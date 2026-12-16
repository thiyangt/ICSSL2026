###############################################################
# Colombo: expanding-window evaluation
#   Training: all data up to 2019, up to 2020, ..., up to 2025
#   Test    : first 12 weeks of the following year (2020, ..., 2026)
# Models   : ARIMA (frequency 52), INGARCH/tscount variants, + naive benchmarks
# Needs    : srilanka_weekly_data in the session
###############################################################
library(tidyverse)
library(forecast)
library(tscount)

DISTRICT   <- "Colombo"
END_YEARS  <- 2019:2025
TEST_WEEKS <- 12
K_FOURIER  <- 3
MASE_LAG   <- 52

# ------------------------------------------------------------
# 1. Colombo weekly series on a regular 52-week-per-year grid
#    (week 53 dropped so frequency = 52 is exact)
# ------------------------------------------------------------
colombo <- srilanka_weekly_data %>%
  filter(district == DISTRICT, week >= 1, week <= 52) %>%
  group_by(year, week) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop") %>%
  complete(year = full_seq(year, 1), week = 1:52) %>%
  arrange(year, week) %>%
  mutate(t = row_number())

# the first year in the file starts at week 52 only: drop the incomplete leading year
first_full_year <- colombo %>% group_by(year) %>% summarise(n = sum(!is.na(cases))) %>%
  filter(n >= 40) %>% slice(1) %>% pull(year)
colombo <- colombo %>% filter(year >= first_full_year) %>% mutate(t = row_number())

cat("Colombo series:", min(colombo$year), "to", max(colombo$year), "| rows:", nrow(colombo),
    "| missing:", sum(is.na(colombo$cases)), "\n")

# ------------------------------------------------------------
# 2. INGARCH specifications (earlier short-lag models + seasonal-lag models)
# ------------------------------------------------------------
specs_short <- tribble(
  ~model,            ~distr,    ~past_obs, ~past_mean, ~fourier,
  "pois_obs1-2",     "poisson", list(1:2), NA,         TRUE,
  "nb_obs1-2",       "nbinom",  list(1:2), NA,         TRUE,
  "pois_obs1_mean1", "poisson", list(1),   1,          TRUE,
  "nb_obs1_mean1",   "nbinom",  list(1),   1,          TRUE
)

lag_sets <- list("L1.52" = c(1, 52), "L1.2.52" = c(1, 2, 52),
                 "L1.2.51.52.53" = c(1, 2, 51, 52, 53))
specs_seas <- expand_grid(lags = names(lag_sets), fourier = c(FALSE, TRUE),
                          distr = c("poisson", "nbinom")) %>%
  mutate(model = paste0(if_else(distr == "poisson", "pois", "nb"), "_", lags,
                        if_else(fourier, "_F", "_noF")),
         past_obs = unname(lag_sets[lags]), past_mean = NA_real_) %>%
  select(model, distr, past_obs, past_mean, fourier)

specs <- bind_rows(specs_short, specs_seas)
cat("INGARCH variants:", nrow(specs), "\n")

# ------------------------------------------------------------
# 3. Forecast functions
# ------------------------------------------------------------
fc_ingarch <- function(ty, h, distr, past_obs, past_mean, use_fourier) {
  y <- as.numeric(ty)
  if (use_fourier) { xr <- fourier(ty, K = K_FOURIER); xn <- fourier(ty, K = K_FOURIER, h = h)
  } else { xr <- NULL; xn <- NULL }
  mod <- list(past_obs = past_obs)
  if (!is.na(past_mean)) mod$past_mean <- past_mean
  fit <- tsglm(y, model = mod, xreg = xr, link = "log", distr = distr)
  list(fc = as.numeric(predict(fit, n.ahead = h, newxreg = xn)$pred), info = "")
}

fc_arima <- function(ty, h, type) {
  ly <- log1p(ty)
  if (type == "auto_arima_seasonal") {          # seasonal ARIMA, frequency 52
    fit <- auto.arima(ly, seasonal = TRUE, stepwise = TRUE, approximation = TRUE)
    f <- forecast(fit, h = h)$mean
  } else {                                      # ARIMA errors + Fourier terms
    xr <- fourier(ty, K = K_FOURIER); xn <- fourier(ty, K = K_FOURIER, h = h)
    fit <- auto.arima(ly, xreg = xr, seasonal = FALSE)
    f <- forecast(fit, h = h, xreg = xn)$mean
  }
  list(fc = pmax(expm1(as.numeric(f)), 0),
       info = paste0("(", paste(arimaorder(fit), collapse = ","), ")"))
}

# ------------------------------------------------------------
# 4. Loop over forecast origins and models
# ------------------------------------------------------------
score <- function(actual, fc, y_tr) {
  err <- actual - fc; nz <- actual != 0
  tibble(MASE = mean(abs(err)) / mean(abs(diff(y_tr, lag = MASE_LAG))),
         MAPE = if (any(nz)) mean(abs(err[nz] / actual[nz])) * 100 else NA_real_,
         RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)))
}

run_one <- function(end_year, model, runner) {
  tr <- colombo %>% filter(year <= end_year)
  te <- colombo %>% filter(year == end_year + 1, week <= TEST_WEEKS)
  y_tr <- as.numeric(na.interp(ts(tr$cases, frequency = 52)))
  ty   <- ts(round(y_tr), frequency = 52,
             start = c(first_full_year, 1))
  h <- nrow(te); actual <- te$cases
  t0 <- Sys.time()
  out <- tryCatch({
    r <- runner(ty, h)
    list(ok = TRUE, fc = r$fc, info = r$info)
  }, error = function(e) list(ok = FALSE, fc = rep(NA_real_, h), info = conditionMessage(e)))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  
  m <- if (out$ok) score(actual, out$fc, as.numeric(ty)) else
    tibble(MASE = NA_real_, MAPE = NA_real_, RMSE = NA_real_, MAE = NA_real_)
  list(
    metrics = bind_cols(tibble(train_end = end_year, test_year = end_year + 1, model = model,
                               n_train = length(ty), info = out$info,
                               status = if (out$ok) "ok" else "error", secs = secs), m),
    fc = tibble(train_end = end_year, model = model, week = te$week,
                actual = actual, forecast = out$fc))
}

runners <- c(
  list(
    naive  = function(ty, h) list(fc = rep(tail(as.numeric(ty), 1), h), info = ""),
    snaive = function(ty, h) list(fc = rep_len(tail(as.numeric(ty), 52), h), info = ""),
    auto_arima_seasonal = function(ty, h) fc_arima(ty, h, "auto_arima_seasonal"),
    auto_arima_fourier  = function(ty, h) fc_arima(ty, h, "auto_arima_fourier")
  ),
  setNames(pmap(specs, function(model, distr, past_obs, past_mean, fourier)
    function(ty, h) fc_ingarch(ty, h, distr, past_obs[[1]], past_mean, fourier)),
    specs$model)
)

grid <- expand_grid(end_year = END_YEARS, model = names(runners))
cat("Fits to run:", nrow(grid), "\n")

res <- pmap(grid, function(end_year, model) {
  message("train up to ", end_year, " | ", model)
  run_one(end_year, model, runners[[model]])
})

acc_colombo <- map_dfr(res, "metrics")
fc_colombo  <- map_dfr(res, "fc")

cat("Failed fits:", sum(acc_colombo$status != "ok"), "of", nrow(acc_colombo), "\n")
print(acc_colombo %>% filter(status != "ok") %>% select(train_end, model, info), n = 30)

# ------------------------------------------------------------
# 5. Reports
# ------------------------------------------------------------
cat("\n--- Accuracy: every model x training period ---\n")
print(acc_colombo %>% filter(status == "ok") %>%
        select(train_end, model, info, MASE, MAPE, RMSE, MAE) %>%
        arrange(train_end, MAPE), n = 40)

summary_model <- acc_colombo %>% filter(status == "ok") %>%
  group_by(model) %>%
  summarise(MASE = mean(MASE, na.rm = TRUE), MAPE = mean(MAPE, na.rm = TRUE),
            RMSE = mean(RMSE, na.rm = TRUE), n_ok = n(), .groups = "drop") %>%
  arrange(MAPE)
cat("\n--- Mean accuracy over the 7 forecast origins ---\n"); print(summary_model, n = Inf)

best_by_origin <- acc_colombo %>% filter(status == "ok", is.finite(MAPE)) %>%
  group_by(train_end) %>% arrange(MAPE, MASE, .by_group = TRUE) %>% slice(1) %>% ungroup() %>%
  select(train_end, test_year, best_model = model, MAPE, MASE, RMSE)
cat("\n--- Best model (by MAPE) for each training period ---\n"); print(best_by_origin)

# MAPE matrix: model x training end year
mape_matrix <- acc_colombo %>% filter(status == "ok") %>%
  select(model, train_end, MAPE) %>%
  pivot_wider(names_from = train_end, values_from = MAPE) %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))
print(mape_matrix, n = Inf, width = Inf)

# ------------------------------------------------------------
# 6. Plots
# ------------------------------------------------------------
top_models <- summary_model$model[1:3]
plot_models <- unique(c(top_models, "auto_arima_seasonal", "auto_arima_fourier", "snaive"))

plot_df <- fc_colombo %>% filter(model %in% plot_models) %>%
  mutate(test_year = train_end + 1)
act_df <- fc_colombo %>% distinct(train_end, week, actual) %>% mutate(test_year = train_end + 1)

p1 <- ggplot() +
  geom_line(data = act_df, aes(week, actual), colour = "black", linewidth = 1) +
  geom_line(data = plot_df, aes(week, forecast, colour = model)) +
  facet_wrap(~ test_year, scales = "free_y") +
  labs(x = "Week of test year", y = "Cases", colour = NULL,
       title = "Colombo: first 12 weeks, actual (black) vs forecasts")
print(p1)

p2 <- acc_colombo %>% filter(status == "ok") %>%
  ggplot(aes(factor(train_end), MASE, group = model, colour = model)) +
  geom_line(alpha = 0.7) + geom_point(size = 1) +
  labs(x = "Training data up to", y = "MASE", colour = NULL,
       title = "Colombo: 12-week MASE by training period") +
  theme(legend.position = "bottom")
print(p2)

write_csv(acc_colombo, "results/colombo_accuracy_by_model_and_origin.csv")
write_csv(fc_colombo,  "results/colombo_forecasts.csv")
write_csv(best_by_origin, "results/colombo_best_model_by_origin.csv")
