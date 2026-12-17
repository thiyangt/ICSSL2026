###############################################################
# Colombo: forecast origin = end of 2025, training windows of 2..10 years
#   y2 = 2024-2025, y3 = 2023-2025, ..., y10 = 2016-2025
#   Test = weeks 1-12 of 2026
# Models: naive, snaive, auto.arima (seasonal, frequency 52), auto.arima + Fourier,
#         16 INGARCH (tscount) variants
# Needs : srilanka_weekly_data in the session
###############################################################
library(tidyverse)
library(forecast)
library(tscount)
library(denguedatahub)

DISTRICT   <- "Colombo"
ORIGIN     <- 2025
WINDOWS    <- 2:10
TEST_WEEKS <- 12
K_FOURIER  <- 3
MASE_LAG   <- 52

# ---- data: regular 52 weeks per year (week 53 dropped) ----
colombo <- srilanka_weekly_data %>%
  filter(district == DISTRICT, week >= 1, week <= 52) %>%
  group_by(year, week) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop") %>%
  complete(year = full_seq(year, 1), week = 1:52) %>%
  arrange(year, week)

test <- colombo %>% filter(year == ORIGIN + 1, week <= TEST_WEEKS)
stopifnot(nrow(test) == TEST_WEEKS)
cat("Test weeks:", nrow(test), "| actual:", paste(test$cases, collapse = " "), "\n")

# ---- INGARCH specs (same 16 as before) ----
specs_short <- tribble(
  ~model,            ~distr,    ~past_obs, ~past_mean, ~fourier,
  "pois_obs1-2",     "poisson", list(1:2), NA,         TRUE,
  "nb_obs1-2",       "nbinom",  list(1:2), NA,         TRUE,
  "pois_obs1_mean1", "poisson", list(1),   1,          TRUE,
  "nb_obs1_mean1",   "nbinom",  list(1),   1,          TRUE)
lag_sets <- list("L1.52" = c(1, 52), "L1.2.52" = c(1, 2, 52),
                 "L1.2.51.52.53" = c(1, 2, 51, 52, 53))
specs_seas <- expand_grid(lags = names(lag_sets), fourier = c(FALSE, TRUE),
                          distr = c("poisson", "nbinom")) %>%
  mutate(model = paste0(if_else(distr == "poisson", "pois", "nb"), "_", lags,
                        if_else(fourier, "_F", "_noF")),
         past_obs = unname(lag_sets[lags]), past_mean = NA_real_) %>%
  select(model, distr, past_obs, past_mean, fourier)
specs <- bind_rows(specs_short, specs_seas)

fc_ingarch <- function(ty, h, distr, past_obs, past_mean, use_fourier) {
  y <- as.numeric(ty)
  if (max(past_obs) + 20 >= length(y)) stop("window too short for lag ", max(past_obs))
  if (use_fourier) { xr <- fourier(ty, K = K_FOURIER); xn <- fourier(ty, K = K_FOURIER, h = h)
  } else { xr <- NULL; xn <- NULL }
  mod <- list(past_obs = past_obs)
  if (!is.na(past_mean)) mod$past_mean <- past_mean
  fit <- tsglm(y, model = mod, xreg = xr, link = "log", distr = distr)
  list(fc = as.numeric(predict(fit, n.ahead = h, newxreg = xn)$pred), info = "")
}

fc_arima <- function(ty, h, type) {
  ly <- log1p(ty)
  if (type == "auto_arima_seasonal") {
    fit <- auto.arima(ly, seasonal = TRUE, stepwise = TRUE, approximation = TRUE)
    f <- forecast(fit, h = h)$mean
  } else {
    xr <- fourier(ty, K = K_FOURIER); xn <- fourier(ty, K = K_FOURIER, h = h)
    fit <- auto.arima(ly, xreg = xr, seasonal = FALSE)
    f <- forecast(fit, h = h, xreg = xn)$mean
  }
  list(fc = pmax(expm1(as.numeric(f)), 0),
       info = paste0("(", paste(arimaorder(fit), collapse = ","), ")"))
}

runners <- c(
  list(
    naive  = function(ty, h) list(fc = rep(tail(as.numeric(ty), 1), h), info = ""),
    snaive = function(ty, h) list(fc = rep_len(tail(as.numeric(ty), 52), h), info = ""),
    auto_arima_seasonal = function(ty, h) fc_arima(ty, h, "auto_arima_seasonal"),
    auto_arima_fourier  = function(ty, h) fc_arima(ty, h, "auto_arima_fourier")),
  setNames(pmap(specs, function(model, distr, past_obs, past_mean, fourier)
    function(ty, h) fc_ingarch(ty, h, distr, past_obs[[1]], past_mean, fourier)),
    specs$model))

score <- function(actual, fc, y_tr) {
  err <- actual - fc; nz <- actual != 0
  tibble(MASE = mean(abs(err)) / mean(abs(diff(y_tr, lag = MASE_LAG))),
         MAPE = if (any(nz)) mean(abs(err[nz] / actual[nz])) * 100 else NA_real_,
         RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)))
}

run_one <- function(n_years, model) {
  tr <- colombo %>% filter(year > ORIGIN - n_years, year <= ORIGIN)
  y_tr <- round(as.numeric(na.interp(ts(tr$cases, frequency = 52))))
  ty <- ts(y_tr, frequency = 52, start = c(ORIGIN - n_years + 1, 1))
  h <- nrow(test)
  out <- tryCatch({ r <- runners[[model]](ty, h); list(ok = TRUE, fc = r$fc, info = r$info) },
                  error = function(e) list(ok = FALSE, fc = rep(NA_real_, h), info = conditionMessage(e)))
  m <- if (out$ok) score(test$cases, out$fc, y_tr) else
    tibble(MASE = NA_real_, MAPE = NA_real_, RMSE = NA_real_, MAE = NA_real_)
  list(metrics = bind_cols(tibble(n_years = n_years, train = paste0(ORIGIN - n_years + 1, "-", ORIGIN),
                                  model = model, info = out$info,
                                  status = if (out$ok) "ok" else "error"), m),
       fc = tibble(n_years = n_years, model = model, week = test$week,
                   actual = test$cases, forecast = out$fc))
}

grid <- expand_grid(n_years = WINDOWS, model = names(runners))
cat("Fits to run:", nrow(grid), "\n")
res <- pmap(grid, function(n_years, model) { message(n_years, "y | ", model); run_one(n_years, model) })

acc <- map_dfr(res, "metrics"); fc <- map_dfr(res, "fc")
cat("Failed fits:", sum(acc$status != "ok"), "of", nrow(acc), "\n")
print(acc %>% filter(status != "ok") %>% select(n_years, model, info), n = 40)

# ---- reports ----
ok <- acc %>% filter(status == "ok")
cat("\n--- Best model by MAPE for each window ---\n")
best_by_window <- ok %>% filter(is.finite(MAPE)) %>% group_by(n_years, train) %>%
  arrange(MAPE, MASE, .by_group = TRUE) %>% slice(1) %>% ungroup() %>%
  select(n_years, train, best_model = model, MAPE, MASE, RMSE)
print(best_by_window)

cat("\n--- MAPE matrix: model x training length ---\n")
mape_matrix <- ok %>% select(model, n_years, MAPE) %>%
  pivot_wider(names_from = n_years, values_from = MAPE, names_prefix = "y") %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))
print(mape_matrix, n = Inf, width = Inf)

cat("\n--- Mean accuracy by model over windows ---\n")
print(ok %>% group_by(model) %>%
        summarise(MAPE = mean(MAPE, na.rm = TRUE), MASE = mean(MASE, na.rm = TRUE),
                  RMSE = mean(RMSE, na.rm = TRUE), .groups = "drop") %>% arrange(MAPE), n = Inf)

cat("\n--- Mean accuracy by window over models ---\n")
print(ok %>% group_by(n_years) %>%
        summarise(MAPE = mean(MAPE, na.rm = TRUE), MASE = mean(MASE, na.rm = TRUE),
                  RMSE = mean(RMSE, na.rm = TRUE), .groups = "drop"))

# ---- plots ----
p1 <- ggplot(ok, aes(n_years, MASE, colour = model)) + geom_line() + geom_point(size = 1) +
  scale_x_continuous(breaks = WINDOWS) +
  labs(x = "Training window (years, ending 2025)", y = "MASE", colour = NULL,
       title = "Colombo: 12-week MASE (weeks 1-12 of 2026) by training length") +
  theme(legend.position = "bottom")
print(p1)

p1 <- ggplot(ok, aes(x = as.character(model), y = MASE, fill = model)) +
  geom_col(position = "dodge", width = 0.7) +
  facet_wrap(~ n_years, scales = "free_x") +
  labs(
    x = "Model",
    y = "MASE",
    fill = NULL,
    title = "Colombo: 12-week MASE by training window",
    subtitle = "Forecast evaluation: weeks 1–12 of 2026"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  )

print(p1)


top3 <- ok %>% group_by(model) %>% summarise(m = mean(MASE, na.rm = TRUE)) %>% slice_min(m, n = 3) %>% pull(model)
p2 <- ggplot() +
  geom_line(data = distinct(fc, week, actual), aes(week, actual), linewidth = 1) +
  geom_line(data = fc %>% filter(model %in% c(top3, "auto_arima_fourier", "snaive")),
            aes(week, forecast, colour = model)) +
  facet_wrap(~ n_years, labeller = label_both) +
  labs(x = "Week of 2026", y = "Cases", colour = NULL, title = "Actual (black) vs forecasts by training length")
print(p2)

write_csv(acc, "results/colombo_origin2025_accuracy.csv")
write_csv(fc,  "results/colombo_origin2025_forecasts.csv")
write_csv(best_by_window, "results/colombo_origin2025_best_by_window.csv")