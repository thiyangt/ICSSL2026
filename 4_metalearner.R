###############################################################################
# Dengue forecasting for Sri Lanka (district-level, weekly) with a stacked
# meta-learner.
#
#  * Data     : srilanka_weekly_data (year, week, start.date, end.date,
#               district, cases)
#  * Test set : all weeks of 2026 (rolling-origin, genuinely out-of-sample)
#  * Horizon  : H = 1..4 weeks ahead (change CFG$H)
#  * Base models (12)
#      Per-district time-series models
#        1 snaive          seasonal naive (52 weeks)
#        2 naive_ma4       mean of last 4 weeks
#        3 ets             ETS on log1p(cases)
#        4 sarima          SARIMA(2,0,1)(0,1,0)[52] on log1p(cases)
#        5 arima_fourier   Fourier terms + ARIMA errors (explicit AR/MA errors)
#        6 stl_ets         STL (52) + ETS on the seasonally adjusted series
#      Pooled count / ML models (direct multi-horizon, district fixed effects)
#        7 glm_pois        Poisson GLM  (HAC/Newey-West SEs reported)
#        8 glm_nb          Negative-binomial GLM
#        9 gam_nb          NB GAM with cyclic seasonal smooth
#       10 glmnet_pois     Elastic-net Poisson regression
#       11 ranger          Random forest (log1p target)
#       12 xgb_pois        XGBoost, count:poisson objective
#  * Reference set for the meta-learner: many (origin, training-window) splits
#    drawn from the PRE-2026 data (expanding + sliding windows of different
#    lengths). Every reference target lies before 2026 -> no leakage.
#  * Meta-learners: simple average, per-horizon non-negative stacking
#    (glmnet, lower.limits = 0), random forest on residuals, XGBoost on
#    residuals. Chosen by blocked (time-ordered) CV on the reference set.
###############################################################################

#### 0. Packages ##############################################################
pkgs <- c("tidyverse", "lubridate", "forecast", "sandwich", "lmtest", "mgcv",
          "glmnet", "ranger", "xgboost", "future.apply", "MASS")
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)

suppressPackageStartupMessages({
  library(tidyverse); library(lubridate); library(forecast)
  library(sandwich);  library(lmtest);    library(mgcv)
  library(glmnet);    library(ranger);    library(xgboost)
  library(future.apply)
})

#### 1. Configuration #########################################################
CFG <- list(
  data_csv          = "srilanka_weekly_data.csv",  # used only if the object
  # srilanka_weekly_data is
  # not already in memory
  test_year         = 2026,
  H                 = 4,                 # forecast horizons 1..H (weeks)
  min_origin        = 260,               # first reference origin (weeks of history)
  ref_step          = 6,                 # spacing of reference origins (weeks)
  ref_windows       = c(156, 312, Inf),  # training-window lengths (weeks); Inf = expanding
  max_ref_scenarios = 150,               # cap on (origin, window) pairs (runtime control)
  cv_folds          = 5,
  workers           = max(1, parallel::detectCores() - 1),
  cache_dir         = "cache",
  out_dir           = "output",
  seed              = 2026
)
set.seed(CFG$seed)
dir.create(CFG$cache_dir, showWarnings = FALSE)
dir.create(CFG$out_dir,   showWarnings = FALSE)

#### 2. Data preparation ######################################################
if (!exists("srilanka_weekly_data")) {
  srilanka_weekly_data <- readr::read_csv(CFG$data_csv, show_col_types = FALSE)
}

raw <- srilanka_weekly_data %>%
  transmute(year, week, district = as.character(district),
            start = mdy(start.date), end = mdy(end.date), cases)

t0  <- min(raw$start)
raw <- raw %>% mutate(idx = as.integer(round(as.numeric(start - t0) / 7)) + 1L)

T_all     <- max(raw$idx)
districts <- sort(unique(raw$district))
D         <- length(districts)

# weeks x districts matrix of cases (a complete weekly grid)
Y   <- matrix(NA_real_, T_all, D, dimnames = list(NULL, districts))
agg <- raw %>% group_by(idx, district) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop")
Y[cbind(agg$idx, match(agg$district, districts))] <- agg$cases

message(sprintf("Weeks: %d | districts: %d | missing cells to interpolate: %d",
                T_all, D, sum(is.na(Y))))
Y <- apply(Y, 2, function(y) {
  if (anyNA(y)) y <- as.numeric(forecast::na.interp(y))
  pmax(round(y), 0)
})

dates_ext <- t0 + 7 * (0:(T_all + CFG$H + 60))   # includes future dates

year_by_idx <- raw %>% group_by(idx) %>% summarise(year = max(year), .groups = "drop")
first_test_idx <- min(year_by_idx$idx[year_by_idx$year == CFG$test_year])
stopifnot("No rows for the test year found" = is.finite(first_test_idx),
          "Not enough pre-test history"      = first_test_idx > CFG$min_origin + CFG$H + 60)
message(sprintf("Test period: week index %d .. %d (%s .. %s)",
                first_test_idx, T_all,
                format(dates_ext[first_test_idx]), format(dates_ext[T_all])))

# Convenience matrices for meta-features
M4  <- apply(Y, 2, function(y) log1p(as.numeric(stats::filter(y, rep(1/4, 4), sides = 1))))
NAT <- log1p(rowSums(Y))

#### 3. Direct-forecast feature tables (pooled models) ########################
# Row (district d, time t) uses ONLY information up to t and targets week t+h.
build_feat <- function(Y, dates_ext, h, start_t = 60) {
  Tn  <- nrow(Y)
  nat <- log1p(rowSums(Y))
  out <- lapply(seq_len(ncol(Y)), function(d) {
    y   <- Y[, d]
    t   <- start_t:Tn
    tgt <- t + h
    m4  <- as.numeric(stats::filter(y, rep(1/4,  4),  sides = 1))
    m8  <- as.numeric(stats::filter(y, rep(1/8,  8),  sides = 1))
    m13 <- as.numeric(stats::filter(y, rep(1/13, 13), sides = 1))
    si  <- tgt - 52                                   # same week last year (<= t)
    doy <- lubridate::yday(dates_ext[tgt])
    tibble::tibble(
      district = factor(colnames(Y)[d], levels = colnames(Y)),
      t = t, h = h,
      l0 = log1p(y[t]), l1 = log1p(y[t - 1]), l2 = log1p(y[t - 2]), l3 = log1p(y[t - 3]),
      m4 = log1p(m4[t]), m8 = log1p(m8[t]), m13 = log1p(m13[t]),
      seas  = log1p(y[si]),
      seas3 = log1p((y[si - 1] + y[si] + y[pmin(si + 1, t)]) / 3),
      nat0 = nat[t], nat1 = nat[t - 1],
      doy = doy,
      s1 = sin(2 * pi * doy / 365.25), c1 = cos(2 * pi * doy / 365.25),
      s2 = sin(4 * pi * doy / 365.25), c2 = cos(4 * pi * doy / 365.25),
      y  = ifelse(tgt <= Tn, y[pmin(tgt, Tn)], NA_real_)
    )
  })
  dplyr::bind_rows(out)
}
FEAT <- lapply(seq_len(CFG$H), function(h) build_feat(Y, dates_ext, h))

#### 3b. Diagnostic: Poisson GLM with autocorrelation-consistent (HAC) SEs ####
# HAC/panel Newey-West covariance does not change point forecasts; it gives
# valid inference for the coefficients when residuals are serially correlated.
local({
  tr <- FEAT[[1]] %>% filter(t < first_test_idx, !is.na(y))
  m  <- glm(y ~ district + l0 + l1 + l2 + m4 + m8 + m13 + seas3 + nat0 + s1 + c1 + s2 + c2,
            family = poisson, data = tr)
  vc <- tryCatch(
    sandwich::vcovPL(m, cluster = tr$district, order.by = tr$t, lag = "NW"),
    error = function(e) sandwich::vcovHAC(m)
  )
  ct <- lmtest::coeftest(m, vcov. = vc)
  message("\nPoisson GLM (h = 1) with HAC standard errors (non-district terms):")
  print(ct[!grepl("^district", rownames(ct)), , drop = FALSE])
  utils::write.csv(as.data.frame(unclass(ct)),
                   file.path(CFG$out_dir, "poisson_glm_HAC_coefficients.csv"))
})

#### 4. Base models ###########################################################
SERIES_MODELS <- c("snaive", "naive_ma4", "ets", "sarima", "arima_fourier", "stl_ets")
POOLED_MODELS <- c("glm_pois", "glm_nb", "gam_nb", "glmnet_pois", "ranger", "xgb_pois")
ALL_MODELS    <- c(SERIES_MODELS, POOLED_MODELS)

## 4a. per-district time-series models --------------------------------------
fit_series <- function(y, H) {
  n   <- length(y)
  ly  <- log1p(y)
  tsy <- stats::ts(ly, frequency = 52)
  fb  <- rep(mean(utils::tail(y, 4)), H)
  tryf <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) fb)
  
  list(
    snaive    = y[n - 52 + seq_len(H)],
    naive_ma4 = fb,
    ets = tryf(expm1(as.numeric(
      forecast::forecast(forecast::ets(stats::ts(ly), model = "ZZN"), h = H)$mean))),
    sarima = tryf(expm1(as.numeric(
      forecast::forecast(
        forecast::Arima(tsy, order = c(2, 0, 1), seasonal = c(0, 1, 0), method = "CSS"),
        h = H)$mean))),
    arima_fourier = tryf({
      fit <- forecast::auto.arima(tsy, xreg = forecast::fourier(tsy, K = 4),
                                  seasonal = FALSE, max.p = 3, max.q = 2,
                                  stepwise = TRUE, approximation = TRUE)
      expm1(as.numeric(forecast::forecast(
        fit, xreg = forecast::fourier(tsy, K = 4, h = H))$mean))
    }),
    stl_ets = tryf(expm1(as.numeric(
      forecast::stlf(tsy, h = H, s.window = "periodic", robust = TRUE)$mean)))
  )
}

## 4b. pooled count / ML models (direct forecasts) ---------------------------
FEAT_COLS <- c("district", "l0", "l1", "l2", "l3", "m4", "m8", "m13", "seas", "seas3",
               "nat0", "nat1", "doy", "s1", "c1", "s2", "c2")

fit_pooled <- function(train, test) {
  fb <- expm1(test$m4)
  f_glm <- y ~ district + l0 + l1 + l2 + m4 + m8 + m13 + seas3 + nat0 + s1 + c1 + s2 + c2
  f_mm  <- ~ district + l0 + l1 + l2 + m4 + m8 + m13 + seas3 + nat0 + s1 + c1 + s2 + c2
  tryf  <- function(expr) tryCatch(suppressWarnings(as.numeric(expr)), error = function(e) fb)
  
  glm_pois <- tryf({
    m <- glm(f_glm, family = poisson, data = train)
    predict(m, test, type = "response")
  })
  glm_nb <- tryf({
    m <- MASS::glm.nb(f_glm, data = train, control = glm.control(maxit = 50))
    predict(m, test, type = "response")
  })
  gam_nb <- tryf({
    m <- tryCatch(
      mgcv::bam(y ~ district + s(l0, k = 6) + s(m4, k = 6) + s(m13, k = 6) +
                  s(seas3, k = 6) + s(nat0, k = 6) + s(doy, bs = "cc", k = 8),
                family = mgcv::nb(), data = train, method = "fREML",
                knots = list(doy = c(0.5, 366.5))),
      error = function(e)
        mgcv::bam(y ~ district + s(l0, k = 6) + s(m4, k = 6) + s(seas3, k = 6) +
                    s(doy, bs = "cc", k = 8),
                  family = poisson(), data = train, method = "fREML",
                  knots = list(doy = c(0.5, 366.5))))
    predict(m, test, type = "response")
  })
  glmnet_pois <- tryf({
    x  <- model.matrix(f_mm, train)[, -1, drop = FALSE]
    xt <- model.matrix(f_mm, test)[, -1, drop = FALSE]
    cv <- glmnet::cv.glmnet(x, train$y, family = "poisson", alpha = 0.5, nfolds = 5)
    predict(cv, xt, s = "lambda.min", type = "response")
  })
  rf <- tryf({
    trn <- as.data.frame(train[, FEAT_COLS]); trn$ylog <- log1p(train$y)
    m <- ranger::ranger(ylog ~ ., data = trn, num.trees = 300, min.node.size = 5,
                        num.threads = 1, respect.unordered.factors = "order", seed = 1)
    expm1(predict(m, as.data.frame(test[, FEAT_COLS]))$predictions)
  })
  xgb <- tryf({
    prep <- function(d) { z <- as.data.frame(d[, FEAT_COLS]); z$district <- as.integer(z$district); as.matrix(z) }
    dtr  <- xgboost::xgb.DMatrix(prep(train), label = train$y)
    bst  <- xgboost::xgb.train(
      params = list(objective = "count:poisson", eta = 0.05, max_depth = 4,
                    subsample = 0.8, colsample_bytree = 0.8, nthread = 1),
      data = dtr, nrounds = 250, verbose = 0)
    predict(bst, prep(test))
  })
  
  list(glm_pois = glm_pois, glm_nb = glm_nb, gam_nb = gam_nb,
       glmnet_pois = glmnet_pois, ranger = rf, xgb_pois = xgb)
}

#### 5. Run all base models for one forecast origin / training window #########
run_scenario <- function(o, W, H, Y, FEAT, dates_ext) {
  Dn    <- ncol(Y)
  start <- if (is.finite(W)) max(1, o - W + 1) else 1
  caps  <- unname(5 * apply(Y[1:o, , drop = FALSE], 2, max) + 10)  # sanity cap
  
  ser <- dplyr::bind_rows(lapply(seq_len(Dn), function(d) {
    p <- fit_series(Y[start:o, d], H)
    tibble::tibble(district = colnames(Y)[d],
                   h        = rep(seq_len(H), length(p)),
                   model    = rep(names(p), each = H),
                   pred     = unlist(p, use.names = FALSE))
  }))
  
  poo <- dplyr::bind_rows(lapply(seq_len(H), function(h) {
    fh <- FEAT[[h]]
    tr <- fh[fh$t >= max(60, start) & fh$t <= o - h, ]
    te <- fh[fh$t == o, ]
    p  <- fit_pooled(tr, te)
    dplyr::bind_rows(lapply(names(p), function(nm)
      tibble::tibble(district = as.character(te$district), h = h, model = nm,
                     pred = as.numeric(p[[nm]]))))
  }))
  
  out <- dplyr::bind_rows(ser, poo)
  cap <- caps[match(out$district, colnames(Y))]
  out$pred       <- ifelse(is.finite(out$pred), pmin(pmax(out$pred, 0), cap), NA_real_)
  out$origin     <- o
  out$window     <- W
  out$target_idx <- o + out$h
  out
}

run_grid <- function(grid, label) {
  if (CFG$workers > 1) future::plan(future::multisession, workers = CFG$workers)
  else                 future::plan(future::sequential)
  message(sprintf("[%s] %d scenarios on %d worker(s) ...", label, nrow(grid), CFG$workers))
  t_start <- Sys.time()
  res <- future.apply::future_lapply(
    seq_len(nrow(grid)),
    function(i) tryCatch(run_scenario(grid$o[i], grid$W[i], CFG$H, Y, FEAT, dates_ext),
                         error = function(e) NULL),
    future.seed = TRUE,
    future.packages = c("tidyverse", "forecast", "mgcv", "glmnet", "ranger", "xgboost"))
  future::plan(future::sequential)
  message(sprintf("[%s] done in %.1f min", label,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  dplyr::bind_rows(res)
}

#### 6. Reference set for the meta-learner (PRE-2026 only) ####################
# Many different train/test splits: varying forecast origin and training window
# (sliding 3y, sliding 6y, expanding). Targets always before the test year.
ref_file <- file.path(CFG$cache_dir, "ref_long.rds")
if (file.exists(ref_file)) {
  ref_long <- readRDS(ref_file)
  message("Loaded cached reference set.")
} else {
  origins_ref <- seq(CFG$min_origin, first_test_idx - 1 - CFG$H, by = CFG$ref_step)
  grid_ref <- tidyr::expand_grid(o = origins_ref, W = CFG$ref_windows) %>%
    filter(is.infinite(W) | o >= W)
  if (nrow(grid_ref) > CFG$max_ref_scenarios)
    grid_ref <- dplyr::slice_sample(grid_ref, n = CFG$max_ref_scenarios)
  ref_long <- run_grid(grid_ref, "reference set")
  saveRDS(ref_long, ref_file)
}

#### 7. Evaluation forecasts for 2026 (rolling origin, expanding window) ######
eval_file <- file.path(CFG$cache_dir, "eval_long.rds")
if (file.exists(eval_file)) {
  eval_long_raw <- readRDS(eval_file)
  message("Loaded cached 2026 base forecasts.")
} else {
  grid_eval <- tibble::tibble(o = (first_test_idx - 1):(T_all - 1), W = Inf)
  eval_long_raw <- run_grid(grid_eval, "2026 evaluation")
  saveRDS(eval_long_raw, eval_file)
}

#### 8. Build meta-learning frames ############################################
make_meta_frame <- function(long) {
  w <- long %>%
    mutate(p = log1p(pred)) %>%
    dplyr::select(district, origin, window, h, target_idx, model, p) %>%
    tidyr::pivot_wider(names_from = model, values_from = p)
  for (m in setdiff(ALL_MODELS, names(w))) w[[m]] <- NA_real_
  
  mat <- as.matrix(w[, ALL_MODELS])
  na  <- which(is.na(mat), arr.ind = TRUE)
  if (nrow(na)) { rm <- rowMeans(mat, na.rm = TRUE); mat[na] <- rm[na[, 1]] }
  w[ALL_MODELS] <- tibble::as_tibble(mat)
  
  dc  <- match(w$district, colnames(Y))
  doy <- lubridate::yday(dates_ext[w$target_idx])
  w$l0       <- log1p(Y[cbind(w$origin, dc)])
  w$m4       <- M4[cbind(w$origin, dc)]
  w$nat0     <- NAT[w$origin]
  w$s1       <- sin(2 * pi * doy / 365.25)
  w$c1       <- cos(2 * pi * doy / 365.25)
  w$ens_sd   <- apply(mat, 1, sd)
  ok         <- w$target_idx <= T_all
  w$y_act    <- ifelse(ok, Y[cbind(pmin(w$target_idx, T_all), dc)], NA_real_)
  w$y_log    <- log1p(w$y_act)
  w
}

ref_w  <- make_meta_frame(ref_long)  %>% filter(!is.na(y_log))
eval_w <- make_meta_frame(eval_long_raw) %>% filter(!is.na(y_log))
stopifnot("Reference targets leak into the test year" =
            max(ref_w$target_idx) < first_test_idx,
          "Evaluation targets must be in the test year" =
            min(eval_w$target_idx) >= first_test_idx)
message(sprintf("Reference rows: %d | evaluation rows: %d", nrow(ref_w), nrow(eval_w)))

#### 9. Meta-learners #########################################################
AUX        <- c("h", "l0", "m4", "nat0", "s1", "c1", "ens_sd")
META_TYPES <- c("avg", "nnls_h", "ranger_resid", "xgb_resid")

fit_meta <- function(type, tr) {
  base    <- ALL_MODELS
  avg_fun <- function(d) rowMeans(as.matrix(d[, base]))
  
  if (type == "avg") return(list(predict = avg_fun))
  
  if (type == "nnls_h") {            # non-negative stacking, one fit per horizon
    hs   <- sort(unique(tr$h))
    fits <- lapply(hs, function(hh) {
      d <- tr[tr$h == hh, ]
      glmnet::cv.glmnet(as.matrix(d[, base]), d$y_log, alpha = 0,
                        lower.limits = 0, standardize = FALSE, nfolds = 5)
    })
    names(fits) <- hs
    return(list(
      fits = fits,
      predict = function(d) {
        out <- rep(NA_real_, nrow(d))
        for (hh in names(fits)) {
          i <- d$h == as.numeric(hh)
          if (any(i)) out[i] <- as.numeric(
            predict(fits[[hh]], as.matrix(d[i, base]), s = "lambda.min"))
        }
        out
      }))
  }
  
  # residual learners: learn the correction to the simple ensemble mean
  cols <- c(base, AUX)
  r    <- tr$y_log - avg_fun(tr)
  if (type == "ranger_resid") {
    df <- as.data.frame(tr[, cols]); df$r <- r
    rf <- ranger::ranger(r ~ ., data = df, num.trees = 500, min.node.size = 30,
                         seed = 1)
    return(list(model = rf, predict = function(d)
      avg_fun(d) + predict(rf, as.data.frame(d[, cols]))$predictions))
  }
  if (type == "xgb_resid") {
    dtr <- xgboost::xgb.DMatrix(as.matrix(tr[, cols]), label = r)
    bst <- xgboost::xgb.train(
      params = list(objective = "reg:squarederror", eta = 0.03, max_depth = 3,
                    subsample = 0.7, colsample_bytree = 0.7, min_child_weight = 20,
                    nthread = max(1, CFG$workers)),
      data = dtr, nrounds = 300, verbose = 0)
    return(list(model = bst, predict = function(d)
      avg_fun(d) + predict(bst, as.matrix(d[, cols]))))
  }
  stop("unknown meta type")
}

## 9a. blocked (time-ordered) cross-validation on the reference set ----------
K <- CFG$cv_folds
brk <- unique(quantile(ref_w$origin, seq(0, 1, length.out = K + 1)))
ref_w$fold <- cut(ref_w$origin, breaks = brk, include.lowest = TRUE, labels = FALSE)

cv_pred <- setNames(lapply(META_TYPES, function(x) rep(NA_real_, nrow(ref_w))), META_TYPES)
for (k in sort(unique(ref_w$fold))) {
  te_i <- ref_w$fold == k
  rng  <- range(ref_w$origin[te_i])
  # purge training rows whose origin is within H weeks of the held-out block
  tr_i <- ref_w$origin < rng[1] - CFG$H | ref_w$origin > rng[2] + CFG$H
  for (ty in META_TYPES) {
    fit <- fit_meta(ty, ref_w[tr_i, ])
    cv_pred[[ty]][te_i] <- fit$predict(ref_w[te_i, ])
  }
}

rmse <- function(a, b) sqrt(mean((a - b)^2))
cv_tab <- bind_rows(
  tibble(model = ALL_MODELS, kind = "base",
         cv_rmse_log = sapply(ALL_MODELS, function(m) rmse(ref_w$y_log, ref_w[[m]]))),
  tibble(model = paste0("meta_", META_TYPES), kind = "meta",
         cv_rmse_log = sapply(META_TYPES, function(m) rmse(ref_w$y_log, cv_pred[[m]])))
) %>% arrange(cv_rmse_log)
message("\nBlocked-CV RMSE (log1p scale) on the reference set:")
print(cv_tab, n = Inf)
write_csv(cv_tab, file.path(CFG$out_dir, "reference_set_cv_scores.csv"))

best_meta <- META_TYPES[which.min(sapply(META_TYPES, function(m) rmse(ref_w$y_log, cv_pred[[m]])))]
message("Selected meta-learner (by blocked CV): ", best_meta)

## 9b. conformal-style prediction intervals from CV residuals (per horizon) ---
res_cv <- ref_w$y_log - cv_pred[[best_meta]]
q_tab  <- tibble(h = sort(unique(ref_w$h))) %>%
  rowwise() %>%
  mutate(q025 = quantile(res_cv[ref_w$h == h], 0.025),
         q10  = quantile(res_cv[ref_w$h == h], 0.10),
         q90  = quantile(res_cv[ref_w$h == h], 0.90),
         q975 = quantile(res_cv[ref_w$h == h], 0.975)) %>% ungroup()

## 9c. final fits on the FULL reference set -----------------------------------
meta_fits <- setNames(lapply(META_TYPES, fit_meta, tr = ref_w), META_TYPES)

# stacking weights (per horizon) for interpretation
w_tab <- bind_rows(lapply(names(meta_fits$nnls_h$fits), function(hh) {
  cf <- as.matrix(coef(meta_fits$nnls_h$fits[[hh]], s = "lambda.min"))
  tibble(h = as.numeric(hh), term = rownames(cf), weight = as.numeric(cf))
}))
write_csv(w_tab, file.path(CFG$out_dir, "nnls_stacking_weights.csv"))

#### 10. Evaluation on 2026 ###################################################
for (ty in META_TYPES) eval_w[[paste0("meta_", ty)]] <- meta_fits[[ty]]$predict(eval_w)

score_cols <- c(ALL_MODELS, paste0("meta_", META_TYPES))
eval_long <- eval_w %>%
  dplyr::select(district, origin, h, target_idx, y_act, all_of(score_cols)) %>%
  pivot_longer(all_of(score_cols), names_to = "model", values_to = "pred_log") %>%
  mutate(pred = pmax(expm1(pred_log), 0),
         kind = ifelse(startsWith(model, "meta_"), "meta", "base"))

metrics <- function(d) d %>%
  summarise(n = n(),
            MAE   = mean(abs(y_act - pred)),
            RMSE  = sqrt(mean((y_act - pred)^2)),
            RMSLE = sqrt(mean((log1p(y_act) - log1p(pred))^2)),
            bias  = mean(pred - y_act), .groups = "drop")

res_overall <- eval_long %>% group_by(model, kind) %>% metrics() %>% arrange(RMSE)
res_by_h    <- eval_long %>% group_by(model, kind, h) %>% metrics() %>% arrange(h, RMSE)
res_national <- eval_long %>%
  group_by(model, kind, h, target_idx) %>%
  summarise(y_act = sum(y_act), pred = sum(pred), .groups = "drop") %>%
  mutate(pred_log = log1p(pred)) %>%
  group_by(model, kind) %>% metrics() %>% arrange(RMSE)

message("\n==== 2026 out-of-sample accuracy, district level (all horizons) ====")
print(res_overall, n = Inf)
message("\n==== 2026 out-of-sample accuracy, national total ====")
print(res_national, n = Inf)

write_csv(res_overall,  file.path(CFG$out_dir, "results_2026_district_overall.csv"))
write_csv(res_by_h,     file.path(CFG$out_dir, "results_2026_district_by_horizon.csv"))
write_csv(res_national, file.path(CFG$out_dir, "results_2026_national.csv"))

# Prediction-interval coverage of the selected meta-learner
pi_tab <- eval_w %>%
  mutate(fit = .data[[paste0("meta_", best_meta)]]) %>%
  left_join(q_tab, by = "h") %>%
  mutate(lo95 = pmax(expm1(fit + q025), 0), hi95 = expm1(fit + q975),
         lo80 = pmax(expm1(fit + q10),  0), hi80 = expm1(fit + q90),
         pred = pmax(expm1(fit), 0))
cov_tab <- pi_tab %>% group_by(h) %>%
  summarise(cover80 = mean(y_act >= lo80 & y_act <= hi80),
            cover95 = mean(y_act >= lo95 & y_act <= hi95), .groups = "drop")
message("\nEmpirical coverage of the meta-learner intervals in 2026:")
print(cov_tab)
write_csv(cov_tab, file.path(CFG$out_dir, "interval_coverage_2026.csv"))

pi_out <- pi_tab %>%
  transmute(district, origin_date = dates_ext[origin], target_date = dates_ext[target_idx],
            h, actual = y_act, forecast = pred, lo80, hi80, lo95, hi95)
write_csv(pi_out, file.path(CFG$out_dir, "meta_forecasts_2026.csv"))

#### 11. Plots ################################################################
best_base <- res_overall %>% filter(kind == "base") %>% slice(1) %>% pull(model)
plot_models <- c(paste0("meta_", best_meta), best_base)

nat_df <- eval_long %>%
  filter(model %in% plot_models, h %in% c(1, CFG$H)) %>%
  group_by(model, h, target_idx) %>%
  summarise(actual = sum(y_act), forecast = sum(pred), .groups = "drop") %>%
  mutate(date = dates_ext[target_idx], h = paste0("h = ", h, " week(s)"))

p1 <- ggplot(nat_df, aes(date)) +
  geom_line(aes(y = actual), colour = "black", linewidth = 0.9) +
  geom_line(aes(y = forecast, colour = model), linewidth = 0.8) +
  facet_wrap(~h, ncol = 1) +
  labs(title = "Sri Lanka dengue, national weekly cases, 2026 out-of-sample",
       subtitle = "Black = observed; coloured = forecasts", x = NULL, y = "Cases", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(CFG$out_dir, "national_forecast_2026.png"), p1, width = 9, height = 6, dpi = 150)

p2 <- res_overall %>%
  mutate(model = forcats::fct_reorder(model, RMSE)) %>%
  ggplot(aes(model, RMSE, fill = kind)) + geom_col() + coord_flip() +
  labs(title = "District-level RMSE in 2026 (all horizons)", x = NULL, y = "RMSE (cases)") +
  theme_minimal(base_size = 12)
ggsave(file.path(CFG$out_dir, "model_rmse_2026.png"), p2, width = 8, height = 6, dpi = 150)

message("\nFinished. Outputs written to: ", normalizePath(CFG$out_dir))