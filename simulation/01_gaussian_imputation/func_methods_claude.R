# Estimators of the marginal Corr(Y, Z) for simulation 01
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Every method consumes one `gaussimp_dataset` and returns one row of the same
# shape (see .method_row). Methods that draw noise sub-seed from the dataset's
# seed_number: 10 * seed + 4 (stochastic), +5 (multiple), +6 (bootstrap),
# +7 (shared-noise failure), +8 (wrong-source failure).

# Shared helpers ----------------------------------------------------------------

# Simple regression of `response` on x, with the closed forms (not lm()) so the
# estimated residual sd uses the n - 2 divisor and the formulas stay visible.
.fit_simple <- function(df, response){
  x_vec <- df$x
  y_vec <- df[[response]]
  slope_val <- stats::cov(x_vec, y_vec) / stats::var(x_vec)
  intercept_val <- mean(y_vec) - slope_val * mean(x_vec)
  resid_vec <- y_vec - intercept_val - slope_val * x_vec

  list(intercept = intercept_val,
       rho = stats::cor(x_vec, y_vec),
       resid_sd = sqrt(sum(resid_vec^2) / (length(x_vec) - 2)),
       slope = slope_val)
}

.predict_simple <- function(fit, x_vec){
  fit$intercept + fit$slope * x_vec
}

# One row per method. `failed` is TRUE when the estimate is not a finite
# number; the estimate is then NA, never a fabricated value.
.method_row <- function(method,
                        estimate,
                        ci_lo = NA_real_,
                        ci_hi = NA_real_,
                        ci_delta_lo = NA_real_,
                        ci_delta_hi = NA_real_,
                        planted = FALSE){
  failed <- !is.finite(estimate)
  if(failed) estimate <- NA_real_

  data.frame(method = method,
             estimate = estimate,
             ci_lo = ci_lo,
             ci_hi = ci_hi,
             ci_delta_lo = ci_delta_lo,
             ci_delta_hi = ci_delta_hi,
             planted = planted,
             failed = failed,
             stringsAsFactors = FALSE)
}

# Imputation methods ------------------------------------------------------------

# Deterministic imputation (also planted failure (a) of the metric audit): in S3 both imputed channels are exact linear
# functions of X, so the sample correlation is +/-1 whatever the truth is.
.method_det_impute <- function(dataset, fit_y, fit_z){
  yhat_vec <- .predict_simple(fit_y, dataset$s3)
  zhat_vec <- .predict_simple(fit_z, dataset$s3)

  .method_row("det_impute",
              suppressWarnings(stats::cor(yhat_vec, zhat_vec)),
              planted = TRUE)
}

# Stochastic imputation with independent residual draws for Y and Z.
.method_stoch_impute <- function(dataset, fit_y, fit_z){
  n3 <- length(dataset$s3)
  set.seed(10 * dataset$seed_number + 4)
  ytil_vec <- .predict_simple(fit_y, dataset$s3) +
    stats::rnorm(n3, sd = fit_y$resid_sd)
  ztil_vec <- .predict_simple(fit_z, dataset$s3) +
    stats::rnorm(n3, sd = fit_z$resid_sd)

  .method_row("stoch_impute", stats::cor(ytil_vec, ztil_vec))
}

# `num_imputations` stochastic imputations; the point estimate is the mean of
# the per-imputation sample correlations (Rubin's rule for the estimate).
.method_multi_impute <- function(dataset, fit_y, fit_z, num_imputations){
  n3 <- length(dataset$s3)
  yhat_vec <- .predict_simple(fit_y, dataset$s3)
  zhat_vec <- .predict_simple(fit_z, dataset$s3)

  set.seed(10 * dataset$seed_number + 5)
  cor_vec <- rep(NA_real_, num_imputations)
  for(i in seq_len(num_imputations)){
    ytil_vec <- yhat_vec + stats::rnorm(n3, sd = fit_y$resid_sd)
    ztil_vec <- zhat_vec + stats::rnorm(n3, sd = fit_z$resid_sd)
    cor_vec[i] <- stats::cor(ytil_vec, ztil_vec)
  }

  .method_row("multi_impute", mean(cor_vec))
}

# Closed-form routes ------------------------------------------------------------

# rho_xy_hat * rho_xz_hat, with a nonparametric bootstrap interval (S1 and S2
# resampled independently) and the delta-method interval as the check:
#   Var ~ rho_xz^2 (1 - rho_xy^2)^2 / n1 + rho_xy^2 (1 - rho_xz^2)^2 / n2
.method_product <- function(dataset, fit_y, fit_z, num_boot){
  est_val <- fit_y$rho * fit_z$rho
  n1 <- nrow(dataset$s1)
  n2 <- nrow(dataset$s2)

  set.seed(10 * dataset$seed_number + 6)
  boot_vec <- rep(NA_real_, num_boot)
  for(i in seq_len(num_boot)){
    idx1_vec <- sample.int(n1, n1, replace = TRUE)
    idx2_vec <- sample.int(n2, n2, replace = TRUE)
    boot_vec[i] <- stats::cor(dataset$s1$x[idx1_vec], dataset$s1$y[idx1_vec]) *
      stats::cor(dataset$s2$x[idx2_vec], dataset$s2$z[idx2_vec])
  }
  boot_ci_vec <- stats::quantile(boot_vec, c(0.025, 0.975), names = FALSE)

  se_val <- sqrt(fit_z$rho^2 * (1 - fit_y$rho^2)^2 / n1 +
                   fit_y$rho^2 * (1 - fit_z$rho^2)^2 / n2)

  .method_row("product", est_val,
              ci_lo = boot_ci_vec[1], ci_hi = boot_ci_vec[2],
              ci_delta_lo = est_val - 1.96 * se_val,
              ci_delta_hi = est_val + 1.96 * se_val)
}

# The identified interval: product -/+ estimated width. This is the sensitivity
# analysis at delta_0 = -1 and +1, reported as one row (estimate = the delta_0 =
# 0 value; ci_lo, ci_hi = the delta_0 = -1, +1 values).
.method_identified_interval <- function(fit_y, fit_z){
  est_val <- fit_y$rho * fit_z$rho
  width_val <- sqrt((1 - fit_y$rho^2) * (1 - fit_z$rho^2))

  .method_row("identified_interval", est_val,
              ci_lo = est_val - width_val, ci_hi = est_val + width_val)
}

# The ceiling: sample correlation in a source where Y and Z are co-observed.
.method_oracle_s4 <- function(dataset){
  if(is.null(dataset$s4)) return(.method_row("oracle_s4", NA_real_))

  .method_row("oracle_s4", stats::cor(dataset$s4$y, dataset$s4$z))
}

# Planted failures --------------------------------------------------------------

# Y and Z receive the *same* standard-normal residual draw (a shared seed, the
# GenFI random-number artifact): the correlation lands at the top of the
# identified interval, rho_xy * rho_xz + w.
.method_shared_noise <- function(dataset, fit_y, fit_z){
  n3 <- length(dataset$s3)
  set.seed(10 * dataset$seed_number + 7)
  shared_vec <- stats::rnorm(n3)
  ytil_vec <- .predict_simple(fit_y, dataset$s3) + fit_y$resid_sd * shared_vec
  ztil_vec <- .predict_simple(fit_z, dataset$s3) + fit_z$resid_sd * shared_vec

  .method_row("shared_noise", stats::cor(ytil_vec, ztil_vec), planted = TRUE)
}

# Z is imputed with the model fitted for Y (the wrong source). The correlation
# targets rho_xy^2 instead of rho_xy * rho_xz, so it fails only when rho_xy
# and rho_xz differ.
.method_wrong_source <- function(dataset, fit_y){
  n3 <- length(dataset$s3)
  set.seed(10 * dataset$seed_number + 8)
  ytil_vec <- .predict_simple(fit_y, dataset$s3) +
    stats::rnorm(n3, sd = fit_y$resid_sd)
  ztil_vec <- .predict_simple(fit_y, dataset$s3) +
    stats::rnorm(n3, sd = fit_y$resid_sd)

  .method_row("wrong_source", stats::cor(ytil_vec, ztil_vec), planted = TRUE)
}

# All methods ---------------------------------------------------------------------

# Runs every method on one dataset. A method that errors records a failed row.
#
# @returns a data frame, one row per method: `method`, `estimate`, `ci_lo`,
#   `ci_hi` (bootstrap interval for `product`; identified interval for
#   `identified_interval`), `ci_delta_lo`, `ci_delta_hi`, `planted`, `failed`.
run_methods <- function(dataset,
                        num_boot = 200,
                        num_imputations = 20){
  stopifnot(inherits(dataset, "gaussimp_dataset"), num_boot > 1,
            num_imputations > 0)

  fit_y <- .fit_simple(dataset$s1, "y")
  fit_z <- .fit_simple(dataset$s2, "z")

  method_list <- list(
    det_impute = function() .method_det_impute(dataset, fit_y, fit_z),
    stoch_impute = function() .method_stoch_impute(dataset, fit_y, fit_z),
    multi_impute = function() .method_multi_impute(dataset, fit_y, fit_z,
                                                   num_imputations),
    product = function() .method_product(dataset, fit_y, fit_z, num_boot),
    identified_interval = function() .method_identified_interval(fit_y, fit_z),
    oracle_s4 = function() .method_oracle_s4(dataset),
    shared_noise = function() .method_shared_noise(dataset, fit_y, fit_z),
    wrong_source = function() .method_wrong_source(dataset, fit_y))

  row_list <- lapply(names(method_list), function(method_name){
    tryCatch(method_list[[method_name]](),
             error = function(e){
               row_df <- .method_row(method_name, NA_real_)
               row_df$planted <- method_name %in%
                 c("det_impute", "shared_noise", "wrong_source")
               row_df
             })
  })

  do.call(rbind, row_list)
}
