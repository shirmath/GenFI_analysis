# Aggregator: flat CSVs from the trailblazing results for simulation 01
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Run from this folder:  GAUSSIMP_ROUND=_r1 Rscript make_csvs_claude.R
# Reads output/*.rds, writes results/*.csv (round-suffixed).

round_suffix <- Sys.getenv("GAUSSIMP_ROUND", unset = "_r1")
results_df <- readRDS(file.path("output",
                                paste0("results_trailblaze", round_suffix, ".rds")))
realized_df <- readRDS(file.path("output",
                                 paste0("realized_trailblaze", round_suffix, ".rds")))

# Per-level summary -----------------------------------------------------------

results_df$bias <- results_df$estimate - results_df$truth
results_df$covers_truth <- results_df$ci_lo <= results_df$truth &
  results_df$truth <= results_df$ci_hi
results_df$covers_truth_delta <- results_df$ci_delta_lo <= results_df$truth &
  results_df$truth <= results_df$ci_delta_hi

summarize_group <- function(df){
  data.frame(num_reps = nrow(df),
             mean_estimate = mean(df$estimate, na.rm = TRUE),
             sd_estimate = stats::sd(df$estimate, na.rm = TRUE),
             truth = mean(df$truth),
             bias = mean(df$bias, na.rm = TRUE),
             rmse = sqrt(mean(df$bias^2, na.rm = TRUE)),
             coverage_ci = mean(df$covers_truth, na.rm = TRUE),
             coverage_ci_delta = mean(df$covers_truth_delta, na.rm = TRUE),
             mean_ci_width = mean(df$ci_hi - df$ci_lo, na.rm = TRUE),
             num_failed = sum(df$failed))
}

key_vec <- c("axis", "level_idx", "label", "rho_xy", "rho_xz", "delta", "n1",
             "n2", "n3", "n4", "is_null", "method")
group_id <- do.call(paste, c(results_df[key_vec], sep = "|"))
summary_list <- lapply(split(results_df, group_id), function(df){
  data.frame(df[1, key_vec], summarize_group(df), row.names = NULL)
})
summary_df <- do.call(rbind, summary_list)
summary_df <- summary_df[order(summary_df$axis, summary_df$level_idx,
                               summary_df$is_null, summary_df$method), ]

# Realized versus target ------------------------------------------------------

realized_df$max_abs_error <- pmax(
  abs(realized_df$rho_xy_realized - realized_df$rho_xy_target),
  abs(realized_df$rho_xz_realized - realized_df$rho_xz_target),
  abs(realized_df$rho_yz_realized - realized_df$rho_yz_target))

# A single 1e6-row draw has sampling error about 0.001, so 3 decimals would
# fail by chance; the tolerance is 0.004.
realized_df$within_tol <- realized_df$max_abs_error < 0.004

# Metric audit ----------------------------------------------------------------
# Rule 1: at delta = 0 (axis A level 3) every good fit has smaller RMSE than
#         every planted failure that is wrong at that level.
# Rule 2: wrong_source is judged at the unequal-rho level with delta = 0
#         (B_unequal level 1), where it is wrong.
# Rule 3: the oracle has smaller RMSE than every planted failure at every
#         level of every axis.
non_null_df <- summary_df[!summary_df$is_null, ]
good_vec <- c("stoch_impute", "product", "multi_impute")
planted_vec <- c("det_impute", "shared_noise")

audit_row <- function(rule, label, good, failure, metric_good, metric_fail){
  data.frame(rule = rule, label = label, good = good, failure = failure,
             rmse_good = metric_good, rmse_failure = metric_fail,
             good_ranks_above = metric_good < metric_fail)
}
get_rmse <- function(label, method){
  non_null_df$rmse[non_null_df$label == label & non_null_df$method == method]
}

audit_list <- list()
for(good in good_vec){
  for(failure in planted_vec){
    audit_list[[length(audit_list) + 1]] <- audit_row(
      "1: good fit above planted failure at delta = 0", "A_delta_3", good,
      failure, get_rmse("A_delta_3", good), get_rmse("A_delta_3", failure))
  }
  audit_list[[length(audit_list) + 1]] <- audit_row(
    "2: good fit above wrong_source at unequal rho, delta = 0", "B_unequal_1",
    good, "wrong_source", get_rmse("B_unequal_1", good),
    get_rmse("B_unequal_1", "wrong_source"))
}
for(label in unique(non_null_df$label)){
  for(failure in c(planted_vec, "wrong_source")){
    # wrong_source only fails where rho_xy != rho_xz, so skip equal-rho levels
    row_df <- non_null_df[non_null_df$label == label, ][1, ]
    if(failure == "wrong_source" && row_df$rho_xy == row_df$rho_xz) next
    audit_list[[length(audit_list) + 1]] <- audit_row(
      "3: oracle above planted failure at every level", label, "oracle_s4",
      failure, get_rmse(label, "oracle_s4"), get_rmse(label, failure))
  }
}
audit_df <- do.call(rbind, audit_list)

# Liveness --------------------------------------------------------------------

liveness_df <- data.frame(num_fits = nrow(results_df),
                          num_failed = sum(results_df$failed),
                          num_nonfinite_estimate = sum(!is.finite(
                            results_df$estimate[!results_df$failed])),
                          max_seconds_per_dataset = max(results_df$seconds),
                          median_seconds_per_dataset =
                            stats::median(results_df$seconds))

# Write -----------------------------------------------------------------------

write_one <- function(df, name){
  utils::write.csv(df, file.path("results", paste0(name, round_suffix, ".csv")),
                   row.names = FALSE)
}
write_one(results_df, "results_long")
write_one(summary_df, "summary")
write_one(realized_df, "realized_vs_target")
write_one(audit_df, "metric_audit")
write_one(liveness_df, "liveness")

table(audit_df$rule, audit_df$good_ranks_above, useNA = "ifany")
stopifnot(!anyNA(audit_df$good_ranks_above), all(realized_df$within_tol))
liveness_df
