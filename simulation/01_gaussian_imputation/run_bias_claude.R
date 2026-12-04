# Focused study: the naive correlation of stochastically imputed (Y, Z) is
# biased for Corr(Y, Z), and the bias grows with the partial correlation delta.
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Only one estimator is run: stochastic imputation of Y and Z in S3 (independent
# residual draws), then the sample correlation of the imputed pair. Theory:
#   estimator -> rho_xy * rho_xz,  truth = rho_xy * rho_xz + delta * w,
#   so bias = -delta * w,  w = sqrt((1 - rho_xy^2) * (1 - rho_xz^2)).
#
# Run from this folder:  Rscript run_bias_claude.R
# Env vars: GAUSSIMP_BIAS_REPS (default 1000), GAUSSIMP_FORCE (overwrite).

source("func_generate_claude.R")
source("func_methods_claude.R")

num_reps <- as.integer(Sys.getenv("GAUSSIMP_BIAS_REPS", "1000"))
bool_force <- nzchar(Sys.getenv("GAUSSIMP_FORCE"))
stopifnot(num_reps >= 2, num_reps <= 9999)

# Design --------------------------------------------------------------------------

# Headline panel is rho = 0.7; 0.5 and 0.9 show how the interval width w moves
# the bias at a given delta.
rho_vec <- c(0.5, 0.7, 0.9)
delta_vec <- seq(-0.8, 0.8, by = 0.2)
n1 <- 500
n2 <- 500
n3 <- 1000

design_df <- expand.grid(delta = delta_vec, rho = rho_vec)
design_df$level <- seq_len(nrow(design_df))

out_dir <- "results"
csv_path <- file.path(out_dir, "bias_replicates_r1.csv")
if(file.exists(csv_path) && !bool_force){
  stop("`", csv_path, "` exists; set GAUSSIMP_FORCE=1 to overwrite")
}

# Replicates ----------------------------------------------------------------------

# Seed for (level, rep) is 1e4 * level + rep, so every level has its own block
# and rep < 10000 cannot spill into the next level. generate_dataset() and the
# stochastic stage derive their own sub-seeds from it.
row_list <- vector("list", nrow(design_df) * num_reps)
row_idx <- 0
for(level_idx in seq_len(nrow(design_df))){
  rho_val <- design_df$rho[level_idx]
  delta_val <- design_df$delta[level_idx]

  for(rep_idx in seq_len(num_reps)){
    dataset <- generate_dataset(rho_xy = rho_val,
                                rho_xz = rho_val,
                                delta = delta_val,
                                n1 = n1,
                                n2 = n2,
                                n3 = n3,
                                seed_number = 10000 * level_idx + rep_idx)
    fit_y <- .fit_simple(dataset$s1, "y")
    fit_z <- .fit_simple(dataset$s2, "z")
    est_row <- .method_stoch_impute(dataset, fit_y, fit_z)

    row_idx <- row_idx + 1
    row_list[[row_idx]] <- data.frame(rho = rho_val,
                                      delta = delta_val,
                                      rep = rep_idx,
                                      truth = dataset$truth,
                                      estimate = est_row$estimate)
  }
  print(paste0("level ", level_idx, " / ", nrow(design_df), " done"))
}
rep_df <- do.call(rbind, row_list)
rep_df$bias <- rep_df$estimate - rep_df$truth
stopifnot(!anyNA(rep_df$estimate))

dir.create(out_dir, showWarnings = FALSE)
utils::write.csv(rep_df, csv_path, row.names = FALSE)

# Summary -------------------------------------------------------------------------

summary_df <- do.call(rbind, lapply(split(rep_df, list(rep_df$rho, rep_df$delta)),
                                    function(sub_df){
  width_val <- 1 - sub_df$rho[1]^2  # equal rho: w = 1 - rho^2
  data.frame(rho = sub_df$rho[1],
             delta = sub_df$delta[1],
             truth = sub_df$truth[1],
             mean_estimate = mean(sub_df$estimate),
             sd_estimate = stats::sd(sub_df$estimate),
             mean_bias = mean(sub_df$bias),
             mc_se_bias = stats::sd(sub_df$bias) / sqrt(nrow(sub_df)),
             theory_bias = -sub_df$delta[1] * width_val,
             recovered_part = sub_df$rho[1]^2,
             rmse = sqrt(mean(sub_df$bias^2)))
}))
summary_df <- summary_df[order(summary_df$rho, summary_df$delta), ]
rownames(summary_df) <- NULL
utils::write.csv(summary_df, file.path(out_dir, "bias_summary_r1.csv"),
                 row.names = FALSE)

# Check against theory: the simulated mean bias must sit within 4 Monte Carlo
# standard errors (plus a small floor for the plug-in estimation of rho) of
# -delta * w. A failure here is a code bug, not a finding.
gap_vec <- abs(summary_df$mean_bias - summary_df$theory_bias)
stopifnot(all(gap_vec < 4 * summary_df$mc_se_bias + 0.003))
print(paste0("max |simulated - theoretical bias| = ", signif(max(gap_vec), 3)))

# Figures -------------------------------------------------------------------------

summary_df$rho_label <- paste0("rho_xy = rho_xz = ", summary_df$rho)
rep_df$rho_label <- paste0("rho_xy = rho_xz = ", rep_df$rho)
rep_df$delta_factor <- factor(rep_df$delta)

# Figure 1: the naive estimate does not follow the truth.
plot1 <- ggplot2::ggplot(summary_df, ggplot2::aes(x = delta))
plot1 <- plot1 + ggplot2::geom_abline(slope = 0, intercept = 0, colour = "grey85")
plot1 <- plot1 + ggplot2::geom_line(ggplot2::aes(y = truth, colour = "True Corr(Y, Z)"))
plot1 <- plot1 + ggplot2::geom_line(ggplot2::aes(y = mean_estimate,
                                                 colour = "Mean naive estimate"))
plot1 <- plot1 + ggplot2::geom_pointrange(ggplot2::aes(y = mean_estimate,
                                                       ymin = mean_estimate - 1.96 * sd_estimate,
                                                       ymax = mean_estimate + 1.96 * sd_estimate,
                                                       colour = "Mean naive estimate"),
                                          size = 0.3)
plot1 <- plot1 + ggplot2::facet_wrap(ggplot2::vars(rho_label))
plot1 <- plot1 + ggplot2::scale_colour_manual(values = c("True Corr(Y, Z)" = "black",
                                                         "Mean naive estimate" = "#D55E00"))
plot1 <- plot1 + ggplot2::labs(x = "Partial correlation of Y, Z given X (delta)",
                               y = "Corr(Y, Z)", colour = NULL,
                               caption = paste0(num_reps, " replicates per point; bars are the central 95% of replicate estimates."))
plot1 <- plot1 + ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
plot(plot1)
ggplot2::ggsave(file.path(out_dir, "fig_estimate_vs_truth_r1.png"), plot1,
                width = 9, height = 3.8, dpi = 200)

# Figure 2: bias grows linearly in |delta|, matching -delta * w.
plot2 <- ggplot2::ggplot(summary_df, ggplot2::aes(x = delta))
plot2 <- plot2 + ggplot2::geom_hline(yintercept = 0, colour = "grey60")
plot2 <- plot2 + ggplot2::geom_line(ggplot2::aes(y = theory_bias), linetype = "dashed")
plot2 <- plot2 + ggplot2::geom_pointrange(ggplot2::aes(y = mean_bias,
                                                       ymin = mean_bias - 1.96 * mc_se_bias,
                                                       ymax = mean_bias + 1.96 * mc_se_bias),
                                          colour = "#D55E00", size = 0.3)
plot2 <- plot2 + ggplot2::facet_wrap(ggplot2::vars(rho_label))
plot2 <- plot2 + ggplot2::labs(x = "Partial correlation of Y, Z given X (delta)",
                               y = "Bias of naive estimate (estimate - truth)",
                               caption = "Points: simulated mean bias (95% Monte Carlo interval). Dashed: theory, -delta * sqrt((1 - rho_xy^2)(1 - rho_xz^2)).")
plot2 <- plot2 + ggplot2::theme_bw()
plot(plot2)
ggplot2::ggsave(file.path(out_dir, "fig_bias_vs_delta_r1.png"), plot2,
                width = 9, height = 3.8, dpi = 200)

print(summary_df[summary_df$rho == 0.7,
                 c("delta", "truth", "mean_estimate", "mean_bias", "theory_bias", "rmse")])
