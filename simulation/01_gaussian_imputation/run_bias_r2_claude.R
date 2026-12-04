# Focused study, round 2: boxplots of the naive stochastic-imputation estimate
# of Corr(Y, Z), one panel per (rho_xy, rho_xz) column and true rho_yz row.
# Shirley Mathur, drafted by Claude 2026-12-03
#
# The design is indexed by the TRUE rho_yz (the quantity the reader cares about)
# rather than delta; delta is derived from it:
#   delta = (rho_yz - rho_xy * rho_xz) / sqrt((1 - rho_xy^2) * (1 - rho_xz^2)).
# A (pair, rho_yz) cell is feasible only when |delta| < 1, i.e. rho_yz lies
# inside the identified interval rho_xy * rho_xz +/- w; other cells are blank.
# Theory: the naive estimate -> rho_xy * rho_xz, so bias = rho_xy*rho_xz - rho_yz.
#
# Run from this folder:  Rscript run_bias_r2_claude.R
# Env vars: GAUSSIMP_BIAS_REPS (default 1000), GAUSSIMP_FORCE (overwrite),
# GAUSSIMP_COLS=3 keeps only the first three pairs (rho = 0.3, 0.5, 0.7) and
# writes `_r2_3col` outputs plus the figure under figures/ (default: all five).

source("func_generate_claude.R")
source("func_methods_claude.R")

num_reps <- as.integer(Sys.getenv("GAUSSIMP_BIAS_REPS", "1000"))
bool_force <- nzchar(Sys.getenv("GAUSSIMP_FORCE"))
stopifnot(num_reps >= 2, num_reps <= 9999)

# Design --------------------------------------------------------------------------

pair_df <- data.frame(rho_xy = c(0.3, 0.5, 0.7, 0.9, 0.9),
                      rho_xz = c(0.3, 0.5, 0.7, 0.9, 0.3))
bool_three_col <- identical(Sys.getenv("GAUSSIMP_COLS"), "3")
if(bool_three_col) pair_df <- pair_df[1:3, ]
round_tag <- if(bool_three_col) "_r2_3col" else "_r2"
# Repo-root figures folder, one directory per writeup.
fig_dir <- file.path("..", "..", "figures", "Writeup1_naive-imputation-bias")
rho_yz_vec <- c(0.2, 0.4, 0.6, 0.8)
n1 <- 500
n2 <- 500
n3 <- 1000

grid_df <- merge(pair_df, data.frame(rho_yz = rho_yz_vec))
grid_df$width <- sqrt((1 - grid_df$rho_xy^2) * (1 - grid_df$rho_xz^2))
grid_df$delta <- (grid_df$rho_yz - grid_df$rho_xy * grid_df$rho_xz) / grid_df$width
grid_df$feasible <- abs(grid_df$delta) < 1
grid_df <- grid_df[order(grid_df$rho_yz, grid_df$rho_xy, grid_df$rho_xz), ]
design_df <- grid_df[grid_df$feasible, ]
design_df$level <- seq_len(nrow(design_df))

out_dir <- "results"
csv_path <- file.path(out_dir, paste0("bias_replicates", round_tag, ".csv"))
if(file.exists(csv_path) && !bool_force){
  stop("`", csv_path, "` exists; set GAUSSIMP_FORCE=1 to overwrite")
}

# Replicates ----------------------------------------------------------------------

# Seed for (level, rep) is 1e4 * level + rep: one block per level, no spill.
row_list <- vector("list", nrow(design_df) * num_reps)
row_idx <- 0
for(level_idx in seq_len(nrow(design_df))){
  for(rep_idx in seq_len(num_reps)){
    dataset <- generate_dataset(rho_xy = design_df$rho_xy[level_idx],
                                rho_xz = design_df$rho_xz[level_idx],
                                delta = design_df$delta[level_idx],
                                n1 = n1,
                                n2 = n2,
                                n3 = n3,
                                seed_number = 10000 * level_idx + rep_idx)
    fit_y <- .fit_simple(dataset$s1, "y")
    fit_z <- .fit_simple(dataset$s2, "z")
    est_row <- .method_stoch_impute(dataset, fit_y, fit_z)

    row_idx <- row_idx + 1
    row_list[[row_idx]] <- data.frame(level = level_idx,
                                      rho_xy = design_df$rho_xy[level_idx],
                                      rho_xz = design_df$rho_xz[level_idx],
                                      rho_yz = design_df$rho_yz[level_idx],
                                      rep = rep_idx,
                                      truth = dataset$truth,
                                      estimate = est_row$estimate)
  }
}
rep_df <- do.call(rbind, row_list)
rep_df$bias <- rep_df$estimate - rep_df$truth
stopifnot(!anyNA(rep_df$estimate),
          max(abs(rep_df$truth - rep_df$rho_yz)) < 1e-12)

dir.create(out_dir, showWarnings = FALSE)
utils::write.csv(rep_df, csv_path, row.names = FALSE)

# Summary and theory check ----------------------------------------------------------

summary_df <- do.call(rbind, lapply(split(rep_df, rep_df$level), function(sub_df){
  data.frame(rho_xy = sub_df$rho_xy[1],
             rho_xz = sub_df$rho_xz[1],
             rho_yz = sub_df$rho_yz[1],
             median_estimate = stats::median(sub_df$estimate),
             mean_bias = mean(sub_df$bias),
             mc_se_bias = stats::sd(sub_df$bias) / sqrt(nrow(sub_df)),
             theory_bias = sub_df$rho_xy[1] * sub_df$rho_xz[1] - sub_df$rho_yz[1],
             rmse = sqrt(mean(sub_df$bias^2)))
}))
rownames(summary_df) <- NULL
utils::write.csv(summary_df, file.path(out_dir, paste0("bias_summary", round_tag, ".csv")),
                 row.names = FALSE)

# A failure here is a code bug, not a finding.
gap_vec <- abs(summary_df$mean_bias - summary_df$theory_bias)
stopifnot(all(gap_vec < 4 * summary_df$mc_se_bias + 0.003))
print(paste0("max |simulated - theoretical bias| = ", signif(max(gap_vec), 3)))

# Figure ------------------------------------------------------------------------------

col_label_fun <- function(rho_xy, rho_xz){
  paste0("rho_xy = ", rho_xy, ", rho_xz = ", rho_xz)
}
pair_levels <- unique(col_label_fun(pair_df$rho_xy, pair_df$rho_xz))
row_levels <- paste0("true rho_yz = ", rho_yz_vec)

rep_df$col_label <- factor(col_label_fun(rep_df$rho_xy, rep_df$rho_xz),
                           levels = pair_levels)
rep_df$row_label <- factor(paste0("true rho_yz = ", rep_df$rho_yz),
                           levels = row_levels)
grid_df$col_label <- factor(col_label_fun(grid_df$rho_xy, grid_df$rho_xz),
                            levels = pair_levels)
grid_df$row_label <- factor(paste0("true rho_yz = ", grid_df$rho_yz),
                            levels = row_levels)
grid_df$product <- grid_df$rho_xy * grid_df$rho_xz
infeasible_df <- grid_df[!grid_df$feasible, ]
feasible_df <- grid_df[grid_df$feasible, ]

plot1 <- ggplot2::ggplot(rep_df, ggplot2::aes(x = "naive", y = estimate))
plot1 <- plot1 + ggplot2::geom_boxplot(fill = "#F0B27A", colour = "#D55E00",
                                       outlier.size = 0.4, width = 0.5)
plot1 <- plot1 + ggplot2::geom_hline(data = feasible_df,
                                     ggplot2::aes(yintercept = rho_yz),
                                     colour = "black", linewidth = 0.7)
plot1 <- plot1 + ggplot2::geom_hline(data = feasible_df,
                                     ggplot2::aes(yintercept = product),
                                     colour = "grey40", linetype = "dotted")
plot1 <- plot1 + ggplot2::geom_text(data = infeasible_df, x = "naive", y = 0.5,
                                    label = "infeasible:\nrho_yz outside\nidentified interval",
                                    colour = "grey50", size = 2.8)
plot1 <- plot1 + ggplot2::facet_grid(rows = ggplot2::vars(row_label),
                                     cols = ggplot2::vars(col_label))
plot1 <- plot1 + ggplot2::scale_y_continuous(limits = c(0, 1))
plot1 <- plot1 + ggplot2::labs(x = NULL,
                               y = "Naive estimate of Corr(Y, Z)",
                               caption = paste0(num_reps, " replicates per panel. Solid line: true rho_yz. Dotted line: rho_xy * rho_xz, where the naive estimate concentrates."))
plot1 <- plot1 + ggplot2::theme_bw()
plot1 <- plot1 + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                axis.ticks.x = ggplot2::element_blank(),
                                strip.text = ggplot2::element_text(size = 7))
plot(plot1)
ggplot2::ggsave(file.path(out_dir, paste0("fig_boxplots", round_tag, ".png")),
                plot1, width = if(bool_three_col) 8 else 11, height = 7,
                dpi = 200)
if(bool_three_col){
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(fig_dir, "fig_boxplots_3col_claude.png"), plot1,
                  width = 8, height = 7, dpi = 200)
  ggplot2::ggsave(file.path(fig_dir, "fig_boxplots_3col_claude.pdf"), plot1,
                  width = 8, height = 7)
}

print(summary_df)
