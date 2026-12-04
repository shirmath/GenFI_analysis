# Round 3 of the focused study: the same grid as run_bias_r2_claude.R, with two
# naive imputation routes side by side: deterministic and stochastic (single
# draw). (Multiple imputation with Rubin's rules was tried and dropped as
# redundant for this study.)
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Datasets reuse the round-2 seeds (10000 * level + replicate), so the stochastic
# column must reproduce round 2 exactly; the script stops if it does not.
#
# Run from this folder:  Rscript run_methods_r3_claude.R
# Env vars: GAUSSIMP_BIAS_REPS (default 1000), GAUSSIMP_FORCE (overwrite).

source("func_generate_claude.R")
source("func_methods_claude.R")

num_reps <- as.integer(Sys.getenv("GAUSSIMP_BIAS_REPS", "1000"))
bool_force <- nzchar(Sys.getenv("GAUSSIMP_FORCE"))
stopifnot(num_reps >= 2, num_reps <= 9999)

# Design: identical to round 2 (same pairs, same true rho_yz rows, same order, so
# the level numbers and seeds match).
pair_df <- data.frame(rho_xy = c(0.3, 0.5, 0.7, 0.9, 0.9),
                      rho_xz = c(0.3, 0.5, 0.7, 0.9, 0.3))
grid_df <- merge(pair_df, data.frame(rho_yz = c(0.2, 0.4, 0.6, 0.8)))
grid_df$width <- sqrt((1 - grid_df$rho_xy^2) * (1 - grid_df$rho_xz^2))
grid_df$delta <- (grid_df$rho_yz - grid_df$rho_xy * grid_df$rho_xz) / grid_df$width
grid_df <- grid_df[order(grid_df$rho_yz, grid_df$rho_xy, grid_df$rho_xz), ]
design_df <- grid_df[abs(grid_df$delta) < 1, ]
design_df$level <- seq_len(nrow(design_df))

out_dir <- "results"
csv_path <- file.path(out_dir, "methods_replicates_r3.csv")
if(file.exists(csv_path) && !bool_force){
  stop("`", csv_path, "` exists; set GAUSSIMP_FORCE=1 to overwrite")
}

row_list <- vector("list", nrow(design_df) * num_reps)
row_idx <- 0
for(level_idx in seq_len(nrow(design_df))){
  for(rep_idx in seq_len(num_reps)){
    dataset <- generate_dataset(rho_xy = design_df$rho_xy[level_idx],
                                rho_xz = design_df$rho_xz[level_idx],
                                delta = design_df$delta[level_idx],
                                n1 = 500, n2 = 500, n3 = 1000,
                                seed_number = 10000 * level_idx + rep_idx)
    fit_y <- .fit_simple(dataset$s1, "y")
    fit_z <- .fit_simple(dataset$s2, "z")
    method_df <- rbind(.method_det_impute(dataset, fit_y, fit_z),
                       .method_stoch_impute(dataset, fit_y, fit_z))

    row_idx <- row_idx + 1
    row_list[[row_idx]] <- data.frame(level = level_idx,
                                      rho_xy = design_df$rho_xy[level_idx],
                                      rho_xz = design_df$rho_xz[level_idx],
                                      rho_yz = design_df$rho_yz[level_idx],
                                      rep = rep_idx,
                                      truth = dataset$truth,
                                      method_df[, c("method", "estimate")])
  }
  print(paste0("level ", level_idx, " / ", nrow(design_df), " done"))
}
rep_df <- do.call(rbind, row_list)
rep_df$bias <- rep_df$estimate - rep_df$truth
stopifnot(!anyNA(rep_df$estimate))

# Drift check: the stochastic column must equal round 2 exactly.
r2_df <- utils::read.csv(file.path(out_dir, "bias_replicates_r2.csv"))
stoch_df <- rep_df[rep_df$method == "stoch_impute", ]
stopifnot(nrow(stoch_df) == nrow(r2_df),
          max(abs(stoch_df$estimate - r2_df$estimate)) < 1e-12)

dir.create(out_dir, showWarnings = FALSE)
utils::write.csv(rep_df, csv_path, row.names = FALSE)

# Summary -----------------------------------------------------------------------------

summary_df <- do.call(rbind, lapply(split(rep_df, list(rep_df$level, rep_df$method),
                                          drop = TRUE), function(sub_df){
  data.frame(method = sub_df$method[1],
             rho_xy = sub_df$rho_xy[1],
             rho_xz = sub_df$rho_xz[1],
             rho_yz = sub_df$rho_yz[1],
             median_estimate = stats::median(sub_df$estimate),
             mean_bias = mean(sub_df$bias),
             rmse = sqrt(mean(sub_df$bias^2)))
}))
rownames(summary_df) <- NULL
summary_df <- summary_df[order(summary_df$method, summary_df$rho_yz,
                               summary_df$rho_xy, summary_df$rho_xz), ]
utils::write.csv(summary_df, file.path(out_dir, "methods_summary_r3.csv"),
                 row.names = FALSE)

# Figure --------------------------------------------------------------------------------

method_levels <- c("det_impute", "stoch_impute")
method_labels <- c("deterministic", "stochastic")
col_label_fun <- function(rho_xy, rho_xz) paste0("rho_xy = ", rho_xy, ", rho_xz = ", rho_xz)
pair_levels <- unique(col_label_fun(pair_df$rho_xy, pair_df$rho_xz))
row_levels <- paste0("true rho_yz = ", c(0.2, 0.4, 0.6, 0.8))

rep_df$method_factor <- factor(rep_df$method, levels = method_levels,
                               labels = method_labels)
rep_df$col_label <- factor(col_label_fun(rep_df$rho_xy, rep_df$rho_xz),
                           levels = pair_levels)
rep_df$row_label <- factor(paste0("true rho_yz = ", rep_df$rho_yz),
                           levels = row_levels)
# The dotted line is the design value rho_xy * rho_xz, not the per-replicate
# plug-in `product` (which varies by replicate and would draw a line each).
rep_df$design_product <- rep_df$rho_xy * rep_df$rho_xz
line_df <- unique(rep_df[, c("col_label", "row_label", "truth", "design_product")])
infeasible_df <- merge(expand.grid(col_label = factor(pair_levels, levels = pair_levels),
                                   row_label = factor(row_levels, levels = row_levels)),
                       unique(rep_df[, c("col_label", "row_label")]),
                       all.x = TRUE)
grid_all_df <- expand.grid(col_label = factor(pair_levels, levels = pair_levels),
                           row_label = factor(row_levels, levels = row_levels))
present_key <- paste(rep_df$col_label, rep_df$row_label)
grid_all_df$present <- paste(grid_all_df$col_label, grid_all_df$row_label) %in% present_key
infeasible_df <- grid_all_df[!grid_all_df$present, ]

plot1 <- ggplot2::ggplot(rep_df, ggplot2::aes(x = method_factor, y = estimate,
                                              fill = method_factor,
                                              colour = method_factor))
plot1 <- plot1 + ggplot2::geom_boxplot(alpha = 0.45, outlier.size = 0.3, width = 0.6)
plot1 <- plot1 + ggplot2::geom_hline(data = line_df, ggplot2::aes(yintercept = truth),
                                     colour = "black", linewidth = 0.7)
plot1 <- plot1 + ggplot2::geom_hline(data = line_df, ggplot2::aes(yintercept = design_product),
                                     colour = "grey40", linetype = "dotted")
plot1 <- plot1 + ggplot2::geom_text(data = infeasible_df, x = 2, y = 0.5,
                                    label = "infeasible", colour = "grey50", size = 2.8,
                                    inherit.aes = FALSE)
plot1 <- plot1 + ggplot2::facet_grid(rows = ggplot2::vars(row_label),
                                     cols = ggplot2::vars(col_label))
plot1 <- plot1 + ggplot2::scale_fill_manual(values = c("#CC79A7", "#D55E00"))
plot1 <- plot1 + ggplot2::scale_colour_manual(values = c("#CC79A7", "#D55E00"))
# coord_cartesian, not scale limits: limits would drop out-of-range replicates
# before the boxplot statistics are computed.
plot1 <- plot1 + ggplot2::coord_cartesian(ylim = c(-0.1, 1.05))
plot1 <- plot1 + ggplot2::labs(x = NULL, y = "Naive estimate of Corr(Y, Z)",
                               fill = NULL, colour = NULL,
                               caption = paste0(num_reps, " replicates per panel. Solid line: true rho_yz. Dotted line: rho_xy * rho_xz."))
plot1 <- plot1 + ggplot2::theme_bw()
plot1 <- plot1 + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                                axis.ticks.x = ggplot2::element_blank(),
                                legend.position = "bottom",
                                strip.text = ggplot2::element_text(size = 7))
plot(plot1)
ggplot2::ggsave(file.path(out_dir, "fig_methods_r3.png"), plot1,
                width = 11, height = 7.5, dpi = 200)
# Writeup-facing copy, repo-root figures folder (one directory per writeup).
fig_dir <- file.path("..", "..", "figures", "Writeup1_naive-imputation-bias")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(file.path(fig_dir, "fig_methods_5col_claude.png"), plot1,
                width = 11, height = 7.5, dpi = 200)
ggplot2::ggsave(file.path(fig_dir, "fig_methods_5col_claude.pdf"), plot1,
                width = 11, height = 7.5)

print(stats::aggregate(cbind(mean_bias, rmse) ~ method, data = summary_df, FUN = mean))
