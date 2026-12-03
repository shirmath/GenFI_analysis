# Sweep engine for simulation 01 (Gaussian imputation toy)
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Seeds are derived, never drawn. Replicate r of level j on an axis seeds as
#   seed_base(axis) + 1e4 * j + r          (r = 1, ..., 2999)
# signal-free null draws take  + 5000 + r, and diagnostic draws  + 8000, so
# none can collide while r <= 2999 (the guard in run_level enforces it). The stride of 1e4 (rather than 100) leaves room
# for the full run's 1000 replicates; it is a design constant, fixed before any
# draw was made.

.seed_stride <- 1e4
.seed_null_offset <- 5000
.seed_diag_offset <- 8000

.axis_seed_base <- function(axis){
  base_vec <- c(A_delta = 1e6, B_rho_d0 = 2e6, B_rho_d05 = 3e6,
                B_unequal = 4e6, C_n = 5e6)
  stopifnot(axis %in% names(base_vec))

  unname(base_vec[axis])
}

# Design ------------------------------------------------------------------------

# Level ladder, one row per (axis, level). Held values are the memo's defaults:
# rho_xy = rho_xz = 0.7, n1 = n2 = 500, n3 = 1000, n4 = 500.
make_design <- function(){
  default_list <- list(rho_xy = 0.7, rho_xz = 0.7, delta = 0.5,
                       n1 = 500, n2 = 500, n3 = 1000, n4 = 500)
  one_axis <- function(axis, change_df){
    level_df <- do.call(rbind, lapply(seq_len(nrow(change_df)), function(i){
      row_list <- default_list
      for(name in names(change_df)) row_list[[name]] <- change_df[[name]][i]
      as.data.frame(row_list)
    }))
    data.frame(axis = axis, level_idx = seq_len(nrow(level_df)), level_df,
               stringsAsFactors = FALSE)
  }

  axis_a <- one_axis("A_delta",
                     data.frame(delta = c(-0.8, -0.4, 0, 0.4, 0.8)))
  rho_vec <- c(0.3, 0.5, 0.7, 0.9, 0.99)
  axis_b0 <- one_axis("B_rho_d0",
                      data.frame(rho_xy = rho_vec, rho_xz = rho_vec,
                                 delta = 0))
  axis_b05 <- one_axis("B_rho_d05",
                       data.frame(rho_xy = rho_vec, rho_xz = rho_vec,
                                  delta = 0.5))
  axis_bu <- one_axis("B_unequal",
                      data.frame(rho_xy = 0.9, rho_xz = 0.3,
                                 delta = c(0, 0.5)))
  n_df <- expand.grid(n3_mult = c(1, 10), n1 = c(50, 200, 1000))
  axis_c <- one_axis("C_n",
                     data.frame(n1 = n_df$n1, n2 = n_df$n1,
                                n3 = n_df$n1 * n_df$n3_mult))

  design_df <- rbind(axis_a, axis_b0, axis_b05, axis_bu, axis_c)
  design_df$label <- paste0(design_df$axis, "_", design_df$level_idx)

  design_df
}

# Realized versus target ----------------------------------------------------------

# Covariance of one very large draw against the target matrix, per level.
# The draws take diagnostic seeds, so they never collide with a replicate.
compute_realized <- function(design_df,
                             num_draw = 1e6){
  stopifnot(inherits(design_df, "data.frame"), num_draw > 1e4)

  row_list <- lapply(seq_len(nrow(design_df)), function(i){
    row_df <- design_df[i, ]
    sigma_mat <- .build_sigma(row_df$rho_xy, row_df$rho_xz, row_df$delta)
    set.seed(10 * (.axis_seed_base(row_df$axis) +
                     .seed_stride * row_df$level_idx + .seed_diag_offset))
    realized_mat <- stats::cor(.draw_gaussian(num_draw, sigma_mat))

    data.frame(label = row_df$label,
               rho_xy_target = sigma_mat["x", "y"],
               rho_xy_realized = realized_mat["x", "y"],
               rho_xz_target = sigma_mat["x", "z"],
               rho_xz_realized = realized_mat["x", "z"],
               rho_yz_target = sigma_mat["y", "z"],
               rho_yz_realized = realized_mat["y", "z"],
               stringsAsFactors = FALSE)
  })

  do.call(rbind, row_list)
}

# One level ---------------------------------------------------------------------

# Runs `num_reps` datasets of one design row. For the signal-free null
# (`bool_null`), X is independent of Y and Z and so are Y and Z (all three
# correlation knobs zero), with the level's sample sizes and null seeds.
#
# @returns a data frame, one row per (replicate, method), with the design
#   columns, `rep`, `is_null`, `truth`, `seconds` (wall-clock for the whole
#   dataset) and the columns of run_methods().
run_level <- function(design_row,
                      num_reps,
                      bool_null = FALSE,
                      num_boot = 200,
                      progress_file = NULL){
  stopifnot(nrow(design_row) == 1, num_reps >= 1, num_reps <= 2999)

  rho_xy <- if(bool_null) 0 else design_row$rho_xy
  rho_xz <- if(bool_null) 0 else design_row$rho_xz
  delta <- if(bool_null) 0 else design_row$delta
  seed_offset <- if(bool_null) .seed_null_offset else 0

  rep_list <- vector("list", num_reps)
  for(r in seq_len(num_reps)){
    seed_number <- .axis_seed_base(design_row$axis) +
      .seed_stride * design_row$level_idx + seed_offset + r
    start_time <- Sys.time()
    dataset <- generate_dataset(rho_xy = rho_xy, rho_xz = rho_xz, delta = delta,
                                n1 = design_row$n1, n2 = design_row$n2,
                                n3 = design_row$n3, n4 = design_row$n4,
                                seed_number = seed_number)
    method_df <- run_methods(dataset, num_boot = num_boot)
    seconds_val <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

    # Null rows carry the correlations they were drawn with, not the level's.
    design_row$rho_xy <- rho_xy
    design_row$rho_xz <- rho_xz
    design_row$delta <- delta
    rep_list[[r]] <- data.frame(design_row, rep = r, is_null = bool_null,
                                seed_number = seed_number,
                                truth = dataset$truth, seconds = seconds_val,
                                method_df, row.names = NULL)
    .write_progress(progress_file,
                    paste0(design_row$label, if(bool_null) " (null)" else "",
                           " rep ", r, ": ", round(seconds_val, 3), " s"))
  }

  do.call(rbind, rep_list)
}

# The whole sweep ---------------------------------------------------------------

.write_progress <- function(progress_file, text){
  if(is.null(progress_file)) return(invisible(NULL))
  cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", text, "\n"),
      file = progress_file, append = TRUE)
}

# Loops levels x replicates (and the signal-free null at every level), saves
# the results after every level, and writes one summary line per level.
#
# @returns the full results data frame (also saved to `output_file` as RDS).
run_sweep <- function(design_df,
                      num_reps,
                      output_file,
                      progress_file,
                      num_boot = 200,
                      verbose = 0){
  stopifnot(inherits(design_df, "data.frame"), num_reps >= 1)

  result_list <- list()
  for(i in seq_len(nrow(design_df))){
    design_row <- design_df[i, ]
    if(verbose > 0) print(paste0("Level ", i, " of ", nrow(design_df), ": ",
                                 design_row$label))
    level_df <- run_level(design_row, num_reps, bool_null = FALSE,
                          num_boot = num_boot, progress_file = progress_file)
    null_df <- run_level(design_row, num_reps, bool_null = TRUE,
                         num_boot = num_boot, progress_file = progress_file)
    result_list[[i]] <- rbind(level_df, null_df)

    for(method_name in c("stoch_impute", "product")){
      bias_vec <- level_df$estimate[level_df$method == method_name] -
        level_df$truth[level_df$method == method_name]
      .write_progress(progress_file,
                      paste0("SUMMARY ", design_row$label, " ", method_name,
                             ": mean bias ", round(mean(bias_vec), 4),
                             ", sd ", round(stats::sd(bias_vec), 4)))
    }

    results_df <- do.call(rbind, result_list)
    saveRDS(results_df, output_file)
  }

  results_df
}
