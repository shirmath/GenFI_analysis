# Driver: trailblazing round for simulation 01 (Gaussian imputation toy)
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Run from this folder:  Rscript run_trailblaze_claude.R
# Environment variables:
#   GAUSSIMP_DRY=1    two levels per axis, one replicate, `_dry` suffix
#   GAUSSIMP_FORCE=1  overwrite an existing output file
#   GAUSSIMP_ROUND    output suffix (default "_r1")
#   GAUSSIMP_REPS     replicates per level (default 20)
# Outputs go to output/ (small; the RDS and progress files are git-ignored).

source("func_generate_claude.R")
source("func_methods_claude.R")
source("func_sweep_claude.R")

# Design constants -------------------------------------------------------------

bool_dry <- Sys.getenv("GAUSSIMP_DRY") == "1"
round_suffix <- Sys.getenv("GAUSSIMP_ROUND", unset = "_r1")
# The protocol suggests ~2 replicates; the whole sweep takes seconds, so 20
# gives readable bias curves while keeping the same seed scheme.
num_reps <- as.numeric(Sys.getenv("GAUSSIMP_REPS", unset = "20"))
suffix <- paste0(round_suffix, if(bool_dry) "_dry" else "")

output_dir <- "output"
output_file <- file.path(output_dir, paste0("results_trailblaze", suffix, ".rds"))
progress_file <- file.path(output_dir,
                           paste0("progress_trailblaze", suffix, ".txt"))

if(file.exists(output_file) && Sys.getenv("GAUSSIMP_FORCE") != "1"){
  stop("`", output_file, "` exists; set GAUSSIMP_FORCE=1 to overwrite")
}

# Run -------------------------------------------------------------------------------

design_df <- make_design()
if(bool_dry){
  design_df <- design_df[design_df$level_idx <= 2, ]
  num_reps <- 1
}
dim(design_df)

unlink(progress_file)
start_time <- Sys.time()
results_df <- run_sweep(design_df, num_reps = num_reps,
                        output_file = output_file,
                        progress_file = progress_file, verbose = 1)
print(Sys.time() - start_time)

realized_df <- compute_realized(design_df)
saveRDS(realized_df, file.path(output_dir,
                               paste0("realized_trailblaze", suffix, ".rds")))

dim(results_df)
table(results_df$method, results_df$failed)
