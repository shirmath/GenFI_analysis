# Generator for simulation 01 (Gaussian imputation toy)
# Shirley Mathur, drafted by Claude 2026-12-03
#
# Nothing else touches the generative knobs. Seeds are sub-seeded as
# 10 * seed_number + stage, so adding a stage cannot shift another stream.
#   stage 0: S1 (X, Y)   stage 1: S2 (X, Z)   stage 2: S3 (X)
#   stage 3: S4 (X, Y, Z) oracle source
# Stages 4-9 are reserved for the methods (see func_methods_claude.R).

# Covariance construction -------------------------------------------------------

# Correlation matrix of (X, Y, Z) from the three knobs. `delta` is the partial
# correlation of Y and Z given X, so rho_yz is derived, not chosen:
#   rho_yz = rho_xy * rho_xz + delta * sqrt((1 - rho_xy^2) * (1 - rho_xz^2))
# Any delta in [-1, 1] gives a positive semi-definite matrix.
.build_sigma <- function(rho_xy, rho_xz, delta){
  width_val <- sqrt((1 - rho_xy^2) * (1 - rho_xz^2))
  rho_yz <- rho_xy * rho_xz + delta * width_val

  sigma_mat <- matrix(c(1, rho_xy, rho_xz,
                        rho_xy, 1, rho_yz,
                        rho_xz, rho_yz, 1),
                      nrow = 3, ncol = 3)
  colnames(sigma_mat) <- rownames(sigma_mat) <- c("x", "y", "z")

  sigma_mat
}

# `n` rows from N(0, sigma_mat); the caller sets the seed.
.draw_gaussian <- function(n, sigma_mat){
  draw_mat <- matrix(stats::rnorm(n * 3), nrow = n, ncol = 3)
  draw_mat <- draw_mat %*% chol(sigma_mat)
  colnames(draw_mat) <- colnames(sigma_mat)

  draw_mat
}

# Dataset -----------------------------------------------------------------------

# Draws the three sources (and optionally the oracle source S4).
#
# @param rho_xy,rho_xz correlations of X with Y and with Z, in (-1, 1)
# @param delta partial correlation of Y and Z given X, in [-1, 1]
# @param n1,n2,n3 sizes of S1 = (X, Y), S2 = (X, Z), S3 = X only
# @param n4 size of the oracle source S4 = (X, Y, Z); 0 means none
# @returns a `gaussimp_dataset`: `s1` (data frame x, y), `s2` (x, z), `s3`
#   (numeric vector x), `s4` (data frame x, y, z or NULL), `seed_number`,
#   `sigma_mat` (true correlation matrix) and `truth` (true Corr(Y, Z)).
generate_dataset <- function(rho_xy,
                             rho_xz,
                             delta,
                             n1,
                             n2,
                             n3,
                             n4 = 0,
                             seed_number = 10){
  stopifnot(abs(rho_xy) < 1, abs(rho_xz) < 1, abs(delta) <= 1,
            n1 > 2, n2 > 2, n3 > 2, n4 >= 0, !is.null(seed_number))

  sigma_mat <- .build_sigma(rho_xy, rho_xz, delta)

  set.seed(10 * seed_number + 0)
  s1_mat <- .draw_gaussian(n1, sigma_mat)
  set.seed(10 * seed_number + 1)
  s2_mat <- .draw_gaussian(n2, sigma_mat)
  set.seed(10 * seed_number + 2)
  s3_mat <- .draw_gaussian(n3, sigma_mat)

  s4_df <- NULL
  if(n4 > 0){
    set.seed(10 * seed_number + 3)
    s4_df <- as.data.frame(.draw_gaussian(n4, sigma_mat))
  }

  structure(list(s1 = data.frame(x = s1_mat[, "x"], y = s1_mat[, "y"]),
                 s2 = data.frame(x = s2_mat[, "x"], z = s2_mat[, "z"]),
                 s3 = s3_mat[, "x"],
                 s4 = s4_df,
                 seed_number = seed_number,
                 sigma_mat = sigma_mat,
                 truth = sigma_mat["y", "z"]),
            class = "gaussimp_dataset")
}
