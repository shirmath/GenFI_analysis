# Generation-only demo: checks the closed-form results in design_memo_claude.md.
# No method comparison; runs in seconds. Writes demo_theory_check.csv beside this file.

make_sigma <- function(rho_xy, rho_xz, delta) {
  w <- sqrt((1 - rho_xy^2) * (1 - rho_xz^2))
  rho_yz <- rho_xy * rho_xz + delta * w
  matrix(c(1, rho_xy, rho_xz,
           rho_xy, 1, rho_yz,
           rho_xz, rho_yz, 1), 3, 3)
}

draw <- function(n, sigma) {
  z <- matrix(rnorm(n * 3), n, 3) %*% chol(sigma)
  colnames(z) <- c("x", "y", "z")
  z
}

one_rep <- function(rho_xy, rho_xz, delta, n1, n2, n3, sigma) {
  s1 <- draw(n1, sigma)[, c("x", "y")]
  s2 <- draw(n2, sigma)[, c("x", "z")]
  x3 <- draw(n3, sigma)[, "x"]
  fit_y <- lm(y ~ x, data = as.data.frame(s1))
  fit_z <- lm(z ~ x, data = as.data.frame(s2))
  yhat <- coef(fit_y)[1] + coef(fit_y)[2] * x3
  zhat <- coef(fit_z)[1] + coef(fit_z)[2] * x3
  ytil <- yhat + rnorm(n3, sd = sigma(fit_y))
  ztil <- zhat + rnorm(n3, sd = sigma(fit_z))
  c(det = cor(yhat, zhat),
    stoch = cor(ytil, ztil),
    product = cor(s1[, "x"], s1[, "y"]) * cor(s2[, "x"], s2[, "z"]))
}

set.seed(2026)
grid <- expand.grid(rho = c(0.3, 0.7, 0.9), delta = c(-0.8, 0, 0.8))
n1 <- n2 <- 500; n3 <- 1000; reps <- 2000
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  rho <- grid$rho[i]; delta <- grid$delta[i]
  sigma <- make_sigma(rho, rho, delta)
  w <- 1 - rho^2
  est <- t(replicate(reps, one_rep(rho, rho, delta, n1, n2, n3, sigma)))
  data.frame(rho = rho, delta = delta, truth = sigma[2, 3],
             product_target = rho^2, interval_lo = rho^2 - w, interval_hi = rho^2 + w,
             mean_det = mean(est[, "det"]), mean_stoch = mean(est[, "stoch"]),
             mean_product = mean(est[, "product"]),
             bias_stoch = mean(est[, "stoch"]) - sigma[2, 3],
             var_product_sim = var(est[, "product"]),
             var_product_delta = (rho^2 * (1 - rho^2)^2 / n1) * 2)
}))
write.csv(res, "demo_theory_check.csv", row.names = FALSE)
print(round(res, 4), row.names = FALSE)
