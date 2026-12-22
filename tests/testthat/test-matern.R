test_that("Matern defaults to zero-mean across all links and supports intercept = TRUE / beta_fixed", {
  set.seed(1)
  loc <- seq(0, 1, length.out = 20)
  s <- rep(0.08, length(loc))

  for (lnk in c("identity", "softplus", "log")) {
    eta <- 0.5 + 0.6 * sin(2 * pi * loc)
    mu <- if (lnk == "identity") eta else if (lnk == "log") exp(eta) else .softplus_stable(eta)
    x <- mu + rnorm(length(loc), sd = s)

    fit_def <- ebnm_Matern_generator(locations = loc, link = lnk)(x, s)
    fit_zero <- ebnm_Matern_generator(locations = loc, link = lnk)(x, s, beta_fixed = 0)
    expect_equal(fit_def$beta_mode, "fixed")
    expect_equal(fit_def$fitted_beta, 0)
    expect_equal(fit_def$fitted_g$beta, 0)
    expect_equal(fit_def$posterior$mean, fit_zero$posterior$mean, tolerance = 1e-10)
    expect_equal(as.numeric(fit_def$log_likelihood), as.numeric(fit_zero$log_likelihood), tolerance = 1e-10)

    fit_eb <- ebnm_Matern_generator(locations = loc, link = lnk, intercept = TRUE)(x, s)
    expect_equal(fit_eb$beta_mode, "empirical_bayes")
    expect_gt(abs(fit_eb$fitted_beta), 0.05)

    fit_custom <- ebnm_Matern_generator(locations = loc, link = lnk)(x, s, beta_fixed = 0.7)
    expect_equal(fit_custom$beta_mode, "fixed")
    expect_equal(fit_custom$fitted_beta, 0.7)
  }
})

test_that("Matern exact identity matches TMB laplace backend across beta modes", {
  set.seed(12)
  loc <- seq(0, 1, length.out = 18)
  s <- rep(0.1, length(loc))
  x <- 0.6 + sin(2 * pi * loc) + rnorm(length(loc), sd = s)
  setup <- Matern_setup(loc, alpha = 2)

  for (icpt in c(FALSE, TRUE)) {
    fit_ex <- ebnm_Matern_generator(setup = setup, intercept = icpt)(x, s)
    fit_tmb <- ebnm_Matern_generator(setup = setup, intercept = icpt, backend = "laplace")(x, s)
    expect_equal(fit_ex$backend, "exact")
    expect_equal(fit_tmb$backend, "laplace")
    expect_equal(fit_ex$fitted_g$theta, fit_tmb$fitted_g$theta, tolerance = 1e-3)
    expect_equal(fit_ex$fitted_g$sigma, fit_tmb$fitted_g$sigma, tolerance = 1e-3)
    expect_equal(fit_ex$fitted_beta, fit_tmb$fitted_beta, tolerance = 1e-3)
    expect_equal(fit_ex$posterior$mean, fit_tmb$posterior$mean, tolerance = 1e-3)
    expect_equal(fit_ex$posterior$var, fit_tmb$posterior$var, tolerance = 1e-3)
    expect_equal(as.numeric(fit_ex$log_likelihood), as.numeric(fit_tmb$log_likelihood), tolerance = 1e-4)
  }
})

test_that("Matern non-identity initialization keeps latent and raw scales separate", {
  x <- c(0.5, 1, 2, 4)
  s <- c(1, 2, 1, 2)
  w <- 1 / s^2
  x_floor <- pmax(x, min(x[x > 0]) / 2)

  init_log <- EBSmoothr:::.resolve_matern_g_init(x = x, s = s, penalty_range0 = 1, link = "log")
  beta_log <- log(stats::weighted.mean(x, w = w))
  eta_log <- log(x_floor)
  w_log <- x_floor^2 / s^2
  sigma_log <- sqrt(sum(w_log * (eta_log - beta_log)^2) / sum(w_log))
  expect_equal(init_log$beta_init, beta_log, tolerance = 1e-12)
  expect_equal(init_log$sigma_data, sigma_log, tolerance = 1e-12)

  init_softplus <- EBSmoothr:::.resolve_matern_g_init(x = x, s = s, penalty_range0 = 1, link = "softplus")
  beta_softplus <- .inverse_softplus_stable(stats::weighted.mean(x, w = w))
  eta_softplus <- .inverse_softplus_stable(x_floor)
  w_softplus <- .sigmoid_stable(eta_softplus)^2 / s^2
  sigma_softplus <- sqrt(sum(w_softplus * (eta_softplus - beta_softplus)^2) / sum(w_softplus))
  expect_equal(init_softplus$beta_init, beta_softplus, tolerance = 1e-12)
  expect_equal(init_softplus$sigma_data, sigma_softplus, tolerance = 1e-12)
})

test_that("Matern softplus and log links default to Fisher-PQL (20 max iters) and agree closely with Laplace", {
  set.seed(21)
  loc <- seq(0, 1, length.out = 25)
  s <- rep(0.08, length(loc))

  for (lnk in c("softplus", "log")) {
    eta <- 0.3 + 0.7 * sin(2 * pi * loc)
    mu <- if (lnk == "log") exp(eta) else .softplus_stable(eta)
    x <- pmax(mu + rnorm(length(loc), sd = s), 0.05)

    fit_pql <- ebnm_Matern_generator(locations = loc, link = lnk)(x, s)
    fit_lap <- ebnm_Matern_generator(locations = loc, link = lnk, backend = "laplace")(x, s)

    expect_equal(fit_pql$backend, "fisher_pql")
    expect_equal(fit_pql$laplace_implementation, "exact_fisher_pql")
    expect_equal(fit_pql$laplace_curvature, "fisher")
    expect_equal(fit_pql$fisher_pql_diagnostics$max_inner_iter, 20L)
    expect_true(fit_pql$fisher_pql_diagnostics$inner_iterations <= 20L)
    expect_equal(fit_pql$link, lnk)
    expect_true(all(fit_pql$posterior$mean > 0))
    expect_true(is.finite(as.numeric(fit_pql$log_likelihood)))

    expect_equal(fit_lap$backend, "laplace")
    expect_equal(fit_lap$laplace_curvature, "observed")
    expect_lt(max(abs(fit_pql$posterior$mean - fit_lap$posterior$mean)), 0.05)
    expect_lt(max(abs(fit_pql$posterior$sd - fit_lap$posterior$sd)), 0.03)
    expect_lt(abs(as.numeric(fit_pql$log_likelihood) - as.numeric(fit_lap$log_likelihood)), 0.5)
  }
})

test_that("Matern Fisher-PQL threads range_max and allows early stopping", {
  set.seed(31)
  loc <- seq(0, 10, length.out = 40)
  s <- rep(0.08, length(loc))
  x <- .softplus_stable(2 - 0.15 * exp(-(loc - 2)^2)) + rnorm(length(loc), sd = s)

  fit <- ebnm_Matern_generator(locations = loc, link = "softplus", range_max = 12)(x, s, beta_fixed = 2)
  expect_lte(exp(fit$fitted_g$theta), 12 * (1 + 1e-6))
  expect_true(fit$fisher_pql_diagnostics$eta_converged)
  expect_lt(fit$fisher_pql_diagnostics$inner_iterations, 20L)

  # 1-step PQL mode matches sparse reference solve at the fitted hyperparameters
  fit1 <- ebnm_Matern_generator(locations = loc, link = "log", pql_inner_iter = 1L)(
    exp(0.2 + 0.2 * sin(loc / 2)) + 0.01, rep(0.05, length(loc)), beta_fixed = 0.2
  )
  setup <- Matern_setup(loc)
  ref <- EBSmoothr:::.matern_fisher_pql_reference_mode_at_params(
    x = fit1$data$x, s = fit1$data$s, A = setup$A, spde_template = setup$spde_template,
    alpha = setup$alpha, d = setup$d, log_range = fit1$fitted_g$theta,
    log_sigma = log(fit1$fitted_g$sigma), beta_value = 0.2, link = "log"
  )
  expect_equal(fit1$fisher_pql_mode, ref$mode, tolerance = 1e-6)
  expect_equal(fit1$fitted_s, fit1$data$s / exp(fit1$posterior_eta$mean), tolerance = 1e-8)
})

test_that("Matern softplus posterior moments match empirical moments from posterior draws", {
  set.seed(212)
  loc <- seq(0, 1, length.out = 16)
  s <- rep(0.08, length(loc))
  eta <- -0.4 + 1.2 * sin(2 * pi * loc)
  x <- log1p(exp(eta)) + rnorm(length(loc), sd = s)

  for (bk in c("fisher_pql", "laplace")) {
    fit <- ebnm_Matern_generator(locations = loc, link = "softplus", backend = bk)(x, s)
    nsamp <- 10000
    draws <- fit$posterior_sampler(nsamp)
    draw_mean <- colMeans(draws)
    draw_var <- apply(draws, 2, var)
    mean_tol <- 5 * max(apply(draws, 2, stats::sd) / sqrt(nsamp)) + 1e-4
    var_tol <- 8 * max(sqrt(2 / (nsamp - 1)) * pmax(draw_var, fit$posterior$var)) + 1e-4
    expect_lt(max(abs(draw_mean - fit$posterior$mean)), mean_tol)
    expect_lt(max(abs(draw_var - fit$posterior$var)), var_tol)
  }
})

test_that("Matern supports 2D locations, higher integer alpha, and FEM recursion", {
  set.seed(41)
  loc2 <- as.matrix(expand.grid(x = seq(0, 1, length.out = 4), y = seq(0, 1, length.out = 4)))
  s2 <- rep(0.1, nrow(loc2))
  eta2 <- 0.2 + 0.3 * sin(2 * pi * loc2[, 1]) + 0.2 * cos(2 * pi * loc2[, 2])
  x2_id <- eta2 + rnorm(nrow(loc2), sd = s2)
  x2_sp <- .softplus_stable(eta2) + rnorm(nrow(loc2), sd = s2)
  setup2 <- Matern_setup(loc2, max.edge = 0.6, alpha = 2)

  fit_id <- ebnm_Matern_generator(setup = setup2)(x2_id, s2)
  fit_sp_pql <- ebnm_Matern_generator(setup = setup2, link = "softplus")(x2_sp, s2)
  fit_sp_lap <- ebnm_Matern_generator(setup = setup2, link = "softplus", backend = "laplace")(x2_sp, s2)
  expect_true(all(is.finite(fit_id$posterior$mean)))
  expect_lt(max(abs(fit_sp_pql$posterior$mean - fit_sp_lap$posterior$mean)), 0.08)

  # FEM Lindgren-Rue-Lindstrom recursion in 1D (alpha = 1..4) and 2D (alpha = 2..3)
  loc1 <- seq(0, 1, length.out = 10)
  for (alpha in 1:4) {
    st <- Matern_setup(loc1, alpha = alpha)
    kappa <- 1.7; tau <- 0.9
    Q <- EBSmoothr:::.matern_fem_precision(st$fem, kappa = kappa, tau = tau)
    expect_true(all(eigen(as.matrix(Q), symmetric = TRUE, only.values = TRUE)$values > 0))
    if (alpha >= 3L) {
      K <- kappa^2 * st$fem$matrices$G0 + st$fem$matrices$G1
      Cinv <- Matrix::Diagonal(x = 1 / Matrix::diag(st$fem$matrices$G0))
      Q_prev <- EBSmoothr:::.matern_fem_precision(Matern_setup(loc1, alpha = alpha - 2L)$fem, kappa = kappa, tau = tau)
      expect_equal(as.matrix(Q), as.matrix(K %*% Cinv %*% Q_prev %*% Cinv %*% K), tolerance = 1e-10)
    }
    fit_a <- ebnm_Matern_generator(setup = st)(sin(2 * pi * loc1) + rnorm(10, 0, 0.1), rep(0.1, 10))
    expect_true(all(is.finite(fit_a$posterior$mean)))
  }

  expect_error(Matern_setup(loc1, alpha = 1.5), "integer")
  expect_error(Matern_setup(loc2, alpha = 1), "alpha > d / 2")
})

test_that("Sparse precision sampler and SPD factorization cache are exact", {
  set.seed(51)
  st1 <- Matern_setup(seq(0, 1, length.out = 12), alpha = 2)
  Q1 <- EBSmoothr:::.matern_fem_precision(st1$fem, kappa = 2.0, tau = 1.3)
  f1 <- EBSmoothr:::.factorize_spd(Q1)
  expect_equal(f1$logdet, as.numeric(determinant(as.matrix(Q1), logarithm = TRUE)$modulus), tolerance = 1e-11)

  # Symbolic cache reuse across distinct precision values on same pattern
  Q2 <- EBSmoothr:::.matern_fem_precision(st1$fem, kappa = 0.8, tau = 0.6)
  f2 <- EBSmoothr:::.factorize_spd(Q2)
  expect_equal(f2$logdet, as.numeric(determinant(as.matrix(Q2), logarithm = TRUE)$modulus), tolerance = 1e-11)

  # Deterministic covariance accuracy of CholeskyLt/Pt precision sampler
  mu <- seq(-0.5, 0.5, length.out = nrow(Q1))
  draws <- EBSmoothr:::.sample_spd_precision(f1, mu, nsamp = 8000)
  expect_equal(dim(draws), c(8000L, nrow(Q1)))
  Qinv <- solve(as.matrix(Q1))
  expect_lt(max(abs(colMeans(draws) - mu)), 6 * max(sqrt(diag(Qinv) / nrow(draws))))
  expect_lt(max(abs(cov(draws) - Qinv)) / max(Qinv), 0.08)
})

test_that("Matern exact objective rejects singular precisions and generator validates arguments", {
  s <- rep(0.1, 10)
  ub <- EBSmoothr:::.exact_matern_loglik_upper_bound(s)
  expect_error(EBSmoothr:::.exact_matern_assert_loglik_valid(ub + 1e-3, s), "exceeds its theoretical upper bound")
  expect_true(EBSmoothr:::.exact_matern_assert_loglik_valid(ub - 1, s))

  loc <- seq(0, 1, length.out = 10)
  x <- sin(2 * pi * loc)
  expect_error(ebnm_Matern_generator(locations = loc, backend = "inla"))
  expect_error(ebnm_Matern_generator(locations = loc, backend = "laplace_fisher"))
  expect_error(ebnm_Matern_generator(locations = loc, link = "logit"))
  expect_error(ebnm_Matern_generator(locations = loc, link = "softplus", backend = "exact"))
  expect_error(ebnm_Matern_generator(locations = loc, link = "identity", backend = "fisher_pql"))
})

test_that("Matern fix_params works on exact, fisher_pql, and TMB laplace backends", {
  set.seed(61)
  loc <- seq(0, 1, length.out = 14)
  s <- rep(0.08, length(loc))
  x <- .softplus_stable(0.3 + sin(2 * pi * loc)) + rnorm(length(loc), sd = s)
  g_init <- Matern(theta = log(0.3), sigma = 0.8, beta = 0.2)

  for (cfg in list(list(link = "identity", backend = "exact"),
                   list(link = "softplus", backend = "fisher_pql"),
                   list(link = "softplus", backend = "laplace"))) {
    gen <- ebnm_Matern_generator(locations = loc, link = cfg$link, backend = cfg$backend, intercept = TRUE)
    r_sig <- gen(x, s, g_init = g_init, fix_params = "sigma")
    r_rng <- gen(x, s, g_init = g_init, fix_params = "range")
    r_both <- gen(x, s, g_init = g_init, fix_g = TRUE, beta_fixed = 0.2)
    expect_equal(r_sig$fitted_g$sigma, 0.8, tolerance = 1e-10)
    expect_equal(r_rng$fitted_g$theta, log(0.3), tolerance = 1e-10)
    expect_equal(r_both$fitted_g$theta, log(0.3), tolerance = 1e-10)
    expect_equal(r_both$fitted_g$sigma, 0.8, tolerance = 1e-10)
    expect_equal(r_both$fitted_beta, 0.2, tolerance = 1e-10)
  }
})

test_that("ebnm_Matern_generator integrates cleanly with flashier and flash_greedy_init_smooth", {
  skip_if_not_installed("flashier")
  set.seed(71)
  tt <- seq(0, 1, length.out = 24)
  L0 <- cbind(sin(2 * pi * tt), exp(-(tt - 0.5)^2 / 0.03))
  F0 <- matrix(rexp(40 * 2), 40, 2)
  Y <- L0 %*% t(F0) + matrix(rnorm(24 * 40, sd = 0.2), 24, 40)

  prior_L <- ebnm_Matern_generator(setup = Matern_setup(tt, alpha = 2))
  init_fn <- function(f) flash_greedy_init_smooth(f, x = tt, sign_constraints = c(0, 1))
  fl <- flashier::flash_init(Y, var_type = 0)
  fl <- flashier::flash_greedy(
    fl, Kmax = 2, init_fn = init_fn,
    ebnm_fn = list(prior_L, ebnm_scale_exponential),
    verbose = 0
  )
  fl <- suppressWarnings(flashier::flash_backfit(fl, maxiter = 25, verbose = 0))

  expect_gte(fl$n_factors, 1L)
  expect_true(all(vapply(fl$L_ghat, function(g) g$beta == 0, logical(1))))
  expect_true(all(fl$F_pm >= 0))
})

test_that("exact Matern quadratic forms do not cancel for tiny s or large offsets", {
  set.seed(1)
  n <- 20
  t <- seq(0, 1, length.out = n)
  x0 <- sin(2 * pi * t) + rnorm(n, sd = 0.1)
  st <- Matern_setup(t)
  A <- as.matrix(st$A)
  exact_ll <- function(x, s, range, sigma, beta) {
    ts <- .matern_tau_from_range_sigma(range, sigma, 2, 1)
    Q <- as.matrix(.matern_fem_precision(st$spde_template, ts$kappa, ts$tau))
    Dinv <- diag(1 / s^2)
    Qp <- Q + t(A) %*% Dinv %*% A
    m <- solve(Qp, t(A) %*% Dinv %*% (x - beta))
    r <- x - beta - A %*% m
    -0.5 * (n * log(2 * pi) + sum(log(s^2)) - as.numeric(determinant(Q)$modulus) +
              as.numeric(determinant(Qp)$modulus) + sum(r^2 / s^2) + sum(m * (Q %*% m)))
  }
  f0 <- ebnm_Matern_generator(locations = t)
  g <- Matern(theta = log(0.3), sigma = 1, beta = 0)
  for (sv in c(1e-6, 1e-8)) {
    fit <- f0(x0, rep(sv, n), g_init = g, fix_g = TRUE)
    expect_equal(as.numeric(fit$log_likelihood), exact_ll(x0, rep(sv, n), 0.3, 1, 0), tolerance = 1e-8)
  }
  ## The EB intercept fit is invariant to adding a constant to x.
  fi <- ebnm_Matern_generator(locations = t, intercept = TRUE)
  a <- fi(x0, rep(0.1, n))
  b <- fi(1e6 + x0, rep(0.1, n))
  expect_equal(as.numeric(b$log_likelihood), as.numeric(a$log_likelihood), tolerance = 1e-6)
  expect_equal(b$fitted_g$beta - 1e6, a$fitted_g$beta, tolerance = 1e-6)
  expect_error(ebnm_Matern_generator(locations = 0.5)(2, 1), "two distinct")
})

test_that("the posterior precision on Q's pattern equals the generic sparse sum", {
  add <- EBSmoothr:::.add_spd_same_pattern
  generic <- function(Q, M) Matrix::forceSymmetric(Matrix::Matrix(Q + M, sparse = TRUE))
  set.seed(1)
  t1 <- sort(runif(25))
  loc2 <- cbind(runif(40), runif(40))
  cases <- list(
    list(st = Matern_setup(t1, alpha = 1)),
    list(st = Matern_setup(t1, alpha = 2)),
    list(st = Matern_setup(t1, alpha = 3)),
    list(st = Matern_setup(c(t1, t1[1:5]), alpha = 2)),
    list(st = Matern_setup(loc2, alpha = 2))
  )
  for (case in cases) {
    st <- case$st
    A <- st$A
    Q <- EBSmoothr:::.matern_fem_precision(st$spde_template, kappa = 5, tau = 0.3)
    M <- EBSmoothr:::.exact_matern_data_stats(rnorm(nrow(A)), runif(nrow(A), 0.1, 1), A)$AtWA
    Q0 <- Q@x + 0
    S <- add(Q, M)
    expect_s4_class(S, "dsCMatrix")
    expect_identical(as.matrix(S), as.matrix(generic(Q, M)))
    ## Neither the input nor a factorization cached on it leaks into the sum.
    expect_identical(Q@x, Q0)
    invisible(Matrix::Cholesky(Q))
    S <- add(Q, M)
    expect_length(S@factors, 0L)
    expect_equal(as.numeric(EBSmoothr:::.factorize_spd(S)$logdet),
                 as.numeric(determinant(as.matrix(Q) + as.matrix(M))$modulus), tolerance = 1e-10)
  }

  ## Entries of M outside Q's pattern, or the other triangle: generic sum.
  Q <- Matrix::forceSymmetric(Matrix::sparseMatrix(i = 1:4, j = 1:4, x = 2), uplo = "U")
  Q <- as(Q, "CsparseMatrix")
  M <- Matrix::sparseMatrix(i = c(1, 1, 2), j = c(1, 3, 2), x = c(1, 0.5, 1), dims = c(4, 4), symmetric = TRUE)
  expect_equal(as.matrix(add(Q, M)), as.matrix(Q) + as.matrix(M))
  expect_equal(as.matrix(add(M + Q, Matrix::t(M))), as.matrix(Q) + 2 * as.matrix(M))
})
