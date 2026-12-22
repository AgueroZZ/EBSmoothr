test_that("Matern exact nugget matches dense multivariate Gaussian posterior and log-likelihood", {
  set.seed(101)
  loc <- seq(0, 1, length.out = 18)
  setup <- Matern_setup(loc, alpha = 2)
  A <- as.matrix(setup$A)
  s <- seq(0.08, 0.22, length.out = length(loc))
  x <- 0.4 + 1.1 * sin(2 * pi * loc) + rnorm(length(loc), sd = 0.35)

  dense_check <- function(fit, beta_val) {
    g <- fit$fitted_g
    tk <- EBSmoothr:::.matern_tau_from_range_sigma(
      range = exp(g$theta), sigma = g$sigma, alpha = setup$alpha, d = setup$d
    )
    Q <- as.matrix(EBSmoothr:::.matern_fem_precision(setup$fem, kappa = tk$kappa, tau = tk$tau))
    K_smooth <- A %*% solve(Q) %*% t(A)
    K_tot <- K_smooth + diag(g$nugget^2, length(loc))
    Sigma_x <- K_tot + diag(s^2)
    Sigma_inv <- solve(Sigma_x)
    resid <- x - beta_val

    ll_ref <- -0.5 * (length(loc) * log(2 * pi) +
      as.numeric(determinant(Sigma_x, logarithm = TRUE)$modulus) +
      as.numeric(t(resid) %*% Sigma_inv %*% resid))
    mu_tot <- as.numeric(beta_val + K_tot %*% Sigma_inv %*% resid)
    cov_tot <- K_tot - K_tot %*% Sigma_inv %*% K_tot
    mu_sm <- as.numeric(beta_val + K_smooth %*% Sigma_inv %*% resid)
    cov_sm <- K_smooth - K_smooth %*% Sigma_inv %*% K_smooth

    expect_equal(as.numeric(fit$log_likelihood), ll_ref, tolerance = 1e-10)
    expect_equal(fit$posterior$mean, mu_tot, tolerance = 1e-10)
    expect_equal(fit$posterior$var, diag(cov_tot), tolerance = 1e-10)
    expect_equal(fit$posterior$second_moment, mu_tot^2 + diag(cov_tot), tolerance = 1e-10)
    expect_equal(fit$posterior_smooth$mean, mu_sm, tolerance = 1e-10)
    expect_equal(fit$posterior_smooth$var, diag(cov_sm), tolerance = 1e-10)
    cov_tot
  }

  # Fixed nugget, zero intercept
  fit_fix <- ebnm_Matern_generator(setup = setup, nugget = 0.25)(x, s)
  expect_equal(fit_fix$fitted_g$nugget, 0.25, tolerance = 1e-12)
  cov_fix <- dense_check(fit_fix, 0)

  # Estimated nugget, zero intercept, custom beta_fixed, and EB intercept
  fit_est0 <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x, s)
  expect_gt(fit_est0$fitted_g$nugget, 0.05)
  expect_gt(fit_est0$fitted_g$sigma, 0.05)
  cov_est0 <- dense_check(fit_est0, 0)

  fit_est_bf <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x, s, beta_fixed = 0.5)
  dense_check(fit_est_bf, 0.5)

  fit_est_eb <- ebnm_Matern_generator(setup = setup, nugget = TRUE, intercept = TRUE)(x, s)
  dense_check(fit_est_eb, fit_est_eb$fitted_beta)

  # Posterior sampler matches exact mean and full covariance (including off-diagonals)
  nsamp <- 10000
  draws <- fit_est0$posterior_sampler(nsamp)
  expect_equal(dim(draws), c(nsamp, length(loc)))
  expect_lt(max(abs(colMeans(draws) - fit_est0$posterior$mean)),
            6 * max(sqrt(diag(cov_est0) / nsamp)))
  expect_lt(max(abs(cov(draws) - cov_est0)) / max(diag(cov_est0)), 0.08)

  # nugget = 0 matches nugget = FALSE identically
  fit_no <- ebnm_Matern_generator(setup = setup, nugget = FALSE)(x, s)
  fit_z0 <- ebnm_Matern_generator(setup = setup, nugget = 0)(x, s)
  expect_equal(fit_no$fitted_g$nugget, 0)
  expect_equal(fit_z0$posterior$mean, fit_no$posterior$mean, tolerance = 1e-12)
  expect_equal(as.numeric(fit_z0$log_likelihood), as.numeric(fit_no$log_likelihood), tolerance = 1e-12)
  expect_gte(as.numeric(fit_est0$log_likelihood), as.numeric(fit_no$log_likelihood) - 1e-8)
})

test_that("Matern nugget handles pure-smooth, pure-nugget, fix_g, fix_params, and warm starts", {
  set.seed(202)
  loc <- seq(0, 1, length.out = 30)
  setup <- Matern_setup(loc, alpha = 2)
  s <- rep(0.1, length(loc))

  # 1. Pure high-frequency / negatively autocorrelated signal: exact EB collapses
  #    to pure nugget (sigma = 0) and matches ebnm_normal exactly
  x_alt <- rep(c(-1.2, 1.2), length.out = length(loc))
  fit_alt <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_alt, s)
  fit_norm <- ebnm::ebnm_normal(x_alt, s, mode = 0)
  expect_equal(fit_alt$fitted_g$sigma, 0, tolerance = 1e-4)
  expect_equal(fit_alt$smoothness, 0, tolerance = 1e-4)
  expect_equal(as.numeric(fit_alt$log_likelihood), as.numeric(fit_norm$log_likelihood), tolerance = 1e-6)
  expect_equal(fit_alt$posterior$mean, fit_norm$posterior$mean, tolerance = 1e-5)
  expect_equal(fit_alt$posterior$sd, fit_norm$posterior$sd, tolerance = 1e-5)

  # Exact pure-nugget boundary check via fix_g = TRUE at sigma = 0
  g_pn <- Matern(theta = log(0.2), sigma = 0, beta = 0, nugget = fit_norm$fitted_g$sd)
  fit_pn_fix <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_alt, s, g_init = g_pn, fix_g = TRUE)
  expect_equal(fit_pn_fix$fitted_g$sigma, 0)
  expect_equal(fit_pn_fix$fitted_g$nugget, fit_norm$fitted_g$sd, tolerance = 1e-12)
  expect_equal(as.numeric(fit_pn_fix$log_likelihood), as.numeric(fit_norm$log_likelihood), tolerance = 1e-10)
  expect_equal(fit_pn_fix$posterior$mean, fit_norm$posterior$mean, tolerance = 1e-10)
  expect_equal(fit_pn_fix$posterior$sd, fit_norm$posterior$sd, tolerance = 1e-10)

  # 2. Pure smooth signal: nugget stays small and log-lik >= no-nugget Matern
  x_sm <- 2 * sin(2 * pi * loc) + rnorm(length(loc), sd = 0.1)
  fit_sm_nug <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_sm, s)
  fit_sm_no <- ebnm_Matern_generator(setup = setup, nugget = FALSE)(x_sm, s)
  expect_gte(as.numeric(fit_sm_nug$log_likelihood), as.numeric(fit_sm_no$log_likelihood) - 1e-6)
  expect_gt(fit_sm_nug$smoothness, 0.85)

  # 3. Smooth + genuine nugget: strictly beats both pure Matern and normal EBNM
  x_mix <- 1.5 * sin(2 * pi * loc) + rnorm(length(loc), sd = 0.5)
  fit_mix_nug <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_mix, s)
  fit_mix_no <- ebnm_Matern_generator(setup = setup, nugget = FALSE)(x_mix, s)
  fit_mix_norm <- ebnm::ebnm_normal(x_mix, s, mode = 0)
  expect_gt(fit_mix_nug$fitted_g$sigma, 0.3)
  expect_gt(fit_mix_nug$fitted_g$nugget, 0.2)
  expect_gt(as.numeric(fit_mix_nug$log_likelihood), as.numeric(fit_mix_no$log_likelihood) + 0.5)
  expect_gt(as.numeric(fit_mix_nug$log_likelihood), as.numeric(fit_mix_norm$log_likelihood) + 0.5)

  # 4. Warm-starting from nugget = 0 moves off boundary when real nugget is present
  g_zero_nug <- Matern(theta = log(0.25), sigma = 1.0, beta = 0, nugget = 0)
  fit_warm <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_mix, s, g_init = g_zero_nug)
  fit_at_init <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_mix, s, g_init = g_zero_nug, fix_g = TRUE)
  expect_gt(fit_warm$fitted_g$nugget, 0.15)
  expect_gt(as.numeric(fit_warm$log_likelihood), as.numeric(fit_at_init$log_likelihood))

  # 5. fix_params = "nugget" and fix_params = "sigma"
  g0 <- Matern(theta = log(0.3), sigma = 0.9, beta = 0, nugget = 0.3)
  f_fix_n <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_mix, s, g_init = g0, fix_params = "nugget")
  expect_equal(f_fix_n$fitted_g$nugget, 0.3, tolerance = 1e-12)
  f_fix_s <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x_mix, s, g_init = g0, fix_params = "sigma")
  expect_equal(f_fix_s$fitted_g$sigma, 0.9, tolerance = 1e-12)
  expect_gt(f_fix_s$fitted_g$nugget, 0.1)
})

test_that("krige_GP and krige_flash work accurately with Matern nugget and flashier", {
  skip_if_not_installed("flashier")
  set.seed(303)
  tt <- seq(0, 1, length.out = 24)
  setup <- Matern_setup(tt, alpha = 2)
  s <- rep(0.1, length(tt))
  x <- 1.2 * sin(2 * pi * tt) + rnorm(length(tt), sd = 0.35)

  fit <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x, s)
  kg_fem <- krige_GP(fit, setup, tt, method = "fem")
  expect_equal(kg_fem$mean, fit$posterior_smooth$mean, tolerance = 1e-10)
  expect_equal(kg_fem$sd, fit$posterior_smooth$sd, tolerance = 1e-10)

  # Pure-nugget krige returns constant beta with 0 smooth SD
  g_pn <- Matern(theta = log(0.2), sigma = 0, beta = 0.4, nugget = 0.5)
  fit_pn <- ebnm_Matern_generator(setup = setup, nugget = TRUE)(x, s, g_init = g_pn, fix_g = TRUE, beta_fixed = 0.4)
  kg_pn <- krige_GP(fit_pn, setup, c(0.2, 0.5, 0.8))
  expect_equal(kg_pn$mean, rep(0.4, 3), tolerance = 1e-12)
  expect_equal(kg_pn$sd, rep(0, 3), tolerance = 1e-12)

  # flashier integration + monotone ELBO + krige_flash strips nugget
  L_sm <- sin(2 * pi * tt) + rnorm(length(tt), sd = 0.35)
  L_ns <- rnorm(length(tt), sd = 1.0)
  F0 <- matrix(rnorm(40 * 2), 40, 2)
  Y <- cbind(L_sm, L_ns) %*% t(F0) + matrix(rnorm(24 * 40, sd = 0.25), 24, 40)

  prior_L <- ebnm_Matern_generator(setup = setup, nugget = TRUE)
  init_fn <- function(f) flash_greedy_init_smooth(f, x = tt)
  fl <- flashier::flash_init(Y, var_type = 0) |>
    flashier::flash_greedy(
      Kmax = 2,
      ebnm_fn = c(prior_L, ebnm::ebnm_point_laplace),
      init_fn = init_fn,
      verbose = 0
    ) |>
    flashier::flash_backfit(maxiter = 200, verbose = 0)

  expect_true(is.finite(fl$elbo))
  expect_lte(max(unlist(fl$flash_fit$KL)), 1e-7)

  grid <- seq(0, 1, length.out = 40)
  kf <- krige_flash(fl, setup, grid, method = "analytical")
  expect_equal(dim(kf), c(40L, fl$n_factors))
  for (k in seq_len(fl$n_factors)) {
    prob_k <- flash_ebnm_data(fl, k = k, n = 1)
    ref_k <- krige_GP(prob_k, setup, grid, method = "analytical")$mean
    expect_equal(as.numeric(kf[, k]), ref_k, tolerance = 1e-10)
  }
})

test_that("Matern nugget validates arguments cleanly", {
  loc <- seq(0, 1, length.out = 10)
  x <- sin(2 * pi * loc)
  s <- rep(0.1, length(loc))

  expect_error(Matern(sigma = 0), "positive")
  expect_error(Matern(sigma = 1, nugget = -0.1), "non-negative")
  expect_s3_class(Matern(sigma = 0, nugget = 0.5), "Matern")

  expect_error(ebnm_Matern_generator(locations = loc, nugget = -0.1), "nugget")
  expect_error(ebnm_Matern_generator(locations = loc, nugget = NA), "nugget")
  expect_error(ebnm_Matern_generator(locations = loc, nugget = "yes"), "nugget")
  expect_error(ebnm_Matern_generator(locations = loc, link = "softplus", nugget = TRUE), "identity")
  expect_error(ebnm_Matern_generator(locations = loc, backend = "laplace", nugget = TRUE), "exact")

  expect_error(eb_smoother(x, s = NULL, family = "matern", locations = loc, nugget = TRUE), "unidentifiable")
  expect_error(eb_smoother(x, s = s, family = "lgp", locations = loc, nugget = TRUE), "matern")
  fit_eb <- eb_smoother(x, s = s, family = "matern", locations = loc, nugget = 0.2)
  expect_equal(fit_eb$fitted_g$nugget, 0.2, tolerance = 1e-12)
})
