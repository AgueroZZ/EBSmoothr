## Tests for `veb_reg()`, `ebnm_bspline_nn()`, and `ebnm_bspline_unimodal_ms()`
## (R/09_veb_reg.R and R/10_bspline_veb.R).

nm_ll_observed <- function(x, s, pm, m2) {
  obs <- is.finite(s) & (s > 0)
  sum(-0.5 * log(2 * pi * s[obs]^2) -
        0.5 * (x[obs]^2 - 2 * x[obs] * pm[obs] + m2[obs]) / s[obs]^2)
}

count_strict_peaks <- function(y, dy_tol = 1e-7) {
  mx <- max(abs(y))
  if (mx < 1e-8) return(0L)
  dy <- diff(y / mx)
  dy[abs(dy) < dy_tol] <- 0
  s_nz <- sign(dy[dy != 0])
  if (length(s_nz) == 0L) return(0L)
  as.integer(s_nz[1L] == -1) +
    sum(s_nz[-length(s_nz)] == 1 & s_nz[-1L] == -1) +
    as.integer(s_nz[length(s_nz)] == 1)
}

test_that("veb_reg reproduces 1-D ebnm solvers on orthogonal/diagonal designs", {
  set.seed(101)
  n <- 80L
  s <- runif(n, 0.4, 1.2)

  ## Signed data for point_normal, normal, scale_normal, point_laplace
  theta_pn <- c(rep(0, 50), rnorm(30, 0, 2.5))
  x_pn <- 2 * theta_pn + rnorm(n, 0, s)
  Phi_diag <- 2 * diag(n)

  for (fam in c("point_normal", "scale_normal", "normal", "point_laplace")) {
    eb_fam <- if (fam == "scale_normal") "normal_scale_mixture" else fam
    ref <- ebnm::ebnm(x_pn / 2, s / 2, prior_family = eb_fam, output = ebnm::ebnm_output_all())
    fit <- veb_reg(x_pn, s, Phi = Phi_diag, prior_family = fam, output = ebnm::ebnm_output_all())
    expect_s3_class(fit, "veb_reg")
    expect_s3_class(fit, "ebnm")
    expect_equal(fit$coef$mean, ref$posterior$mean, tolerance = 1e-8)
    expect_equal(fit$coef$sd, ref$posterior$sd, tolerance = 1e-8)
    expect_equal(fit$posterior$mean, 2 * ref$posterior$mean, tolerance = 1e-8)
    expect_equal(fit$posterior$sd, 2 * ref$posterior$sd, tolerance = 1e-8)
  }

  ## Non-negative data for point_exponential and scale_exponential on identity Phi
  theta_pe <- c(rep(0, 45), rexp(35, rate = 0.5))
  x_pe <- theta_pe + rnorm(n, 0, s)

  ref_pe <- ebnm::ebnm_point_exponential(x_pe, s, output = ebnm::ebnm_output_all())
  fit_pe <- veb_reg(x_pe, s, Phi = diag(n), prior_family = "point_exponential",
                    output = ebnm::ebnm_output_all())
  expect_equal(as.numeric(fit_pe$log_likelihood), as.numeric(ref_pe$log_likelihood), tolerance = 1e-8)
  expect_equal(fit_pe$posterior$mean, ref_pe$posterior$mean, tolerance = 1e-8)
  expect_equal(fit_pe$coef$lfsr, ref_pe$posterior$lfsr, tolerance = 1e-8)

  ref_se <- ebnm_scale_exponential(x_pe, s, output = ebnm::ebnm_output_all())
  fit_se <- veb_reg(x_pe, s, Phi = diag(n), prior_family = "scale_exponential",
                    output = ebnm::ebnm_output_all())
  expect_equal(as.numeric(fit_se$log_likelihood), as.numeric(ref_se$log_likelihood), tolerance = 1e-8)
  expect_equal(fit_se$posterior$mean, ref_se$posterior$mean, tolerance = 1e-8)
})

test_that("veb_reg matches exact conjugate posterior mean under fixed normal prior on correlated Phi", {
  set.seed(102)
  t_grid <- seq(0, 1, length.out = 90)
  B <- bspline_basis(t_grid, df = 14)
  s <- seq(0.3, 0.8, length.out = 90)
  w <- 1 / s^2
  x <- sin(2 * pi * t_grid) + rnorm(90, 0, s)

  sigma0 <- 1.4
  g0 <- ebnm::ebnm(0, 1, prior_family = "normal", scale = sigma0)$fitted_g
  fit <- veb_reg(x, s, Phi = B, prior_family = "normal", g_init = g0, fix_g = TRUE,
                 maxiter = 400L, tol = 1e-11)

  ## Exact Gaussian posterior mean: (B^T W B + sigma0^-2 I)^-1 B^T W x
  G <- crossprod(B, B * w)
  mu_exact <- as.vector(solve(G + diag(1 / sigma0^2, ncol(B)), crossprod(B, w * x)))
  expect_equal(fit$coef$mean, mu_exact, tolerance = 1e-5)
  expect_equal(fit$posterior$mean, as.vector(B %*% mu_exact), tolerance = 1e-5)
  expect_true(all(diff(fit$diagnostics$elbo_trace) >= -1e-9))
})

test_that("all veb_reg prior families satisfy monotone ELBO and KL <= 0 on coupled B-spline bases", {
  set.seed(103)
  t_grid <- seq(0, 1, length.out = 100)
  B <- bspline_basis(t_grid, df = 18)
  s <- rep(0.3, 100)
  truth_nn <- 2.2 * exp(-100 * (t_grid - 0.3)^2) + 1.4 * exp(-80 * (t_grid - 0.72)^2)
  x_nn <- truth_nn + rnorm(100, 0, s)

  families <- list(
    "point_normal",
    "normal_scale_mixture",
    "scale_normal",
    "normal",
    "point_exponential",
    "scale_exponential",
    "point_laplace",
    "unimodal_symmetric",
    ebnm::ebnm_point_laplace
  )

  for (fam in families) {
    fit <- veb_reg(x_nn, s, Phi = B, prior_family = fam, output = ebnm::ebnm_output_all())
    tr <- fit$diagnostics$elbo_trace
    if (length(tr) > 1L) expect_gte(min(diff(tr)), -1e-8)
    kl <- as.numeric(fit$log_likelihood) -
      nm_ll_observed(x_nn, s, fit$posterior$mean, fit$posterior$second_moment)
    expect_lte(kl, 1e-7)
    rmse <- sqrt(mean((fit$posterior$mean - truth_nn)^2))
    expect_lt(rmse, 0.20)

    ## Check fix_g = TRUE round-trip
    fit_fix <- veb_reg(x_nn, s, Phi = B, prior_family = fam,
                       g_init = fit$fitted_g, fix_g = TRUE)
    kl_fix <- as.numeric(fit_fix$log_likelihood) -
      nm_ll_observed(x_nn, s, fit_fix$posterior$mean, fit_fix$posterior$second_moment)
    expect_lte(kl_fix, 1e-7)
  }
})

test_that("veb_reg handles missing observations (s = Inf), non-zero mode, and posterior_sampler", {
  set.seed(104)
  t_grid <- seq(0, 1, length.out = 120)
  B <- bspline_basis(t_grid, df = 20)
  truth <- 0.5 + 2.0 * exp(-90 * (t_grid - 0.5)^2)
  x_full <- truth + rnorm(120, 0, 0.25)

  ## Create a wide missing gap [0.22, 0.45] that leaves some interior B-splines unobserved
  obs <- !(t_grid >= 0.22 & t_grid <= 0.45)
  x_gap <- ifelse(obs, x_full, NA_real_)
  s_gap <- ifelse(obs, 0.25, Inf)

  fit <- veb_reg(x_gap, s_gap, Phi = B, prior_family = "point_exponential",
                 mode = 0.5, output = ebnm::ebnm_output_all())
  expect_true(all(is.finite(fit$posterior$mean)))
  expect_true(all(fit$posterior$mean >= 0.5 - 1e-12))
  kl <- as.numeric(fit$log_likelihood) -
    nm_ll_observed(x_gap, s_gap, fit$posterior$mean, fit$posterior$second_moment)
  expect_lte(kl, 1e-7)

  draws <- fit$posterior_sampler(4000)
  expect_equal(dim(draws), c(4000L, 120L))
  z_err <- max(abs(colMeans(draws)[obs] - fit$posterior$mean[obs]) /
                 pmax(fit$posterior$sd[obs] / sqrt(4000), 1e-3))
  expect_lt(z_err, 6)
})

test_that("ebnm_bspline_nn and ebnm_bspline_unimodal_ms enforce shape constraints and recover m0", {
  set.seed(105)
  t_grid <- seq(0, 1, length.out = 160)
  ## Asymmetric unimodal curve with broad right shoulder at t* = 0.35
  truth <- pmax(ifelse(
    t_grid <= 0.15 | t_grid >= 0.82, 0,
    ifelse(t_grid < 0.35,
           2.6 * exp(-((t_grid - 0.35) / 0.085)^2),
           2.6 * (0.65 * exp(-((t_grid - 0.35) / 0.09)^2) +
                    0.35 * (1 - ((t_grid - 0.35) / 0.47)^2)^2))
  ) - 0.03, 0)
  s <- rep(0.28, 160)
  x <- truth + rnorm(160, 0, s)

  fit_nn  <- ebnm_bspline_nn(x, s, t = t_grid, df = 24)
  fit_uni <- ebnm_bspline_unimodal_ms(x, s, t = t_grid, df = 24,
                                      output = ebnm::ebnm_output_all())

  expect_true(all(fit_nn$posterior$mean >= 0))
  expect_true(all(fit_uni$posterior$mean >= 0))
  expect_equal(count_strict_peaks(fit_uni$posterior$mean), 1L)

  ## Oracle m0 on noiseless truth is around knot 10; noisy m0 should land within +-1
  ora_m0 <- ebnm_bspline_unimodal_ms(truth, 0.01, t = t_grid, df = 24)$fitted_g$m0
  expect_lte(abs(fit_uni$fitted_g$m0 - ora_m0), 1L)

  ## fix_g = TRUE preserves m0 and satisfies KL <= 0
  fit_fix <- ebnm_bspline_unimodal_ms(x, s, t = t_grid, df = 24,
                                      g_init = fit_uni$fitted_g, fix_g = TRUE)
  expect_equal(fit_fix$fitted_g$m0, fit_uni$fitted_g$m0)
  kl_fix <- as.numeric(fit_fix$log_likelihood) -
    nm_ll_observed(x, s, fit_fix$posterior$mean, fit_fix$posterior$second_moment)
  expect_lte(kl_fix, 1e-7)

  ## Pure noise shrinks cleanly to exact null (is_null = TRUE, KL = 0)
  x0 <- rnorm(160, 0, 0.35)
  fit_null <- ebnm_bspline_unimodal_ms(x0, 0.35, t = t_grid, df = 24)
  expect_true(fit_null$fitted_g$is_null)
  expect_equal(max(abs(fit_null$posterior$mean)), 0)
})

test_that("generators work cleanly inside flashier (CRAN flashier 1.0.7 compatible)", {
  skip_if_not_installed("flashier")
  set.seed(106)
  T_n <- 80L; N_n <- 40L
  t_grid <- seq(0, 1, length.out = T_n)
  l1 <- 2.2 * exp(-((t_grid - 0.25) / 0.10)^2)
  l2 <- 2.2 * exp(-((t_grid - 0.75) / 0.10)^2)
  L_tr <- cbind(l1, l2)
  ## Add small positive baseline in F_tr + Gaussian noise so no row/col is all-zero or all-NA
  F_tr <- matrix(0.2 + rexp(N_n * 2L, 1.0), N_n, 2L)
  Y <- tcrossprod(L_tr, F_tr) + matrix(rnorm(T_n * N_n, 0, 0.35), T_n, N_n)

  gen_nn  <- ebnm_bspline_nn_generator(t_grid, df = 18)
  gen_uni <- ebnm_bspline_unimodal_ms_generator(t_grid, df = 18)
  init_fn <- function(fl) flash_greedy_init_smooth(fl, x = t_grid, sign_constraints = c(1, 1))

  fl_nn <- flashier::flash_init(Y, var_type = 0) |>
    flashier::flash_greedy(Kmax = 3, ebnm_fn = list(gen_nn, ebnm_scale_exponential),
                           init_fn = init_fn, verbose = 0) |>
    flashier::flash_backfit(maxiter = 100, verbose = 0)
  expect_gte(fl_nn$n_factors, 2L)
  expect_true(all(fl_nn$L_pm >= -1e-12))
  expect_true(all(unlist(fl_nn$flash_fit$KL) <= 1e-5))

  fl_uni <- flashier::flash_init(Y, var_type = 0) |>
    flashier::flash_greedy(Kmax = 3, ebnm_fn = list(gen_uni, ebnm_scale_exponential),
                           init_fn = init_fn, verbose = 0) |>
    flashier::flash_backfit(maxiter = 100, verbose = 0) |>
    flashier::flash_nullcheck(remove = TRUE, verbose = 0)
  expect_equal(fl_uni$n_factors, 2L)
  expect_true(all(fl_uni$L_pm >= -1e-12))
  expect_true(all(unlist(fl_uni$flash_fit$KL) <= 1e-5))
  pks <- apply(fl_uni$L_pm, 2L, count_strict_peaks)
  expect_true(all(pks == 1L))
})

test_that("posterior_sampler respects non-negativity and prior moments on unobserved columns", {
  set.seed(107)
  t_grid <- seq(0, 1, length.out = 100)
  obs <- t_grid >= 0.30
  truth <- 2.0 * exp(-60 * (t_grid - 0.65)^2)
  x_gap <- ifelse(obs, truth + rnorm(100, 0, 0.2), NA_real_)
  s_gap <- ifelse(obs, 0.2, Inf)

  fit_nn <- ebnm_bspline_nn(x_gap, s_gap, t = t_grid, df = 24,
                            output = ebnm::ebnm_output_all())
  draws <- fit_nn$posterior_sampler(10000)
  expect_gte(min(draws), 0)
  z_err_all <- max(abs(colMeans(draws) - fit_nn$posterior$mean) /
                     pmax(fit_nn$posterior$sd / sqrt(10000), 1e-3))
  expect_lt(z_err_all, 6)

  fit_gb <- veb_reg(x_gap, s_gap, Phi = bspline_basis(t_grid, df = 16),
                    prior_family = "generalized_binary",
                    output = ebnm::ebnm_output_all())
  draws_gb <- fit_gb$posterior_sampler(4000)
  expect_gte(min(draws_gb), 0)
})

test_that("Gram diagonal check and active column selection are scale-invariant", {
  ## Extreme column norm disparity must not misclassify collinear columns as orthogonal
  A <- rbind(c(1e7, 0, 0), c(0, 1, 1))
  g_std <- ebnm::ebnm(0, 1, prior_family = "normal", scale = 1)$fitted_g
  fit_disp <- veb_reg(c(0, 3), s = 1, Phi = A, prior_family = "normal",
                      g_init = g_std, fix_g = TRUE)
  expect_equal(fit_disp$posterior$mean, c(0, 2), tolerance = 1e-6)
  ## Exact log marginal likelihood: N(0; 0, 1e14 + 1) + N(3; 0, 1 + 1 + 1 = 3)
  ll_exact <- stats::dnorm(0, 0, sqrt(1e14 + 1), log = TRUE) +
    stats::dnorm(3, 0, sqrt(3), log = TRUE)
  expect_lte(as.numeric(fit_disp$log_likelihood), ll_exact + 1e-8)

  ## Scale equivariance across Phi -> c * Phi for tiny (1e-8) and huge (1e8) c
  set.seed(108)
  t_grid <- seq(0, 1, length.out = 60)
  B <- bspline_basis(t_grid, df = 12)
  x <- 1.8 * exp(-50 * (t_grid - 0.5)^2) + rnorm(60, 0, 0.25)

  for (fam in c("point_exponential", "point_normal")) {
    ref <- veb_reg(x, 0.25, Phi = B, prior_family = fam)
    fit_tiny <- veb_reg(x, 0.25, Phi = 1e-8 * B, prior_family = fam)
    fit_huge <- veb_reg(x, 0.25, Phi = 1e8 * B, prior_family = fam)
    expect_equal(fit_tiny$posterior$mean, ref$posterior$mean, tolerance = 1e-5)
    expect_equal(fit_huge$posterior$mean, ref$posterior$mean, tolerance = 1e-5)
    expect_equal(as.numeric(fit_tiny$log_likelihood), as.numeric(ref$log_likelihood), tolerance = 1e-5)
    expect_equal(as.numeric(fit_huge$log_likelihood), as.numeric(ref$log_likelihood), tolerance = 1e-5)
  }
})

test_that("generic backend stays inside prior family G and matches fix_g round-trip", {
  A <- rbind(c(1, 0), c(1, 1))
  expect_silent(fit_pm <- veb_reg(c(0, 0), s = 1, Phi = A, prior_family = "point_mass", mode = 2))
  expect_equal(fit_pm$posterior$mean, c(2, 4))
  expect_silent(fit_pm_fix <- veb_reg(c(0, 0), s = 1, Phi = A, prior_family = "point_mass",
                                      g_init = fit_pm$fitted_g, fix_g = TRUE))
  expect_equal(fit_pm_fix$posterior$mean, fit_pm$posterior$mean)
  expect_equal(as.numeric(fit_pm_fix$log_likelihood), as.numeric(fit_pm$log_likelihood))

  expect_silent(fit_fl <- veb_reg(c(1, 3), s = 1, Phi = A, prior_family = "flat"))
  expect_true(all(is.finite(fit_fl$posterior$mean)))

  set.seed(109)
  B <- bspline_basis(seq(0, 1, length.out = 60), df = 10)
  y <- 1.5 * exp(-40 * (seq(0, 1, length.out = 60) - 0.5)^2) + rnorm(60, 0, 0.3)
  expect_silent(fit_np <- veb_reg(y, s = 0.3, Phi = B, prior_family = "npmle"))
  expect_lte(as.numeric(fit_np$log_likelihood) -
               nm_ll_observed(y, rep(0.3, 60), fit_np$posterior$mean, fit_np$posterior$second_moment), 1e-7)
})

test_that("posterior$lfsr and early-stopped posterior_sampler are internally consistent", {
  ## 1-component Exp(1) prior on identity and B-spline designs has exact lfsr = 0
  g_exp1 <- ebnm::gammamix(pi = 1, shape = 1, scale = 1)
  fit_id <- veb_reg(c(0.5, 1.0), s = 1, Phi = diag(2), prior_family = "point_exponential",
                    g_init = g_exp1, fix_g = TRUE, output = ebnm::ebnm_output_all())
  expect_equal(fit_id$coef$lfsr, c(0, 0))
  expect_equal(fit_id$posterior$lfsr, c(0, 0))

  B_small <- bspline_basis(seq(0, 1, length.out = 20), df = 6)
  fit_bs <- veb_reg(rep(0.5, 20), s = 1, Phi = B_small, prior_family = "point_exponential",
                    g_init = g_exp1, fix_g = TRUE, output = ebnm::ebnm_output_all())
  expect_equal(fit_bs$coef$lfsr, rep(0, 6))
  expect_equal(fit_bs$posterior$lfsr, rep(0, 20))

  ## Early stopping at maxiter = 1 with mismatched g_init keeps sampler aligned with posterior$mean
  set.seed(110)
  Phi2 <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  g_init_small <- ebnm::gammamix(pi = c(0.5, 0.5), shape = c(1, 1), scale = c(0, 0.3))
  fit_1it <- veb_reg(c(20, 10), s = 1, Phi = Phi2, prior_family = "point_exponential",
                     g_init = g_init_small, maxiter = 1L, output = ebnm::ebnm_output_all())
  draws_1it <- fit_1it$posterior_sampler(30000)
  z_err <- max(abs(colMeans(draws_1it) - fit_1it$posterior$mean) /
                 pmax(fit_1it$posterior$sd / sqrt(30000), 1e-3))
  expect_lt(z_err, 5)
  kl_1it <- as.numeric(fit_1it$log_likelihood) -
    nm_ll_observed(c(20, 10), c(1, 1), fit_1it$posterior$mean, fit_1it$posterior$second_moment)
  expect_lte(kl_1it, 1e-7)
})
