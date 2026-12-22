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

  ## Signed data for point_normal, normal, scale_normal / ash
  theta_pn <- c(rep(0, 50), rnorm(30, 0, 2.5))
  x_pn <- 2 * theta_pn + rnorm(n, 0, s)
  Phi_diag <- 2 * diag(n)

  for (fam in c("point_normal", "scale_normal", "ash", "normal")) {
    eb_fam <- if (fam %in% c("scale_normal", "ash")) "normal_scale_mixture" else fam
    fit <- veb_reg(x_pn, s, Phi = Phi_diag, prior_family = fam, output = ebnm::ebnm_output_all())
    expect_s3_class(fit, "veb_reg")
    expect_s3_class(fit, "ebnm")
    ## ebnm sees x / 2 with sd s / 2, which adds n * log(2) to the log-likelihood.
    ll_fit <- as.numeric(fit$log_likelihood) + n * log(2)
    ## Under the fitted prior, the posterior and the likelihood are exactly ebnm's.
    ref_g <- ebnm::ebnm(x_pn / 2, s / 2, prior_family = eb_fam, g_init = fit$fitted_g,
                        fix_g = TRUE, output = ebnm::ebnm_output_all())
    expect_equal(fit$coef$mean, ref_g$posterior$mean, tolerance = 1e-8)
    expect_equal(fit$coef$sd, ref_g$posterior$sd, tolerance = 1e-8)
    expect_equal(fit$posterior$mean, 2 * ref_g$posterior$mean, tolerance = 1e-8)
    expect_equal(fit$posterior$sd, 2 * ref_g$posterior$sd, tolerance = 1e-8)
    expect_equal(ll_fit, as.numeric(ref_g$log_likelihood), tolerance = 1e-10)
    if (eb_fam == "normal_scale_mixture") {
      ## Scale mixtures use veb_reg's own default grid on every design (the same
      ## grid as the iterative path), so compare with ebnm on that grid. ebnm's
      ## weight solver (mixsqp) stops within its default tolerance of the
      ## optimum, at a point that depends on the last bits of the data (x / 2
      ## here, the Gram-scaled data inside veb_reg) and on the BLAS: with the
      ## reference BLAS, ebnm with default control stops 0.004 below the
      ## optimum here. So compare with a tightly converged fit, up to that accuracy.
      ref <- ebnm::ebnm(x_pn / 2, s / 2, prior_family = eb_fam, scale = fit$fitted_g$sd,
                        control = list(convtol.sqp = 1e-10, eps = 1e-12, tol.svd = 0))
      gap <- as.numeric(ref$log_likelihood) - ll_fit
      expect_gte(gap, -1e-8)
      expect_lt(gap, 0.01)
    } else {
      ref <- ebnm::ebnm(x_pn / 2, s / 2, prior_family = eb_fam, output = ebnm::ebnm_output_all())
      expect_equal(fit$coef$mean, ref$posterior$mean, tolerance = 1e-8)
      expect_equal(fit$coef$sd, ref$posterior$sd, tolerance = 1e-8)
      expect_equal(ll_fit, as.numeric(ref$log_likelihood), tolerance = 1e-8)
    }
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

test_that("all exact VEB-EM prior families satisfy monotone ELBO and KL <= 0 on coupled B-spline bases", {
  set.seed(103)
  t_grid <- seq(0, 1, length.out = 100)
  B <- bspline_basis(t_grid, df = 18)
  s <- rep(0.3, 100)
  truth_nn <- 2.2 * exp(-100 * (t_grid - 0.3)^2) + 1.4 * exp(-80 * (t_grid - 0.72)^2)
  x_nn <- truth_nn + rnorm(100, 0, s)

  families <- c(
    "point_normal",
    "normal_scale_mixture",
    "scale_normal",
    "ash",
    "normal",
    "point_exponential",
    "scale_exponential"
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

    ## Check fix_g = TRUE round-trip matches fitted posterior and ELBO
    fit_fix <- veb_reg(x_nn, s, Phi = B, prior_family = fam,
                       g_init = fit$fitted_g, fix_g = TRUE)
    expect_equal(fit_fix$posterior$mean, fit$posterior$mean, tolerance = 1e-5)
    expect_equal(as.numeric(fit_fix$log_likelihood), as.numeric(fit$log_likelihood), tolerance = 1e-5)
  }

  expect_error(veb_reg(x_nn, s, Phi = B, prior_family = "horseshoe"))
})

test_that("veb_reg handles missing observations (s = Inf), non-zero mode, and boundary tiny-weight sampling", {
  set.seed(104)
  t_grid <- seq(0, 1, length.out = 120)
  B <- bspline_basis(t_grid, df = 20)
  truth <- 0.5 + 2.0 * exp(-90 * (t_grid - 0.5)^2)
  x_full <- truth + rnorm(120, 0, 0.25)

  ## Interior gap leaving some B-splines completely unobserved (G_{jj} == 0)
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

  draws <- fit$posterior_sampler(8000)
  expect_gte(min(draws), 0.5 - 1e-12)
  z_err <- max(abs(colMeans(draws) - fit$posterior$mean) /
                 pmax(fit$posterior$sd / sqrt(8000), 1e-3))
  expect_lt(z_err, 6)

  ## Missing endpoint with tiny non-zero B-spline weight (s_tilde >> tau, t_j ~ 3.5e9)
  set.seed(107)
  t_bnd <- c(0, 1 / 3 - 1e-4, seq(1 / 3, 1, length.out = 25))
  x_bnd <- 4 - 3 * t_bnd
  x_bnd[1L] <- NA_real_
  s_bnd <- c(Inf, rep(0.2, length(t_bnd) - 1L))

  f_nn <- ebnm_bspline_nn(x_bnd, s_bnd, t = t_bnd, df = 6,
                          output = ebnm::ebnm_output_all())
  dr_nn <- f_nn$posterior_sampler(10000)
  expect_gte(min(dr_nn), 0)
  expect_lte(abs(mean(dr_nn[, 1L]) - f_nn$posterior$mean[1L]),
             5 * f_nn$posterior$sd[1L] / sqrt(10000))
  expect_lt(abs(stats::sd(dr_nn[, 1L]) - f_nn$posterior$sd[1L]) / f_nn$posterior$sd[1L], 0.06)

  f_uni <- ebnm_bspline_unimodal_ms(x_bnd, s_bnd, t = t_bnd, df = 6,
                                    output = ebnm::ebnm_output_all())
  dr_uni <- f_uni$posterior_sampler(10000)
  expect_gte(min(dr_uni), 0)
  expect_lte(abs(mean(dr_uni[, 1L]) - f_uni$posterior$mean[1L]),
             5 * f_uni$posterior$sd[1L] / sqrt(10000))
  expect_lt(abs(stats::sd(dr_uni[, 1L]) - f_uni$posterior$sd[1L]) / f_uni$posterior$sd[1L], 0.06)
})

test_that("ebnm_bspline_nn and ebnm_bspline_unimodal_ms enforce shape constraints and recover m0", {
  set.seed(105)
  t_grid <- seq(0, 1, length.out = 160)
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

  ora_m0 <- ebnm_bspline_unimodal_ms(truth, 0.01, t = t_grid, df = 24)$fitted_g$m0
  expect_lte(abs(fit_uni$fitted_g$m0 - ora_m0), 1L)

  fit_fix <- ebnm_bspline_unimodal_ms(x, s, t = t_grid, df = 24,
                                      g_init = fit_uni$fitted_g, fix_g = TRUE)
  expect_equal(fit_fix$fitted_g$m0, fit_uni$fitted_g$m0)
  kl_fix <- as.numeric(fit_fix$log_likelihood) -
    nm_ll_observed(x, s, fit_fix$posterior$mean, fit_fix$posterior$second_moment)
  expect_lte(kl_fix, 1e-7)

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

test_that("Gram orthogonality, small-s precision, scale equivariance, lfsr, and component ordering hold", {
  ## 1. Extreme column norm disparity must not misclassify collinear columns as orthogonal
  A <- rbind(c(1e7, 0, 0), c(0, 1, 1))
  g_std <- ebnm::ebnm(0, 1, prior_family = "normal", scale = 1)$fitted_g
  fit_disp <- veb_reg(c(0, 3), s = 1, Phi = A, prior_family = "normal",
                      g_init = g_std, fix_g = TRUE)
  expect_equal(fit_disp$posterior$mean, c(0, 2), tolerance = 1e-6)
  ll_exact <- stats::dnorm(0, 0, sqrt(1e14 + 1), log = TRUE) +
    stats::dnorm(3, 0, sqrt(3), log = TRUE)
  expect_lte(as.numeric(fit_disp$log_likelihood), ll_exact + 1e-8)

  ## 2. Tiny standard error s = 1e-8 preserves exact posterior SD and ELBO without cancellation
  fit_small_s <- veb_reg(1, s = 1e-8, Phi = matrix(1), prior_family = "normal",
                         g_init = g_std, fix_g = TRUE)
  expect_equal(fit_small_s$posterior$sd, 1e-8 / sqrt(1 + 1e-16), tolerance = 1e-14)
  expect_equal(as.numeric(fit_small_s$log_likelihood),
               stats::dnorm(1, 0, sqrt(1 + 1e-16), log = TRUE), tolerance = 1e-12)

  fit_orth_est <- veb_reg(c(1, 2), s = 1e-8, Phi = diag(2), prior_family = "normal")
  expect_equal(fit_orth_est$posterior$sd, rep(1e-8, 2), tolerance = 1e-13)
  expect_true(is.finite(as.numeric(fit_orth_est$log_likelihood)) &&
                as.numeric(fit_orth_est$log_likelihood) < 0)

  ## 3. Scale equivariance across Phi -> c * Phi for tiny (1e-8) and huge (1e8) c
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

  ## 4. Positive-mode Exp / scale_exponential and 1-component gammamix have exact lfsr = 0
  g_exp1 <- ebnm::gammamix(pi = 1, shape = 1, scale = 1)
  fit_id <- veb_reg(c(0.5, 1.0), s = 1, Phi = diag(2), prior_family = "point_exponential",
                    g_init = g_exp1, fix_g = TRUE, output = ebnm::ebnm_output_all())
  expect_equal(fit_id$coef$lfsr, c(0, 0))
  expect_equal(fit_id$posterior$lfsr, c(0, 0))

  g_se_pos <- .expmix_g(c(0.5, 0.5), 1, mode = 1)
  fit_se_pos <- veb_reg(c(1, 1), s = 1, Phi = diag(2), prior_family = "scale_exponential",
                        g_init = g_se_pos, fix_g = TRUE, output = ebnm::ebnm_output_all())
  expect_equal(fit_se_pos$coef$lfsr, c(0, 0))
  expect_equal(fit_se_pos$posterior$lfsr, c(0, 0))

  ## 5. Reversed component order sd = c(1, 0) in point_normal matches sd = c(0, 1)
  g_fwd <- structure(list(pi = c(0.5, 0.5), mean = c(0, 0), sd = c(0, 1)), class = "normalmix", row.names = 1:2)
  g_rev <- structure(list(pi = c(0.5, 0.5), mean = c(0, 0), sd = c(1, 0)), class = "normalmix", row.names = 1:2)
  Phi_c <- rbind(c(1, 0), c(1, 1))
  fit_fwd <- veb_reg(c(5, 5), s = 1, Phi = Phi_c, prior_family = "point_normal", g_init = g_fwd, fix_g = TRUE)
  fit_rev <- veb_reg(c(5, 5), s = 1, Phi = Phi_c, prior_family = "point_normal", g_init = g_rev, fix_g = TRUE)
  expect_equal(fit_rev$posterior$mean, fit_fwd$posterior$mean, tolerance = 1e-12)
  expect_equal(as.numeric(fit_rev$log_likelihood), as.numeric(fit_fwd$log_likelihood), tolerance = 1e-12)

  ## 6. Early stopping at maxiter = 1 keeps sampler aligned with posterior$mean
  set.seed(110)
  Phi2 <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  g_init_small <- ebnm::gammamix(pi = c(0.5, 0.5), shape = c(1, 1), scale = c(0, 0.3))
  fit_1it <- veb_reg(c(20, 10), s = 1, Phi = Phi2, prior_family = "point_exponential",
                     g_init = g_init_small, maxiter = 1L, output = ebnm::ebnm_output_all())
  draws_1it <- fit_1it$posterior_sampler(30000)
  z_err <- max(abs(colMeans(draws_1it) - fit_1it$posterior$mean) /
                 pmax(fit_1it$posterior$sd / sqrt(30000), 1e-3))
  expect_lt(z_err, 5)
})

test_that("orthogonal designs use the mode argument with any g_init, as the iterative path does", {
  g5 <- structure(list(pi = c(0.5, 0.5), mean = c(5, 5), sd = c(0, 1)),
                  class = "normalmix", row.names = 1:2)
  fit <- veb_reg(rep(5, 4), 1, diag(4), "ash", mode = 0, g_init = g5)
  expect_equal(unique(fit$fitted_g$mean), 0)
  fit_fix <- veb_reg(rep(5, 4), 1, diag(4), "ash", g_init = fit$fitted_g, fix_g = TRUE)
  expect_equal(fit_fix$posterior$mean, fit$posterior$mean, tolerance = 1e-10)
  expect_equal(as.numeric(fit_fix$log_likelihood), as.numeric(fit$log_likelihood),
               tolerance = 1e-10)
  ## point_normal used to stop inside ebnm ("mode ... must agree").
  fit_pn <- veb_reg(rep(5, 4), 1, diag(4), "point_normal", mode = 0, g_init = g5)
  expect_equal(unique(fit_pn$fitted_g$mean), 0)
  fit_pn_fix <- veb_reg(rep(5, 4), 1, diag(4), "point_normal",
                        g_init = fit_pn$fitted_g, fix_g = TRUE)
  expect_equal(fit_pn_fix$posterior$mean, fit_pn$posterior$mean, tolerance = 1e-10)
  ## A fixed ash grid gets the point mass in both paths.
  fit_grid <- veb_reg(c(0.1, 3), 1, diag(2), "ash", scale = c(1, 2))
  expect_equal(fit_grid$fitted_g$sd, c(0, 1, 2))
})

test_that("with no observed design column the prior keeps a fixed scale and the mode", {
  fit <- veb_reg(c(0, NA), c(1, Inf), matrix(c(0, 1), 2), "normal", mode = 3, scale = 2,
                 output = ebnm::ebnm_output_all())
  expect_equal(fit$fitted_g$sd, 2)
  expect_equal(fit$coef$mean, 3)
  expect_equal(fit$coef$sd, 2)
  expect_equal(fit$posterior$mean, c(0, 3))
  expect_equal(fit$posterior$sd, c(0, 2))
  expect_equal(fit$coef$lfsr, stats::pnorm(-1.5))
  g0 <- structure(list(pi = 1, mean = 0, sd = 1), class = "normalmix", row.names = 1L)
  fit_g <- veb_reg(c(0, NA), c(1, Inf), matrix(c(0, 1), 2), "normal", mode = 3, g_init = g0)
  expect_equal(fit_g$fitted_g$mean, 3)
  expect_error(veb_reg(c(0, NA), c(1, Inf), matrix(c(0, 1), 2), "normal", scale = -1),
               "positive scalar")
})

test_that("lfsr is exact for shifted exponential priors and mixed-sign rows with point masses", {
  ## Exp(1) - 1 prior, an essentially uninformative observation: lfsr = exp(-1).
  g <- .expmix_g(c(0, 1), 1, -1)
  fit <- veb_reg(0, 1, matrix(1e-9), "point_exponential", g_init = g, fix_g = TRUE,
                 output = ebnm::ebnm_output_all())
  expect_equal(fit$coef$lfsr, exp(-1), tolerance = 1e-6)
  expect_equal(fit$posterior$lfsr, exp(-1), tolerance = 1e-6)
  fit_se <- ebnm_scale_exponential(0, 1e9, g_init = g, fix_g = TRUE,
                                   output = ebnm::ebnm_output_all())
  expect_equal(fit_se$posterior$lfsr, exp(-1), tolerance = 1e-6)

  ## l = theta_1 - theta_2 under a point-normal posterior: P(l = 0) = q0^2 plus
  ## half of the symmetric continuous rest.
  g_pn <- structure(list(pi = c(0.99, 0.01), mean = c(0, 0), sd = c(0, 1)),
                    class = "normalmix", row.names = 1:2)
  fit_pn <- veb_reg(0, 1, matrix(c(1, -1), 1, 2), "point_normal", g_init = g_pn,
                    fix_g = TRUE, output = ebnm::ebnm_output_all())
  q0 <- 1 - 2 * (1 - fit_pn$coef$lfsr[1])
  expect_equal(fit_pn$posterior$lfsr, q0^2 + (1 - q0^2) / 2, tolerance = 1e-12)

  ## Mixed-sign rows under an ash posterior with a real point mass agree with
  ## Monte Carlo (the old normal approximation ignored the point mass).
  set.seed(111)
  t_grid <- seq(0, 1, length.out = 40)
  D <- bspline_basis(t_grid, df = 8) %*% (diag(8) - rbind(0, diag(8)[-8, ]))
  x <- sin(2 * pi * t_grid) + rnorm(40, 0, 0.4)
  g_ash <- structure(list(pi = c(0.6, 0.2, 0.2), mean = c(0, 0, 0), sd = c(0, 0.5, 2)),
                     class = "normalmix", row.names = 1:3)
  fit_ash <- veb_reg(x, 0.4, D, "ash", g_init = g_ash, fix_g = TRUE,
                     output = ebnm::ebnm_output_all())
  dr <- fit_ash$posterior_sampler(40000)
  mc <- apply(dr, 2, function(z) mean(z == 0) + min(mean(z > 0), mean(z < 0)))
  expect_lt(max(abs(fit_ash$posterior$lfsr - mc)), 0.02)
})

test_that("ebnm_bspline_unimodal_ms() warm-starts every candidate mode from g_init", {
  set.seed(112)
  t_grid <- seq(0, 1, length.out = 60)
  x <- 2.5 * exp(-((t_grid - 0.35) / 0.12)^2) + rnorm(60, sd = 0.25)
  fit <- ebnm_bspline_unimodal_ms(x, s = 0.25, t = t_grid, df = 8)
  seen <- list()
  veb_orig <- veb_reg
  testthat::local_mocked_bindings(veb_reg = function(...) {
    seen[[length(seen) + 1L]] <<- list(...)$g_init
    veb_orig(...)
  })
  warm <- ebnm_bspline_unimodal_ms(x, s = 0.25, t = t_grid, df = 8,
                                   g_init = fit$fitted_g, fix_g = FALSE)
  expect_length(seen, 8L)
  expect_true(all(vapply(seen, function(g) identical(g, fit$fitted_g$g_alpha), logical(1))))
  expect_equal(warm$fitted_g$m0, fit$fitted_g$m0)
  expect_error(ebnm_bspline_unimodal_ms(x, s = 0.25, t = t_grid, df = 8, g_init = list(1)),
               "bspline_unimodal_prior")
})

test_that("warm starts from boundary priors reach the cold-start optimum", {
  tg <- seq(0, 1, length.out = 100)
  B <- bspline_basis(tg, df = 10)
  set.seed(12)
  g_null <- veb_reg(rnorm(100, 0, 1), 1, B, "point_normal")$fitted_g
  set.seed(27)
  g_dense <- veb_reg(3 + 2 * cos(2 * pi * tg) + rnorm(100, 0, 0.3), 0.3, B, "point_normal")$fitted_g
  for (sd in c(12, 8, 11)) {
    set.seed(sd)
    xb <- 1.2 * sin(2 * pi * tg) + rnorm(100, 0, 1)
    cold <- veb_reg(xb, 1, B, "point_normal", maxiter = 3000L)
    for (g in list(g_null, g_dense)) {
      warm <- veb_reg(xb, 1, B, "point_normal", g_init = g, maxiter = 3000L)
      expect_gt(as.numeric(warm$log_likelihood), as.numeric(cold$log_likelihood) - 1e-3)
    }
  }
  ## point_exponential on an orthogonal design, from pi0 = 0 (ebnm's one-component
  ## form) and, shifted, from pi0 = 1e-8: both reach the exact 1-D optimum.
  set.seed(3)
  x <- c(rep(0, 15), rexp(15, 1 / 3)) + rnorm(30)
  opt <- as.numeric(ebnm::ebnm_point_exponential(x, 1)$log_likelihood)
  g1 <- ebnm::gammamix(pi = 1, shape = 1, scale = 2)
  expect_equal(as.numeric(veb_reg(x, 1, diag(30), "point_exponential", g_init = g1)$log_likelihood),
               opt, tolerance = 1e-6)
  g3 <- ebnm::gammamix(pi = c(1e-8, 1 - 1e-8), shape = c(1, 1), scale = c(0, 2), shift = c(1, 1))
  expect_equal(as.numeric(veb_reg(x + 1, 1, diag(30), "point_exponential", mode = 1,
                                  g_init = g3)$log_likelihood), opt, tolerance = 1e-6)
})

test_that("a nearly unobserved column does not stretch the ash grid or inflate the posterior sd", {
  t_bnd <- c(0, 1 / 3 - 1e-4, seq(1 / 3, 1, length.out = 25))
  B <- bspline_basis(t_bnd, df = 6)
  set.seed(16)
  x <- 4 - 3 * t_bnd + rnorm(length(t_bnd), 0, 0.2); x[1] <- NA
  s <- c(Inf, rep(0.2, length(t_bnd) - 1))
  f <- veb_reg(x, s, B, "ash", output = ebnm::ebnm_output_all())
  expect_lt(max(f$fitted_g$sd), 1e3)
  expect_lt(f$posterior$sd[1], 10)
  set.seed(1)
  dr <- f$posterior_sampler(20000)
  expect_lt(abs(stats::sd(dr[, 1]) / f$posterior$sd[1] - 1), 0.05)
})

test_that("orthogonal and near-orthogonal designs fit the same model", {
  set.seed(2)
  n <- 40
  x <- c(rep(0, 25), rnorm(15, 0, 3)) + rnorm(n)
  P_near <- diag(n); P_near[1, 2] <- 1e-9
  for (fam in c("ash", "point_normal")) {
    a <- veb_reg(x, 1, diag(n), fam)
    b <- veb_reg(x, 1, P_near, fam, maxiter = 2000L, tol = 1e-12)
    ## ash's iterative VEB-EM approaches the exact 1-D optimum slowly.
    expect_equal(as.numeric(a$log_likelihood), as.numeric(b$log_likelihood),
                 tolerance = if (fam == "ash") 5e-4 else 1e-6)
  }
  ## A shifted problem on an orthogonal design uses the exact 1-D solver too.
  set.seed(3)
  xe <- c(rep(0, 60), rexp(40, 0.5)) + rnorm(100)
  for (fam in c("point_exponential", "scale_exponential")) {
    f0 <- veb_reg(xe, 1, diag(100), fam)
    f1 <- veb_reg(xe + 1.5, 1, diag(100), fam, mode = 1.5)
    expect_equal(as.numeric(f1$log_likelihood), as.numeric(f0$log_likelihood), tolerance = 1e-6)
    expect_equal(f1$posterior$mean, f0$posterior$mean + 1.5, tolerance = 1e-4)
  }
})

test_that("argument checks, df, output names, and ebnm-object g_init follow ebnm", {
  B <- bspline_basis(seq(0, 1, length.out = 30), df = 6)
  x <- sin(seq(0, 3, length.out = 30)) + 0.1
  expect_error(veb_reg(x, 1, B, maxiter = 0), "maxiter")
  expect_error(veb_reg(x, 1, B, tol = NA), "tol")
  expect_error(veb_reg(x, 1, B, ridge = -1), "ridge")
  expect_error(veb_reg(x, 1, diag(30), "point_normal", scale = -1), "positive scalar")
  expect_error(veb_reg(x, 1, B, output = c("posterior_mean", "posterior_sdd")), "Invalid")
  ## ridge = 0 with a duplicated column falls back instead of aborting.
  expect_no_error(veb_reg(x, 1, cbind(B, B[, 1]), "point_normal", ridge = 0))
  f <- veb_reg(x, 1, B, "point_normal")
  expect_equal(attr(f$log_likelihood, "df"), 2L)
  expect_equal(attr(veb_reg(x, 1, B, "point_normal", scale = 1)$log_likelihood, "df"), 1L)
  f_fix <- veb_reg(x, 1, B, "point_normal", g_init = f, fix_g = TRUE)
  expect_equal(attr(f_fix$log_likelihood, "df"), 0L)
  expect_equal(as.numeric(f_fix$log_likelihood), as.numeric(f$log_likelihood), tolerance = 1e-6)
  expect_true(is.finite(stats::AIC(f)))
  expect_true(isTRUE(f$diagnostics$converged) || isFALSE(f$diagnostics$converged))
  ## A point-exponential prior with a zero-weight extra component can be fixed.
  g3 <- ebnm::gammamix(pi = c(0.5, 0.5, 0), shape = c(1, 1, 1), scale = c(0, 1, 5))
  expect_no_error(veb_reg(abs(x), 1, B, "point_exponential", g_init = g3, fix_g = TRUE))
  ## Huge Gram diagonals must not be mistaken for an orthogonal design.
  A <- crossprod(B * 1e80)
  expect_false(.veb_is_diagonal_gram(A, diag(A)))
})

test_that("generators answer flashier's sign probe with the curves' sign", {
  t_grid <- seq(0, 1, length.out = 40)
  probe <- function(fn) {
    p <- fn(c(-10, 0, 10), 1, g_init = NULL, fix_g = FALSE,
            output = c("posterior_mean", "posterior_second_moment", "fitted_g", "log_likelihood"))
    m <- p$posterior$mean
    if (all(m >= 0)) 1 else if (all(m <= 0)) -1 else 0
  }
  expect_equal(probe(ebnm_bspline_nn_generator(t_grid, df = 8)), 1)
  expect_equal(probe(ebnm_bspline_unimodal_ms_generator(t_grid, df = 8)), 1)
  expect_equal(probe(veb_reg_generator(bspline_basis(t_grid, df = 8), "point_normal")), 0)
  gen <- ebnm_bspline_nn_generator(t_grid, df = 8)
  expect_error(gen(c(1, 2, 3), 1), "must equal")
  expect_error(ebnm_bspline_nn_generator(t_grid, prior_family = "point_normal"), "non-negative")
  expect_error(ebnm_bspline_nn(rep(1, 40), 1, t = t_grid, df = 8, mode = 0.5), "mode")
  expect_error(bspline_basis(t_grid, df = 5, degree = 0), "positive integer")
})

test_that("unimodal fits keep exact output names and check a fixed prior against M", {
  set.seed(5)
  t_grid <- seq(0, 1, length.out = 60)
  x <- 2.5 * exp(-((t_grid - 0.4) / 0.12)^2) + rnorm(60, sd = 0.25)
  r <- ebnm_bspline_unimodal_ms(x, 0.25, t = t_grid, df = 8, output = "posterior_sampler")
  expect_null(r[["posterior"]])
  fit <- ebnm_bspline_unimodal_ms(x, 0.25, t = t_grid, df = 8)
  expect_equal(fit$fitted_g$M, 8L)
  expect_error(ebnm_bspline_unimodal_ms(x, 0.25, t = t_grid, df = 10,
                                        g_init = fit$fitted_g, fix_g = TRUE), "basis functions")
  bad <- fit$fitted_g; bad$M <- NULL; bad$m0 <- 0
  expect_error(ebnm_bspline_unimodal_ms(x, 0.25, t = t_grid, df = 8, g_init = bad, fix_g = TRUE),
               "integer in")
})

test_that("heteroscedastic s and differently scaled columns keep shaping grids and starts", {
  ## One very precise observation must not make the other columns "uninformative".
  set.seed(21)
  tg <- seq(0, 1, length.out = 101)
  B <- bspline_basis(tg, df = 12)
  truth <- 5 * pmax(abs(tg - 0.5) - 0.15, 0) / 0.35
  s <- rep(0.5, 101); s[51] <- 1e-4
  x <- truth + s * rnorm(101)
  for (fam in c("ash", "scale_exponential", "point_normal")) {
    f <- veb_reg(x, s, B, fam)
    expect_lt(sqrt(mean((f$posterior$mean - truth)^2)), 0.3)
  }
  ## Columns in other units.
  set.seed(3)
  Phi <- cbind(matrix(rnorm(200 * 10), 200, 10), 1e4 * matrix(rnorm(200 * 2), 200, 2))
  theta <- c(4, -3, 0, 0, 2, 0, 0, 0, 0, 5, 2e-4, 0)
  y <- as.vector(Phi %*% theta) + rnorm(200)
  f <- veb_reg(y, 1, Phi, "point_normal", maxiter = 500L)
  expect_equal(f$coef$mean[c(1, 2, 10)], c(4, -3, 5), tolerance = 0.05)
})

test_that("warm starts never end below their own g_init, and weights do not die by underflow", {
  tg <- seq(0, 1, length.out = 80)
  set.seed(14)
  B <- bspline_basis(tg, df = 8) %*% (diag(8) - rbind(0, diag(8)[-8, ]))
  th <- ifelse(runif(8) < 0.5, 0, rnorm(8, 0, 3))
  x <- as.vector(B %*% th) + rnorm(80, 0, 0.02)
  f <- veb_reg(x, 0.02, B, "ash", maxiter = 3000L, tol = 1e-10)
  expect_true(all(f$fitted_g$pi > 0))
  fix <- veb_reg(x, 0.02, B, "ash", g_init = f$fitted_g, fix_g = TRUE, maxiter = 3000L, tol = 1e-10)
  warm <- veb_reg(x, 0.02, B, "ash", g_init = f$fitted_g)
  expect_gte(as.numeric(warm$log_likelihood), as.numeric(fix$log_likelihood) - 0.05)
  ## A dense point-normal prior (pi0 at its clamp) as the warm start.
  set.seed(27)
  tb <- seq(0, 1, length.out = 100)
  Bb <- bspline_basis(tb, df = 10)
  g_dense <- veb_reg(3 + 2 * cos(2 * pi * tb) + rnorm(100, 0, 0.3), 0.3, Bb, "point_normal")$fitted_g
  for (sd_noise in c(0.3, 1)) {
    set.seed(5)
    xb <- 3 + 2 * cos(2 * pi * tb) + rnorm(100, 0, sd_noise)
    fx <- veb_reg(xb, sd_noise, Bb, "point_normal", g_init = g_dense, fix_g = TRUE)
    wm <- veb_reg(xb, sd_noise, Bb, "point_normal", g_init = g_dense)
    expect_gte(as.numeric(wm$log_likelihood), as.numeric(fx$log_likelihood) - 1e-6)
  }
})

test_that("curve lfsr stays exact for point-normal rows beyond 12 non-zero entries", {
  pi0 <- 0.5; sig <- 20
  g <- structure(list(pi = c(pi0, 1 - pi0), mean = c(0, 0), sd = c(0, sig)),
                 class = "normalmix", row.names = 1:2)
  exact_lfsr <- function(cvec, z, s) {
    p1 <- (1 - pi0) * dnorm(z, 0, sqrt(sig^2 + s^2)); p1 <- p1 / (p1 + pi0 * dnorm(z, 0, s))
    m1 <- z * sig^2 / (sig^2 + s^2); v1 <- s^2 * sig^2 / (sig^2 + s^2)
    k <- length(cvec); P0 <- Pp <- Pn <- 0
    for (code in 0:(2^k - 1)) {
      on <- bitwAnd(code, bitwShiftL(1L, 0:(k - 1))) > 0
      w <- prod(ifelse(on, p1, 1 - p1))
      if (!any(on)) { P0 <- P0 + w; next }
      mu <- sum(cvec[on] * m1[on]); sdv <- sqrt(sum(cvec[on]^2 * v1[on]))
      Pp <- Pp + w * pnorm(mu / sdv); Pn <- Pn + w * pnorm(-mu / sdv)
    }
    P0 + min(Pp, Pn)
  }
  k <- 13
  cvec <- c(1, -1, rep(0.01, k - 2))
  z <- c(7.36, 0.87, rep(0, k - 2)); s <- c(4, 0.3, rep(1, k - 2))
  f <- veb_reg(c(NA, z), c(Inf, s), rbind(cvec, diag(k)), "point_normal", g_init = g,
               fix_g = TRUE, output = "lfsr")
  expect_equal(f$posterior$lfsr[1], exact_lfsr(cvec, z, s), tolerance = 1e-3)
})

test_that("converged is FALSE when variational EM stops at maxiter, also for the null fallback", {
  set.seed(9)
  B <- bspline_basis(seq(0, 1, length.out = 100), df = 10)
  x <- 0.15 * sin(2 * pi * seq(0, 1, length.out = 100)) + rnorm(100)
  for (fam in c("point_normal", "ash")) {
    f3 <- veb_reg(x, 1, B, fam, maxiter = 3L, tol = 0)
    expect_false(f3$diagnostics$converged)
  }
  expect_error(ebnm_scale_exponential(1:3, 1, mult = 1), "mult")
})

test_that("fixed scales, grid-less g_init and B-spline prior shifts behave as documented", {
  ## (b) Orthogonal design: a fixed scale takes precedence over g_init.
  g_sd1 <- structure(list(pi = c(0.5, 0.5), mean = c(0, 0), sd = c(0, 1)),
                     class = "normalmix", row.names = 1:2)
  set.seed(2)
  xo <- c(rep(0, 20), rnorm(20, 0, 3)) + rnorm(40)
  expect_equal(veb_reg(xo, 1, diag(40), "point_normal", scale = 2, g_init = g_sd1)$fitted_g$sd,
               c(0, 2))
  ## (c) A gammamix without exponential components does not become a grid {1}.
  B <- bspline_basis(seq(0, 1, length.out = 50), df = 8)
  set.seed(3)
  xb <- pmax(sin(2 * pi * seq(0, 1, length.out = 50)), 0) * 2 + rnorm(50, 0, 0.3)
  f <- veb_reg(xb, 0.3, B, "scale_exponential",
               g_init = ebnm::gammamix(pi = 1, shape = 1, scale = 0, shift = 0))
  expect_gt(length(f$fitted_g$scale) - 1, 1)
  ## B-spline solvers: a fixed prior with another shift is rejected (it would
  ## give negative curves); step-increment warm starts must be gammamix.
  tg <- seq(0, 1, length.out = 40)
  g_neg <- .expmix_g(c(0.5, 0.5), 1, -1)
  expect_error(ebnm_bspline_nn(rep(1, 40), 0.3, t = tg, df = 8, g_init = g_neg, fix_g = TRUE),
               "shift")
  expect_error(ebnm_bspline_nn_generator(tg, df = 8)(rep(1, 40), 0.3, g_init = g_neg, fix_g = TRUE),
               "shift")
  expect_error(ebnm_bspline_unimodal_ms(rep(1, 40), 0.3, t = tg, df = 8, g_init = g_sd1),
               "gammamix")
})

test_that("ebnm_bspline_unimodal() spans the full unimodal cone, enforces KL <= 0, and works in flashier", {
  set.seed(121)
  t_grid <- seq(0, 1, length.out = 140)
  ## Long monotone ramp that multiscale offsets = c(0,1,2,4,8) would plateau on
  truth_ramp <- 2.4 * t_grid^2
  x_ramp <- truth_ramp + rnorm(140, 0, 0.22)

  fit_full <- ebnm_bspline_unimodal(x_ramp, s = 0.22, t = t_grid, df = 16,
                                    maxiter = 600L, tol = 1e-9,
                                    output = ebnm::ebnm_output_all())
  fit_ms   <- ebnm_bspline_unimodal_ms(x_ramp, s = 0.22, t = t_grid, df = 16)

  expect_true(all(fit_full$posterior$mean >= 0))
  expect_equal(count_strict_peaks(fit_full$posterior$mean), 1L)
  expect_identical(fit_full$fitted_g$mode_prior, "eb")
  ## Full cone tracks long monotone stretches strictly better than truncated dyadic offsets
  rmse_full <- sqrt(mean((fit_full$posterior$mean - truth_ramp)^2))
  rmse_ms   <- sqrt(mean((fit_ms$posterior$mean   - truth_ramp)^2))
  expect_lt(rmse_full, rmse_ms)

  ## KL <= 0 under pure EB mode selection (`mode_prior = "eb"`, log_p_m0 = 0)
  kl_full <- as.numeric(fit_full$log_likelihood) -
    nm_ll_observed(x_ramp, rep(0.22, 140), fit_full$posterior$mean, fit_full$posterior$second_moment)
  expect_lte(kl_full, 1e-7)

  ## fix_g = TRUE round-trip for both mode_prior = "eb" and mode_prior = "uniform"
  fix_eb <- ebnm_bspline_unimodal(x_ramp, s = 0.22, t = t_grid, df = 16,
                                  g_init = fit_full$fitted_g, fix_g = TRUE,
                                  maxiter = 600L, tol = 1e-9)
  expect_equal(fix_eb$posterior$mean, fit_full$posterior$mean, tolerance = 1e-4)
  expect_equal(as.numeric(fix_eb$log_likelihood), as.numeric(fit_full$log_likelihood), tolerance = 1e-4)

  fit_unif <- ebnm_bspline_unimodal(x_ramp, s = 0.22, t = t_grid, df = 16,
                                    mode_prior = "uniform", maxiter = 600L, tol = 1e-9)
  expect_identical(fit_unif$fitted_g$mode_prior, "uniform")
  expect_equal(as.numeric(fit_full$log_likelihood) - as.numeric(fit_unif$log_likelihood),
               log(16), tolerance = 1e-6)
  fix_unif <- ebnm_bspline_unimodal(x_ramp, s = 0.22, t = t_grid, df = 16,
                                    g_init = fit_unif$fitted_g, fix_g = TRUE,
                                    maxiter = 600L, tol = 1e-9)
  expect_equal(as.numeric(fix_unif$log_likelihood), as.numeric(fit_unif$log_likelihood), tolerance = 1e-4)

  ## Sign probe and flashier integration
  gen_u <- ebnm_bspline_unimodal_generator(t_grid, df = 14)
  p <- gen_u(c(-10, 0, 10), 1, g_init = NULL, fix_g = FALSE,
             output = c("posterior_mean", "posterior_second_moment", "fitted_g", "log_likelihood"))
  expect_true(all(p$posterior$mean >= 0))

  if (requireNamespace("flashier", quietly = TRUE)) {
    set.seed(122)
    l1 <- 2.2 * exp(-((t_grid - 0.28) / 0.10)^2)
    l2 <- 2.0 * exp(-((t_grid - 0.72) / 0.11)^2)
    Y <- tcrossprod(cbind(l1, l2), matrix(0.2 + rexp(35 * 2, 1), 35, 2)) +
      matrix(rnorm(140 * 35, 0, 0.35), 140, 35)
    init_fn <- function(fl) flash_greedy_init_smooth(fl, x = t_grid, sign_constraints = c(1, 1))
    fl <- flashier::flash_init(Y, var_type = 0) |>
      flashier::flash_greedy(Kmax = 3, ebnm_fn = list(gen_u, ebnm_scale_exponential),
                             init_fn = init_fn, verbose = 0) |>
      flashier::flash_backfit(maxiter = 60, extrapolate = FALSE, verbose = 0) |>
      flashier::flash_nullcheck(remove = TRUE, verbose = 0)
    expect_gte(fl$n_factors, 2L)
    expect_true(all(fl$L_pm >= -1e-12))
    expect_true(all(unlist(fl$flash_fit$KL) <= 1e-5))
    expect_true(all(apply(fl$L_pm, 2L, count_strict_peaks) == 1L))
  }
})

test_that("scale_exponential allows 1000 variational EM iterations by default", {
  set.seed(1)
  tt <- seq(0, 1, length.out = 100)
  x <- 2.5 * exp(-((tt - 0.35) / 0.12)^2) + rnorm(100, sd = 0.3)
  iters <- function(fam, ...) {
    ebnm_bspline_nn(x, 0.3, t = tt, prior_family = fam, ...)$diagnostics$n_iter
  }
  expect_gt(iters("scale_exponential"), 100L)
  expect_lte(iters("scale_exponential"), 1000L)
  expect_lte(iters("point_exponential"), 100L)
  expect_equal(iters("scale_exponential", maxiter = 7L), 7L)
  gen <- ebnm_bspline_nn_generator(tt, prior_family = "scale_exponential")
  fit <- gen(x, 0.3)
  expect_equal(fit$diagnostics$n_iter, iters("scale_exponential"))
  ## More iterations only raise the ELBO.
  short <- ebnm_bspline_nn(x, 0.3, t = tt, prior_family = "scale_exponential", maxiter = 100L)
  expect_gt(as.numeric(fit$log_likelihood), as.numeric(short$log_likelihood))
})
