## ebnm_scale_exponential() (R/08_ebnm_scale_exponential.R).

# One exponential component by numerical integration over u = theta / s.
integrate_component <- function(x, s, sigma) {
  f <- function(u) dexp(u * s, 1 / sigma) * s * dnorm(x, u * s, s)
  brk <- c(0, 50 * min(sigma / s, 1), max(x / s, 0) + 40 + 40 * sigma / s)
  I <- function(g) sum(vapply(1:2, function(i) {
    stats::integrate(g, brk[i], brk[i + 1], rel.tol = 1e-12, abs.tol = 0)$value
  }, numeric(1)))
  p0 <- I(f)
  c(ll = log(p0), m1 = I(function(u) u * s * f(u)) / p0,
    m2 = I(function(u) (u * s)^2 * f(u)) / p0)
}

test_that("component likelihood and moments match numerical integration, also for s >> scale", {
  for (ratio in c(1e-3, 1, 4.9, 5.1, 1e3, 1e9)) {
    for (x in c(-3, 0, 2, 10)) {
      sigma <- 1 / ratio
      ref <- integrate_component(x, 1, sigma)
      ll <- .expmix_loglik_matrix(x, 1, 0, sigma)[, 2]
      mom <- .expmix_trunc_moments(1 / sigma - x)
      expect_equal(ll, unname(ref["ll"]), tolerance = 1e-10)
      expect_equal(mom$h, unname(ref["m1"]), tolerance = 1e-10)
      expect_equal(mom$m2, unname(ref["m2"]), tolerance = 1e-10)
    }
  }
})

test_that("with a one-scale prior it reproduces ebnm_point_exponential()", {
  set.seed(1)
  x <- c(rep(0, 150), rexp(100, 1 / 3)) + rnorm(250)
  pe <- ebnm::ebnm_point_exponential(x, 1, output = ebnm::ebnm_output_all())
  fit <- ebnm_scale_exponential(x, 1, g_init = pe$fitted_g, fix_g = TRUE,
                                output = ebnm::ebnm_output_all())
  expect_equal(as.numeric(fit$log_likelihood), as.numeric(pe$log_likelihood), tolerance = 1e-10)
  expect_equal(fit$posterior$mean, pe$posterior$mean, tolerance = 1e-10)
  expect_equal(fit$posterior$sd, pe$posterior$sd, tolerance = 1e-8)
  expect_equal(fit$posterior$lfsr, pe$posterior$lfsr, tolerance = 1e-10)
})

test_that("the estimated prior is non-negative, normalized and beats one scale on a two-scale truth", {
  set.seed(3)
  x <- c(rep(0, 300), rexp(200, 1), rexp(100, 1 / 20)) + rnorm(600)
  fit <- ebnm_scale_exponential(x, 1)
  expect_s3_class(fit, "ebnm")
  expect_s3_class(fit$fitted_g, "gammamix")
  expect_true(all(fit$fitted_g$pi >= 0))
  expect_equal(sum(fit$fitted_g$pi), 1)
  expect_true(all(fit$posterior$mean >= 0))
  expect_gt(as.numeric(fit$log_likelihood),
            as.numeric(ebnm::ebnm_point_exponential(x, 1)$log_likelihood) + 10)
  # A finer grid nests the default one, so the likelihood cannot go down.
  finer <- ebnm_scale_exponential(x, 1, mult = 2^(1 / 4))
  expect_gte(as.numeric(finer$log_likelihood), as.numeric(fit$log_likelihood) - 1e-6)
})

test_that("flashier's KL term stays <= 0 when s >> scale", {
  set.seed(4)
  s <- rep(1e4, 50)
  x <- rnorm(50, 0, 1e4)
  g <- ebnm::gammamix(pi = c(0.5, 0.5), shape = c(1, 1), scale = c(0, 1e-4), shift = c(0, 0))
  fit <- ebnm_scale_exponential(x, s, g_init = g, fix_g = TRUE,
                                output = ebnm::ebnm_output_all())
  nm_ll <- sum(-0.5 * log(2 * pi * s^2) -
                 0.5 * (x^2 - 2 * x * fit$posterior$mean + fit$posterior$second_moment) / s^2)
  kl <- as.numeric(fit$log_likelihood) - nm_ll
  expect_lte(kl, 1e-8)
  expect_gt(kl, -1e-6)
})

test_that("mode shifts the support and the posterior sampler matches the posterior", {
  set.seed(5)
  x <- 2 + c(rep(0, 100), rexp(100, 1 / 2)) + rnorm(200, 0, 0.5)
  fit <- ebnm_scale_exponential(x, 0.5, mode = 2, output = ebnm::ebnm_output_all())
  expect_true(all(fit$posterior$mean >= 2))
  draws <- fit$posterior_sampler(5000)
  expect_true(all(draws >= 2))
  z <- (colMeans(draws) - fit$posterior$mean) / (fit$posterior$sd / sqrt(5000))
  expect_lt(max(abs(z)), 6)
})

test_that("works as a flashier ebnm_fn", {
  skip_if_not_installed("flashier")
  set.seed(6)
  L <- matrix(rexp(60 * 2) * rbinom(60 * 2, 1, 0.5), 60, 2)
  F <- matrix(rexp(80 * 2) * rbinom(80 * 2, 1, 0.5), 80, 2)
  Y <- L %*% t(F) + matrix(rnorm(60 * 80, 0, 0.5), 60, 80)
  fl <- flashier::flash(Y, ebnm_fn = ebnm_scale_exponential, greedy_Kmax = 3,
                        backfit = TRUE, verbose = 0)
  expect_gte(fl$n_factors, 1)
  expect_true(all(fl$L_pm >= 0))
  expect_true(all(fl$F_pm >= 0))
  expect_true(all(unlist(fl$flash_fit$KL) <= 1e-6))
})

test_that("a fixed all-null prior gives the exact null posterior and log-likelihood", {
  ## Zero-weight exponential components must not set the likelihood scaling.
  g0 <- .expmix_g(c(1, 0), 1, 0)
  fit <- ebnm_scale_exponential(2, 0.05, g_init = g0, fix_g = TRUE,
                                output = ebnm::ebnm_output_all())
  expect_equal(fit$posterior$mean, 0)
  expect_equal(fit$posterior$sd, 0)
  expect_equal(fit$posterior$lfsr, 1)
  expect_equal(as.numeric(fit$log_likelihood), stats::dnorm(2, 0, 0.05, log = TRUE))
  expect_equal(fit$posterior_sampler(5), matrix(0, 5, 1))

  ## Same with a zero-weight point mass and a far-away dominant zero-weight scale.
  g1 <- .expmix_g(c(0, 1, 0), c(1e-3, 50), 0)
  fit1 <- ebnm_scale_exponential(c(40, 60), 0.05, g_init = g1, fix_g = TRUE,
                                 output = ebnm::ebnm_output_all())
  expect_true(all(is.finite(c(fit1$posterior$mean, fit1$posterior$sd,
                              as.numeric(fit1$log_likelihood)))))
  ll_ref <- sum(.expmix_loglik_matrix(c(40, 60), c(0.05, 0.05), 0, 1e-3)[, 2])
  expect_equal(as.numeric(fit1$log_likelihood), ll_ref, tolerance = 1e-12)
})

test_that("one observation, and observations that leave grid columns at zero, need no mixsqp workaround", {
  fit <- ebnm_scale_exponential(2, 0.05)
  expect_equal(sum(fit$fitted_g$pi), 1)
  expect_equal(max(fit$fitted_g$pi), 1)
  ## The single-observation MLE puts all weight on the best component.
  ll <- .expmix_loglik_matrix(2, 0.05, 0, fit$fitted_g$scale[-1])
  expect_equal(which.max(fit$fitted_g$pi), which.max(ll[1, ]))
  expect_equal(as.numeric(fit$log_likelihood), max(ll[1, ]))
  expect_no_warning(ebnm_scale_exponential(c(2, 3), 0.05))
  fit_v <- veb_reg(2, 0.05, matrix(1), "scale_exponential")
  expect_equal(fit_v$posterior$mean, fit$posterior$mean, tolerance = 1e-10)
  expect_error(ebnm_scale_exponential(numeric(0)), "at least one")
  expect_error(ebnm_scale_exponential(1, 1, scale = numeric(0)), "positive scales")
})

test_that("cold-start weights satisfy the KKT conditions (mixsqp can stop at a vertex)", {
  kkt_gap <- function(x, s, fit) {
    ll <- .expmix_loglik_matrix(x, rep(s, length(x)), 0, fit$fitted_g$scale[-1])
    L <- exp(ll - apply(ll, 1, max))
    max(colMeans(L / drop(L %*% fit$fitted_g$pi))) - 1
  }
  ## Pure noise: the all-null prior is in the family.
  set.seed(4)
  x <- rnorm(2000)
  fit <- ebnm_scale_exponential(x, 1)
  expect_gte(as.numeric(fit$log_likelihood), sum(stats::dnorm(x, log = TRUE)) - 1e-8)
  expect_lte(kkt_gap(x, 1, fit), 1e-6)
  ## Weak signal (used to return pi0 = 0 and lfsr = 0 everywhere).
  set.seed(81)
  x <- ifelse(runif(300) < 0.5, 0, rexp(300, rate = 5)) + rnorm(300)
  fit <- ebnm_scale_exponential(x, 1, output = ebnm::ebnm_output_all())
  warm <- ebnm_scale_exponential(x, 1, g_init = fit$fitted_g)
  expect_lte(kkt_gap(x, 1, fit), 1e-6)
  expect_equal(as.numeric(fit$log_likelihood), as.numeric(warm$log_likelihood), tolerance = 1e-8)
  ## Invariance to permuting x and equivariance to (x, s) -> (3 x, 3 s).
  set.seed(25)
  x <- ifelse(runif(300) < 0.5, 0, rexp(300, rate = 5)) + rnorm(300)
  f1 <- ebnm_scale_exponential(x, 1)
  f2 <- ebnm_scale_exponential(rev(x), 1)
  f3 <- ebnm_scale_exponential(3 * x, 3)
  expect_equal(as.numeric(f2$log_likelihood), as.numeric(f1$log_likelihood), tolerance = 1e-8)
  expect_equal(as.numeric(f3$log_likelihood) + 300 * log(3), as.numeric(f1$log_likelihood),
               tolerance = 1e-8)
})

test_that("s = 0, fixed-g df, g_init's mode, and stale warm-start grids follow ebnm conventions", {
  ## flashier passes s = 0 for fixed elements; ebnm replaces them with small SEs.
  expect_warning(f0 <- ebnm_scale_exponential(c(0.5, 1, 3), c(0, 1, 1),
                                              output = ebnm::ebnm_output_all()),
                 "Nonpositive SEs")
  expect_true(all(is.finite(c(f0$posterior$mean, f0$posterior$sd))))
  expect_equal(f0$posterior$mean[1], 0.5, tolerance = 1e-6)
  expect_error(ebnm_scale_exponential(1, Inf), "finite")

  set.seed(31)
  x <- 2 + c(rep(0, 40), rexp(60, 1)) + rnorm(100, 0, 0.3)
  g2 <- ebnm_scale_exponential(x, 0.3, mode = 2)$fitted_g
  expect_equal(attr(ebnm_scale_exponential(x, 0.3, g_init = g2, fix_g = TRUE)$log_likelihood, "df"), 0L)
  ## Without an explicit mode the warm start keeps g_init's mode (as in ebnm).
  fw <- ebnm_scale_exponential(x, 0.3, g_init = g2)
  expect_equal(unique(fw$fitted_g$shift), 2)
  expect_warning(ebnm_scale_exponential(x, 0.3, mode = 0, g_init = g2, fix_g = TRUE),
                 "mode and scale parameters are ignored")

  ## A warm-start grid from noisier data is extended down to min(s) / 10.
  set.seed(32)
  x1 <- c(rep(0, 100), rexp(100, 1)) + rnorm(200)
  g1 <- ebnm_scale_exponential(x1, 1)$fitted_g
  x2 <- c(rep(0, 100), rexp(100, 20)) + rnorm(200, 0, 0.01)
  fw2 <- ebnm_scale_exponential(x2, 0.01, g_init = g1)
  fc2 <- ebnm_scale_exponential(x2, 0.01)
  expect_lte(min(fw2$fitted_g$scale[-1]), 0.001 * sqrt(2) * (1 + 1e-8))
  expect_gt(as.numeric(fw2$log_likelihood), as.numeric(fc2$log_likelihood) - 1)
})

test_that("an explicit mode re-centres g_init and short warm-start grids are extended upward", {
  ## (a) g_init's grid is reused (re-centred), not dropped, under another mode.
  set.seed(1)
  g0 <- ebnm_scale_exponential(c(rep(0, 50), rexp(50, 1)) + rnorm(100, 0, 0.2), 0.2,
                               scale = c(0.3, 1, 3))$fitted_g
  x <- 1 + c(rep(0, 50), rexp(50, 1)) + rnorm(100, 0, 0.2)
  fa <- ebnm_scale_exponential(x, 0.2, mode = 1, g_init = g0)
  expect_true(all(c(0.3, 1, 3) %in% fa$fitted_g$scale))
  expect_equal(unique(fa$fitted_g$shift), 1)
  ## (d) A grid that does not reach the data is extended upward, keeping its scales.
  set.seed(4)
  xl <- c(rep(0, 50), rexp(50, 0.2)) + rnorm(100, 0, 0.2)
  gg <- ebnm_scale_exponential(xl, 0.2, g_init = .expmix_g(c(0.5, 0.25, 0.25), c(0.1, 0.2), 0))$fitted_g$scale[-1]
  expect_true(all(c(0.1, 0.2) %in% gg))
  expect_gte(max(gg), 2 * max(xl) * (1 - 1e-8))
})
