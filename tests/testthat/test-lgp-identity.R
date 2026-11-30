# Observation-space Gaussian conditioning provides an independent reference
# for the exact coefficient-space L-GP solver. Work in rescaled units so the
# reference itself does not lose accuracy on large-scale regressions.
lgp_identity_reference <- function(fit, setup, x, s, unit) {
  B <- as.matrix(setup$B)
  X <- as.matrix(setup$X)
  C <- exp(-(fit$fitted_g$scale + 2 * log(unit))) *
    B %*% solve(as.matrix(setup$P), t(B))
  V <- C + diag((s / unit)^2)
  Vi <- chol2inv(chol(V))
  logdetV <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
  mu <- drop(X %*% (fit$fitted_beta / unit))
  r <- x / unit - mu
  mean <- drop(mu + C %*% Vi %*% r)
  cov <- C - C %*% Vi %*% C
  ll <- -0.5 * (length(x) * log(2 * pi) + logdetV + sum(r * (Vi %*% r))) - length(x) * log(unit)
  list(mean = mean, var = pmax(diag(cov), 0), log_likelihood = ll)
}

test_that("exact L-GP identity matches Gaussian conditioning at ordinary and large scales", {
  t <- seq(0, 1, length.out = 16)
  setup <- LGP_setup(t, num_knots = 8)
  fit_fun <- ebnm_LGP_generator(setup)
  signal <- 0.3 - 0.2 * t + sin(2 * pi * t) + 0.15 * cos(7 * pi * t)
  noise <- rep(c(0.12, 0.2), length.out = length(t))

  for (unit in c(1, 1e6)) {
    for (mode in c("fixed", "empirical_bayes")) {
      args <- list(
        x = unit * signal,
        s = unit * noise,
        g_init = LGP(scale = -2 * log(unit), beta = unit * c(0.3, -0.2))
      )
      if (identical(mode, "fixed")) args$beta_fixed <- unit * c(0.3, -0.2)

      fit <- do.call(fit_fun, args)
      ref <- lgp_identity_reference(fit, setup, args$x, args$s, unit)
      label <- paste(mode, "scale", unit)

      expect_equal(fit$backend, "exact", info = label)
      expect_equal(fit$beta_mode, mode, info = label)
      expect_equal(fit$posterior$mean / unit, ref$mean, tolerance = 1e-8, info = label)
      expect_equal(fit$posterior$var / unit^2, ref$var, tolerance = 1e-8, info = label)
      expect_equal(as.numeric(fit$log_likelihood), ref$log_likelihood, tolerance = 1e-8, info = label)
      expect_equal(as.numeric(fit$log_likelihood_stepB_laplace), ref$log_likelihood, tolerance = 1e-8, info = label)
      expect_equal(fit$posterior$second_moment, fit$posterior$mean^2 + fit$posterior$var, tolerance = 1e-12, info = label)

      if (unit == 1) {
        fit_tmb <- ebnm_LGP_generator(setup, backend = "laplace")(
          x = args$x, s = args$s, beta_fixed = args$beta_fixed
        )
        expect_equal(fit$fitted_g$scale, fit_tmb$fitted_g$scale, tolerance = 1e-4, info = label)
        expect_equal(fit$fitted_beta, fit_tmb$fitted_beta, tolerance = 1e-4, info = label)
        expect_equal(fit$posterior$mean, fit_tmb$posterior$mean, tolerance = 1e-4, info = label)
        expect_equal(fit$posterior$var, fit_tmb$posterior$var, tolerance = 1e-4, info = label)
        expect_equal(as.numeric(fit$log_likelihood), as.numeric(fit_tmb$log_likelihood), tolerance = 1e-5, info = label)
      }
    }
  }
})

test_that("exact L-GP fixed-parameter path and posterior sampler are scale equivariant", {
  t <- seq(0, 1, length.out = 16)
  setup <- LGP_setup(t, num_knots = 8)
  unit <- 1e6
  x <- unit * (0.3 + sin(2 * pi * t))
  s <- unit * rep(c(0.12, 0.2), length.out = length(t))
  g <- LGP(scale = -5 - 2 * log(unit), beta = unit * c(0.3, 0))

  for (mode in c("fixed", "empirical_bayes")) {
    args <- list(x = x, s = s, g_init = g, fix_params = "scale")
    if (identical(mode, "fixed")) args$beta_fixed <- g$beta
    fit <- do.call(ebnm_LGP_generator(setup), args)
    ref <- lgp_identity_reference(fit, setup, x, s, unit)

    expect_equal(fit$posterior$mean / unit, ref$mean, tolerance = 1e-8)
    expect_equal(fit$posterior$var / unit^2, ref$var, tolerance = 1e-8)
    expect_equal(as.numeric(fit$log_likelihood), ref$log_likelihood, tolerance = 1e-8)

    set.seed(666)
    draws <- fit$posterior_sampler(4000) / unit
    expect_equal(dim(draws), c(4000L, length(t)))
    expect_lt(max(abs(colMeans(draws) - ref$mean)), 6 * max(sqrt(ref$var / nrow(draws))) + 1e-6)
    expect_lt(max(abs(apply(draws, 2, var) - ref$var)), 8 * max(ref$var * sqrt(2 / (nrow(draws) - 1))) + 1e-6)
  }
})

test_that("exact L-GP learned-noise optimizer recovers scale, beta, and noise SD", {
  set.seed(12)
  t <- seq(0, 1, length.out = 80)
  noise_true <- 0.25
  f_true <- 0.8 - 0.5 * t + sin(2 * pi * t)
  x <- f_true + rnorm(length(t), sd = noise_true)
  setup <- LGP_setup(t, num_knots = 20)

  fit <- eb_smoother(x, s = NULL, family = "lgp", setup = setup)
  fit_exact_at_s <- ebnm_LGP_generator(setup)(x, s = fit$fitted_noise_sd)
  fit_at_true_s <- ebnm_LGP_generator(setup)(x, s = noise_true)

  expect_equal(fit$backend, "exact")
  expect_true(is.finite(fit$fitted_noise_sd))
  expect_lt(abs(fit$fitted_noise_sd - noise_true), 0.06)
  expect_gte(as.numeric(fit$log_likelihood), as.numeric(fit_at_true_s$log_likelihood) - 1e-7)
  expect_equal(as.numeric(fit$log_likelihood), as.numeric(fit_exact_at_s$log_likelihood), tolerance = 1e-5)
  expect_lt(sqrt(mean((fit$posterior$mean - f_true)^2)), 0.12)
})

test_that("LGP_setup builds matching basis and precision when the locations straddle 0", {
  set.seed(1)
  t <- seq(-1, 1, length.out = 20)
  x <- 2 + sin(3 * t) + rnorm(20, sd = 0.2)
  st <- LGP_setup(t)                      # 0 is not one of the 30 equally spaced knots
  expect_equal(ncol(st$B), nrow(st$P))
  expect_equal(st$logPdet, sum(log(diag(as.matrix(st$P)))))
  fit <- ebnm_LGP_generator(st)(x, rep(0.2, 20))
  expect_true(is.finite(as.numeric(fit$log_likelihood)))
  ## Same as a shifted grid that does not straddle 0 only through the basis; the
  ## widths are those of the intervals behind the columns of B.
  w <- local_interval_widths_helper(seq(-1, 1, length.out = 30))
  expect_equal(length(w), ncol(st$B))
  expect_equal(sum(w), 2)
  expect_error(LGP_setup(0.5), "two distinct")
  expect_error(LGP_setup(rep(0.5, 3)), "two distinct")
  expect_error(LGP_setup(t, num_knots = 1), "num_knots")
})
