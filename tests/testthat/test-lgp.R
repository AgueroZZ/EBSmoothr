test_that("LGP defaults to empirical-Bayes beta and rejects removed betaprec >= 0", {
  set.seed(1)

  t <- seq(0, 1, length.out = 40)
  s <- rep(0.1, length(t))
  x <- 0.5 + sin(2 * pi * t) + rnorm(length(t), sd = s)
  setup <- LGP_setup(t = t)
  fit_fun <- ebnm_LGP_generator(setup)

  expect_equal(setup$betaprec, -1)
  fit_eb <- fit_fun(x, s)
  expect_equal(fit_eb$beta_mode, "empirical_bayes")
  expect_equal(fit_eb$backend, "exact")
  expect_equal(fit_eb$fitted_beta, fit_eb$fitted_g$beta, tolerance = 1e-12)

  expect_error(LGP_setup(t = t, betaprec = 0), "removed in EBSmoothr 0.5.0")
  expect_error(LGP_setup(t = t, betaprec = 1), "removed in EBSmoothr 0.5.0")
  expect_error(LGP(scale = 0, beta_prec = 0), "unused argument")
})

test_that("LGP fixed beta works even when fix_g is FALSE", {
  set.seed(2)

  t <- seq(0, 1, length.out = 50)
  s <- rep(0.1, length(t))
  x <- 0.4 + sin(2 * pi * t) + rnorm(length(t), sd = s)
  setup <- LGP_setup(t = t)
  fit_fun <- ebnm_LGP_generator(setup)

  beta_fixed <- c(0.4, 0)
  fit <- fit_fun(x, s, beta_fixed = beta_fixed)

  expect_equal(fit$beta_mode, "fixed")
  expect_equal(unname(fit$fitted_beta), beta_fixed, tolerance = 1e-12)
  expect_equal(unname(fit$fitted_g$beta), beta_fixed, tolerance = 1e-12)
})

test_that("LGP g_init beta is stored and normalized in fit state", {
  set.seed(3)

  t <- seq(0, 1, length.out = 45)
  s <- rep(0.1, length(t))
  x <- 0.2 + sin(2 * pi * t) + rnorm(length(t), sd = s)
  setup <- LGP_setup(t = t)
  fit_fun <- ebnm_LGP_generator(setup)

  g_init <- LGP(scale = 0, beta = c(0.1, 0))
  fit <- fit_fun(x, s, g_init = g_init)

  expect_s3_class(fit$g_init, "LGP")
  expect_equal(unname(fit$g_init$beta), c(0.1, 0), tolerance = 1e-10)
})

test_that("LGP non-identity initialization matches response-scale means", {
  t <- seq(0, 1, length.out = 12)
  s <- rep(c(0.08, 0.16), length.out = length(t))
  w <- 1 / s^2

  x_log <- exp(0.4 + 0.2 * t)
  setup_log <- LGP_setup(t = t, num_knots = 6, link = "log")
  fit_log <- ebnm_LGP_generator(setup_log, link = "log")(x_log, s)
  expect_equal(
    unname(fit_log$g_init$beta),
    c(log(stats::weighted.mean(x_log, w = w)), 0),
    tolerance = 1e-10
  )

  x_softplus <- .softplus_stable(-0.8 + 2 * t)
  setup_softplus <- LGP_setup(t = t, num_knots = 6, link = "softplus")
  fit_softplus <- ebnm_LGP_generator(setup_softplus, link = "softplus")(x_softplus, s)
  expect_equal(
    unname(fit_softplus$g_init$beta),
    c(.inverse_softplus_stable(stats::weighted.mean(x_softplus, w = w)), 0),
    tolerance = 1e-10
  )

  scale_only <- LGP(scale = 0.25)
  fit_scale_only <- ebnm_LGP_generator(setup_log, link = "log")(x_log, s, g_init = scale_only)
  expect_equal(fit_scale_only$g_init$scale, 0.25, tolerance = 1e-12)
  expect_equal(
    unname(fit_scale_only$g_init$beta),
    c(log(stats::weighted.mean(x_log, w = w)), 0),
    tolerance = 1e-10
  )

  fixed_beta <- c(0.2, -0.1)
  fit_fixed_beta <- ebnm_LGP_generator(setup_log, link = "log")(x_log, s, beta_fixed = fixed_beta)
  expect_equal(unname(fit_fixed_beta$g_init$beta), fixed_beta, tolerance = 1e-12)
})

test_that("LGP learned-noise initialization uses response-scale beta", {
  t <- seq(0, 1, length.out = 10)
  x <- exp(0.3 + 0.25 * t)
  setup <- LGP_setup(t = t, num_knots = 6, link = "log")

  fit <- eb_smoother(x, s = NULL, family = "lgp", setup = setup, link = "log")

  expect_equal(unname(fit$g_init$beta), c(log(mean(x)), 0), tolerance = 1e-10)
  expect_true(is.finite(fit$fitted_noise_sd))
  expect_gt(fit$fitted_noise_sd, 0)
})

test_that("LGP log-link auto backend uses Fisher Laplace", {
  set.seed(6)

  t <- seq(0, 1, length.out = 16)
  s <- rep(0.08, length(t))
  x <- exp(0.1 + 0.15 * sin(2 * pi * t)) + rnorm(length(t), sd = s)
  setup <- LGP_setup(t = t, num_knots = 8, link = "log")

  fit_auto <- ebnm_LGP_generator(setup, link = "log")(x, s)
  fit_observed <- ebnm_LGP_generator(setup, link = "log", backend = "laplace")(x, s)
  fit_wrap <- eb_smoother(x, s = s, family = "lgp", setup = setup, link = "log")
  fit_learned <- eb_smoother(x, s = NULL, family = "lgp", setup = setup, link = "log")

  expect_equal(fit_auto$backend, "laplace_fisher")
  expect_equal(fit_auto$laplace_curvature, "fisher")
  expect_equal(fit_auto$log_likelihood_semantics, "laplace_fisher_empirical_bayes")
  expect_equal(fit_observed$backend, "laplace")
  expect_equal(fit_observed$laplace_curvature, "observed")
  expect_lt(max(abs(fit_auto$posterior$mean - fit_observed$posterior$mean)), 0.01)
  expect_equal(fit_wrap$backend, "laplace_fisher")
  expect_equal(fit_learned$backend, "laplace_fisher")
  expect_true(is.finite(fit_learned$fitted_noise_sd))
  expect_gt(fit_learned$fitted_noise_sd, 0)
})

test_that("LGP softplus link defaults to observed Laplace and allows Fisher", {
  set.seed(9)
  n <- 40
  t <- seq(0, 1, length.out = n)
  eta <- seq(-6, 6, length.out = n)
  x <- log1p(exp(eta)) + rnorm(n, sd = 0.08)
  s <- rep(0.08, n)
  setup <- LGP_setup(t = t, num_knots = 8, link = "softplus")

  fit_auto <- ebnm_LGP_generator(setup, link = "softplus")(x, s)
  fit_fisher <- ebnm_LGP_generator(setup, link = "softplus", backend = "laplace_fisher")(x, s)

  expect_equal(fit_auto$backend, "laplace")
  expect_equal(fit_auto$laplace_curvature, "observed")
  expect_equal(fit_fisher$backend, "laplace_fisher")
  expect_equal(fit_fisher$laplace_curvature, "fisher")
})

test_that("LGP softplus posterior moments match empirical moments from posterior draws", {
  set.seed(10)
  n <- 36
  t <- seq(0, 1, length.out = n)
  s <- rep(0.07, n)
  eta <- 0.3 + 1.4 * sin(2 * pi * t)
  x <- log1p(exp(eta)) + rnorm(n, sd = s)
  fit <- ebnm_LGP_generator(
    LGP_setup(t = t, num_knots = 10, link = "softplus"),
    link = "softplus",
    backend = "laplace"
  )(x, s)

  nsamp <- 12000
  draws <- fit$posterior_sampler(nsamp)
  draw_mean <- colMeans(draws)
  draw_var <- apply(draws, 2, var)

  mean_tol <- 5 * max(apply(draws, 2, stats::sd) / sqrt(nsamp)) + 1e-4
  var_tol <- 8 * max(sqrt(2 / (nsamp - 1)) * pmax(draw_var, fit$posterior$var)) + 1e-4
  expect_lt(max(abs(draw_mean - fit$posterior$mean)), mean_tol)
  expect_lt(max(abs(draw_var - fit$posterior$var)), var_tol)
})

test_that("LGP fix_params supports scale and beta fixing and validates backends", {
  set.seed(7)

  t <- seq(0, 1, length.out = 18)
  s <- rep(0.08, length(t))
  x <- exp(0.1 + 0.12 * sin(2 * pi * t)) + rnorm(length(t), sd = s)
  setup <- LGP_setup(t = t, num_knots = 8, link = "log")
  g_init <- LGP(scale = 0.25, beta = c(0.1, 0))

  fit_scale <- ebnm_LGP_generator(setup, link = "log")(x, s, g_init = g_init, fix_params = "scale")
  fit_fix_g <- ebnm_LGP_generator(setup, link = "log")(x, s, g_init = g_init, fix_g = TRUE)
  fit_beta_arg <- ebnm_LGP_generator(setup, link = "log")(x, s, g_init = g_init, beta_fixed = c(0.2, 0.1), fix_params = "beta")
  fit_beta_g <- ebnm_LGP_generator(setup, link = "log")(x, s, g_init = g_init, fix_params = "beta")

  expect_equal(fit_scale$fitted_g$scale, 0.25, tolerance = 1e-12)
  expect_equal(fit_fix_g$fitted_g$scale, 0.25, tolerance = 1e-12)
  expect_equal(unname(fit_beta_arg$fitted_beta), c(0.2, 0.1), tolerance = 1e-12)
  expect_equal(unname(fit_beta_g$fitted_beta), c(0.1, 0), tolerance = 1e-12)

  expect_error(ebnm_LGP_generator(setup, link = "log")(x, s, fix_params = "scale"), "requires `g_init\\$scale`")
  expect_error(ebnm_LGP_generator(setup, link = "log")(x, s, fix_params = "sigma"), "unsupported value")
  expect_error(ebnm_LGP_generator(LGP_setup(t = t, num_knots = 8), link = "identity", backend = "laplace_fisher"), "only available")
  expect_error(ebnm_LGP_generator(setup, link = "log", backend = "exact"), "only available")
})

test_that("LGP posterior variances match exact conditional precision matrix", {
  # MACS CD4 data on which finite-difference Hessians previously failed.
  t <- round(seq(0.1, 5.9, by = 0.1), 1)
  x <- c(
    -0.040813, -0.199299, 0.0772324, -0.27512, -0.132185, -0.0766526, -0.251626, -0.130936,
    -0.273515, -0.168829, -0.64935, 0.0177568, -0.043419, -0.982366, -0.00384134, 0.103939,
    0.19565, 0.326493, 0.0741639, 0.178716, 0.796182, 0.657178, 0.773066, 1.31791,
    0.449437, 0.628056, 0.758241, 0.487914, 0.814099, 0.263147, 0.549451, 0.289569,
    1.10598, 0.0449059, -0.319995, -0.0208971, 0.0583886, -0.130171, 0.344796, -0.216905,
    -0.290471, -0.0620152, -0.307795, -0.734135, -0.412321, -0.325843, -0.0811713, -0.355778,
    -0.359046, -0.540386, -0.428005, -0.53867, -0.111299, -0.0543097, 0.136815, -0.158036,
    -0.400224, -0.377207, 0.0120042
  )
  s <- c(
    2.05618, 0.15916, 0.432936, 1.26813, 0.173545, 2.26581, 1.0149, 0.92181,
    1.47179, 2.2466, 0.389214, 0.940669, 2.38833, 0.784954, 3.10584, 1.47748,
    1.61921, 0.466, 0.48914, 3.69407, 0.173833, 1.47594, 2.22807, 0.503743,
    3.24518, 2.60785, 1.35866, 1.8493, 0.617568, 3.6055, 2.44609, 2.90931,
    1.43196, 4.61945, 0.592094, 3.01026, 5.82614, 1.81412, 5.95663, 0.603805,
    5.20462, 2.14709, 5.44384, 0.620159, 2.72925, 3.4533, 6.23679, 2.19072,
    0.622803, 2.89023, 5.31919, 2.29545, 12.4426, 0.623284, 7.46874, 4.61738,
    7.68697, 3.85822, 19.6418
  )
  setup <- LGP_setup(t = t)
  B <- as.matrix(setup$B)
  P <- as.matrix(setup$P)
  diag_AQA <- function(A, H) rowSums((A %*% solve(H)) * A)

  fit <- ebnm_LGP_generator(setup)(x, s)
  H <- exp(fit$fitted_g$scale) * P + crossprod(B / s)
  expect_equal(fit$posterior$var, diag_AQA(B, H), tolerance = 1e-8)

  fit_l <- eb_smoother(x, s = NULL, family = "lgp", setup = setup)
  H_l <- exp(fit_l$fitted_g$scale) * P + crossprod(B) / fit_l$fitted_noise_sd^2
  expect_equal(fit_l$posterior$var, diag_AQA(B, H_l), tolerance = 1e-8)
})
