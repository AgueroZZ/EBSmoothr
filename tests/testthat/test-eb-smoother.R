test_that("eb_smoother known-noise wrapper matches generator for Matern and LGP", {
  set.seed(101)
  loc <- seq(0, 1, length.out = 20)
  s <- rep(0.09, length(loc))
  x_id <- 0.3 + sin(2 * pi * loc) + rnorm(length(loc), sd = s)
  x_sp <- .softplus_stable(0.3 + sin(2 * pi * loc)) + rnorm(length(loc), sd = s)

  st_m <- Matern_setup(loc, alpha = 2)
  g_m <- ebnm_Matern_generator(setup = st_m)(x_id, s)
  w_m <- eb_smoother(x_id, s = s, family = "matern", setup = st_m)
  expect_s3_class(w_m, "eb_smoother_fit")
  expect_equal(w_m$family, "matern")
  expect_equal(w_m$noise_mode, "fixed")
  expect_equal(w_m$beta_mode, "fixed")
  expect_equal(w_m$fitted_beta, 0)
  expect_equal(w_m$posterior$mean, g_m$posterior$mean, tolerance = 1e-12)
  expect_equal(as.numeric(w_m$log_likelihood), as.numeric(g_m$log_likelihood), tolerance = 1e-12)

  g_m_sp <- ebnm_Matern_generator(setup = st_m, link = "softplus", intercept = TRUE)(x_sp, s)
  w_m_sp <- eb_smoother(x_sp, s = s, family = "matern", setup = st_m, link = "softplus", intercept = TRUE)
  expect_equal(w_m_sp$backend, "fisher_pql")
  expect_equal(w_m_sp$beta_mode, "empirical_bayes")
  expect_equal(w_m_sp$posterior$mean, g_m_sp$posterior$mean, tolerance = 1e-12)

  st_l <- LGP_setup(loc, num_knots = 10)
  g_l <- ebnm_LGP_generator(st_l)(x_id, s)
  w_l <- eb_smoother(x_id, s = s, family = "lgp", setup = st_l)
  expect_equal(w_l$family, "lgp")
  expect_equal(w_l$beta_mode, "empirical_bayes")
  expect_equal(w_l$posterior$mean, g_l$posterior$mean, tolerance = 1e-12)
  expect_equal(as.numeric(w_l$log_likelihood), as.numeric(g_l$log_likelihood), tolerance = 1e-12)
})

test_that("eb_smoother learns scalar noise SD across Matern and LGP backends and links", {
  set.seed(102)
  loc <- seq(0, 1, length.out = 36)
  f_true <- sin(2 * pi * loc)
  x_id <- f_true + rnorm(length(loc), sd = 0.2)
  x_pos <- pmax(.softplus_stable(0.5 + f_true) + rnorm(length(loc), sd = 0.08), 0.05)

  m_id <- eb_smoother(x_id, s = NULL, family = "matern", locations = loc)
  expect_equal(m_id$noise_mode, "learned")
  expect_equal(m_id$fitted_beta, 0)
  expect_true(is.finite(m_id$fitted_noise_sd) && m_id$fitted_noise_sd > 0)
  expect_lt(abs(m_id$fitted_noise_sd - 0.2), 0.06)

  m_pql <- eb_smoother(x_pos, s = NULL, family = "matern", locations = loc, link = "softplus")
  expect_equal(m_pql$backend, "fisher_pql")
  expect_true(is.finite(m_pql$fitted_noise_sd) && m_pql$fitted_noise_sd > 0)

  m_lap <- eb_smoother(x_pos, s = NULL, family = "matern", locations = loc, link = "log", backend = "laplace")
  expect_equal(m_lap$backend, "laplace")
  expect_true(is.finite(m_lap$fitted_noise_sd) && m_lap$fitted_noise_sd > 0)

  l_sp <- eb_smoother(x_pos, s = NULL, family = "lgp", locations = loc, link = "softplus")
  expect_equal(l_sp$backend, "laplace")
  expect_equal(l_sp$beta_mode, "empirical_bayes")
  expect_true(is.finite(l_sp$fitted_noise_sd) && l_sp$fitted_noise_sd > 0)

  l_log <- eb_smoother(x_pos, s = NULL, family = "lgp", locations = loc, link = "log")
  expect_equal(l_log$backend, "laplace_fisher")
  expect_true(is.finite(l_log$fitted_noise_sd) && l_log$fitted_noise_sd > 0)
})

test_that("eb_smoother print and summary methods work cleanly and removed options error", {
  set.seed(103)
  loc <- seq(0, 1, length.out = 20)
  x <- sin(2 * pi * loc) + rnorm(length(loc), sd = 0.1)
  fit <- eb_smoother(x, s = NULL, family = "matern", locations = loc)

  out_print <- capture.output(print(fit))
  out_sum <- capture.output(print(summary(fit)))
  expect_true(any(grepl("noise SD", out_print)))
  expect_true(any(grepl("matern", out_sum)))

  expect_error(eb_smoother(x, s = 0.1, family = "constant"), "should be one of")
  expect_error(eb_smoother(x, s = 0.1, family = "matern", locations = loc, backend = "inla"))
})
