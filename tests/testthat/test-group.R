test_that("grouped fits restore row order and preserve independent priors", {
  id <- factor(c("B", "A", "A", "B", "A"), levels = c("A", "B", "C"))
  x <- c(-1, 9, 5, 2, 3)
  s <- seq(.1, .5, by = .1)
  gen <- ebnm_group_generator(id, ebnm::ebnm_normal)
  out <- ebnm::ebnm_output_all()
  fit <- gen(x, s, output = out)
  expect_named(fit$fitted_g, c("B", "A"))
  expect_equal(fit$data$s, s)
  ll <- 0
  for (label in c("A", "B")) {
    i <- which(id == label)
    ref <- ebnm::ebnm_normal(x[i], s[i], output = out)
    ll <- ll + as.numeric(ref$log_likelihood)
    expect_equal(fit$fitted_g[[label]], ref$fitted_g)
    for (field in names(ref$posterior)) {
      expect_equal(fit$posterior[[field]][i], ref$posterior[[field]])
    }
  }
  expect_equal(as.numeric(fit$log_likelihood), ll)
  expect_equal(attr(fit$log_likelihood, "df"), 2)
  fixed <- gen(x, s, rev(fit$fitted_g), fix_g = TRUE, output = out)
  expect_equal(fixed$posterior, fit$posterior)
  expect_equal(attr(fixed$log_likelihood, "df"), 0)
  set.seed(241)
  draws <- fit$posterior_sampler(3000)
  expect_equal(dim(draws), c(3000L, 5L))
  expect_lt(max(abs(colMeans(draws) - fit$posterior$mean)), .05)
  expect_equal(gen(x, .2)$posterior, gen(x, rep(.2, 5))$posterior)
  expect_equal(gen(x * ifelse(id == "A", 2, 1), s)$fitted_g$B, fit$fitted_g$B)
  expect_null(gen(x, s, output = "posterior_mean")$fitted_g)
})

test_that("different time grids and a singleton work together", {
  id <- c("long", "short", "one", "long", "short", "long", "long", "short")
  x <- c(2, 1, 5, 1, 0, -1, -2, -1)
  s <- seq(.1, .24, by = .02)
  fns <- list(one = ebnm::ebnm_normal,
              short = ebnm_Matern_generator(locations = c(1, 3, 5)),
              long = ebnm_Matern_generator(locations = c(0, 2, 4, 7), nugget = TRUE))
  gen <- ebnm_group_generator(id, fns)
  out <- ebnm::ebnm_output_all()
  fit <- gen(x, s, output = out)
  ll <- 0
  for (label in names(fns)) {
    i <- which(id == label)
    ref <- fns[[label]](x[i], s[i], output = out)
    ll <- ll + as.numeric(ref$log_likelihood)
    expect_equal(fit$fitted_g[[label]], ref$fitted_g)
    expect_equal(fit$posterior$mean[i], ref$posterior$mean)
    expect_equal(fit$posterior$second_moment[i], ref$posterior$second_moment)
  }
  expect_equal(as.numeric(fit$log_likelihood), ll)
  expect_equal(dim(fit$posterior_sampler(4)), c(4L, 8L))
  expect_equal(gen(x, s, rev(fit$fitted_g), TRUE)$posterior$mean, fit$posterior$mean)
  expect_equal(is.na(fit$posterior$lfsr), id != "one")
})

test_that("flashier accepts grouped priors for greedy, backfit and nullcheck", {
  skip_if_not_installed("flashier")
  set.seed(816)
  tt <- rep(0:5, 2)
  id <- rep(c("b", "a"), each = 6)
  fns <- lapply(split(tt, id), function(t) ebnm_Matern_generator(locations = t))
  gen <- ebnm_group_generator(id, fns)
  Y <- outer(c(1:6, -6:-1), rnorm(24)) + matrix(rnorm(12 * 24, sd = .2), 12)
  Y[1, 2] <- NA
  init <- function(f) flash_greedy_init_smooth(f, x = tt, df = 3L)
  fl <- flashier::flash_init(Y, var_type = 0)
  fl <- flashier::flash_greedy(fl, Kmax = 1L, ebnm_fn = list(gen, ebnm::ebnm_normal),
                               warmstart = TRUE, init_fn = init, verbose = 0)
  fl <- flashier::flash_backfit(fl, maxiter = 200L, verbose = 0)
  fl <- flashier::flash_nullcheck(fl, verbose = 0)
  expect_equal(fl$n_factors, 1)
  expect_named(fl$L_ghat[[1]], c("b", "a"))
  expect_true(all(is.finite(stats::fitted(fl))))
  expect_lte(max(unlist(fl$flash_fit$KL)), 1e-6)
})

test_that("group validation and sign probes do not hide input errors", {
  fn <- ebnm::ebnm_normal
  expect_error(ebnm_group_generator(c("a", NA), fn), "group")
  expect_error(ebnm_group_generator(1:2, list(fn, fn)), "named list")
  expect_error(ebnm_group_generator(1:2, list(a = fn, b = fn)), "named list")
  gen <- ebnm_group_generator(c(2, 1, 2, 1), fn)
  expect_error(gen(1:3, 1), "match")
  expect_error(gen(1:4, 1:2), "scalar")
  expect_error(gen(1:4, g_init = list(a = 1)), "named list")
  expect_error(gen(1:4, fix_g = TRUE), "g_init")
  broken <- ebnm_group_generator(c(2, 1), function(...) stop("solver failed"))
  expect_error(broken(1:2), "Group 2: solver failed")
  probe <- c(-10, 0, 10)
  expect_lt(min(gen(probe, 1)$posterior$mean), 0)
  pos <- ebnm_group_generator(1:4, ebnm::ebnm_point_exponential)
  expect_gte(min(pos(probe, 1)$posterior$mean), 0)
})
