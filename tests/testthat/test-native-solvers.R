## The native loops (src/solvers.cpp) against the sparse CHOLMOD path, numerical
## derivatives, and plain R versions of the same recursions.

with_sparse_matern <- function(expr) {
  old <- options(EBSmoothr.matern_native = FALSE)
  on.exit(options(old))
  force(expr)
}

test_that("1-d Matern: native and sparse evaluations agree at a fixed prior", {
  set.seed(1)
  t_irr <- c(cumsum(runif(40, 0.5, 1.5)) / 40, 0.5125)
  t_irr <- c(t_irr, t_irr[3:5])
  for (alpha in 1:3) {
    for (loc in list(seq(0, 1, length.out = 50), t_irr, c(0, 1))) {
      n <- length(loc)
      setup <- Matern_setup(loc, alpha = alpha)
      x <- 2 + sin(5 * loc) + rnorm(n, sd = 0.3)
      s <- runif(n, 0.1, 0.5)
      g <- Matern(theta = log(0.3), sigma = 0.8, nugget = 0.2)
      for (args in list(list(), list(intercept = TRUE), list(nugget = TRUE))) {
        f <- do.call(ebnm_Matern_generator, c(list(setup = setup), args))
        a <- f(x, s, g_init = g, fix_g = TRUE)
        b <- with_sparse_matern(f(x, s, g_init = g, fix_g = TRUE))
        expect_equal(as.numeric(a$log_likelihood), as.numeric(b$log_likelihood), tolerance = 1e-8)
        expect_equal(a$fitted_beta, b$fitted_beta, tolerance = 1e-7)
        expect_equal(a$posterior, b$posterior, tolerance = 1e-7)
        expect_equal(a$posterior_spatial_field, b$posterior_spatial_field, tolerance = 1e-7)
        set.seed(2)
        draws_a <- a$posterior_sampler(3)
        set.seed(2)
        expect_equal(draws_a, b$posterior_sampler(3), tolerance = 1e-7)
      }
    }
  }
})

test_that("the native Matern gradient matches numerical derivatives", {
  set.seed(3)
  n <- 40
  loc <- seq(0, 1, length.out = n)
  x <- 1 + sin(5 * loc) + rnorm(n, sd = 0.3)
  s <- runif(n, 0.1, 0.5)
  for (alpha in 1:3) {
    setup <- Matern_setup(loc, alpha = alpha)
    band <- EBSmoothr:::.matern_band_setup(setup$A, setup$spde_template, alpha, 1L)
    for (beta0 in list(NULL, 0.4)) {
      ## p: log range, log sigma, added variance, log of a common factor of s.
      value <- function(p) {
        EBSmoothr:::.exact_matern_band_objective(
          band, x, sqrt(s^2 + p[3]) * exp(p[4]), p[1], p[2], beta0
        )
      }
      p <- c(-1.5, 0.2, 0, 0)
      h <- 1e-4 * c(1, 1, 0.1, 1)
      num <- vapply(1:4, function(i) {
        d <- replace(numeric(4), i, h[i])
        (value(p + d)$log_marginal - value(p - d)$log_marginal) / (2 * h[i])
      }, numeric(1))
      expect_equal(unname(value(p)$gradient), num, tolerance = 1e-5)
    }
  }
})

test_that("Matern fits by the analytic gradient are at least as good as by the sparse path", {
  set.seed(4)
  n <- 40
  loc <- seq(0, 1, length.out = n)
  setup <- Matern_setup(loc)
  s <- runif(n, 0.2, 0.4)
  signals <- list(
    smooth = 1 + sin(6 * loc) + rnorm(n, sd = s),
    rough = sin(6 * loc) + rnorm(n, sd = 0.6),
    noise = rnorm(n, sd = s)
  )
  for (x in signals) {
    fits <- list(
      function() ebnm_Matern_generator(setup = setup)(x, s),
      function() ebnm_Matern_generator(setup = setup, intercept = TRUE)(x, s),
      function() ebnm_Matern_generator(setup = setup, nugget = TRUE)(x, s),
      function() ebnm_Matern_generator(setup = setup, nugget = TRUE)(
        x, s, g_init = Matern(theta = log(0.3), sigma = 1, nugget = 0.3), fix_params = "sigma"),
      function() eb_smoother(x, family = "matern", setup = setup)
    )
    for (f in fits) {
      expect_gte(as.numeric(f()$log_likelihood), as.numeric(with_sparse_matern(f())$log_likelihood) - 1e-5)
    }
  }
})

test_that("two-dimensional Matern fits keep the sparse path", {
  set.seed(5)
  loc <- cbind(runif(30), runif(30))
  setup <- Matern_setup(loc)
  expect_null(EBSmoothr:::.matern_band_setup(setup$A, setup$spde_template, setup$alpha, setup$d))
  x <- loc[, 1] + rnorm(30, sd = 0.2)
  f <- ebnm_Matern_generator(setup = setup)
  expect_identical(f(x, rep(0.2, 30))$posterior, with_sparse_matern(f(x, rep(0.2, 30)))$posterior)
})

test_that("native VEB-EM matches an R version for the exponential families", {
  ## Same updates as ebs_exp_vem(), written with .expmix_components().
  r_vem <- function(G, b, x, w_obs, Phi, c0, mu, w, grid, est_scale, point_exp, scale_min, maxiter, tol) {
    a <- diag(G)
    st <- 1 / sqrt(a)
    k <- length(a)
    sweep_r <- function(ord) {
      Pr <- matrix(0, k, length(w))
      va <- nkl <- numeric(k)
      for (j in ord) {
        z <- mu[j] + (b[j] - sum(G[j, ] * mu)) / a[j]
        cmp <- EBSmoothr:::.expmix_components(z, st[j], 0, grid)
        lw <- log(w) + cmp$ll[1, ]
        logm <- max(lw) + log(sum(exp(lw - max(lw))))
        Pr[j, ] <- exp(lw - logm)
        h <- c(0, cmp$h[1, ])
        m <- sum(Pr[j, ] * h)
        va[j] <<- st[j]^2 * sum(Pr[j, ] * (c(0, cmp$v[1, ]) + (h - m)^2))
        mu[j] <<- st[j] * m
        nkl[j] <- logm + 0.5 * (log(2 * pi * st[j]^2) + ((z - mu[j])^2 + va[j]) / st[j]^2)
      }
      list(Pr = Pr, bound = c0 - 0.5 * (sum(w_obs * (x - Phi %*% mu)^2) + sum(a * va)) + sum(nkl))
    }
    va <- numeric(k)
    trace <- numeric(0)
    for (it in seq_len(maxiter)) {
      mu_prev <- mu
      e <- sweep_r(if (it %% 2 == 1) seq_len(k) else rev(seq_len(k)))
      w_old <- w
      grid_old <- grid
      w <- colMeans(e$Pr)
      w <- if (point_exp) {
        p0 <- min(max(w[1], 1e-8), 1 - 1e-8)
        c(p0, 1 - p0)
      } else pmax(w, 1e-15) / sum(pmax(w, 1e-15))
      if (est_scale) grid <- max(sum(mu) / sum(1 - e$Pr[, 1]), scale_min)
      adj <- sum(e$Pr %*% log(w / w_old))
      if (est_scale) {
        adj <- adj - sum(1 - e$Pr[, 1]) * log(grid / grid_old) - sum(mu) * (1 / grid - 1 / grid_old)
      }
      trace[it] <- e$bound + adj
      if (it > 1 && abs(trace[it] - trace[it - 1]) < tol * (1 + abs(trace[it])) &&
          max(abs(mu - mu_prev)) <= tol * max(abs(mu), st)) break
    }
    e <- sweep_r(seq_len(k))
    trace[it] <- e$bound
    list(mu = mu, va = va, Pr = e$Pr, w = w, grid = grid, trace = trace)
  }

  set.seed(6)
  tt <- seq(0, 1, length.out = 60)
  Phi <- bspline_basis(tt, df = 10)
  x <- 2 * exp(-60 * (tt - 0.3)^2) + rnorm(60, sd = 0.3)
  w_obs <- 1 / runif(60, 0.2, 0.4)^2
  G <- crossprod(Phi, Phi * w_obs)
  G <- (G + t(G)) / 2
  b <- as.vector(crossprod(Phi, w_obs * x))
  c0 <- 0.5 * sum(log(w_obs / (2 * pi)))
  for (point_exp in c(TRUE, FALSE)) {
    ## The small scales give t >= 5, i.e. the continued-fraction branch.
    grid <- if (point_exp) 0.5 else 0.01 * 2^(0:8)
    w <- c(0.5, rep(0.5 / length(grid), length(grid)))
    for (maxiter in c(1L, 2L, 60L)) {
      nat <- EBSmoothr:::.veb_exp_vem(G, diag(G), b, x, w_obs, Phi, c0, rep(0, 10), w, grid,
                                      fix_g = FALSE, est_scale = point_exp, point_exp = point_exp,
                                      scale_min = 1e-10, maxiter = maxiter, tol = 1e-7, conv = FALSE)
      ref <- r_vem(G, b, x, w_obs, Phi, c0, rep(0, 10), w, grid, point_exp, point_exp, 1e-10, maxiter, 1e-7)
      for (nm in names(ref)) expect_equal(nat[[nm]], ref[[nm]], tolerance = 1e-9, info = nm)
      expect_equal(nat$bound, nat$trace[length(nat$trace)])
    }
  }
  ## An integer design matrix is accepted.
  Z <- matrix(rep(0:1, length.out = 120), 60, 2)
  Z[, 2] <- rep(c(1L, 1L, 0L), 20)
  Zd <- Z + 0
  expect_equal(veb_reg(x, 0.3, Z, prior_family = "point_exponential")$posterior,
               veb_reg(x, 0.3, Zd, prior_family = "point_exponential")$posterior)
})

test_that("native binary Markov recursions match R versions", {
  set.seed(7)
  n <- 50
  z <- rep(rep(0:1, 5), each = 5)
  x <- z + rnorm(n, sd = 0.6)
  s <- runif(n, 0.3, 0.8)
  s[c(4, 30)] <- Inf
  for (par in list(c(0.1, 0.5), c(0.05, 0.2), c(0.5, 0.5))) {
    em <- EBSmoothr:::.binary_markov_emission(x, s)
    P <- EBSmoothr:::.binary_markov_transition(par[1], par[2])
    init <- c(1 - par[2], par[2])
    alpha <- beta <- matrix(1, n, 2)
    scale <- numeric(n)
    for (i in seq_len(n)) {
      a <- (if (i == 1) init else as.vector(alpha[i - 1, ] %*% P)) * em$E[i, ]
      scale[i] <- sum(a)
      alpha[i, ] <- a / scale[i]
    }
    for (i in (n - 1):1) beta[i, ] <- P %*% (em$E[i + 1, ] * beta[i + 1, ]) / scale[i + 1]
    fwd <- EBSmoothr:::.binary_markov_scaled_forward(em, P, init)
    expect_equal(fwd$alpha, alpha, tolerance = 1e-12)
    expect_equal(fwd$scale, scale, tolerance = 1e-12)
    expect_equal(fwd$log_likelihood, sum(log(scale)) + sum(em$log_max), tolerance = 1e-12)
    expect_identical(EBSmoothr:::.binary_markov_log_likelihood(em, par[1], par[2]), fwd$log_likelihood)
    expect_equal(EBSmoothr:::.binary_markov_scaled_backward(em, P, scale), beta, tolerance = 1e-12)

    ## Viterbi: flipping any one stretch of the path does not improve it.
    path <- EBSmoothr:::.binary_markov_viterbi_general(em$log_emission, P, init)
    lp <- function(p) {
      log(init[p[1] + 1]) + sum(log(P[cbind(p[-n], p[-1]) + 1])) + sum(em$log_emission[cbind(1:n, p + 1)])
    }
    expect_type(path, "integer")
    ends <- subset(expand.grid(i = 1:n, j = 1:n), i <= j)
    other <- mapply(function(i, j) lp(replace(path, i:j, 1L - path[i:j])), ends$i, ends$j)
    expect_lte(max(other), lp(path) + 1e-10)
  }
  expect_length(EBSmoothr:::.binary_markov_viterbi_general(em$log_emission[1, , drop = FALSE], P, init), 1L)
})
