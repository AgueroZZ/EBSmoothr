## Shape-Constrained B-Spline Structured-EBNM Solvers Built on `veb_reg()`.
##
## 1. `bspline_basis()`: evenly spaced B-spline basis matrix B(t).
## 2. `unimodal_step_matrix()`: cumulative step matrix around split knot m0
##    (`offsets = 0:(M - 1)` gives the full M x M unimodal cone bijection T_{m0}).
## 3. `ebnm_bspline_nn()` / `ebnm_bspline_nn_generator()`:
##    one-line call to `veb_reg(x, s, Phi = B, prior_family = "point_exponential")`.
## 4. `ebnm_bspline_unimodal()` / `ebnm_bspline_unimodal_generator()`:
##    evaluates `veb_reg(x, s, Phi = B %*% T_{m0})` across m0 = 1..M on the full
##    unimodal step cone, selecting m0 by empirical Bayes (`mode_prior = "eb"`).
## 5. `ebnm_bspline_unimodal_ms()` / `ebnm_bspline_unimodal_ms_generator()`:
##    dyadic multiscale subset variant under `mode_prior = "uniform"`.

## The B-spline solvers fit non-negative curves: non-negative coefficient
## priors with mode 0 only.
.bspline_check_family <- function(prior_family, dots) {
  if (!is.character(prior_family) || length(prior_family) != 1L ||
      !(prior_family %in% c("point_exponential", "scale_exponential"))) {
    stop("`prior_family` must be \"point_exponential\" or \"scale_exponential\" ",
         "(non-negative coefficient priors).", call. = FALSE)
  }
  if ("mode" %in% names(dots) && !isTRUE(all.equal(dots$mode, 0))) {
    stop("The B-spline solvers fix the coefficient prior mode at 0.", call. = FALSE)
  }
  invisible(TRUE)
}

## ... and a supplied prior (step increments for the unimodal solver) must keep
## that mode: a fixed g_init with another shift would give negative curves.
.bspline_check_g_init <- function(g_init) {
  if (inherits(g_init, "ebnm")) g_init <- g_init$fitted_g
  g <- if (inherits(g_init, "bspline_unimodal_prior")) g_init$g_alpha else g_init
  if (inherits(g, "gammamix") && !isTRUE(all.equal(.veb_normalize_expmix_g(g)$mode, 0))) {
    stop("The B-spline solvers fix the coefficient prior mode at 0; `g_init` has another shift.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Construct an evenly spaced B-spline basis matrix
#'
#' @param t Numeric vector of evaluation locations.
#' @param df Degrees of freedom (number of B-spline basis columns \eqn{M \ge \mathrm{degree} + 1}).
#' @param degree Spline polynomial degree, a positive integer (default `3L` for
#'   cubic \eqn{C^2} B-splines).
#' @param support Length-2 numeric vector giving the domain boundaries
#'   (defaults to `range(t)`).
#'
#' @return Numeric matrix \eqn{B \in \mathbb{R}_+^{T \times M}} whose rows sum to 1.
#'
#' @export
bspline_basis <- function(t, df = 24L, degree = 3L, support = range(t)) {
  t <- as.numeric(t)
  if (length(t) == 0L || any(!is.finite(t))) {
    stop("`t` must be a non-empty finite numeric vector.", call. = FALSE)
  }
  degree <- as.integer(degree)
  df <- as.integer(df)
  if (is.na(degree) || degree < 1L) stop("`degree` must be a positive integer.", call. = FALSE)
  if (is.na(df) || df < degree + 1L) {
    stop("`df` (", df, ") must be >= `degree + 1` (", degree + 1L, ").", call. = FALSE)
  }
  support <- as.numeric(support)
  if (length(support) != 2L || any(!is.finite(support)) || support[1L] >= support[2L]) {
    stop("`support` must be an increasing finite vector of length 2.", call. = FALSE)
  }
  if (any(t < support[1L] - 1e-12 | t > support[2L] + 1e-12)) {
    stop("All entries of `t` must lie within `support`.", call. = FALSE)
  }
  t_clamped <- pmin(pmax(t, support[1L]), support[2L])
  n_int <- df - degree - 1L
  int_knots <- if (n_int > 0L) {
    seq(support[1L], support[2L], length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  } else {
    numeric(0)
  }
  B_raw <- splines::bs(x = t_clamped, knots = int_knots, degree = degree,
                       intercept = TRUE, Boundary.knots = support)
  matrix(as.numeric(B_raw), nrow = length(t_clamped), ncol = ncol(B_raw))
}

#' Construct a dyadic multiscale unimodal step matrix
#'
#' @description
#' Builds the binary step dictionary \eqn{T_{m_0}^{\mathrm{ms}} \in \{0, 1\}^{M \times d}}
#' around split index \eqn{m_0 \in \{1, \dots, M\}}. Any non-negative combination
#' \eqn{\theta = T_{m_0}^{\mathrm{ms}} \alpha} (\eqn{\alpha \ge 0}) satisfies
#' \eqn{0 \le \theta_1 \le \dots \le \theta_{m_0}} and
#' \eqn{\theta_{m_0+1} \ge \dots \ge \theta_M \ge 0}, so \eqn{B(t)\theta} is
#' non-negative and unimodal (non-decreasing, then non-increasing) by the
#' variation-diminishing property of B-splines.
#'
#' The dictionary spans only part of this cone: a step starts (or ends) only at
#' the distances `offsets` from \eqn{m_0} and at the boundaries, so coefficients
#' more than `max(offsets)` indices from \eqn{m_0} on either side share one step
#' and are tied. Where `degree + 1` or more consecutive coefficients are tied,
#' the curve \eqn{B(t)\theta} is exactly constant; use larger `offsets` (up to
#' `0:(M - 1)`, the full cone) for long monotone stretches.
#'
#' @param M Total number of B-spline basis functions (\eqn{M \ge 1}).
#' @param m0 Integer mode split index in `1:M`.
#' @param offsets Non-negative integer offsets around `m0` (default
#'   `c(0L, 1L, 2L, 4L, 8L)`; boundary endpoints `1` and `M` are always included).
#'
#' @return Numeric `M x d` binary matrix.
#'
#' @export
unimodal_step_matrix <- function(M, m0, offsets = c(0L, 1L, 2L, 4L, 8L)) {
  M <- as.integer(M); m0 <- as.integer(m0)
  if (is.na(M) || M < 1L) stop("`M` must be a positive integer.", call. = FALSE)
  if (is.na(m0) || m0 < 1L || m0 > M) stop("`m0` must be an integer in `1:M`.", call. = FALSE)
  offsets <- as.integer(offsets)
  if (length(offsets) == 0L || anyNA(offsets) || any(offsets < 0L)) {
    stop("`offsets` must be a non-empty vector of non-negative integers.", call. = FALSE)
  }
  cols <- list()
  if (m0 >= 1L) {
    for (s_idx in sort(unique(pmax(1L, c(m0 - offsets, 1L))))) {
      v <- numeric(M); v[s_idx:m0] <- 1; cols[[length(cols) + 1L]] <- v
    }
  }
  if (m0 < M) {
    for (e_idx in sort(unique(pmin(M, c(m0 + 1L + offsets, M))))) {
      v <- numeric(M); v[(m0 + 1L):e_idx] <- 1; cols[[length(cols) + 1L]] <- v
    }
  }
  do.call(cbind, cols)
}

#' Non-negative B-spline structured-EBNM solver (`bspline_nn`)
#'
#' @description
#' Fits a smooth non-negative curve \eqn{\ell(t) = \sum_{m=1}^M B_m(t)\theta_m}
#' (\eqn{\theta_m \ge 0}) by calling [veb_reg()] on the B-spline basis matrix
#' \eqn{\Phi = B}. `ebnm_bspline_nn_generator()` precomputes \eqn{B} and returns
#' a closure suitable for `flashier`.
#'
#' @inheritParams veb_reg
#' @inheritParams bspline_basis
#' @param prior_family Non-negative coefficient prior passed to [veb_reg()]:
#'   `"point_exponential"` (default) or `"scale_exponential"`.
#' @param ... Further arguments passed to [veb_reg()] (e.g. `maxiter`, `tol`);
#'   the prior mode is fixed at 0.
#'
#' @return `ebnm_bspline_nn()` returns an object of class `c("veb_reg", "ebnm", "list")`
#'   from [veb_reg()]; `ebnm_bspline_nn_generator()` returns a `flashier`-compatible
#'   `ebnm_fn` closure.
#'
#' @examples
#' set.seed(1)
#' t_grid <- seq(0, 1, length.out = 120)
#' truth <- 2 * exp(-120 * (t_grid - 0.3)^2) + 1.5 * exp(-90 * (t_grid - 0.7)^2)
#' x <- truth + rnorm(120, sd = 0.25)
#' fit <- ebnm_bspline_nn(x, s = 0.25, t = t_grid, df = 24)
#'
#' @export
ebnm_bspline_nn <- function(x,
                            s = 1,
                            t = seq_along(x),
                            df = 24L,
                            degree = 3L,
                            support = range(t),
                            prior_family = "point_exponential",
                            g_init = NULL,
                            fix_g = FALSE,
                            output = ebnm::ebnm_output_default(),
                            ...) {
  .bspline_check_family(prior_family, list(...))
  .bspline_check_g_init(g_init)
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  veb_reg(x = x, s = s, Phi = B, prior_family = prior_family,
          g_init = g_init, fix_g = fix_g, output = output, ...)
}

#' @rdname ebnm_bspline_nn
#' @export
ebnm_bspline_nn_generator <- function(t,
                                      df = 24L,
                                      degree = 3L,
                                      support = range(t),
                                      prior_family = "point_exponential",
                                      ...) {
  .bspline_check_family(prior_family, list(...))
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  gen <- veb_reg_generator(Phi = B, prior_family = prior_family, ...)
  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    .bspline_check_g_init(g_init)
    gen(x, s = s, g_init = g_init, fix_g = fix_g, output = output)
  }
}

.fit_bspline_unimodal_from_bases <- function(x, s, Phi_list, prior_family,
                                             g_init, fix_g, output,
                                             mode_prior = "eb",
                                             warm_start = TRUE,
                                             mc.cores = 1L, ...) {
  if (is.null(output)) output <- ebnm::ebnm_output_default()
  T_n <- nrow(Phi_list[[1L]]); M <- length(Phi_list)
  mode_prior <- match.arg(mode_prior, c("eb", "uniform"))
  log_p_m0 <- if (identical(mode_prior, "uniform")) -log(M) else 0
  mc.cores <- as.integer(mc.cores)
  if (is.na(mc.cores) || mc.cores < 1L) stop("`mc.cores` must be a positive integer.", call. = FALSE)

  if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
    stop("`fix_g` must be TRUE or FALSE.", call. = FALSE)
  }
  if (fix_g && is.null(g_init)) {
    stop("`fix_g = TRUE` requires `g_init`.", call. = FALSE)
  }
  .bspline_check_g_init(g_init)

  make_null_return <- function(x_v, s_v, ll0, mode_elbos = rep(NA_real_, M), g_inner = NULL) {
    ret <- list()
    if ("data" %in% output) ret$data <- .expmix_df(list(x = x_v, s = s_v))
    want_post <- intersect(output, c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr"))
    if (length(want_post) > 0L) {
      post <- list()
      if ("posterior_mean" %in% output) post$mean <- rep(0, T_n)
      if ("posterior_sd" %in% output) post$sd <- rep(0, T_n)
      if ("posterior_second_moment" %in% output) post$second_moment <- rep(0, T_n)
      if ("lfsr" %in% output) post$lfsr <- rep(1, T_n)
      ret$posterior <- .expmix_df(post)
    }
    if ("fitted_g" %in% output) {
      ret$fitted_g <- structure(
        list(is_null = TRUE, m0 = NA_integer_, M = M, mode_prior = mode_prior, g_alpha = g_inner),
        class = "bspline_unimodal_prior"
      )
    }
    if ("log_likelihood" %in% output) {
      ret$log_likelihood <- structure(ll0, class = "logLik", nobs = sum(is.finite(s_v)))
    }
    if ("posterior_sampler" %in% output) {
      ret$posterior_sampler <- function(nsamp) matrix(0, nsamp, T_n)
    }
    ret$diagnostics <- list(mode_elbos = mode_elbos, elbo_null = ll0,
                            best_m0 = NA_integer_, elbo_trace = ll0)
    structure(ret, class = c("ebnm", "list"))
  }

  if (fix_g) {
    if (!inherits(g_init, "bspline_unimodal_prior")) {
      stop("`g_init` must be of class \"bspline_unimodal_prior\" when `fix_g = TRUE`.", call. = FALSE)
    }
    if (isTRUE(g_init$is_null) || isTRUE(is.na(g_init$m0))) {
      x_vec <- as.numeric(x)
      if (length(x_vec) != T_n) {
        stop("`length(x)` (", length(x_vec), ") must equal `nrow(Phi)` (", T_n, ").", call. = FALSE)
      }
      if (!is.numeric(s) || !(length(s) %in% c(1L, T_n))) {
        stop("`s` must be a positive scalar or have the same length as `x`.", call. = FALSE)
      }
      s_vec <- rep(as.numeric(s), length.out = T_n)
      if (anyNA(s_vec) || any(s_vec <= 0) || !any(is.finite(s_vec))) {
        stop("`s` must be positive with at least one finite entry.", call. = FALSE)
      }
      obs <- is.finite(s_vec)
      if (any(!is.finite(x_vec[obs]))) {
        stop("Observed entries `x[is.finite(s)]` must be finite.", call. = FALSE)
      }
      ll0 <- -0.5 * sum(log(2 * pi * s_vec[obs]^2) + (x_vec[obs] / s_vec[obs])^2)
      return(make_null_return(x_vec, s_vec, ll0, g_inner = g_init$g_alpha))
    }
    if (!is.null(g_init$M) && !identical(as.integer(g_init$M), as.integer(M))) {
      stop("`g_init` was fitted with ", g_init$M, " B-spline basis functions, not ", M,
           " (use the same `df` and `degree`).", call. = FALSE)
    }
    m0 <- g_init$m0
    if (!is.numeric(m0) || length(m0) != 1L || m0 != round(m0) || m0 < 1 || m0 > M) {
      stop("`g_init$m0` must be an integer in 1:", M, ".", call. = FALSE)
    }
    mp_fix <- if (!is.null(g_init$mode_prior)) g_init$mode_prior else mode_prior
    lp_fix <- if (identical(mp_fix, "uniform")) -log(M) else 0
    fit <- veb_reg(x = x, s = s, Phi = Phi_list[[m0]],
                   prior_family = prior_family, g_init = g_init$g_alpha,
                   fix_g = TRUE, output = output, ...)
    if ("fitted_g" %in% output) fit$fitted_g <- g_init
    if ("log_likelihood" %in% output) {
      fit$log_likelihood <- structure(
        as.numeric(fit$log_likelihood) + lp_fix,
        class = "logLik", nobs = attr(fit$log_likelihood, "nobs")
      )
    }
    fit$diagnostics$elbo_trace <- fit$diagnostics$elbo_trace + lp_fix
    class(fit) <- c("ebnm", "list")
    return(fit)
  }

  ## Warm start (fix_g = FALSE): when `warm_start = TRUE`, the step-increment
  ## prior `g_alpha` of a previous fit starts every candidate mode's fit.
  g_alpha_init <- NULL
  if (!is.null(g_init)) {
    if (!inherits(g_init, "bspline_unimodal_prior") && !inherits(g_init, "gammamix")) {
      stop("`g_init` must be NULL, a \"bspline_unimodal_prior\", or a step-increment ",
           "prior of class \"gammamix\".", call. = FALSE)
    }
    if (isTRUE(warm_start)) {
      g_alpha_init <- if (inherits(g_init, "bspline_unimodal_prior")) g_init$g_alpha else g_init
    }
  }

  ## Scan all M candidate modes using the shared `veb_reg()` engine
  req_scan <- unique(c(output, "fitted_g", "log_likelihood"))
  scan_one <- function(m0) {
    veb_reg(x = x, s = s, Phi = Phi_list[[m0]], prior_family = prior_family,
            g_init = g_alpha_init, output = req_scan, ...)
  }
  fits <- if (mc.cores > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(M), scan_one, mc.cores = mc.cores)
  } else {
    lapply(seq_len(M), scan_one)
  }
  mode_elbos <- vapply(fits, function(f) as.numeric(f$log_likelihood), numeric(1)) + log_p_m0
  best_m0 <- which.max(mode_elbos)
  ll_zero <- fits[[1L]]$diagnostics$ll_zero

  if (ll_zero >= mode_elbos[best_m0]) {
    s_vec <- rep(as.numeric(s), length.out = T_n)
    return(make_null_return(as.numeric(x), s_vec, ll_zero, mode_elbos, fits[[best_m0]]$fitted_g))
  }

  best <- fits[[best_m0]]
  g_uni <- structure(
    list(is_null = FALSE, m0 = best_m0, M = M, mode_prior = mode_prior, g_alpha = best$fitted_g,
         pi0 = if (!is.null(best$fitted_g$pi)) best$fitted_g$pi[1L] else NA_real_,
         scale = if (!is.null(best$fitted_g$scale) && length(best$fitted_g$scale) >= 2L) best$fitted_g$scale[2L] else NA_real_),
    class = "bspline_unimodal_prior"
  )

  ret <- list()
  if ("data" %in% output) ret$data <- best$data
  if (!is.null(best[["posterior"]])) ret$posterior <- best[["posterior"]]
  ret$coef <- best$coef
  if ("fitted_g" %in% output) ret$fitted_g <- g_uni
  if ("log_likelihood" %in% output) {
    ret$log_likelihood <- structure(
      mode_elbos[best_m0], class = "logLik", nobs = attr(best$log_likelihood, "nobs")
    )
  }
  if ("posterior_sampler" %in% output) ret$posterior_sampler <- best$posterior_sampler
  ret$diagnostics <- list(
    mode_elbos = mode_elbos,
    elbo_null = ll_zero,
    best_m0 = best_m0,
    elbo_trace = best$diagnostics$elbo_trace + log_p_m0,
    n_iter = best$diagnostics$n_iter
  )
  structure(ret, class = c("ebnm", "list"))
}

#' Unimodal non-negative B-spline structured-EBNM solver (`bspline_unimodal`)
#'
#' @description
#' Fits a smooth, non-negative, **unimodal** curve
#' \eqn{\ell(t) = (B T_{m_0} \alpha)(t)} (\eqn{\alpha_j \ge 0}) using the full
#' \eqn{M \times M} cumulative step dictionary \eqn{T_{m_0}} (`offsets = 0:(M - 1)`),
#' which forms an exact bijection with the unimodal non-negative B-spline cone
#' \eqn{0 \le \theta_1 \le \dots \le \theta_{m_0}},
#' \eqn{\theta_{m_0+1} \ge \dots \ge \theta_M \ge 0}. Each candidate split
#' \eqn{m_0 \in \{1, \dots, M\}} is fitted modularly via [veb_reg()]; by default
#' (`mode_prior = "eb"`), \eqn{\hat{m}_0 = \arg\max_{m_0}\mathcal{F}_{\mathrm{VEB}}(\Phi_{m_0})}
#' is selected by empirical Bayes and compared against the exact zero curve
#' \eqn{\ell \equiv 0}. `ebnm_bspline_unimodal_generator()` precomputes the
#' \eqn{M} step-spline dictionaries and returns a `flashier`-compatible
#' `ebnm_fn` closure.
#'
#' @inheritParams ebnm_bspline_nn
#' @param mode_prior Mode treatment across \eqn{m_0 \in \{1, \dots, M\}}:
#'   `"eb"` (default, pure empirical Bayes over \eqn{m_0} with zero mode penalty)
#'   or `"uniform"` (adds \eqn{-\log M} corresponding to a uniform discrete
#'   prior \eqn{p(m_0) = 1 / M}).
#' @param g_init Optional prior: a `"bspline_unimodal_prior"` (the `fitted_g`
#'   of a previous fit), or with `fix_g = FALSE` also a step-increment prior
#'   (`"gammamix"`, with shift 0). With `fix_g = TRUE` the prior, including its
#'   mode split `m0`, is held fixed.
#' @param warm_start Logical (default `FALSE` for `ebnm_bspline_unimodal()`):
#'   when `fix_g = FALSE` and `g_init` is supplied, whether to pass `g_init`'s
#'   step-increment prior `g_alpha` as the starting prior to all \eqn{M}
#'   candidate modes. Keeping `warm_start = FALSE` makes each mode scan
#'   stateless across different candidate cones \eqn{\Phi_{m_0}}.
#' @param mc.cores Positive integer number of worker processes used via
#'   `parallel::mclapply()` across candidate modes on Unix (default `1L`).
#'
#' @return `ebnm_bspline_unimodal()` returns an `"ebnm"` object whose `fitted_g`
#'   has class `"bspline_unimodal_prior"` (recording `m0`, `M`, `mode_prior`,
#'   and `g_alpha`), and whose `coef` holds the posterior moments of the step
#'   increments \eqn{\alpha} of the selected split (absent when the fit is the
#'   zero curve); `ebnm_bspline_unimodal_generator()` returns a
#'   `flashier`-compatible closure.
#'
#' @examples
#' set.seed(1)
#' t_grid <- seq(0, 1, length.out = 120)
#' truth <- 2.5 * exp(-((t_grid - 0.35) / 0.12)^2)
#' x <- truth + rnorm(120, sd = 0.25)
#' fit <- ebnm_bspline_unimodal(x, s = 0.25, t = t_grid, df = 24)
#' fit$fitted_g$m0
#'
#' @export
ebnm_bspline_unimodal <- function(x,
                                  s = 1,
                                  t = seq_along(x),
                                  df = 24L,
                                  degree = 3L,
                                  support = range(t),
                                  mode_prior = c("eb", "uniform"),
                                  prior_family = "point_exponential",
                                  g_init = NULL,
                                  fix_g = FALSE,
                                  output = ebnm::ebnm_output_default(),
                                  warm_start = FALSE,
                                  mc.cores = 1L,
                                  ...) {
  mode_prior <- match.arg(mode_prior)
  .bspline_check_family(prior_family, list(...))
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  M <- ncol(B)
  full_off <- 0L:(M - 1L)
  Phi_list <- lapply(seq_len(M), function(m0) B %*% unimodal_step_matrix(M, m0, full_off))
  .fit_bspline_unimodal_from_bases(
    x = x, s = s, Phi_list = Phi_list, prior_family = prior_family,
    g_init = g_init, fix_g = fix_g, output = output,
    mode_prior = mode_prior, warm_start = warm_start, mc.cores = mc.cores, ...
  )
}

#' @rdname ebnm_bspline_unimodal
#' @export
ebnm_bspline_unimodal_generator <- function(t,
                                            df = 24L,
                                            degree = 3L,
                                            support = range(t),
                                            mode_prior = c("eb", "uniform"),
                                            prior_family = "point_exponential",
                                            warm_start = FALSE,
                                            mc.cores = 1L,
                                            ...) {
  mode_prior <- match.arg(mode_prior)
  .bspline_check_family(prior_family, list(...))
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  T_n <- nrow(B); M <- ncol(B)
  full_off <- 0L:(M - 1L)
  Phi_list <- lapply(seq_len(M), function(m0) B %*% unimodal_step_matrix(M, m0, full_off))
  force(prior_family); force(mode_prior); force(warm_start); force(mc.cores)
  dots <- list(...)

  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    if (length(x) != T_n) {
      ## flashier's sign probe: the curves are non-negative.
      probe <- .veb_sign_probe(x, s, output, nonneg = TRUE)
      if (!is.null(probe)) return(probe)
      stop("`length(x)` (", length(x), ") must equal `length(t)` (", T_n, ").", call. = FALSE)
    }
    do.call(.fit_bspline_unimodal_from_bases, c(list(
      x = x, s = s, Phi_list = Phi_list, prior_family = prior_family,
      g_init = g_init, fix_g = fix_g, output = output,
      mode_prior = mode_prior, warm_start = warm_start, mc.cores = mc.cores
    ), dots))
  }
}

#' Multiscale unimodal non-negative B-spline structured-EBNM solver (`bspline_unimodal_ms`)
#'
#' @description
#' Fits a smooth, non-negative, **unimodal** curve
#' \eqn{\ell(t) = (B T_{m_0}^{\mathrm{ms}} \alpha)(t)} (\eqn{\alpha_j \ge 0})
#' by evaluating [veb_reg()] across candidate mode splits \eqn{m_0 = 1, \dots, M}
#' under a uniform discrete mode prior \eqn{p(m_0) = 1 / M}, and comparing the
#' best mode bound \eqn{\max_{m_0}[\mathcal{F}_{\mathrm{VEB}}(\Phi_{m_0}^{\mathrm{ms}}) - \log M]}
#' against the exact zero curve \eqn{\ell \equiv 0}.
#' `ebnm_bspline_unimodal_ms_generator()` precomputes the \eqn{M} multiscale
#' dictionaries and returns a `flashier`-compatible `ebnm_fn` closure.
#'
#' The dictionaries span only part of the unimodal cone (see
#' [unimodal_step_matrix()]): far from the mode split the fitted curve can be
#' exactly constant. The split \eqn{m_0 = M} gives non-decreasing curves, while
#' non-increasing curves are represented by \eqn{m_0 = 1}, whose dictionary is
#' not the mirror image; fits of `x` and `rev(x)` therefore need not be mirror
#' images when the best split is at a boundary.
#'
#' @inheritParams ebnm_bspline_nn
#' @inheritParams unimodal_step_matrix
#' @param g_init Optional prior: a `"bspline_unimodal_prior"` (the `fitted_g`
#'   of a previous fit), or with `fix_g = FALSE` also a step-increment prior
#'   (`"gammamix"`, with shift 0). With `fix_g = FALSE` its step-increment
#'   prior `g_alpha` is the starting prior of every candidate mode's
#'   [veb_reg()] fit (a warm start, e.g. inside `flashier`'s backfit); with
#'   `fix_g = TRUE` the prior, including its mode split `m0`, is held fixed.
#'
#' @return `ebnm_bspline_unimodal_ms()` returns an `"ebnm"` object whose
#'   `fitted_g` has class `"bspline_unimodal_prior"` (recording `m0`, the
#'   number of basis functions `M`, and the fitted step-increment prior
#'   `g_alpha`), and whose `coef` holds the posterior moments of the step
#'   increments \eqn{\alpha} of the selected split (absent when the fit is the
#'   zero curve);
#'   `ebnm_bspline_unimodal_ms_generator()` returns a `flashier`-compatible
#'   closure.
#'
#' @examples
#' set.seed(1)
#' t_grid <- seq(0, 1, length.out = 120)
#' truth <- 2.5 * exp(-((t_grid - 0.35) / 0.12)^2)
#' x <- truth + rnorm(120, sd = 0.25)
#' fit <- ebnm_bspline_unimodal_ms(x, s = 0.25, t = t_grid, df = 24)
#' fit$fitted_g$m0
#'
#' @export
ebnm_bspline_unimodal_ms <- function(x,
                                     s = 1,
                                     t = seq_along(x),
                                     df = 24L,
                                     degree = 3L,
                                     support = range(t),
                                     offsets = c(0L, 1L, 2L, 4L, 8L),
                                     prior_family = "point_exponential",
                                     g_init = NULL,
                                     fix_g = FALSE,
                                     output = ebnm::ebnm_output_default(),
                                     ...) {
  .bspline_check_family(prior_family, list(...))
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  M <- ncol(B)
  Phi_list <- lapply(seq_len(M), function(m0) B %*% unimodal_step_matrix(M, m0, offsets))
  .fit_bspline_unimodal_from_bases(
    x = x, s = s, Phi_list = Phi_list, prior_family = prior_family,
    g_init = g_init, fix_g = fix_g, output = output,
    mode_prior = "uniform", ...
  )
}

#' @rdname ebnm_bspline_unimodal_ms
#' @export
ebnm_bspline_unimodal_ms_generator <- function(t,
                                               df = 24L,
                                               degree = 3L,
                                               support = range(t),
                                               offsets = c(0L, 1L, 2L, 4L, 8L),
                                               prior_family = "point_exponential",
                                               ...) {
  .bspline_check_family(prior_family, list(...))
  B <- bspline_basis(t = t, df = df, degree = degree, support = support)
  T_n <- nrow(B); M <- ncol(B)
  Phi_list <- lapply(seq_len(M), function(m0) B %*% unimodal_step_matrix(M, m0, offsets))
  force(prior_family)
  dots <- list(...)

  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    if (length(x) != T_n) {
      ## flashier's sign probe: the curves are non-negative.
      probe <- .veb_sign_probe(x, s, output, nonneg = TRUE)
      if (!is.null(probe)) return(probe)
      stop("`length(x)` (", length(x), ") must equal `length(t)` (", T_n, ").", call. = FALSE)
    }
    do.call(.fit_bspline_unimodal_from_bases, c(list(
      x = x, s = s, Phi_list = Phi_list, prior_family = prior_family,
      g_init = g_init, fix_g = fix_g, output = output, mode_prior = "uniform"
    ), dots))
  }
}
