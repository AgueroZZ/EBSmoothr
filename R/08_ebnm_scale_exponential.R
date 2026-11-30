## Scale mixture of exponentials: a non-negative ebnm solver.
##
## ebnm_scale_exponential() fits the prior
##   g = pi_0 delta_mode + sum_k pi_k (mode + Exp(scale = sigma_k))
## on a fixed grid of scales sigma_k, estimating only the weights (mixsqp).
## It is the non-negative analogue of ebnm::ebnm_normal_scale_mixture() and
## more flexible than ebnm::ebnm_point_exponential(), which has a single scale.
##
## Every quantity is written in terms of t = s / sigma - (x - mode) / s and the
## Mills ratio R(t) = (1 - Phi(t)) / phi(t), so that nothing cancels when the
## noise s is much larger than sigma (where ebnm_point_exponential() loses
## accuracy).

## Moments of Z ~ N(-t, 1) truncated to [0, Inf), and the log Mills ratio
## log R(t) = log(1 - Phi(t)) - log phi(t):
##   h  = E[Z]   = 1 / R(t) - t,
##   m2 = E[Z^2] = 1 - t h(t).
## Direct formulas for t < 5. For t >= 5 use the continued fraction
## 1 / R(t) = t + 1 / (t + c), c = 2 / (t + 3 / (t + 4 / (t + ...))), so that
## h = 1 / (t + c), m2 = c h and log R = -log(t + h), with no cancellation
## (depth 30 is exact to double precision for t >= 5).
.expmix_trunc_moments <- function(t, depth = 30L) {
  h <- m2 <- v <- log_R <- t
  small <- t < 5
  if (any(small)) {
    ts <- t[small]
    lr <- stats::pnorm(ts, lower.tail = FALSE, log.p = TRUE) -
      stats::dnorm(ts, log = TRUE)
    lam <- exp(-lr)
    hs <- lam - ts
    log_R[small] <- lr
    h[small] <- hs
    m2[small] <- 1 - ts * hs
    v[small] <- pmax(1 - lam * hs, 0)
  }
  if (any(!small)) {
    tl <- t[!small]
    cf <- 0
    for (k in seq.int(depth, 2L)) cf <- k / (tl + cf)
    hl <- 1 / (tl + cf)
    log_R[!small] <- -log(tl + hl)
    h[!small] <- hl
    m2[!small] <- cf * hl
    v[!small] <- pmax(hl * (cf - hl), 0)
  }
  list(h = h, m2 = m2, v = v, log_R = log_R)
}

## Sample U = Z' - t >= 0 where Z' ~ N(0, 1) truncated to [t, Inf).
## Inverse CDF for t <= 5; Robert (1995) exponential accept-reject for t > 5
## (avoids qnorm underflow and zp - t catastrophic cancellation when t >> 1).
.expmix_sample_trunc_norm <- function(t_vec) {
  n <- length(t_vec)
  if (n == 0L) return(numeric(0))
  out <- numeric(n)
  small <- t_vec <= 5
  if (any(small)) {
    ts <- t_vec[small]
    logp <- stats::pnorm(ts, lower.tail = FALSE, log.p = TRUE) +
      log(stats::runif(length(ts)))
    zp <- stats::qnorm(logp, lower.tail = FALSE, log.p = TRUE)
    out[small] <- pmax(zp - ts, 0)
  }
  if (any(!small)) {
    tl <- t_vec[!small]
    rem <- seq_along(tl)
    res_l <- numeric(length(tl))
    delta <- 2 / (tl * (1 + sqrt(1 + 4 / (tl^2))))
    alpha <- tl + delta
    while (length(rem) > 0L) {
      u_prop <- stats::rexp(length(rem)) / alpha[rem]
      acc <- stats::rexp(length(rem)) >= 0.5 * ((u_prop - delta[rem])^2)
      if (any(acc)) {
        res_l[rem[acc]] <- u_prop[acc]
        rem <- rem[!acc]
      }
    }
    out[!small] <- res_l
  }
  out
}

## Default grid: from min(s) / 10 up to 2 * max(x - mode), spaced by `mult`.
.expmix_default_scale <- function(x, s, mode, mult = sqrt(2)) {
  lo <- min(s) / 10
  hi <- max(2 * max(x - mode), lo * mult)
  n_grid <- ceiling(log(hi / lo) / log(mult)) + 1
  lo * mult^(seq_len(n_grid) - 1)
}

## Component log marginal likelihoods and posterior moments, all at once.
## ll is n x (K + 1), column 1 the point mass at mode; h, m2, and v are n x K
## (moments of (theta - mode) / s under each exponential component). For scale
## sigma (rate a = 1 / sigma), with z = (x - mode) / s, r = s a, and t = r - z:
##   log p(x | k) = -log sigma + 0.5 * (r - 2 z) * r + log(1 - Phi(t))  (t < 5)
##                = -log sigma - 0.5 * log(2 pi) - 0.5 * z^2 + log R(t) (t >= 5),
## avoiding both z^2 - t^2 cancellation as s -> 0 and 1 - Phi(t) underflow as s -> Inf.
.expmix_components <- function(x, s, mode, scale) {
  z <- (x - mode) / s
  base <- -0.5 * log(2 * pi) - 0.5 * z^2
  r <- outer(s, 1 / scale)
  tt <- r - z
  mom <- .expmix_trunc_moments(tt)
  log_sc <- rep(log(scale), each = length(x))
  ll_exp <- matrix(0, length(x), length(scale))
  sm <- tt < 5
  if (any(sm)) {
    ll_exp[sm] <- 0.5 * (r[sm] - 2 * rep(z, length(scale))[sm]) * r[sm] +
      stats::pnorm(tt[sm], lower.tail = FALSE, log.p = TRUE) - log_sc[sm]
  }
  if (any(!sm)) {
    ll_exp[!sm] <- rep(base, length(scale))[!sm] + mom$log_R[!sm] - log_sc[!sm]
  }
  ll <- cbind(base - log(s), ll_exp)
  list(ll = ll, h = mom$h, m2 = mom$m2, v = mom$v, z = z, tt = tt, r = r)
}

.expmix_loglik_matrix <- function(x, s, mode, scale) {
  .expmix_components(x, s, mode, scale)$ll
}

## The prior as an ebnm "gammamix" with all shapes 1 (component 1: scale 0,
## the point mass), the class ebnm::ebnm_point_exponential() also returns.
## Same object as ebnm::gammamix(), built without its data.frame() call.
.expmix_g <- function(pi, scale, mode) {
  K <- length(scale) + 1L
  structure(
    list(pi = pi, shape = rep(1, K), scale = c(0, scale), shift = rep(mode, K)),
    class = "gammamix",
    row.names = seq_len(K)
  )
}

## data.frame() is slow relative to the rest of a call inside flashier.
.expmix_df <- function(cols) {
  structure(cols, class = "data.frame", row.names = .set_row_names(length(cols[[1]])))
}

.expmix_check_g <- function(g) {
  ok <- inherits(g, "gammamix") && length(g$pi) >= 1L &&
    length(g$scale) == length(g$pi) && length(g$shape) == length(g$pi) &&
    length(g$shift) == length(g$pi) &&
    all(is.finite(g$pi)) && all(g$pi >= 0) && sum(g$pi) > 0 &&
    all(g$shape == 1) && all(is.finite(g$shift)) &&
    length(unique(g$shift)) == 1L && all(is.finite(g$scale)) &&
    g$scale[1] == 0 && all(g$scale[-1] > 0)
  if (!ok) {
    stop("g_init must be a \"gammamix\" with all shapes 1, one common finite shift, ",
         "scale[1] = 0 (the point mass), positive finite other scales, and ",
         "non-negative weights with a positive sum.", call. = FALSE)
  }
  invisible(g)
}

## Maximum-likelihood mixture weights for the component log-likelihood matrix
## `ll` (n x K). Columns whose scaled likelihood underflows to zero in every row
## cannot carry weight at the optimum: they are dropped before mixsqp (whose own
## removal of such columns drops the matrix dimensions when n = 1, and warns)
## and get weight 0. With a single observation the optimum is closed-form: all
## weight on the component with the largest likelihood.
.expmix_mle_weights <- function(ll, pi_init = NULL, control = NULL) {
  n <- nrow(ll)
  K <- ncol(ll)
  ll_max <- ll[cbind(seq_len(n), max.col(ll, ties.method = "first"))]
  L <- exp(ll - ll_max)
  w <- numeric(K)
  if (n == 1L) {
    w[which.max(ll[1L, ])] <- 1
    return(w)
  }
  keep <- colSums(L) > 0
  if (sum(keep) == 1L) {
    w[keep] <- 1
    return(w)
  }
  ## Rows of L have maximum 1, so a small eps is safe; mixsqp's default
  ## (1e-8) stops short of the optimum on fine, near-collinear grids.
  ctrl <- utils::modifyList(
    list(verbose = FALSE, eps = 1e-12, convtol.sqp = 1e-10, tol.svd = 0,
         normalize.rows = FALSE),
    as.list(control)
  )
  Lk <- L[, keep, drop = FALSE]
  ## Warm start (e.g. flashier backfit): skip mixsqp's initial EM steps.
  ctrl_warm <- utils::modifyList(list(numiter.em = 0), ctrl)
  norm_w <- function(v) {
    v <- pmax(v, 0)
    v / sum(v)
  }
  wk <- norm_w(if (is.null(pi_init)) {
    mixsqp::mixsqp(Lk, control = ctrl)$x
  } else {
    mixsqp::mixsqp(Lk, x0 = pmax(pi_init[keep], 1e-8), control = ctrl_warm)$x
  })
  ## mixsqp can stop at a non-optimal vertex of the simplex and still report
  ## convergence (e.g. cold starts on near-collinear columns, s >> scales).
  ## The weight problem is convex, so check the KKT conditions
  ## max_k mean_i L_ik / (L w)_i <= 1 and restart from the returned point,
  ## moved off the boundary, until they hold.
  loglik_w <- function(v) sum(log(as.vector(Lk %*% v)))
  kkt_gap <- function(v) max(colMeans(Lk / as.vector(Lk %*% v))) - 1
  for (i in seq_len(5L)) {
    if (!(kkt_gap(wk) > 1e-7)) break
    w_new <- norm_w(mixsqp::mixsqp(Lk, x0 = pmax(wk, 1e-8), control = ctrl_warm)$x)
    if (!(loglik_w(w_new) >= loglik_w(wk) - 1e-10)) break
    wk <- w_new
  }
  w[keep] <- wk
  w
}

## Canonical grid and weights of a checked gammamix: exponential scales sorted
## and unique (weights of duplicates summed), point-mass weight first.
.expmix_canon_grid <- function(g) {
  pi <- as.numeric(g$pi) / sum(g$pi)
  sc <- as.numeric(g$scale[-1])
  wp <- pi[-1]
  o <- order(sc)
  sc <- sc[o]
  wp <- wp[o]
  if (anyDuplicated(sc)) {
    u <- unique(sc)
    wp <- vapply(u, function(v) sum(wp[sc == v]), numeric(1))
    sc <- u
  }
  list(grid = sc, pi = c(pi[1], wp))
}

## Extend a warm-start grid (ratio `mult`) so that it covers the default range:
## downward when its smallest scale is more than one step above `lo` =
## min(s) / 10, and upward to `hi` = 2 max(x - mode) when it no longer reaches
## max(x - mode). New scales start with weight 0, so a warm start can neither
## truncate the prior nor lock in the lower end of an earlier, noisier fit.
.expmix_extend_grid <- function(grid, pi, lo, reach, hi, mult) {
  low <- numeric(0)
  g_min <- grid[1L]
  while (g_min > lo * mult * (1 + 1e-10)) {
    g_min <- g_min / mult
    low <- c(g_min, low)
  }
  high <- numeric(0)
  if (grid[length(grid)] < reach) {
    g_max <- grid[length(grid)]
    while (g_max < hi * (1 - 1e-10)) {
      g_max <- g_max * mult
      high <- c(high, g_max)
    }
  }
  list(grid = c(low, grid, high),
       pi = c(pi[1L], rep(0, length(low)), pi[-1L], rep(0, length(high))))
}

## Log marginal likelihood and posterior component weights given weights `w`.
## The row scaling uses only components with positive weight, so a zero-weight
## component with a much larger likelihood (e.g. a fixed all-null prior) cannot
## underflow the mixture likelihood to zero.
.expmix_posterior_weights <- function(ll, w) {
  n <- nrow(ll)
  log_w <- rep(-Inf, length(w))
  log_w[w > 0] <- log(w[w > 0])
  lw <- ll + rep(log_w, each = n)
  lw_max <- lw[cbind(seq_len(n), max.col(lw, ties.method = "first"))]
  E <- exp(lw - lw_max)
  lik_rows <- rowSums(E)
  list(W = E / lik_rows, loglik_rows = lw_max + log(lik_rows))
}

#' Scale mixture of exponentials (non-negative) ebnm solver
#'
#' @description
#' Solves the empirical Bayes normal means problem
#' \deqn{x_j \sim N(\theta_j, s_j^2), \quad \theta_j \sim g,}
#' with the prior
#' \deqn{g = \pi_0 \delta_{m} + \sum_{k = 1}^K \pi_k \, (m + \mathrm{Exp}(\sigma_k)),}
#' a point mass at the mode \eqn{m} plus a mixture of exponentials with scales
#' (means) \eqn{\sigma_1 < \dots < \sigma_K} on a fixed grid. Only the weights
#' \eqn{\pi} are estimated, by maximizing the marginal likelihood with
#' [mixsqp::mixsqp()]. This is the non-negative analogue of
#' [ebnm::ebnm_normal_scale_mixture()]: it nests
#' [ebnm::ebnm_point_exponential()] (one scale) and can fit heavier tails and
#' multi-scale non-negative effects.
#'
#' The interface follows the `ebnm` package, so the function can be passed
#' directly as `ebnm_fn` to `flashier::flash()`, `flashier::flash_greedy()` or
#' `flashier::flash_factors_init()` (for example `ebnm_fn = c(ebnm_Matern,
#' ebnm_scale_exponential)` for a semi-non-negative fit, or on both sides for a
#' non-negative matrix factorization).
#'
#' @details
#' Each component's marginal likelihood and posterior (a normal truncated to
#' \eqn{[m, \infty)}) are computed through the Mills ratio with a continued
#' fraction in the tail, so the log-likelihood and posterior moments stay
#' accurate when \eqn{s_j \gg \sigma_k}, a regime where
#' [ebnm::ebnm_point_exponential()] loses precision.
#'
#' **Grid.** With `scale = "estimate"` the grid runs from `min(s) / 10` to
#' `2 * max(x - mode)` in multiples of `mult`. If `g_init` is supplied its grid
#' is reused (and its weights are the starting point of the optimization),
#' unless `scale` is given explicitly. A warm-start grid is extended (in
#' multiples of `mult`, new scales starting at weight 0) when it no longer
#' reaches `max(x - mode)`, or when its smallest scale lies more than one step
#' above `min(s) / 10`, so warm starts inside flashier's backfit can neither
#' truncate the prior nor keep the coarse lower end of an earlier fit.
#'
#' **Weights.** The weights are fitted by [mixsqp::mixsqp()]. Because mixsqp can
#' stop at a non-optimal vertex of the simplex while reporting convergence, the
#' optimality (KKT) conditions of this convex problem are checked afterwards
#' and mixsqp is restarted from its solution until they hold.
#'
#' @param x Vector of observations.
#' @param s Vector of standard errors (or a scalar), finite. As in `ebnm`,
#'   non-positive values (flashier passes `s = 0` for fixed elements) are
#'   replaced by a small positive value, with a warning.
#' @param mode Location of the point mass and lower end of the support. Fixed
#'   (not estimated); default 0. If `g_init` is supplied and `mode` is not, the
#'   mode is `g_init`'s shift; an explicit `mode` re-centres `g_init`. Ignored
#'   (with a warning if it conflicts) when `fix_g = TRUE`.
#' @param scale Either `"estimate"` (default grid, see Details) or a numeric
#'   vector of positive exponential scales \eqn{\sigma_k} (the point mass is
#'   always added).
#' @param g_init Optional prior of class `"gammamix"` with all shapes 1 and
#'   `scale[1] = 0` (e.g. the `fitted_g` of a previous fit, or of
#'   [ebnm::ebnm_point_exponential()]), used as the grid and starting weights, or as the prior
#'   itself when `fix_g = TRUE`.
#' @param fix_g If `TRUE`, `g_init` is used as the prior without estimation.
#' @param output Character vector of outputs, as in [ebnm::ebnm()]; see
#'   [ebnm::ebnm_output_default()] and [ebnm::ebnm_output_all()].
#' @param mult Spacing of the default grid (ratio of consecutive scales).
#' @param control List of control parameters passed to [mixsqp::mixsqp()]
#'   (defaults here: `verbose = FALSE`, `eps = 1e-12`, `convtol.sqp = 1e-10`).
#'
#' @return An object of class `"ebnm"` with elements `data`, `posterior`
#'   (columns `mean`, `sd`, `second_moment`, `lfsr` as requested), `fitted_g`
#'   (class `"gammamix"`, as in [ebnm::ebnm_point_exponential()]: `pi`,
#'   `shape` (all 1), `scale` with `scale[1] = 0` for the point mass, and
#'   `shift` = `mode`), `log_likelihood` (class `"logLik"`, with `df` the
#'   number of free weights, 0 when `fix_g = TRUE`) and, if requested,
#'   `posterior_sampler`. The local false sign rate is
#'   \eqn{\min\{P(\theta_j \ge 0), P(\theta_j \le 0)\}} under the posterior:
#'   the posterior probability that \eqn{\theta_j = 0} when `mode = 0`, 0 when
#'   `mode > 0` (the support lies above 0), and
#'   \eqn{\min\{P(\theta_j > 0), P(\theta_j < 0)\}} when `mode < 0`.
#'
#' @examples
#' set.seed(1)
#' theta <- c(rep(0, 200), rexp(100, 1), rexp(100, 1 / 10))
#' x <- theta + rnorm(400)
#' fit <- ebnm_scale_exponential(x, s = 1)
#' fit$fitted_g$pi[1]          # estimated null proportion
#' head(fit$posterior)
#'
#' @export
ebnm_scale_exponential <- function(x,
                                   s = 1,
                                   mode = 0,
                                   scale = "estimate",
                                   g_init = NULL,
                                   fix_g = FALSE,
                                   output = ebnm::ebnm_output_default(),
                                   mult = sqrt(2),
                                   control = NULL) {
  mode_given <- !missing(mode)
  if (length(x) < 1L) {
    stop("x must have at least one observation.", call. = FALSE)
  }
  if (length(s) == 1L) s <- rep(s, length(x))
  if (length(s) != length(x)) {
    stop("s must be a scalar or have the same length as x.", call. = FALSE)
  }
  if (!is.numeric(x) || any(!is.finite(x)) || !is.numeric(s) || anyNA(s) ||
      any(is.infinite(s))) {
    stop("x must be finite and s must be finite.", call. = FALSE)
  }
  if (any(s <= 0)) {
    ## As ebnm (handle_standard_errors): flashier passes s = 0 for fixed
    ## elements (e.g. its posterior sampler on partially fixed factors).
    s_min <- if (any(s > 0)) min(s[s > 0]) else Inf
    s_small <- min(s_min, (max(x) - min(x)) * sqrt(.Machine$double.eps))
    if (!(s_small > 0)) s_small <- sqrt(.Machine$double.eps) * max(1, abs(x))
    s[s <= 0] <- s_small
    warning("Nonpositive SEs have been replaced by small positive SEs.", call. = FALSE)
  }
  if (!is.numeric(mode) || length(mode) != 1L || !is.finite(mode)) {
    stop("mode must be a single finite number.", call. = FALSE)
  }
  if (!is.numeric(mult) || length(mult) != 1L || !is.finite(mult) || mult <= 1) {
    stop("mult must be a single finite number > 1.", call. = FALSE)
  }
  if (!is.null(g_init)) .expmix_check_g(g_init)
  if (fix_g && is.null(g_init)) {
    stop("fix_g = TRUE requires g_init.", call. = FALSE)
  }

  pi_init <- NULL
  if (fix_g) {
    if ((mode_given && mode != g_init$shift[1]) || !identical(scale, "estimate")) {
      warning("mode and scale parameters are ignored when g is fixed.", call. = FALSE)
    }
    mode <- g_init$shift[1]
    grid <- g_init$scale[-1]
  } else {
    ## With g_init and no explicit mode, the mode is g_init's (as in ebnm);
    ## an explicit mode re-centres g_init's grid and weights.
    if (!is.null(g_init) && !mode_given) mode <- g_init$shift[1]
    if (!identical(scale, "estimate")) {
      if (!is.numeric(scale) || length(scale) < 1L || any(!is.finite(scale)) ||
          any(scale <= 0)) {
        stop("scale must be \"estimate\" or a vector of positive scales.", call. = FALSE)
      }
      grid <- sort(unique(as.numeric(scale)))
    } else if (!is.null(g_init) && length(g_init$scale) > 1L) {
      cg <- .expmix_canon_grid(g_init)
      reach <- max(x - mode)
      ext <- .expmix_extend_grid(cg$grid, cg$pi, lo = min(s) / 10, reach = reach,
                                 hi = max(2 * reach, min(s) / 10 * mult), mult = mult)
      grid <- ext$grid
      pi_init <- ext$pi
    } else {
      grid <- .expmix_default_scale(x, s, mode, mult)
    }
  }

  comp <- .expmix_components(x, s, mode, grid)
  ll <- comp$ll
  z <- comp$z

  if (fix_g) {
    w <- as.numeric(g_init$pi)
    w <- w / sum(w)
  } else {
    w <- .expmix_mle_weights(ll, pi_init, control)
  }

  pw <- .expmix_posterior_weights(ll, w)
  W <- pw$W
  loglik <- sum(pw$loglik_rows)

  g <- .expmix_g(w, grid, mode)
  retlist <- list()

  if ("data" %in% output) {
    retlist$data <- .expmix_df(list(x = x, s = s))
  }

  want_post <- intersect(
    output,
    c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr")
  )
  if (length(want_post) > 0 || "posterior_sampler" %in% output) {
    ## Posterior component weights W (n x (K + 1)) come from
    ## .expmix_posterior_weights() above.
    ## theta - mode = s * Z, Z ~ N(-t, 1) truncated to [0, Inf).
    hbar <- rowSums(W[, -1, drop = FALSE] * comp$h)
    m1 <- s * hbar
    vz <- rowSums(W[, -1, drop = FALSE] * comp$v) +
      W[, 1] * (hbar^2) +
      rowSums(W[, -1, drop = FALSE] * ((comp$h - hbar)^2))
    post_var <- (s^2) * pmax(vz, 0)
    post_mean <- mode + m1
    post_m2 <- post_mean^2 + post_var

    posterior <- list()
    if ("posterior_mean" %in% output) posterior$mean <- post_mean
    if ("posterior_sd" %in% output) posterior$sd <- sqrt(post_var)
    if ("posterior_second_moment" %in% output) posterior$second_moment <- post_m2
    if ("lfsr" %in% output) {
      posterior$lfsr <- .veb_expmix_lfsr(W, x - mode, s, grid, mode)
    }
    if (length(want_post) > 0) retlist$posterior <- .expmix_df(posterior)
  }

  if ("fitted_g" %in% output) {
    retlist$fitted_g <- g
  }

  if ("log_likelihood" %in% output) {
    retlist$log_likelihood <- structure(
      loglik,
      class = "logLik",
      df = if (fix_g) 0L else length(grid),
      nobs = length(x)
    )
  }

  if ("posterior_sampler" %in% output) {
    retlist$posterior_sampler <- function(nsamp) {
      n <- length(x)
      out <- matrix(mode, nsamp, n)
      for (j in seq_len(n)) {
        k <- sample.int(length(w), nsamp, replace = TRUE, prob = W[j, ])
        nz <- k > 1L
        if (any(nz)) {
          tj <- s[j] / grid[k[nz] - 1L] - z[j]
          out[nz, j] <- mode + s[j] * .expmix_sample_trunc_norm(tj)
        }
      }
      out
    }
  }

  structure(retlist, class = c("ebnm", "list"))
}
