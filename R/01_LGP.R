# ---- internal: L-GP design and precision helpers ----

# Compute the diagonal precision matrix for the L-GP random effects from knot spacing.
compute_weights_precision_helper <- function(x) {
  d <- diff(x)
  diag(d)
}

# Compute the global polynomial design matrix [1, x, ..., x^(p-1)].
global_poly_helper <- function(x, p = 2) {
  result <- NULL
  for (i in 1:p) {
    result <- cbind(result, x^(i - 1))
  }
  result
}

# Compute the local polynomial design matrix, handling negative and positive knots separately.
local_poly_helper <- function(knots, refined_x, p = 2, neg_sign_order = 0) {
  if (min(knots) >= 0) {
    D <- get_local_poly(knots, refined_x, p)
  } else if (max(knots) <= 0) {
    refined_x_neg <- ifelse(refined_x < 0, -refined_x, 0)
    knots_neg <- unique(sort(ifelse(knots < 0, -knots, 0)))
    D <- get_local_poly(knots_neg, refined_x_neg, p)
    D <- D * ((-1)^neg_sign_order)
  } else {
    refined_x_neg <- ifelse(refined_x < 0, -refined_x, 0)
    knots_neg <- unique(sort(ifelse(knots < 0, -knots, 0)))
    D1 <- get_local_poly(knots_neg, refined_x_neg, p)
    D1 <- D1 * ((-1)^neg_sign_order)
    refined_x_pos <- ifelse(refined_x > 0, refined_x, 0)
    knots_pos <- unique(sort(ifelse(knots > 0, knots, 0)))
    D2 <- get_local_poly(knots_pos, refined_x_pos, p)
    D <- cbind(D1, D2)
  }
  D
}

# Widths of the knot intervals behind the columns of local_poly_helper(), in
# the same order. When the knots straddle 0 the basis is built separately on
# each side of 0 (with 0 added as a knot on both sides), so its columns are the
# intervals of the negative side (from 0 outward) followed by those of the
# positive side; the precision weights and their log-determinant must use these
# intervals, not diff(knots).
local_interval_widths_helper <- function(knots) {
  if (min(knots) >= 0) return(diff(knots))
  knots_neg <- unique(sort(ifelse(knots < 0, -knots, 0)))
  if (max(knots) <= 0) return(diff(knots_neg))
  knots_pos <- unique(sort(ifelse(knots > 0, knots, 0)))
  c(diff(knots_neg), diff(knots_pos))
}

get_local_poly <- function(knots, refined_x, p) {
  dif <- diff(knots)
  nn <- length(refined_x)
  n <- length(knots)
  D <- matrix(0, nrow = nn, ncol = n - 1)
  for (j in 1:nn) {
    for (i in 1:(n - 1)) {
      if (refined_x[j] <= knots[i]) {
        D[j, i] <- 0
      } else if (refined_x[j] <= knots[i + 1] && refined_x[j] >= knots[i]) {
        D[j, i] <- (1 / factorial(p)) * (refined_x[j] - knots[i])^p
      } else {
        k <- 1:p
        D[j, i] <- sum((dif[i]^k) * ((refined_x[j] - knots[i + 1])^(p - k)) /
                         (factorial(k) * factorial(p - k)))
      }
    }
  }
  D
}

#' Define the L-GP Object
#'
#' @description Creates an object from the one-parameter L-GP family.
#'
#' @param scale A numeric value representing the log-precision parameter `theta` of the L-GP.
#' @param beta Optional global polynomial coefficient vector stored with the L-GP object.
#'
#' @return An object of class `"LGP"`.
#'
#' @examples
#' gp <- LGP(1.5)
#' print(gp)
#'
#' @export
LGP <- function(scale = 0, beta = NULL) {
  scale <- .check_single_numeric(scale, "scale")
  beta <- .check_optional_beta_vector(beta, "beta")

  structure(
    list(
      scale = scale,
      beta = beta
    ),
    class = "LGP"
  )
}

#' Build design/penalty matrices for L-GP smoothing
#'
#' @description
#' Precomputes the design matrices and penalty components used by the
#' L-GP smoother. The returned list can be passed directly to
#' \code{\link{ebnm_LGP_generator}} for known-standard-error workflows, or
#' reused through \code{\link{eb_smoother}} with \code{family = "lgp"}.
#'
#' The model uses a global polynomial basis \code{X} (degree \code{p - 1})
#' and a local spline-like basis \code{B}. The local coefficients are
#' assigned an integrated Wiener process prior represented through a precision
#' matrix \code{P} and a single log-precision parameter \code{theta}.
#' Global polynomial coefficients \code{beta} are estimated by empirical Bayes
#' by default (or fixed via \code{beta_fixed} at fit time).
#'
#' @param t Numeric vector of locations (length \code{n}).
#' @param p Integer polynomial degree for the global trend basis
#'   (default \code{2}, corresponding to an intercept + linear term).
#' @param num_knots Integer number of knots used to build the local basis
#'   (default \code{30}).
#' @param betaprec Must be negative (default \code{-1}, empirical-Bayes
#'   \code{beta}). Random or flat prior modes on \code{beta}
#'   (\code{betaprec >= 0}) were removed in EBSmoothr 0.5.0.
#' @param link One of \code{"identity"}, \code{"softplus"}, or \code{"log"}.
#'   Stored as \code{link_id}; the final link used by the fitter is controlled by
#'   the \code{link} argument to \code{\link{ebnm_LGP_generator}} or
#'   \code{\link{eb_smoother}}.
#'
#' @return A list containing sparse matrices \code{X}, \code{B}, \code{P} and
#'   associated metadata, with locations, knots, and \code{p} attached as
#'   attribute \code{"lgp_design"} for \code{\link{krige_GP}} and
#'   \code{\link{krige_flash}}.
#'
#' @examples
#' t <- seq(0, 1, length.out = 40)
#' setup <- LGP_setup(t, p = 2, num_knots = 15)
#' str(setup, max.level = 1)
#'
#' @export
LGP_setup <- function(t,
                      p = 2,
                      num_knots = 30,
                      betaprec = -1,
                      link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  betaprec <- .check_single_numeric(betaprec, "betaprec")
  if (!is.finite(betaprec) || betaprec >= 0) {
    stop(
      "Random/flat priors on `beta` (`betaprec >= 0`) were removed in EBSmoothr 0.5.0. ",
      "Use default `betaprec = -1` (empirical-Bayes `beta`) or supply `beta_fixed` at fit time.",
      call. = FALSE
    )
  }
  t <- as.numeric(t)
  if (!length(t) || anyNA(t) || any(!is.finite(t))) {
    stop("`t` must be a non-empty vector of finite locations.")
  }
  if (!(max(t) > min(t))) {
    stop("`t` must contain at least two distinct locations.", call. = FALSE)
  }
  num_knots <- .check_single_numeric(num_knots, "num_knots")
  if (!is.finite(num_knots) || num_knots < 2 || num_knots != floor(num_knots)) {
    stop("`num_knots` must be an integer >= 2.", call. = FALSE)
  }

  knots <- seq(min(t), max(t), length.out = num_knots)
  X <- global_poly_helper(x = t, p = p)
  B <- local_poly_helper(knots = knots, refined_x = t, p = p)
  widths <- local_interval_widths_helper(knots)
  P <- diag(widths, nrow = length(widths))
  if (ncol(B) != length(widths)) {
    stop("Internal error: L-GP basis and precision dimensions differ.", call. = FALSE)
  }

  tmbdat <- list(
    X = as(Matrix::Matrix(X, sparse = TRUE), "TsparseMatrix"),
    B = as(Matrix::Matrix(B, sparse = TRUE), "TsparseMatrix"),
    P = as(Matrix::Matrix(P, sparse = TRUE), "TsparseMatrix"),
    logPdet = sum(log(widths)),
    betaprec = as.numeric(betaprec),
    link_id = if (identical(link, "identity")) 0L else if (identical(link, "log")) 1L else 2L,
    model_id = 0L
  )
  # Locations, knots and degree, for krige_GP() and krige_flash().
  attr(tmbdat, "lgp_design") <- list(t = t, p = as.integer(p), knots = knots)
  tmbdat
}

# ---- internal: L-GP beta resolution and initialization ----

.validate_lgp_setup <- function(LGP_setup) {
  if (is.null(LGP_setup$X) || is.null(LGP_setup$B) || is.null(LGP_setup$P)) {
    stop("`LGP_setup` must contain X, B, and P.")
  }
  if (ncol(LGP_setup$B) != nrow(LGP_setup$P) || nrow(LGP_setup$P) != ncol(LGP_setup$P)) {
    stop("`LGP_setup$B` has ", ncol(LGP_setup$B), " columns but `LGP_setup$P` is ",
         nrow(LGP_setup$P), " x ", ncol(LGP_setup$P),
         "; rebuild it with LGP_setup() (EBSmoothr >= 0.6.3).", call. = FALSE)
  }
  if (!is.null(LGP_setup$betaprec) && is.numeric(LGP_setup$betaprec) &&
      length(LGP_setup$betaprec) == 1L && is.finite(LGP_setup$betaprec) &&
      LGP_setup$betaprec >= 0) {
    stop(
      "Random/flat priors on `beta` (`betaprec >= 0`) were removed in EBSmoothr 0.5.0. ",
      "Rebuild `LGP_setup()` with `betaprec = -1` (default empirical-Bayes `beta`) or supply `beta_fixed` at fit time.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.resolve_lgp_beta_mode <- function(beta_fixed, pX) {
  if (!is.null(beta_fixed)) {
    beta_val <- .check_optional_beta_vector(beta_fixed, "beta_fixed", expected_length = pX, allow_null = FALSE)
    return(list(mode = "fixed", beta_fixed = beta_val))
  }
  list(mode = "empirical_bayes", beta_fixed = NULL)
}

.lgp_default_log_scale <- function(x, link = "identity") {
  if (!identical(link, "identity")) return(0)
  sx <- stats::sd(as.numeric(x))
  if (!is.finite(sx) || sx <= 0) return(0)
  -2 * log(sx)
}

.resolve_lgp_initial_state <- function(x,
                                       X,
                                       s = NULL,
                                       g_init = NULL,
                                       beta_fixed = NULL,
                                       link = c("identity", "softplus", "log"),
                                       learn_noise = FALSE) {
  link <- match.arg(link)
  x <- as.numeric(x)
  X <- Matrix::Matrix(X, sparse = TRUE)
  pX <- ncol(X)

  if (is.null(g_init)) {
    g_init <- LGP(scale = .lgp_default_log_scale(x, link = link), beta = NULL)
  } else if (!is.null(g_init$beta_prec)) {
    stop("`g_init$beta_prec` is no longer supported in EBSmoothr 0.5.0; remove `beta_prec` from `LGP()`.")
  }
  theta0 <- .check_single_numeric(g_init$scale, "g_init$scale")
  beta_init <- if (!is.null(beta_fixed)) {
    .check_optional_beta_vector(beta_fixed, "beta_fixed", expected_length = pX, allow_null = FALSE)
  } else if (!is.null(g_init$beta)) {
    .check_optional_beta_vector(g_init$beta, "g_init$beta", expected_length = pX, allow_null = FALSE)
  } else {
    out <- rep(0, pX)
    if (pX > 0L) {
      out[1L] <- .response_beta_init(x, s = s, link = link)
    }
    out
  }

  eta_init <- as.numeric(X %*% beta_init)
  noise_sd0 <- if (isTRUE(learn_noise)) {
    .response_raw_residual_scale(x, eta = eta_init, link = link)
  } else {
    NA_real_
  }

  list(
    theta0 = theta0,
    beta_init = as.numeric(beta_init),
    noise_sd0 = as.numeric(noise_sd0),
    g_init = LGP(scale = theta0, beta = as.numeric(beta_init))
  )
}

# ---- internal: exact Gaussian L-GP solver (link = "identity") ----

.fit_lgp_exact <- function(x,
                           s = NULL,
                           LGP_setup,
                           g_init = NULL,
                           fix_g = FALSE,
                           beta_fixed = NULL,
                           fix_params = character(),
                           learn_noise = FALSE) {
  x <- as.numeric(x)
  n <- length(x)
  B_dense <- as.matrix(LGP_setup$B)
  X_dense <- as.matrix(LGP_setup$X)
  P_dense <- as.matrix(LGP_setup$P)
  pB <- ncol(B_dense)
  pX <- ncol(X_dense)
  logPdet <- as.numeric(LGP_setup$logPdet)

  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "scale"))
  if ("scale" %in% fix_params && (is.null(g_init) || is.null(g_init$scale))) {
    stop("`fix_params = \"scale\"` requires `g_init$scale`.")
  }

  beta_spec <- .resolve_lgp_beta_mode(beta_fixed = beta_fixed, pX = pX)
  beta_mode <- beta_spec$mode
  beta_fixed_use <- beta_spec$beta_fixed

  init <- .resolve_lgp_initial_state(
    x = x,
    X = LGP_setup$X,
    s = if (isTRUE(learn_noise)) NULL else s,
    g_init = g_init,
    beta_fixed = beta_fixed_use,
    link = "identity",
    learn_noise = learn_noise
  )
  theta0 <- init$theta0
  beta_init <- init$beta_init
  noise_sd0 <- init$noise_sd0

  # Scale everything internally by `unit` so extreme data magnitudes (e.g. 1e6)
  # remain well-conditioned in Cholesky solves and optimization.
  unit <- if (isTRUE(learn_noise)) {
    u <- stats::sd(x)
    if (!is.finite(u) || u <= 0) u <- max(abs(x), 1, na.rm = TRUE)
    if (!is.finite(u) || u <= 0) 1 else u
  } else {
    u <- stats::median(as.numeric(s))
    if (!is.finite(u) || u <= 0) 1 else u
  }
  log_unit <- log(unit)
  theta_shift <- 2 * log_unit
  x_u <- x / unit
  s_u <- if (isTRUE(learn_noise)) NULL else as.numeric(s) / unit
  beta_fixed_u <- if (is.null(beta_fixed_use)) NULL else beta_fixed_use / unit

  build_stats <- function(s_vec_u) {
    Bw <- B_dense / s_vec_u
    Xw <- X_dense / s_vec_u
    xw <- x_u / s_vec_u
    list(
      s_u = s_vec_u,
      Bw = Bw,
      xw = xw,
      G_BB = crossprod(Bw),
      G_BX = crossprod(Bw, Xw),
      G_XX = crossprod(Xw),
      c_B = as.numeric(crossprod(Bw, xw)),
      c_X = as.numeric(crossprod(Xw, xw)),
      logdet_D_u = sum(log(s_vec_u^2))
    )
  }

  known_stats <- if (isTRUE(learn_noise)) {
    build_stats(rep(1, n))
  } else {
    build_stats(s_u)
  }

  eval_at <- function(theta_u, log_noise_u = NULL) {
    theta_u <- as.numeric(theta_u)[1L]
    if (!is.finite(theta_u)) stop("`theta` is not finite.")
    exp_th <- exp(theta_u)
    if (!is.finite(exp_th) || exp_th <= 0) stop("`exp(theta)` underflowed or overflowed.")

    if (isTRUE(learn_noise)) {
      log_noise_u <- as.numeric(log_noise_u)[1L]
      if (!is.finite(log_noise_u)) stop("`log_noise` is not finite.")
      noise_u <- exp(log_noise_u)
      if (!is.finite(noise_u) || noise_u <= 0) stop("`noise_sd` underflowed or overflowed.")
      inv_sig2 <- 1 / (noise_u^2)
      Bw <- known_stats$Bw / noise_u
      G_BB <- known_stats$G_BB * inv_sig2
      G_BX <- known_stats$G_BX * inv_sig2
      G_XX <- known_stats$G_XX * inv_sig2
      c_B <- known_stats$c_B * inv_sig2
      c_X <- known_stats$c_X * inv_sig2
      xw <- known_stats$xw / noise_u
      s_eff_u <- rep(noise_u, n)
      logdet_D_u <- 2 * n * log_noise_u
    } else {
      Bw <- known_stats$Bw
      G_BB <- known_stats$G_BB
      G_BX <- known_stats$G_BX
      G_XX <- known_stats$G_XX
      c_B <- known_stats$c_B
      c_X <- known_stats$c_X
      xw <- known_stats$xw
      s_eff_u <- known_stats$s_u
      logdet_D_u <- known_stats$logdet_D_u
    }

    Q_post <- exp_th * P_dense + G_BB
    Q_post <- 0.5 * (Q_post + t(Q_post))
    R <- chol(Q_post)
    logdet_Q_post <- 2 * sum(log(diag(R)))

    if (identical(beta_mode, "fixed")) {
      beta_u <- beta_fixed_u
    } else if (pX > 0L) {
      V_BX <- backsolve(R, G_BX, transpose = TRUE)
      v_B <- backsolve(R, c_B, transpose = TRUE)
      M <- G_XX - crossprod(V_BX)
      M <- 0.5 * (M + t(M))
      rhs_b <- c_X - as.numeric(crossprod(V_BX, v_B))
      R_M <- chol(M)
      beta_u <- as.numeric(backsolve(R_M, backsolve(R_M, rhs_b, transpose = TRUE)))
    } else {
      beta_u <- numeric(0)
    }

    rw <- if (pX > 0L) (x_u - as.numeric(X_dense %*% beta_u)) / s_eff_u else xw
    c_r <- as.numeric(crossprod(Bw, rw))
    v_r <- backsolve(R, c_r, transpose = TRUE)
    U_u <- as.numeric(backsolve(R, v_r))
    resid_w <- rw - as.numeric(Bw %*% U_u)
    rss_w <- sum(resid_w^2)
    upu <- sum(U_u * as.numeric(P_dense %*% U_u))

    ll_obs_u <- -0.5 * (n * log(2 * pi) + logdet_D_u + rss_w)
    lp_U_u <- if (pB > 0L) {
      0.5 * (pB * theta_u + logPdet - pB * log(2 * pi) - exp_th * upu)
    } else {
      0
    }
    ll_joint_u <- ll_obs_u + lp_U_u
    ll_marg_u <- ll_joint_u + 0.5 * pB * log(2 * pi) - 0.5 * logdet_Q_post

    Q_post_inv <- chol2inv(R)
    tr_QinvP <- sum(Q_post_inv * P_dense)
    grad_theta_u <- 0.5 * (pB - exp_th * tr_QinvP - exp_th * upu)
    grad_noise_u <- if (isTRUE(learn_noise)) {
      -n + pB - exp_th * tr_QinvP + rss_w
    } else {
      NULL
    }

    list(
      theta_u = theta_u,
      log_noise_u = log_noise_u,
      R = R,
      Q_post = Q_post,
      U_u = U_u,
      beta_u = beta_u,
      ll_marg_u = as.numeric(ll_marg_u),
      ll_joint_u = as.numeric(ll_joint_u),
      grad_theta_u = as.numeric(grad_theta_u),
      grad_noise_u = if (is.null(grad_noise_u)) NULL else as.numeric(grad_noise_u),
      s_eff_u = s_eff_u
    )
  }

  fix_scale <- "scale" %in% fix_params
  theta0_u <- theta0 + theta_shift
  last_key <- NULL
  last_val <- NULL
  eval_cached <- function(theta_u, log_noise_u = NULL) {
    key <- if (is.null(log_noise_u)) {
      sprintf("%.17g", theta_u)
    } else {
      sprintf("%.17g_%.17g", theta_u, log_noise_u)
    }
    if (identical(key, last_key) && !is.null(last_val)) {
      return(last_val)
    }
    val <- eval_at(theta_u, log_noise_u = log_noise_u)
    last_key <<- key
    last_val <<- val
    val
  }

  if (isTRUE(learn_noise)) {
    log_noise0_u <- log(noise_sd0 / unit)
    par0 <- if (fix_scale) {
      c(log_noise = log_noise0_u)
    } else {
      c(theta = theta0_u, log_noise = log_noise0_u)
    }
    expand_par <- function(p) {
      list(
        theta_u = if (fix_scale) theta0_u else p[["theta"]],
        log_noise_u = p[["log_noise"]]
      )
    }
    fn_noise <- function(p) {
      ep <- expand_par(p)
      res <- tryCatch(eval_cached(ep$theta_u, ep$log_noise_u), error = function(e) NULL)
      if (is.null(res) || !is.finite(res$ll_marg_u)) return(NA_real_)
      -res$ll_marg_u
    }
    gr_noise <- function(p) {
      ep <- expand_par(p)
      res <- tryCatch(eval_cached(ep$theta_u, ep$log_noise_u), error = function(e) NULL)
      if (is.null(res)) return(rep(NA_real_, length(p)))
      if (fix_scale) {
        c(log_noise = -res$grad_noise_u)
      } else {
        c(theta = -res$grad_theta_u, log_noise = -res$grad_noise_u)
      }
    }
    lower_b <- if (fix_scale) min(-30, log_noise0_u - 25) else c(min(-35, theta0_u - 30), min(-30, log_noise0_u - 25))
    upper_b <- if (fix_scale) max(30, log_noise0_u + 25) else c(max(35, theta0_u + 30), max(30, log_noise0_u + 25))
    opt <- stats::nlminb(start = par0, objective = fn_noise, gradient = gr_noise, lower = lower_b, upper = upper_b)
    if (!is.finite(opt$objective)) {
      stop("Exact learned-noise L-GP optimization failed with a non-finite objective.")
    }
    ep_opt <- expand_par(opt$par)
    final <- eval_at(ep_opt$theta_u, ep_opt$log_noise_u)
    fitted_noise_sd <- unit * exp(ep_opt$log_noise_u)
    s_final <- rep(fitted_noise_sd, n)
  } else if (fix_scale) {
    final <- eval_at(theta0_u)
    fitted_noise_sd <- NULL
    s_final <- as.numeric(s)
  } else {
    fn_theta <- function(th) {
      res <- tryCatch(eval_cached(th), error = function(e) NULL)
      if (is.null(res) || !is.finite(res$ll_marg_u)) return(NA_real_)
      -res$ll_marg_u
    }
    gr_theta <- function(th) {
      res <- tryCatch(eval_cached(th), error = function(e) NULL)
      if (is.null(res)) return(NA_real_)
      -res$grad_theta_u
    }
    lower_b <- min(-35, theta0_u - 30)
    upper_b <- max(35, theta0_u + 30)
    opt <- stats::nlminb(start = theta0_u, objective = fn_theta, gradient = gr_theta, lower = lower_b, upper = upper_b)
    if (!is.finite(opt$objective)) {
      stop("Exact L-GP optimization failed with a non-finite objective.")
    }
    if (!identical(as.integer(opt$convergence), 0L)) {
      warning("Exact L-GP Step A did not report zero convergence code (nlminb code ",
              opt$convergence,
              if (nzchar(as.character(opt$message))) paste0(": ", opt$message) else "",
              ").", call. = FALSE)
    }
    final <- eval_at(opt$par[1L])
    fitted_noise_sd <- NULL
    s_final <- as.numeric(s)
  }

  fitted_theta <- final$theta_u - theta_shift
  U_hat <- unit * final$U_u
  beta_hat <- unit * final$beta_u
  ll_marginal <- final$ll_marg_u - n * log_unit
  ll_joint <- final$ll_joint_u - (n + pB) * log_unit

  # R^T R = Q_post_u, so Cov(U | x) = unit^2 R^{-1} R^{-T} and
  # Cov(B U | x) = unit^2 (E^T E), where E = R^{-T} B^T (pB x n).
  E <- backsolve(final$R, t(B_dense), transpose = TRUE)
  eta_mean <- as.numeric(B_dense %*% U_hat + if (pX > 0L) X_dense %*% beta_hat else 0)
  eta_var <- pmax((unit^2) * colSums(E^2), 0)

  posterior <- data.frame(
    mean = eta_mean,
    sd = sqrt(eta_var),
    var = eta_var,
    second_moment = eta_mean^2 + eta_var
  )

  log_likelihood <- structure(ll_marginal, class = "logLik")
  log_likelihood_stepB_joint <- structure(ll_joint, class = "logLik")
  log_likelihood_stepB_laplace <- log_likelihood

  posterior_sampler <- function(nsamp) {
    nsamp <- .check_single_numeric(nsamp, "nsamp")
    if (!is.finite(nsamp) || nsamp < 1 || nsamp != floor(nsamp)) {
      stop("`nsamp` must be a positive integer.")
    }
    nsamp <- as.integer(nsamp)
    Z <- matrix(stats::rnorm(pB * nsamp), nrow = pB, ncol = nsamp)
    t(eta_mean + unit * crossprod(E, Z))
  }

  fitted_g <- LGP(scale = fitted_theta, beta = beta_hat)
  out <- list(
    posterior = posterior,
    fitted_g = fitted_g,
    fitted_beta = beta_hat,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0("exact_", beta_mode),
    log_likelihood_stepA = if (fix_scale) structure(NA_real_, class = "logLik") else log_likelihood,
    log_likelihood_stepB_joint = log_likelihood_stepB_joint,
    log_likelihood_stepB_laplace = log_likelihood_stepB_laplace,
    posterior_sampler = posterior_sampler,
    data = data.frame(x = x, s = s_final),
    prior_family = if (isTRUE(learn_noise)) "LGP_learned_noise" else "LGP",
    backend = "exact",
    laplace_implementation = "exact",
    laplace_curvature = "exact",
    link = "identity",
    g_init = init$g_init
  )
  if (isTRUE(learn_noise)) {
    out$fitted_noise_sd <- as.numeric(fitted_noise_sd)
  }
  out
}

# ---- internal: L-GP Laplace helpers (R reference and TMB) ----

.lgp_observation_terms <- function(eta,
                                   x,
                                   s,
                                   link = c("identity", "softplus", "log"),
                                   laplace_curvature = c("observed", "fisher")) {
  link <- match.arg(link)
  laplace_curvature <- match.arg(laplace_curvature)
  eta <- as.numeric(eta)
  x <- as.numeric(x)
  s <- as.numeric(s)
  if (identical(link, "identity")) {
    mu <- eta
    grad <- (mu - x) / (s^2)
    hess_diag <- 1 / (s^2)
  } else if (identical(link, "log")) {
    if (any(eta > 40)) {
      stop("The log-link linear predictor overflowed during L-GP optimization.")
    }
    mu <- exp(eta)
    grad <- mu * (mu - x) / (s^2)
    hess_diag <- if (identical(laplace_curvature, "fisher")) {
      mu^2 / (s^2)
    } else {
      mu * (2 * mu - x) / (s^2)
    }
  } else {
    mu <- .softplus_stable(eta)
    sigmoid <- .sigmoid_stable(eta)
    grad <- ((mu - x) / (s^2)) * sigmoid
    hess_diag <- if (identical(laplace_curvature, "fisher")) {
      (sigmoid^2) / (s^2)
    } else {
      ((sigmoid^2) + (mu - x) * sigmoid * (1 - sigmoid)) / (s^2)
    }
  }
  resid <- x - mu
  nll <- 0.5 * sum((resid / s)^2 + log(2 * pi * s^2))
  if (!is.finite(nll) || any(!is.finite(grad)) || any(!is.finite(hess_diag))) {
    stop("Non-finite observation terms in L-GP Laplace objective.")
  }
  list(nll = as.numeric(nll), grad = as.numeric(grad), hess_diag = as.numeric(hess_diag), mu = mu)
}

.lgp_laplace_inner_objective <- function(x,
                                         s,
                                         B,
                                         X,
                                         P,
                                         logPdet,
                                         theta,
                                         beta_value,
                                         initial_mode = NULL,
                                         link = c("identity", "softplus", "log"),
                                         laplace_curvature = c("observed", "fisher")) {
  link <- match.arg(link)
  laplace_curvature <- match.arg(laplace_curvature)
  x <- as.numeric(x)
  s <- as.numeric(s)
  B <- Matrix::Matrix(B, sparse = TRUE)
  X <- Matrix::Matrix(X, sparse = TRUE)
  P <- Matrix::Matrix(P, sparse = TRUE)
  pB <- ncol(B)
  pX <- ncol(X)
  beta_value <- .check_optional_beta_vector(beta_value, "beta_value", expected_length = pX, allow_null = FALSE)
  Q_u <- Matrix::forceSymmetric(Matrix::Matrix(exp(theta) * P, sparse = TRUE))
  X_beta <- if (pX > 0L) as.numeric(X %*% beta_value) else numeric(length(x))

  z0 <- if (!is.null(initial_mode) && length(initial_mode) == pB && all(is.finite(initial_mode))) {
    as.numeric(initial_mode)
  } else {
    rep(0, pB)
  }

  objective <- function(z) {
    eta <- as.numeric(B %*% z) + X_beta
    obs <- .lgp_observation_terms(eta = eta, x = x, s = s, link = link, laplace_curvature = laplace_curvature)
    obs$nll + as.numeric(0.5 * sum(z * as.numeric(Q_u %*% z)))
  }
  gradient <- function(z) {
    eta <- as.numeric(B %*% z) + X_beta
    obs <- .lgp_observation_terms(eta = eta, x = x, s = s, link = link, laplace_curvature = laplace_curvature)
    as.numeric(Matrix::t(B) %*% obs$grad + Q_u %*% z)
  }
  opt <- stats::nlminb(
    start = z0,
    objective = objective,
    gradient = gradient,
    control = list(eval.max = 1000, iter.max = 1000)
  )
  if (!is.finite(opt$objective)) {
    stop("L-GP Laplace inner optimization failed.")
  }

  U_mode <- as.numeric(opt$par)
  eta_mode <- as.numeric(B %*% U_mode) + X_beta
  obs <- .lgp_observation_terms(eta = eta_mode, x = x, s = s, link = link, laplace_curvature = laplace_curvature)
  W_eta <- Matrix::Diagonal(x = obs$hess_diag)
  H <- Matrix::forceSymmetric(Matrix::Matrix(Q_u + Matrix::t(B) %*% W_eta %*% B, sparse = TRUE))
  H_factor <- .factorize_spd(H)

  log_prior <- 0.5 * (pB * theta + logPdet) - 0.5 * pB * log(2 * pi) -
    0.5 * exp(theta) * sum(U_mode * as.numeric(P %*% U_mode))
  log_joint <- -obs$nll + log_prior
  log_marginal <- log_joint + 0.5 * pB * log(2 * pi) - 0.5 * H_factor$logdet
  eta_var <- pmax(.compute_diag_A_Qinv_At(B, H_factor), 0)
  response <- .response_moments_from_eta(eta_mode, eta_var, link = link)

  list(
    log_marginal = as.numeric(log_marginal),
    log_joint = as.numeric(log_joint),
    mode = U_mode,
    precision = H,
    precision_factor = H_factor,
    fitted_beta = as.numeric(beta_value),
    U_hat = U_mode,
    eta_mean = eta_mode,
    eta_var = eta_var,
    posterior = data.frame(
      mean = response$mean,
      sd = sqrt(pmax(response$var, 0)),
      var = response$var,
      second_moment = response$mean^2 + response$var
    ),
    inner_convergence = opt$convergence,
    inner_message = opt$message
  )
}

.optimize_lgp_objective <- function(par0, fixed_names, safe_objective, eval_objective, failure_label) {
  fixed_names <- intersect(unique(fixed_names), names(par0))
  free_names <- setdiff(names(par0), fixed_names)
  expand_par <- function(par_free) {
    out <- par0
    out[free_names] <- as.numeric(par_free)
    out
  }
  if (!length(free_names)) {
    return(list(objective = eval_objective(par0), opt = NULL, method = "fixed"))
  }
  methods <- c("BFGS", "Nelder-Mead")
  last_message <- NULL
  for (method in methods) {
    opt <- tryCatch(
      stats::optim(par = par0[free_names], fn = function(z) safe_objective(expand_par(z)), method = method),
      error = function(e) e
    )
    if (inherits(opt, "error")) {
      last_message <- conditionMessage(opt)
      next
    }
    if (!is.finite(opt$value) || opt$value >= 1e99) {
      last_message <- sprintf("%s optimization reached the finite penalty under method %s.", failure_label, method)
      next
    }
    objective <- tryCatch(eval_objective(expand_par(opt$par)), error = function(e) e)
    if (inherits(objective, "error")) {
      last_message <- conditionMessage(objective)
      next
    }
    return(list(objective = objective, opt = opt, method = method, free_names = free_names, fixed_names = fixed_names))
  }
  stop(failure_label, ": ", last_message)
}

.fit_lgp_laplace_r <- function(x,
                               s = NULL,
                               LGP_setup,
                               g_init = NULL,
                               fix_g = FALSE,
                               beta_fixed = NULL,
                               fix_params = character(),
                               link = c("identity", "softplus", "log"),
                               learn_noise = FALSE,
                               laplace_curvature = c("observed", "fisher")) {
  link <- match.arg(link)
  laplace_curvature <- match.arg(laplace_curvature)
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "scale"))

  x <- as.numeric(x)
  n <- length(x)
  B <- Matrix::Matrix(LGP_setup$B, sparse = TRUE)
  X <- Matrix::Matrix(LGP_setup$X, sparse = TRUE)
  P <- Matrix::Matrix(LGP_setup$P, sparse = TRUE)
  pX <- ncol(X)
  if (is.null(s)) s <- rep(1, n)
  s <- .normalize_known_s(s, n)

  beta_spec <- .resolve_lgp_beta_mode(beta_fixed = beta_fixed, pX = pX)
  beta_mode <- beta_spec$mode
  beta_fixed_use <- beta_spec$beta_fixed

  if ("scale" %in% fix_params && (is.null(g_init) || is.null(g_init$scale))) {
    stop("`fix_params = \"scale\"` requires `g_init$scale`.")
  }
  init <- .resolve_lgp_initial_state(
    x = x,
    X = X,
    s = if (isTRUE(learn_noise)) NULL else s,
    g_init = g_init,
    beta_fixed = beta_fixed_use,
    link = link,
    learn_noise = learn_noise
  )
  theta0 <- init$theta0
  beta_init <- init$beta_init
  noise_sd0 <- init$noise_sd0

  beta_names <- paste0("beta", seq_len(pX))
  par0 <- c(theta = theta0)
  if (isTRUE(learn_noise)) par0 <- c(par0, log_noise = log(noise_sd0))
  if (identical(beta_mode, "empirical_bayes") && pX > 0L) {
    par0 <- c(par0, stats::setNames(as.numeric(beta_init), beta_names))
  }
  fixed_names <- if ("scale" %in% fix_params) "theta" else character()
  last_inner_mode <- NULL

  eval_objective <- function(par) {
    theta <- as.numeric(par[["theta"]])
    s_use <- if (isTRUE(learn_noise)) rep(exp(as.numeric(par[["log_noise"]])), n) else s
    beta_value <- if (identical(beta_mode, "fixed")) {
      beta_fixed_use
    } else if (pX > 0L) {
      as.numeric(par[beta_names])
    } else {
      numeric(0)
    }
    inner <- .lgp_laplace_inner_objective(
      x = x,
      s = s_use,
      B = B,
      X = X,
      P = P,
      logPdet = LGP_setup$logPdet,
      theta = theta,
      beta_value = beta_value,
      initial_mode = last_inner_mode,
      link = link,
      laplace_curvature = laplace_curvature
    )
    if (!is.null(inner$mode) && all(is.finite(inner$mode))) {
      last_inner_mode <<- as.numeric(inner$mode)
    }
    inner$theta <- theta
    inner$s <- s_use
    inner$fitted_noise_sd <- if (isTRUE(learn_noise)) exp(as.numeric(par[["log_noise"]])) else NULL
    inner
  }
  safe_objective <- function(par) {
    objective <- tryCatch(eval_objective(par), error = function(e) e)
    if (inherits(objective, "error")) return(1e100)
    -objective$log_marginal
  }
  opt_res <- .optimize_lgp_objective(
    par0 = par0,
    fixed_names = fixed_names,
    safe_objective = safe_objective,
    eval_objective = eval_objective,
    failure_label = "L-GP Laplace optimization failed"
  )
  objective <- opt_res$objective
  log_likelihood <- structure(objective$log_marginal, class = "logLik")
  log_likelihood_stepB_joint <- structure(objective$log_joint, class = "logLik")
  log_likelihood_stepB_laplace <- log_likelihood
  beta_hat <- as.numeric(objective$fitted_beta)
  posterior_sampler <- function(nsamp) {
    samps <- .sample_spd_precision(objective$precision_factor, objective$mode, nsamp)
    eta_s <- as.matrix(B) %*% t(samps) + as.numeric(X %*% beta_hat)
    if (identical(link, "identity")) t(eta_s) else if (identical(link, "log")) t(exp(eta_s)) else t(.softplus_stable(eta_s))
  }
  fitted_g <- LGP(scale = objective$theta, beta = beta_hat)
  out <- list(
    posterior = objective$posterior,
    fitted_g = fitted_g,
    fitted_beta = beta_hat,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0(
      if (identical(laplace_curvature, "fisher")) "laplace_fisher_" else "laplace_",
      beta_mode
    ),
    log_likelihood_stepA = log_likelihood,
    log_likelihood_stepB_joint = log_likelihood_stepB_joint,
    log_likelihood_stepB_laplace = log_likelihood_stepB_laplace,
    posterior_sampler = posterior_sampler,
    data = data.frame(x = x, s = objective$s),
    prior_family = paste0("LGP", if (isTRUE(learn_noise)) "_learned_noise" else ""),
    backend = if (identical(laplace_curvature, "fisher")) "laplace_fisher" else "laplace",
    laplace_implementation = "r",
    laplace_curvature = laplace_curvature,
    link = link,
    g_init = init$g_init
  )
  if (isTRUE(learn_noise)) {
    out$fitted_noise_sd <- as.numeric(objective$fitted_noise_sd)
  }
  out
}

.lgp_inner_optimize <- function(obj, what = "Step A") {
  par0 <- obj$par
  opt <- tryCatch(stats::nlminb(start = par0, objective = obj$fn, gradient = obj$gr),
                  error = function(e) e)
  if (inherits(opt, "error")) {
    ## The Laplace objective can turn erratic or NaN at very weak priors, where
    ## the inner problem is near-singular ("NA/NaN gradient evaluation"). Retry
    ## from the start with the log precision bounded (as on the Matern TMB path)
    ## and non-finite values treated as a barrier.
    lower <- rep(-Inf, length(par0))
    upper <- rep(Inf, length(par0))
    th <- names(par0) == "theta"
    lower[th] <- par0[th] - log(1e6)
    upper[th] <- par0[th] + log(1e6)
    safe_fn <- function(p) {
      v <- tryCatch(obj$fn(p), error = function(e) NA_real_)
      if (is.finite(v)) v else 1e100
    }
    opt <- stats::nlminb(start = par0, objective = safe_fn, lower = lower, upper = upper)
    if (!is.finite(opt$objective) || opt$objective >= 1e100) {
      stop(what, ": the L-GP Laplace objective could not be evaluated.", call. = FALSE)
    }
  }
  code <- as.integer(opt$convergence)
  if (!identical(code, 0L)) {
    warning(what, ": inner hyperparameter optimization did not converge ",
            "(nlminb code ", code,
            if (nzchar(as.character(opt$message))) paste0(": ", opt$message) else "",
            ").", call. = FALSE)
  }
  list(par = opt$par, value = as.numeric(opt$objective),
       convergence = code, message = opt$message)
}

.fit_lgp_laplace_tmb <- function(x,
                                 s = NULL,
                                 LGP_setup,
                                 g_init = NULL,
                                 fix_g = FALSE,
                                 beta_fixed = NULL,
                                 link = c("identity", "softplus", "log"),
                                 learn_noise = FALSE,
                                 dll = "EBSmoothr") {
  link <- match.arg(link)
  x <- as.numeric(x)
  n <- length(x)
  if (is.null(s)) s <- rep(1, n)
  s <- .normalize_known_s(s, n)

  pB <- ncol(LGP_setup$B)
  pX <- ncol(LGP_setup$X)
  beta_spec <- .resolve_lgp_beta_mode(beta_fixed = beta_fixed, pX = pX)
  beta_mode <- beta_spec$mode
  beta_fixed_use <- beta_spec$beta_fixed

  init <- .resolve_lgp_initial_state(
    x = x,
    X = LGP_setup$X,
    s = if (isTRUE(learn_noise)) NULL else s,
    g_init = g_init,
    beta_fixed = beta_fixed_use,
    link = link,
    learn_noise = learn_noise
  )
  theta0 <- init$theta0
  beta_init <- init$beta_init
  noise_sd0 <- init$noise_sd0

  tmbdat <- list(
    X = as(Matrix::Matrix(LGP_setup$X, sparse = TRUE), "TsparseMatrix"),
    B = as(Matrix::Matrix(LGP_setup$B, sparse = TRUE), "TsparseMatrix"),
    P = as(Matrix::Matrix(LGP_setup$P, sparse = TRUE), "TsparseMatrix"),
    logPdet = as.numeric(LGP_setup$logPdet),
    x = x,
    s = if (isTRUE(learn_noise)) rep(1, n) else s,
    link_id = if (identical(link, "identity")) 0L else if (identical(link, "log")) 1L else 2L,
    learn_noise = if (isTRUE(learn_noise)) 1L else 0L,
    model_id = 0L
  )

  par0 <- list(
    theta = theta0,
    U = rep(0, pB),
    beta = as.numeric(beta_init),
    log_noise = if (isTRUE(learn_noise)) log(noise_sd0) else 0
  )

  fitted_theta <- theta0
  fitted_beta <- as.numeric(beta_init)
  fitted_log_noise <- if (isTRUE(learn_noise)) log(noise_sd0) else 0
  ll_stepA <- NA_real_
  u_warm <- rep(0, pB)

  if (!isTRUE(fix_g) || isTRUE(learn_noise)) {
    mapA <- list()
    if (isTRUE(fix_g)) mapA$theta <- factor(NA)
    if (!isTRUE(learn_noise)) mapA$log_noise <- factor(NA)
    if (identical(beta_mode, "fixed")) mapA$beta <- factor(rep(NA, pX))

    objA <- TMB::MakeADFun(
      data = tmbdat,
      parameters = par0,
      map = mapA,
      DLL = dll,
      random = "U",
      silent = TRUE
    )
    optA <- .lgp_inner_optimize(objA)
    ll_stepA <- -as.numeric(optA$value)
    if (!isTRUE(fix_g)) {
      fitted_theta <- as.numeric(optA$par[["theta"]])
    }
    if (isTRUE(learn_noise)) {
      fitted_log_noise <- as.numeric(optA$par[["log_noise"]])
    }
    if (identical(beta_mode, "empirical_bayes") && pX > 0L) {
      beta_idx <- which(names(optA$par) == "beta")
      if (length(beta_idx) != pX) {
        stop(sprintf("Step A: expected %d beta entries, got %d.", pX, length(beta_idx)))
      }
      fitted_beta <- as.numeric(optA$par[beta_idx])
    }
    best_par <- objA$env$last.par.best
    if (!is.null(best_par)) {
      u_best <- best_par[names(best_par) == "U"]
      if (length(u_best) == pB && all(is.finite(u_best))) {
        u_warm <- as.numeric(u_best)
      }
    }
  }

  beta_hat <- as.numeric(if (identical(beta_mode, "fixed")) beta_fixed_use else fitted_beta)
  mapB <- list(
    theta = factor(NA),
    beta = factor(rep(NA, pX)),
    log_noise = factor(NA)
  )
  parB <- list(
    theta = as.numeric(fitted_theta),
    U = u_warm,
    beta = beta_hat,
    log_noise = as.numeric(fitted_log_noise)
  )
  ff <- TMB::MakeADFun(
    data = tmbdat,
    parameters = parB,
    map = mapB,
    DLL = dll,
    silent = TRUE
  )
  optB <- stats::nlminb(
    start = ff$par,
    objective = ff$fn,
    gradient = ff$gr,
    control = list(eval.max = 20000, iter.max = 20000)
  )

  H <- ff$he(optB$par)
  prec_factor <- .factorize_spd(Matrix::forceSymmetric(H))
  U_hat <- as.numeric(optB$par)
  eta_mean <- as.numeric(tmbdat$B %*% U_hat + if (pX > 0L) tmbdat$X %*% beta_hat else 0)
  eta_var <- pmax(.compute_diag_A_Qinv_At(tmbdat$B, prec_factor), 0)

  response_moments <- .response_moments_from_eta(eta_mean, eta_var, link = link)
  posterior <- data.frame(
    mean = as.numeric(response_moments$mean),
    sd = sqrt(pmax(as.numeric(response_moments$var), 0)),
    var = as.numeric(response_moments$var)
  )
  posterior$second_moment <- posterior$mean^2 + posterior$var

  ll_stepB_joint <- structure(-as.numeric(ff$fn(optB$par)), class = "logLik")
  ll_stepB_laplace <- structure(
    as.numeric(ll_stepB_joint) - 0.5 * prec_factor$logdet + 0.5 * pB * log(2 * pi),
    class = "logLik"
  )
  log_likelihood <- structure(
    if (is.finite(ll_stepA)) ll_stepA else as.numeric(ll_stepB_laplace),
    class = "logLik"
  )

  fitted_s <- if (isTRUE(learn_noise)) rep(exp(fitted_log_noise), n) else s
  posterior_sampler <- function(nsamp) {
    samps <- .sample_spd_precision(prec_factor, U_hat, nsamp)
    eta_s <- as.matrix(tmbdat$B) %*% t(samps) + as.numeric(tmbdat$X %*% beta_hat)
    if (tmbdat$link_id == 0L) t(eta_s) else if (tmbdat$link_id == 1L) t(exp(eta_s)) else t(.softplus_stable(eta_s))
  }

  out <- list(
    posterior = posterior,
    fitted_g = LGP(scale = fitted_theta, beta = beta_hat),
    fitted_beta = beta_hat,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0("laplace_", beta_mode),
    log_likelihood_stepA = structure(ll_stepA, class = "logLik"),
    log_likelihood_stepB_joint = ll_stepB_joint,
    log_likelihood_stepB_laplace = ll_stepB_laplace,
    posterior_sampler = posterior_sampler,
    data = data.frame(x = x, s = fitted_s),
    prior_family = if (isTRUE(learn_noise)) "LGP_learned_noise" else "LGP",
    backend = "laplace",
    laplace_implementation = "tmb",
    laplace_curvature = "observed",
    link = link,
    g_init = init$g_init
  )
  if (isTRUE(learn_noise)) {
    out$fitted_noise_sd <- as.numeric(exp(fitted_log_noise))
  }
  out
}

# ---- exported: ebnm_LGP_generator ----

#' Generate an `ebnm` function for L-GP smoothing
#'
#' @description
#' Returns a function with signature
#' \code{function(x, s, g_init = NULL, fix_g = FALSE, beta_fixed = NULL, fix_params = character(), output = NULL)}
#' that fits an L-GP smoother.
#'
#' This is the recommended public interface when the observation standard
#' errors \code{s} are known and you want an \code{ebnm}-compatible L-GP
#' smoother, for example inside \code{flashier}. If standard errors are unknown
#' and you want to estimate one common noise SD instead, use
#' \code{\link{eb_smoother}} with \code{family = "lgp"} and \code{s = NULL}.
#'
#' The fitted latent linear predictor is
#' \deqn{\eta = B U + X \beta,}
#' where \code{U} are local-basis coefficients (random effects) and
#' \code{beta} are global polynomial coefficients. The single L-GP scale parameter
#' \code{theta} controls smoothing through the prior precision \eqn{\exp(\theta) P}
#' on \code{U}.
#'
#' @details
#' For \code{link = "identity"} (the default), \code{backend = "auto"} resolves
#' to \code{"exact"}, which performs exact Gaussian marginal-likelihood
#' optimization and conditional inference via profiled generalized least squares
#' and Cholesky solves without TMB overhead.
#'
#' For non-identity links, \code{backend = "auto"} resolves to \code{"laplace"}
#' for \code{link = "softplus"} and \code{"laplace_fisher"} for
#' \code{link = "log"}. Posterior moments for \code{"log"} use log-normal
#' moment formulas; posterior moments for \code{"softplus"} use deterministic
#' Gauss-Hermite quadrature matched to \code{posterior_sampler()}.
#'
#' Global polynomial coefficients \code{beta} are estimated by empirical Bayes
#' (marginal likelihood maximization) unless \code{beta_fixed} or
#' \code{fix_params = "beta"} is supplied.
#'
#' @param LGP_setup A list returned by \code{\link{LGP_setup}}.
#' @param link One of \code{"identity"}, \code{"softplus"}, or \code{"log"}.
#'   Overrides \code{LGP_setup$link_id} when present.
#' @param backend Backend choice: \code{"auto"}, \code{"exact"}, \code{"laplace"},
#'   or \code{"laplace_fisher"}.
#' @param dll Compiled TMB DLL name (default \code{"EBSmoothr"}).
#'
#' @return A function returning an object of class \code{c("list", "ebnm")}.
#'
#' @examples
#' set.seed(1)
#' t <- seq(0, 1, length.out = 50)
#' x <- sin(2 * pi * t) + rnorm(length(t), sd = 0.2)
#' setup <- LGP_setup(t, num_knots = 20)
#' ebnm_lgp <- ebnm_LGP_generator(setup)
#' fit <- ebnm_lgp(x, s = rep(0.2, length(t)))
#' fit$fitted_g
#'
#' @export
ebnm_LGP_generator <- function(LGP_setup,
                               link = c("identity", "softplus", "log"),
                               backend = c("auto", "exact", "laplace", "laplace_fisher"),
                               dll = "EBSmoothr") {
  .validate_lgp_setup(LGP_setup)
  link <- match.arg(link)
  backend <- match.arg(backend)
  backend_use <- if (identical(backend, "auto")) {
    if (identical(link, "identity")) "exact" else if (identical(link, "softplus")) "laplace" else "laplace_fisher"
  } else {
    backend
  }
  if (identical(backend_use, "exact") && !identical(link, "identity")) {
    stop("`backend = \"exact\"` for L-GP is only available for `link = \"identity\"`.")
  }
  if (identical(backend_use, "laplace_fisher") && !(identical(link, "softplus") || identical(link, "log"))) {
    stop("`backend = \"laplace_fisher\"` is only available for `link = \"softplus\"` or `link = \"log\"`.")
  }

  link_id_arg <- if (identical(link, "identity")) 0L else if (identical(link, "log")) 1L else 2L
  if (!is.null(LGP_setup$link_id) && as.integer(LGP_setup$link_id) != link_id_arg) {
    warning("`link` overrides `LGP_setup$link_id` (they differ). Using link = '", link, "'.")
  }

  ebnm_gp <- function(x,
                      s,
                      g_init = NULL,
                      fix_g = FALSE,
                      beta_fixed = NULL,
                      fix_params = character(),
                      output = NULL) {
    .validate_lgp_setup(LGP_setup)
    n <- length(x)
    if (nrow(LGP_setup$X) != n || nrow(LGP_setup$B) != n) {
      if (length(s) == 3 && length(x) == 3) return(ebnm::ebnm_flat(x))
      stop("length(x) must match nrow(X) and nrow(B) in LGP_setup.")
    }
    if (anyNA(x) || any(!is.finite(x))) stop("`x` must contain only finite non-NA values.")
    s <- .normalize_known_s(s, n)
    if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
      stop("`fix_g` must be TRUE or FALSE.")
    }

    pX <- ncol(LGP_setup$X)
    fix_params_use <- .normalize_fix_params(
      fix_params = fix_params,
      allowed = c("scale", "beta"),
      fix_g = fix_g,
      fix_g_params = "scale",
      nm = "fix_params"
    )
    if ("scale" %in% fix_params_use && (is.null(g_init) || is.null(g_init$scale))) {
      stop("`fix_params = \"scale\"` requires `g_init$scale`.")
    }
    beta_fixed <- .resolve_fixed_beta_from_fix_params(
      fix_params = fix_params_use,
      beta_fixed = beta_fixed,
      g_init = g_init,
      expected_length = pX
    )

    fit <- if (identical(backend_use, "exact")) {
      .fit_lgp_exact(
        x = x,
        s = s,
        LGP_setup = LGP_setup,
        g_init = g_init,
        fix_g = fix_g,
        beta_fixed = beta_fixed,
        fix_params = fix_params_use,
        learn_noise = FALSE
      )
    } else if (identical(backend_use, "laplace_fisher") || length(fix_params_use) > 0L) {
      .fit_lgp_laplace_r(
        x = x,
        s = s,
        LGP_setup = LGP_setup,
        g_init = g_init,
        fix_g = fix_g,
        beta_fixed = beta_fixed,
        fix_params = fix_params_use,
        link = link,
        learn_noise = FALSE,
        laplace_curvature = if (identical(backend_use, "laplace_fisher")) "fisher" else "observed"
      )
    } else {
      .fit_lgp_laplace_tmb(
        x = x,
        s = s,
        LGP_setup = LGP_setup,
        g_init = g_init,
        fix_g = fix_g,
        beta_fixed = beta_fixed,
        link = link,
        learn_noise = FALSE,
        dll = dll
      )
    }
    structure(fit, class = c("list", "ebnm"))
  }

  ebnm_gp
}
