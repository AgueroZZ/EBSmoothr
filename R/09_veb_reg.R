## Variational Empirical Bayes Linear Regression (veb_reg).
##
## Fits the known-variance normal linear regression model
##   x_i = (Phi %*% theta)_i + eps_i,   eps_i ~ N(0, s_i^2),
##   theta_j ~ iid g in G,
## via exact mean-field variational EM q(theta) = prod_j q_j(theta_j) following
## Kim, Wang, Carbonetto & Stephens (2024, JMLR 25(185): 1-59).
##
## Supported prior families (all with exact closed-form coordinate CAVI E-steps
## and exact closed-form VEB-EM M-steps):
##   - "point_normal"
##   - "normal"
##   - "normal_scale_mixture" (aliases "scale_normal", "ash")
##   - "point_exponential"
##   - "scale_exponential"

.veb_ridge_solve <- function(G, b, ridge = 0.05) {
  k <- length(b)
  if (k == 0L) return(numeric(0))
  d <- diag(G)
  inv_sd <- 1 / sqrt(d)
  Gs <- (G * inv_sd) * rep(inv_sd, each = k)
  diag(Gs) <- diag(Gs) + ridge
  sol <- tryCatch(solve(Gs, inv_sd * b), error = function(e) NULL)
  if (is.null(sol)) {
    ## Singular (e.g. ridge = 0 with collinear columns): this only sets the
    ## starting point, so regularize a little more.
    diag(Gs) <- diag(Gs) + 1e-8
    sol <- tryCatch(solve(Gs, inv_sd * b), error = function(e) rep(0, k))
  }
  as.vector(inv_sd * sol)
}

## Columns whose observed basis mass is not negligible next to their own total
## mass (sum over observed rows of Phi_tj^2 versus sum over all rows). Only these
## set default grids, initial prior scales and ridge starting values: a column
## seen only through tiny basis values (e.g. a B-spline whose support barely
## reaches the observed points) has an absurd single-column estimate b_j / a_j
## that would stretch the grid by orders of magnitude. The test is per column,
## so it is unaffected by the scale of a column or of s; with no missing rows
## every column is informative.
.veb_informative_cols <- function(Phi_obs_act, Phi_act) {
  colSums(Phi_obs_act^2) >= 1e-6 * colSums(Phi_act^2)
}

## Starting point-mass weight from a warm start. VEB-EM cannot leave the
## boundary (and creeps away from it so slowly that the ELBO test stops it), so
## a warm start with (almost) no or all weight on the point mass restarts at 1/2.
.veb_warm_pi0 <- function(pi0_g, k, restart = TRUE) {
  eps <- 0.5 / k
  if (restart && (pi0_g <= eps || pi0_g >= 1 - eps)) 0.5 else min(max(pi0_g, 1e-8), 1 - 1e-8)
}

## Is a warm start on the boundary that .veb_warm_pi0 / .veb_warm_weights move?
.veb_warm_at_boundary <- function(family, g_norm, k) {
  if (is.null(g_norm) || identical(family, "normal")) return(FALSE)
  eps <- 0.5 / k
  if (family %in% c("point_normal", "point_exponential")) {
    if (identical(family, "point_exponential") && !isTRUE(g_norm$has_grid)) return(FALSE)
    return(g_norm$pi0 <= eps || g_norm$pi0 >= 1 - eps)
  }
  if (identical(family, "scale_exponential") && !isTRUE(g_norm$has_grid)) return(FALSE)
  has_atom <- if (identical(family, "normal_scale_mixture")) g_norm$sd_grid[1L] == 0 else TRUE
  w <- g_norm$w
  has_atom && length(w) > 1L && (w[1L] <= eps || sum(w[-1L]) <= eps)
}

## Starting mixture weights from a warm start (point mass first when
## `has_atom`): as .veb_warm_pi0, a point mass with (almost) no weight gets 1/2
## (the rest rescaled), and a null warm start (almost no weight off the point
## mass) restarts from the default weights; then weights are floored at 1e-12.
.veb_warm_weights <- function(w, has_atom, k, restart = TRUE) {
  eps <- 0.5 / k
  L <- length(w)
  if (restart && has_atom && L > 1L) {
    w_rest <- sum(w[-1L])
    if (w_rest <= eps) {
      w <- c(0.5, rep(0.5 / (L - 1L), L - 1L))
    } else if (w[1L] <= eps) {
      w <- c(0.5, 0.5 * w[-1L] / w_rest)
    }
  }
  w <- pmax(w, 1e-12)
  w / sum(w)
}

.veb_is_diagonal_gram <- function(G_act, a_act, tol = 1e-12) {
  if (length(a_act) <= 1L) return(TRUE)
  off <- abs(G_act)
  diag(off) <- 0
  r <- sqrt(a_act)
  denom <- outer(r, r)
  all(off <= tol * denom)
}

.veb_normmix_g <- function(pi, mean, sd) {
  K <- length(pi)
  structure(
    list(pi = as.numeric(pi), mean = rep(as.numeric(mean), length.out = K), sd = as.numeric(sd)),
    class = "normalmix",
    row.names = seq_len(K)
  )
}

.veb_default_sd_grid <- function(z_est, s_tilde, mult = sqrt(2)) {
  lo <- min(s_tilde) / 10
  hi <- max(2 * max(abs(z_est)), 2 * lo)
  n_grid <- ceiling(log(hi / lo) / log(mult)) + 1L
  c(0, lo * mult^(seq_len(n_grid) - 1L))
}

## Exact ELBO change sum_j sum_l Pr_jl log(w_l / w_old_l) of a mixture-weight
## M-step; components that lose all weight (w_l = 0, so Pr_.l = 0) add 0.
.veb_weight_adj <- function(Pr, w, w_old) {
  pos <- w > 0
  sum(Pr[, pos, drop = FALSE] %*% log(w[pos] / w_old[pos]))
}

## Validate and canonicalize a "normalmix" object regardless of component order
.veb_normalize_normmix_g <- function(g, family, fix_g = FALSE) {
  if (!inherits(g, "normalmix")) {
    stop("For ", family, ", `g_init` must be of class \"normalmix\".", call. = FALSE)
  }
  w <- as.numeric(g$pi)
  L <- length(w)
  if (L < 1L || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
    stop("`g_init$pi` must be a non-empty vector of non-negative weights with positive sum.", call. = FALSE)
  }
  mn <- rep(as.numeric(g$mean), length.out = L)
  sd <- rep(as.numeric(g$sd), length.out = L)
  if (any(!is.finite(mn)) || any(!is.finite(sd)) || any(sd < 0)) {
    stop("`g_init` must have finite `mean` and finite non-negative `sd`.", call. = FALSE)
  }
  if (length(unique(mn[w > 0])) > 1L) {
    stop("`g_init` must have one common prior mode across active components.", call. = FALSE)
  }
  w <- w / sum(w)
  md <- mn[which(w > 0)[1L]]
  w0 <- sum(w[sd == 0])
  pos <- which(sd > 0)
  if (length(pos) > 0L) {
    ord <- order(sd[pos])
    pos_sd <- sd[pos[ord]]
    w_pos <- w[pos[ord]]
    if (anyDuplicated(pos_sd)) {
      usd <- unique(pos_sd)
      w_pos <- vapply(usd, function(val) sum(w_pos[pos_sd == val]), numeric(1))
      pos_sd <- usd
    }
  } else {
    pos_sd <- numeric(0)
    w_pos <- numeric(0)
  }

  ## Parametric families (point_normal, normal) read their slab from the
  ## components that carry weight; zero-weight components are ignored.
  sd_act <- unique(pos_sd[w_pos > 0])
  if (identical(family, "normal")) {
    if (fix_g && ((w0 > 0 && length(sd_act) > 0L) || length(sd_act) > 1L)) {
      stop("For `prior_family = \"normal\"` with `fix_g = TRUE`, `g_init` must have a single normal (or point-mass) component.", call. = FALSE)
    }
  } else if (identical(family, "point_normal")) {
    if (length(sd_act) > 1L) {
      stop("For `prior_family = \"point_normal\"`, `g_init` must have at most one positive `sd` with positive weight.", call. = FALSE)
    }
  }

  has_zero <- (w0 > 0) || any(sd == 0)
  sd_grid <- if (has_zero) c(0, pos_sd) else pos_sd
  w_grid <- if (has_zero) c(w0, w_pos) else w_pos
  list(
    pi0 = w0,
    sigma2 = if (length(sd_act) > 0L) max(sd_act)^2 else 0,
    sd_grid = sd_grid,
    w = w_grid,
    mode = md,
    canon_g = .veb_normmix_g(w_grid, md, sd_grid)
  )
}

## Validate and canonicalize a "gammamix" with shape = 1 into (scale[1] = 0, scale[-1] > 0)
.veb_normalize_expmix_g <- function(g) {
  if (!inherits(g, "gammamix") || any(g$shape != 1)) {
    stop("`g_init` must be a \"gammamix\" with all shapes equal to 1.", call. = FALSE)
  }
  w <- as.numeric(g$pi)
  L <- length(w)
  if (L < 1L || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
    stop("`g_init$pi` must be a non-empty vector of non-negative weights with positive sum.", call. = FALSE)
  }
  sc <- rep(as.numeric(g$scale), length.out = L)
  sh <- if (is.null(g$shift)) rep(0, L) else rep(as.numeric(g$shift), length.out = L)
  if (any(!is.finite(sh)) || length(unique(sh[w > 0])) > 1L || any(!is.finite(sc)) || any(sc < 0)) {
    stop("`g_init` must have one common finite shift and finite non-negative scales.", call. = FALSE)
  }
  w <- w / sum(w)
  md <- sh[which(w > 0)[1L]]
  w0 <- sum(w[sc == 0])
  pos <- which(sc > 0)
  if (length(pos) == 0L) {
    ## Point mass only: `grid = 1` is a placeholder (has_grid = FALSE), never a
    ## starting grid or scale.
    return(list(pi0 = 1, w = c(1, 0), grid = 1, mode = md, has_grid = FALSE))
  }
  ord <- order(sc[pos])
  grid_u <- sc[pos[ord]]
  w_pos <- w[pos[ord]]
  if (anyDuplicated(grid_u)) {
    ug <- unique(grid_u)
    w_pos <- vapply(ug, function(val) sum(w_pos[grid_u == val]), numeric(1))
    grid_u <- ug
  }
  list(pi0 = w0, w = c(w0, w_pos), grid = grid_u, mode = md, has_grid = TRUE)
}

## Starting exponential scale from a normalized gammamix: its single scale, or
## the mean scale of its exponential components (the geometric grid mean when
## they carry no weight).
.veb_expmix_tau_init <- function(g_norm) {
  grid <- g_norm$grid
  if (length(grid) == 1L) return(grid)
  w_pos <- g_norm$w[-1L]
  if (sum(w_pos) > 0) sum(w_pos * grid) / sum(w_pos) else exp(mean(log(grid)))
}

## Validate the numeric controls of veb_reg() / veb_reg_generator().
.veb_check_controls <- function(maxiter, tol, ridge) {
  if (!is.numeric(maxiter) || length(maxiter) != 1L || !is.finite(maxiter) || maxiter < 1) {
    stop("`maxiter` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("`tol` must be a finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) {
    stop("`ridge` must be a finite non-negative number.", call. = FALSE)
  }
  invisible(TRUE)
}

## Number of estimated prior parameters (the logLik `df`, as in ebnm).
.veb_df <- function(family, g, scale, fix_g) {
  if (fix_g) return(0L)
  sc_fixed <- !identical(scale, "estimate")
  df <- switch(family,
    point_normal = 2L - sc_fixed,
    normal = 1L - sc_fixed,
    point_exponential = 2L - sc_fixed,
    normal_scale_mixture = length(g$pi) - 1L,
    scale_exponential = length(g$pi) - 1L)
  as.integer(df)
}

## Answer to flashier's sign probe (flashier:::test.ebnm.fn calls the ebnm_fn
## on x = c(-10, 0, 10), s = 1 and reads the signs of the posterior means) for
## a structured solver whose data have another length: a stand-in 1-D fit
## with the same sign constraint, so that flashier's default initialization
## respects it. NULL when `x` is not the probe.
.veb_sign_probe <- function(x, s, output, nonneg) {
  if (length(x) != 3L || !isTRUE(all.equal(as.numeric(x), c(-10, 0, 10))) ||
      !(length(s) %in% c(1L, 3L)) || !isTRUE(all(s == 1))) {
    return(NULL)
  }
  out <- if (is.null(output)) ebnm::ebnm_output_default() else output
  if (nonneg) {
    ebnm::ebnm_point_exponential(x, s = s, output = out)
  } else {
    ebnm::ebnm_point_normal(x, s = s, output = out)
  }
}

## Validate `scale` for a prior family (not used when fix_g = TRUE).
.veb_check_scale <- function(family, scale) {
  if (identical(scale, "estimate")) return(invisible(TRUE))
  if (family %in% c("point_normal", "normal", "point_exponential")) {
    if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
      stop("For ", family, ", `scale` must be \"estimate\" or a positive scalar.", call. = FALSE)
    }
  } else if (identical(family, "normal_scale_mixture")) {
    if (!is.numeric(scale) || length(scale) < 1L || any(!is.finite(scale)) ||
        any(scale < 0) || all(scale == 0)) {
      stop("`scale` must be \"estimate\" or a numeric vector of non-negative scales (at least one > 0).", call. = FALSE)
    }
  } else if (!is.numeric(scale) || length(scale) < 1L || any(!is.finite(scale)) ||
             any(scale <= 0)) {
    stop("For scale_exponential, `scale` must be \"estimate\" or a vector of positive scales.", call. = FALSE)
  }
  invisible(TRUE)
}

## Prior returned when no design column is observed (fix_g = FALSE). The
## marginal likelihood then does not depend on g, so every member of the family
## maximizes it and VEB-EM never leaves its starting point: return g_init's
## weights and scales re-centred at `md` when g_init is given, else the null
## prior (point mass at `md`). A fixed `scale` is always honoured; for
## "normal" it determines g completely, N(md, scale^2).
.veb_degenerate_g <- function(family, md, scale, g_norm) {
  sc_fixed <- !identical(scale, "estimate")
  if (identical(family, "normal")) {
    sd1 <- if (sc_fixed) as.numeric(scale) else if (!is.null(g_norm)) sqrt(g_norm$sigma2) else 0
    return(.veb_normmix_g(1, md, sd1))
  }
  if (identical(family, "point_normal")) {
    sd1 <- if (sc_fixed) {
      as.numeric(scale)
    } else if (!is.null(g_norm) && g_norm$sigma2 > 0) {
      sqrt(g_norm$sigma2)
    } else 1
    pi0 <- if (!is.null(g_norm)) g_norm$pi0 else 1
    return(.veb_normmix_g(c(pi0, 1 - pi0), md, c(0, sd1)))
  }
  if (identical(family, "normal_scale_mixture")) {
    if (sc_fixed) {
      grid <- sort(unique(c(0, as.numeric(scale))))
      return(.veb_normmix_g(c(1, rep(0, length(grid) - 1L)), md, grid))
    }
    if (!is.null(g_norm)) return(.veb_normmix_g(g_norm$w, md, g_norm$sd_grid))
    return(.veb_normmix_g(1, md, 0))
  }
  has_g <- !is.null(g_norm) && isTRUE(g_norm$has_grid)
  if (identical(family, "point_exponential")) {
    tau <- if (sc_fixed) as.numeric(scale) else if (has_g) .veb_expmix_tau_init(g_norm) else 1
    pi0 <- if (has_g) g_norm$pi0 else 1
    return(.expmix_g(c(pi0, 1 - pi0), tau, md))
  }
  ## scale_exponential
  if (sc_fixed) {
    grid <- sort(unique(as.numeric(scale)))
    return(.expmix_g(c(1, rep(0, length(grid))), grid, md))
  }
  if (has_g) return(.expmix_g(g_norm$w, g_norm$grid, md))
  ## No data and no grid: the point mass alone (no invented exponential scale).
  .expmix_g(1, numeric(0), md)
}

## Starting prior for the one-dimensional solver on an orthogonal design
## (fix_g = FALSE). The prior mode is always `md` there, and g_init supplies
## only starting weights and scales, as in the iterative path; so g_init is
## re-centred at `md` and made consistent with a fixed `scale`, or dropped
## (NULL) when it carries no usable start or a fixed grid replaces its grid.
.veb_diag_g_init <- function(family, g_norm, md, scale, k, restart = TRUE) {
  if (is.null(g_norm)) return(NULL)
  sc_fixed <- !identical(scale, "estimate")
  warm_null <- restart && g_norm$pi0 >= 1 - 0.5 / k
  if (identical(family, "point_normal")) {
    if (warm_null && !sc_fixed) return(NULL)
    sd1 <- if (sc_fixed) as.numeric(scale) else if (g_norm$sigma2 > 0) sqrt(g_norm$sigma2) else return(NULL)
    pi0 <- .veb_warm_pi0(g_norm$pi0, k, restart)
    return(.veb_normmix_g(c(pi0, 1 - pi0), md, c(0, sd1)))
  }
  if (identical(family, "normal")) {
    if (sc_fixed || g_norm$sigma2 <= 0) return(NULL)
    return(.veb_normmix_g(1, md, sqrt(g_norm$sigma2)))
  }
  if (identical(family, "normal_scale_mixture")) {
    if (sc_fixed) return(NULL)
    return(.veb_normmix_g(.veb_warm_weights(g_norm$w, g_norm$sd_grid[1L] == 0, k, restart), md,
                          g_norm$sd_grid))
  }
  if (!isTRUE(g_norm$has_grid)) return(NULL)
  if (identical(family, "point_exponential")) {
    if (warm_null && !sc_fixed) return(NULL)
    tau <- if (sc_fixed) as.numeric(scale) else .veb_expmix_tau_init(g_norm)
    pi0 <- .veb_warm_pi0(g_norm$pi0, k, restart)
    return(.expmix_g(c(pi0, 1 - pi0), tau, md))
  }
  if (sc_fixed) return(NULL)
  .expmix_g(.veb_warm_weights(g_norm$w, TRUE, k, restart), g_norm$grid, md)
}

## Exact prior moments, sign support, and lfsr for unobserved coordinates (q_j^* = g)
.veb_prior_summary <- function(g) {
  if (inherits(g, "normalmix")) {
    w <- as.numeric(g$pi); w <- w / sum(w); L <- length(w)
    m <- rep(as.numeric(g$mean), length.out = L)
    s <- rep(as.numeric(g$sd), length.out = L)
    mu <- sum(w * m)
    v <- sum(w * (s^2 + (m - mu)^2))
    p_neg <- sum(w[s == 0 & m < 0]) +
      if (any(s > 0)) sum(w[s > 0] * stats::pnorm(0, mean = m[s > 0], sd = s[s > 0])) else 0
    p_pos <- sum(w[s == 0 & m > 0]) +
      if (any(s > 0)) sum(w[s > 0] * stats::pnorm(0, mean = m[s > 0], sd = s[s > 0], lower.tail = FALSE)) else 0
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(s[w > 0] == 0 & m[w > 0] >= 0)
    np <- all(s[w > 0] == 0 & m[w > 0] <= 0)
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = np))
  }
  if (inherits(g, "gammamix")) {
    w <- as.numeric(g$pi); w <- w / sum(w); L <- length(w)
    sh <- if (is.null(g$shift)) rep(0, L) else rep(as.numeric(g$shift), length.out = L)
    sc <- rep(as.numeric(g$scale), length.out = L)
    a <- rep(as.numeric(g$shape), length.out = L)
    cm <- sh + a * sc; cv <- a * (sc^2)
    mu <- sum(w * cm)
    v <- sum(w * (cv + (cm - mu)^2))
    p_neg <- 0; p_pos <- 0
    for (l in seq_len(L)) {
      if (w[l] == 0) next
      if (sc[l] == 0) {
        if (sh[l] < 0) p_neg <- p_neg + w[l]
        if (sh[l] > 0) p_pos <- p_pos + w[l]
      } else if (sh[l] >= 0) {
        p_pos <- p_pos + w[l]
      } else {
        p_neg <- p_neg + w[l] * stats::pgamma(-sh[l], shape = a[l], scale = sc[l])
        p_pos <- p_pos + w[l] * stats::pgamma(-sh[l], shape = a[l], scale = sc[l], lower.tail = FALSE)
      }
    }
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(sh[w > 0] >= 0) && all(sc[w > 0] >= 0)
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = FALSE))
  }
  stop("Unsupported fitted prior class: ", paste(class(g), collapse = "/"), call. = FALSE)
}

## Sample `nsamp x m` iid draws directly from a fitted 1-D prior `g`
.veb_sample_prior <- function(g, nsamp, m) {
  N <- nsamp * m
  if (N == 0L) return(matrix(0, nsamp, m))
  if (inherits(g, "normalmix")) {
    w <- pmax(as.numeric(g$pi), 0); w <- w / sum(w); L <- length(w)
    mn <- rep(as.numeric(g$mean), length.out = L)
    sd <- rep(as.numeric(g$sd), length.out = L)
    cj <- sample.int(L, N, replace = TRUE, prob = w)
    vals <- mn[cj]
    nz <- which(sd[cj] > 0)
    if (length(nz)) vals[nz] <- vals[nz] + sd[cj[nz]] * stats::rnorm(length(nz))
    return(matrix(vals, nsamp, m))
  }
  if (inherits(g, "gammamix")) {
    w <- pmax(as.numeric(g$pi), 0); w <- w / sum(w); L <- length(w)
    sh <- if (is.null(g$shift)) rep(0, L) else rep(as.numeric(g$shift), length.out = L)
    sc <- rep(as.numeric(g$scale), length.out = L)
    a <- rep(as.numeric(g$shape), length.out = L)
    cj <- sample.int(L, N, replace = TRUE, prob = w)
    vals <- sh[cj]
    nz <- which(sc[cj] > 0)
    if (length(nz)) {
      vals[nz] <- vals[nz] + stats::rgamma(length(nz), shape = a[cj[nz]], scale = sc[cj[nz]])
    }
    return(matrix(vals, nsamp, m))
  }
  stop("Unsupported fitted prior class: ", paste(class(g), collapse = "/"), call. = FALSE)
}

## Signed normal-mixture lfsr from posterior component weights & parameters
.veb_normmix_lfsr <- function(Phi_resp, Z_mat, V_mat, sd_grid, mode = 0) {
  k <- nrow(Phi_resp); L <- length(sd_grid)
  p_neg <- numeric(k); p_pos <- numeric(k)
  for (l in seq_len(L)) {
    w_l <- Phi_resp[, l]
    if (sd_grid[l] == 0) {
      if (mode < 0) p_neg <- p_neg + w_l
      if (mode > 0) p_pos <- p_pos + w_l
    } else {
      m_jl <- mode + Z_mat[, l]
      v_jl <- V_mat[, l]
      pos_v <- v_jl > 0
      if (any(pos_v)) {
        s_jl <- sqrt(v_jl[pos_v])
        p_neg[pos_v] <- p_neg[pos_v] + w_l[pos_v] * stats::pnorm(0, mean = m_jl[pos_v], sd = s_jl)
        p_pos[pos_v] <- p_pos[pos_v] + w_l[pos_v] * stats::pnorm(0, mean = m_jl[pos_v], sd = s_jl, lower.tail = FALSE)
      }
      if (any(!pos_v)) {
        zv <- !pos_v
        p_neg[zv] <- p_neg[zv] + w_l[zv] * as.numeric(m_jl[zv] < 0)
        p_pos[zv] <- p_pos[zv] + w_l[zv] * as.numeric(m_jl[zv] > 0)
      }
    }
  }
  pmin(pmax(1 - pmax(p_neg, p_pos), 0), 1)
}

## Exact coordinate-level lfsr for point/scale-exponential variational posterior.
## Under component l, theta - mode = s Z with Z ~ N(-t, 1) truncated to
## [0, Inf), so for mode < 0 and c = -mode / s
##   P(theta > 0 | l) = (1 - Phi(t + c)) / (1 - Phi(t)).
## For t >= 5 the log of this ratio is written through log Mills ratios,
##   log R(t + c) - log R(t) - c (t + c / 2),
## because log(1 - Phi(t)) ~ -t^2 / 2 there and the plain difference of the two
## log tail probabilities cancels catastrophically (e.g. an almost
## uninformative coordinate, s >> scale, where t is huge and c tiny).
.veb_expmix_lfsr <- function(Phi_resp, z_last, s_tilde, grid, mode = 0) {
  k <- nrow(Phi_resp)
  if (mode == 0) return(pmin(pmax(Phi_resp[, 1L], 0), 1))
  if (mode > 0) return(rep(0, k))
  s_tilde <- rep_len(s_tilde, k)
  z_last <- rep_len(z_last, k)
  c_cut <- (-mode) / s_tilde
  p_pos <- numeric(k)
  p_neg <- pmin(pmax(Phi_resp[, 1L], 0), 1)
  for (l in seq_along(grid)) {
    w_l <- Phi_resp[, l + 1L]
    tj <- s_tilde / grid[l] - z_last / s_tilde
    lr <- numeric(k)
    big <- tj >= 5
    if (any(!big)) {
      lr[!big] <- stats::pnorm(tj[!big] + c_cut[!big], lower.tail = FALSE, log.p = TRUE) -
        stats::pnorm(tj[!big], lower.tail = FALSE, log.p = TRUE)
    }
    if (any(big)) {
      tb <- tj[big]
      cb <- c_cut[big]
      lr[big] <- .expmix_trunc_moments(tb + cb)$log_R - .expmix_trunc_moments(tb)$log_R -
        cb * (tb + 0.5 * cb)
    }
    lr <- pmin(lr, 0)
    p_pos <- p_pos + w_l * exp(lr)
    p_neg <- p_neg + w_l * (-expm1(lr))
  }
  pmin(pmax(pmin(p_pos, p_neg), 0), 1)
}

## A coefficient's distribution as a normal mixture for the curve lfsr: weights
## `w`, means `mode + m` and variances `v` (v = 0 with m = 0 is the point mass at
## the mode). Exponential-family distributions are represented by their point
## mass plus one normal with the mean and variance of the continuous part.
.veb_exp_comp2 <- function(atom, mean_r, var_r) {
  atom <- pmin(pmax(atom, 0), 1)
  list(w = cbind(atom, 1 - atom), m = cbind(0, mean_r), v = cbind(0, pmax(var_r, 0)))
}

.veb_prior_components <- function(g) {
  if (inherits(g, "normalmix")) {
    gn <- .veb_normalize_normmix_g(g, "normal_scale_mixture", FALSE)
    return(list(w = gn$w, m = rep(0, length(gn$w)), v = gn$sd_grid^2))
  }
  gn <- .veb_normalize_expmix_g(g)
  w_r <- if (isTRUE(gn$has_grid)) sum(gn$w[-1L]) else 0
  if (w_r <= 0) return(list(w = 1, m = 0, v = 0))
  w_p <- gn$w[-1L]
  m_r <- sum(w_p * gn$grid) / w_r
  v_r <- sum(w_p * (gn$grid^2 + (gn$grid - m_r)^2)) / w_r
  list(w = c(gn$w[1L], w_r), m = c(0, m_r), v = c(0, v_r))
}

## Rows of a component matrix list (w, m, v) as per-coefficient lists.
.veb_comp_rows <- function(comp, k) {
  if (is.null(comp)) return(rep(list(list(w = 1, m = 0, v = 0)), k))
  lapply(seq_len(k), function(j) list(w = comp$w[j, ], m = comp$m[j, ], v = comp$v[j, ]))
}

## Point mass at the mode plus one moment-matched normal for the rest.
.veb_collapse_comp <- function(z) {
  atom <- z$v == 0 & z$m == 0
  a <- sum(z$w[atom])
  w_r <- sum(z$w[!atom])
  if (w_r <= 0) return(list(w = a, m = 0, v = 0))
  m_r <- sum(z$w[!atom] * z$m[!atom]) / w_r
  v_r <- sum(z$w[!atom] * (z$v[!atom] + (z$m[!atom] - m_r)^2)) / w_r
  if (a > 0) list(w = c(a, w_r), m = c(0, m_r), v = c(0, v_r)) else list(w = w_r, m = m_r, v = v_r)
}

## Reduce a coefficient's normal mixture (w, m, v) to at most `b` components:
## the point mass at the mode (if any) stays exact, and neighbouring continuous
## components (ordered by mean) are merged by moment matching, lightest pair
## first.
.veb_reduce_comp <- function(z, b) {
  atom <- z$v == 0 & z$m == 0
  a <- sum(z$w[atom])
  w <- z$w[!atom]; m <- z$m[!atom]; v <- z$v[!atom]
  n_max <- max(b - (a > 0), 1L)
  if (length(w) > n_max) {
    o <- order(m, v)
    w <- w[o]; m <- m[o]; v <- v[o]
    while (length(w) > n_max) {
      i <- which.min(w[-1L] + w[-length(w)])
      j <- i + 1L
      ww <- w[i] + w[j]
      mm <- (w[i] * m[i] + w[j] * m[j]) / ww
      vv <- (w[i] * (v[i] + (m[i] - mm)^2) + w[j] * (v[j] + (m[j] - mm)^2)) / ww
      w <- c(w[seq_len(i - 1L)], ww, w[-seq_len(j)])
      m <- c(m[seq_len(i - 1L)], mm, m[-seq_len(j)])
      v <- c(v[seq_len(i - 1L)], vv, v[-seq_len(j)])
    }
  }
  if (a > 0) list(w = c(a, w), m = c(0, m), v = c(0, v)) else list(w = w, m = m, v = v)
}

## Drop mixture components with negligible weight (they cannot move the sign
## probabilities by more than their weight) and renormalize.
.veb_prune_comp <- function(z, tol = 1e-12) {
  keep <- z$w > tol * max(z$w)
  list(w = z$w[keep] / sum(z$w[keep]), m = z$m[keep], v = z$v[keep])
}

## All component combinations of the coefficients' mixtures `zs`: combination
## weights and the per-coefficient component means and variances (ncomb x k).
.veb_enum_comb <- function(zs) {
  L <- vapply(zs, function(z) length(z$w), integer(1))
  idx <- as.matrix(expand.grid(lapply(L, seq_len)))
  k <- length(zs)
  W <- rep(1, nrow(idx))
  M <- V <- matrix(0, nrow(idx), k)
  for (j in seq_len(k)) {
    W <- W * zs[[j]]$w[idx[, j]]
    M[, j] <- zs[[j]]$m[idx[, j]]
    V[, j] <- zs[[j]]$v[idx[, j]]
  }
  list(w = W, M = M, V = V)
}

## P(l = 0) + min(P(l > 0), P(l < 0)) for each column of `Mu` / `Var`
## (combinations x rows): l is a mixture with weights `wc` of normals (or point
## masses where Var = 0).
.veb_sign_probs <- function(wc, Mu, Var) {
  sdv <- sqrt(Var)
  det <- sdv == 0
  z <- Mu / ifelse(det, 1, sdv)
  pp <- ifelse(det, Mu > 0, stats::pnorm(z))
  pn <- ifelse(det, Mu < 0, stats::pnorm(-z))
  p_zero <- colSums(wc * (det & Mu == 0))
  pmin(pmax(p_zero + pmin(colSums(wc * pp), colSums(wc * pn)), 0), 1)
}

## lfsr of l = base + sum_j c_j theta_j when the coefficients are too many to
## enumerate: each theta_j is collapsed to its point mass plus one
## moment-matched normal; the coefficients with the largest variance
## contributions are enumerated exactly, and the others are folded into one
## term that keeps their joint point mass (all at the mode) exact and
## moment-matches the rest by a normal.
.veb_lincomb_lfsr_large <- function(cvec, base, zs, max_comb) {
  k <- length(zs)
  sc <- lapply(seq_len(k), function(j) {
    z <- .veb_collapse_comp(zs[[j]])
    list(w = z$w, m = cvec[j] * z$m, v = (cvec[j]^2) * z$v)
  })
  mean_j <- vapply(sc, function(z) sum(z$w * z$m), numeric(1))
  var_j <- vapply(seq_len(k), function(j) {
    z <- sc[[j]]
    sum(z$w * (z$v + (z$m - mean_j[j])^2))
  }, numeric(1))
  n_top <- max(0L, floor(log2(max_comb)) - 1L)
  top <- order(var_j, decreasing = TRUE)[seq_len(min(k, n_top))]
  rest <- setdiff(seq_len(k), top)
  terms <- sc[top]
  if (length(rest)) {
    a <- vapply(sc[rest], function(z) sum(z$w[z$v == 0 & z$m == 0]), numeric(1))
    log_P0 <- sum(log(a))
    P0 <- exp(log_P0)
    q <- -expm1(log_P0)
    m_sum <- sum(mean_j[rest])
    super <- if (q <= 0) {
      list(w = 1, m = 0, v = 0)
    } else {
      m_r <- m_sum / q
      v_r <- max(sum(var_j[rest]) / q - (m_sum^2) * P0 / q^2, 0)
      if (P0 > 0) list(w = c(P0, q), m = c(0, m_r), v = c(0, v_r)) else list(w = 1, m = m_r, v = v_r)
    }
    terms <- c(terms, list(super))
  }
  en <- .veb_enum_comb(terms)
  .veb_sign_probs(en$w, matrix(base + rowSums(en$M), ncol = 1L), matrix(rowSums(en$V), ncol = 1L))
}

## Curve-level lfsr of l_i = sum_j Phi_ij theta_j under the factorized
## variational posterior q(theta) = prod_j q_j(theta_j) (`comps`: one normal
## mixture per coefficient, see .veb_exp_comp2). Exact for rows with one
## non-zero entry, for same-signed rows under a sign-constrained prior, and for
## the normal families whenever a row has at most `max_comb` combinations of
## posterior components. Otherwise each coefficient's mixture is reduced
## (point mass exact, neighbouring components merged by moment matching), and
## rows with more non-zero entries than can be enumerated use
## .veb_lincomb_lfsr_large(). Rows sharing their non-zero pattern (e.g. the
## rows of a B-spline basis between two knots) are computed together.
.veb_curve_lfsr <- function(Phi, mode, comps, lfsr_coef, prior_nonneg = FALSE,
                            prior_nonpos = FALSE, max_comb = 4096L) {
  T_n <- nrow(Phi)
  out <- rep(1, T_n)
  nzm <- Phi != 0
  k_row <- rowSums(nzm)
  one <- which(k_row == 1L)
  if (length(one)) {
    out[one] <- lfsr_coef[max.col(nzm[one, , drop = FALSE], ties.method = "first")]
  }
  multi <- which(k_row >= 2L)
  if (!length(multi)) return(out)
  if (prior_nonneg || prior_nonpos) {
    Pm <- Phi[multi, , drop = FALSE]
    same <- multi[rowSums(Pm > 0) == k_row[multi] | rowSums(Pm < 0) == k_row[multi]]
    for (i in same) {
      nz <- which(nzm[i, ])
      out[i] <- if (anyNA(lfsr_coef[nz])) NA_real_ else prod(pmin(pmax(lfsr_coef[nz], 0), 1))
    }
    multi <- setdiff(multi, same)
    if (!length(multi)) return(out)
  }
  comps <- lapply(comps, .veb_prune_comp)
  key <- vapply(multi, function(i) paste(which(nzm[i, ]), collapse = ","), character(1))
  for (rows in split(multi, key)) {
    nz <- which(nzm[rows[1L], ])
    k <- length(nz)
    C <- Phi[rows, nz, drop = FALSE]
    base <- mode * rowSums(C)
    zs <- comps[nz]
    L <- vapply(zs, function(z) length(z$w), integer(1))
    if (all(L == 1L)) {
      ## One normal (or point) per coefficient, e.g. the "normal" family.
      m_j <- vapply(zs, function(z) z$m, numeric(1))
      v_j <- vapply(zs, function(z) z$v, numeric(1))
      out[rows] <- .veb_sign_probs(1, matrix(base + as.vector(C %*% m_j), nrow = 1L),
                                   matrix(as.vector((C^2) %*% v_j), nrow = 1L))
      next
    }
    if (prod(L) > max_comb) {
      b <- max(2L, floor(max_comb^(1 / k) + 1e-9))
      zs <- lapply(zs, .veb_reduce_comp, b = b)
      L <- vapply(zs, function(z) length(z$w), integer(1))
    }
    if (prod(L) <= max_comb) {
      en <- .veb_enum_comb(zs)
      n_c <- length(en$w)
      chunk <- max(1L, floor(2e6 / n_c))
      for (ch in split(seq_along(rows), ceiling(seq_along(rows) / chunk))) {
        Cc <- C[ch, , drop = FALSE]
        Mu <- en$M %*% t(Cc) + rep(base[ch], each = n_c)
        Var <- en$V %*% t(Cc^2)
        out[rows[ch]] <- .veb_sign_probs(en$w, Mu, Var)
      }
    } else {
      for (ii in seq_along(rows)) {
        out[rows[ii]] <- .veb_lincomb_lfsr_large(C[ii, ], base[ii], zs, max_comb)
      }
    }
  }
  out
}

## Exact Variational EM for normal, point_normal, and normal_scale_mixture
.veb_fit_normal_family <- function(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                                   c0, ll_mode, family, mode, scale, g_init, g_norm,
                                   fix_g, is_diag, init, ridge, maxiter, tol, need_sampler,
                                   inf_j = NULL, warm_restart = TRUE) {
  k <- length(a_act)
  s_tilde <- 1 / sqrt(a_act)
  s2_tilde <- 1 / a_act
  mu0 <- if (fix_g && is_diag) rep(0, k) else if (init == "ridge") .veb_ridge_solve(G_act, b_act, ridge) else rep(0, k)
  if (is.null(inf_j)) inf_j <- rep(TRUE, k)
  mu0[!inf_j] <- 0
  sigma2_min <- 1e-16 * min(s2_tilde)
  eff_maxiter <- if (fix_g && is_diag) 1L else maxiter
  conv <- fix_g && is_diag

  if (family %in% c("point_normal", "normal")) {
    is_pn <- identical(family, "point_normal")
    scale_fixed <- !identical(scale, "estimate")
    if (fix_g) {
      pi0 <- g_norm$pi0
      sigma2 <- g_norm$sigma2
      if (pi0 >= 1 || sigma2 <= 0) {
        return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                    g = g_init, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                    sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
      }
    } else {
      ## A null warm start (point mass with (almost) all weight) carries no
      ## usable slab: its scale is the EM-shrunken one, so start afresh.
      warm_null <- warm_restart && is_pn && !is.null(g_norm) && g_norm$pi0 >= 1 - 0.5 / k
      pi0 <- if (!is_pn) 0 else if (!is.null(g_norm)) .veb_warm_pi0(g_norm$pi0, k, warm_restart) else 0.5
      if (scale_fixed) {
        if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
          stop("For ", family, ", `scale` must be \"estimate\" or a positive scalar.", call. = FALSE)
        }
        sigma2 <- as.numeric(scale)^2
      } else if (!is.null(g_norm) && g_norm$sigma2 > 0 && !warm_null) {
        sigma2 <- g_norm$sigma2
      } else {
        sigma2 <- max(mean(mu0[inf_j]^2), mean((b_act[inf_j] / a_act[inf_j])^2),
                      mean(s2_tilde[inf_j]))
      }
    }

    estep_pn <- function(mu_v, pi0_v, sig2_v, ord_j = seq_len(k)) {
      r_g <- b_act - as.vector(G_act %*% mu_v)
      va_v <- numeric(k); p1_v <- numeric(k)
      m1_v <- numeric(k); v1_v <- numeric(k); nkl_v <- numeric(k)
      for (j in ord_j) {
        mu_old <- mu_v[j]; z_j <- mu_old + r_g[j] / a_act[j]; v_j <- s2_tilde[j]
        tot_v <- v_j + sig2_v
        ll1 <- -0.5 * (log(2 * pi * tot_v) + (z_j^2) / tot_v)
        if (is_pn) {
          ll0 <- -0.5 * (log(2 * pi * v_j) + (z_j^2) / v_j)
          lw0 <- if (pi0_v > 0) log(pi0_v) + ll0 else -Inf
          lw1 <- if (pi0_v < 1) log1p(-pi0_v) + ll1 else -Inf
          mx <- max(lw0, lw1); logm <- mx + log(exp(lw0 - mx) + exp(lw1 - mx))
          p1 <- exp(lw1 - logm)
        } else {
          logm <- ll1; p1 <- 1
        }
        shrk <- sig2_v / tot_v
        m_c <- shrk * z_j; v_c <- shrk * v_j
        pm_j <- p1 * m_c
        pv_j <- p1 * (v_c + (1 - p1) * (m_c^2))
        ## Cancellation-free (z_j - pm_j)^2: note z_j - m_c = (v_j / tot_v) * z_j
        dz_j <- (1 - p1) * z_j + p1 * (v_j / tot_v) * z_j
        nkl_v[j] <- logm + 0.5 * (log(2 * pi * v_j) + (dz_j^2 + pv_j) / v_j)
        if (pm_j != mu_old) {
          r_g <- r_g - G_act[, j] * (pm_j - mu_old)
          mu_v[j] <- pm_j
        }
        va_v[j] <- pv_j; p1_v[j] <- p1; m1_v[j] <- m_c; v1_v[j] <- v_c
      }
      fit_obs <- as.vector(Phi_obs_act %*% mu_v)
      bnd <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
      list(mu = mu_v, va = va_v, p1 = p1_v, m1 = m1_v, v1 = v1_v, neg_kl = nkl_v, bound = bnd)
    }

    mu_act <- mu0
    trace <- numeric(0)
    g_changed <- FALSE
    st <- NULL

    for (it in seq_len(eff_maxiter)) {
      mu_prev <- mu_act
      ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
      st <- estep_pn(mu_act, pi0, sigma2, ord_j)
      mu_act <- st$mu
      bound <- st$bound
      g_changed <- FALSE
      if (!fix_g) {
        pi0_old <- pi0; sigma2_old <- sigma2
        q0_act <- 1 - st$p1
        if (is_pn) {
          pi0 <- min(max(mean(q0_act), 1e-8), 1 - 1e-8)
        }
        s1 <- sum(st$p1)
        if (!scale_fixed && s1 > 1e-12) {
          sigma2 <- max(sum(mu_act^2 + st$va) / s1, sigma2_min)
        }
        g_changed <- (pi0 != pi0_old) || (sigma2 != sigma2_old)
        if (g_changed) {
          adj <- if (is_pn) {
            q0_act * log(pi0 / pi0_old) + st$p1 * log((1 - pi0) / (1 - pi0_old))
          } else 0
          adj <- adj - 0.5 * st$p1 * log(sigma2 / sigma2_old) -
            0.5 * (mu_act^2 + st$va) * (1 / sigma2 - 1 / sigma2_old)
          bound <- bound + sum(adj)
        }
      }
      trace <- c(trace, bound)
      if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
          max(abs(mu_act - mu_prev)) <= tol * max(max(abs(mu_act)), max(s_tilde))) {
        conv <- TRUE
        break
      }
    }

    if (!fix_g && g_changed) {
      st <- estep_pn(mu_act, pi0, sigma2, seq_len(k))
      mu_act <- st$mu
      bound <- st$bound
      trace[length(trace)] <- bound
    }

    if (!fix_g && (!scale_fixed || is_pn) && ll_mode >= bound) {
      g_out <- if (is_pn) .veb_normmix_g(c(1, 0), mode, c(0, sqrt(sigma2))) else .veb_normmix_g(1, mode, 0)
      return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                  g = g_out, elbo = ll_mode, trace = c(trace, ll_mode), n_iter = length(trace),
                  sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL,
                  converged = conv))
    }

    Phi_resp <- cbind(1 - st$p1, st$p1)
    lfsr_act <- .veb_normmix_lfsr(Phi_resp, cbind(0, st$m1), cbind(0, st$v1), c(0, sqrt(sigma2)), mode)
    g_out <- if (fix_g) {
      g_init
    } else if (is_pn) {
      .veb_normmix_g(c(pi0, 1 - pi0), mode, c(0, sqrt(sigma2)))
    } else {
      .veb_normmix_g(1, mode, sqrt(sigma2))
    }
    sampler_fn <- if (need_sampler) {
      p1_s <- st$p1; m1_s <- st$m1; v1_s <- st$v1; md <- mode
      function(ns) {
        out <- matrix(md, ns, k)
        for (j in seq_len(k)) {
          nz <- stats::runif(ns) < p1_s[j]
          if (any(nz)) out[nz, j] <- md + stats::rnorm(sum(nz), m1_s[j], sqrt(v1_s[j]))
        }
        out
      }
    } else NULL
    return(list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_act,
                g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
                sampler_act = sampler_fn, converged = conv,
                comp = list(w = cbind(1 - st$p1, st$p1), m = cbind(0, st$m1),
                            v = cbind(0, st$v1))))
  }

  ## normal_scale_mixture ("scale_normal", "ash")
  if (fix_g) {
    sd_grid <- g_norm$sd_grid
    w <- g_norm$w
  } else if (!identical(scale, "estimate")) {
    if (!is.numeric(scale) || any(!is.finite(scale)) || any(scale < 0) || all(scale == 0)) {
      stop("`scale` must be \"estimate\" or a numeric vector of non-negative scales (at least one > 0).", call. = FALSE)
    }
    sd_grid <- sort(unique(c(0, as.numeric(scale))))
    w <- rep(1 / length(sd_grid), length(sd_grid))
    w[1L] <- 0.5; w[-1L] <- 0.5 / (length(sd_grid) - 1L)
  } else if (!is.null(g_norm)) {
    sd_grid <- g_norm$sd_grid
    w <- .veb_warm_weights(g_norm$w, sd_grid[1L] == 0, k, warm_restart)
  } else {
    sd_grid <- .veb_default_sd_grid(pmax(abs(b_act / a_act), abs(mu0))[inf_j], s_tilde)
    w <- c(0.5, rep(0.5 / (length(sd_grid) - 1L), length(sd_grid) - 1L))
  }
  L <- length(sd_grid)
  sig2_grid <- sd_grid^2

  if (fix_g && sum(w[sd_grid > 0]) == 0) {
    return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                g = g_init, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
  }

  estep_nsm <- function(mu_v, w_v, ord_j = seq_len(k)) {
    log_w <- ifelse(w_v > 0, log(w_v), -Inf)
    r_g <- b_act - as.vector(G_act %*% mu_v)
    va_v <- numeric(k); nkl_v <- numeric(k)
    Pr <- matrix(0, k, L); Mc <- matrix(0, k, L); Vc <- matrix(0, k, L)
    for (j in ord_j) {
      mu_old <- mu_v[j]; z_j <- mu_old + r_g[j] / a_act[j]; v_j <- s2_tilde[j]
      tot_v <- v_j + sig2_grid
      ll_vec <- -0.5 * (log(2 * pi * tot_v) + (z_j^2) / tot_v)
      lw <- log_w + ll_vec
      mx <- max(lw); logm <- mx + log(sum(exp(lw - mx)))
      phi <- exp(lw - logm)
      shrk <- sig2_grid / tot_v
      m_vec <- shrk * z_j; v_vec <- shrk * v_j
      pm_j <- sum(phi * m_vec)
      ## Cancellation-free total variance: E[Var(theta|l)] + Var(E[theta|l])
      pv_j <- sum(phi * (v_vec + (m_vec - pm_j)^2))
      ## Cancellation-free z_j - pm_j = sum_l phi_l (v_j / tot_v_l) z_j
      dz_j <- sum(phi * (v_j / tot_v)) * z_j
      nkl_v[j] <- logm + 0.5 * (log(2 * pi * v_j) + (dz_j^2 + pv_j) / v_j)
      if (pm_j != mu_old) {
        r_g <- r_g - G_act[, j] * (pm_j - mu_old)
        mu_v[j] <- pm_j
      }
      va_v[j] <- pv_j; Pr[j, ] <- phi; Mc[j, ] <- m_vec; Vc[j, ] <- v_vec
    }
    fit_obs <- as.vector(Phi_obs_act %*% mu_v)
    bnd <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
    list(mu = mu_v, va = va_v, Pr = Pr, Mc = Mc, Vc = Vc, neg_kl = nkl_v, bound = bnd)
  }

  mu_act <- mu0
  trace <- numeric(0)
  g_changed <- FALSE
  st <- NULL

  for (it in seq_len(eff_maxiter)) {
    mu_prev <- mu_act
    ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
    st <- estep_nsm(mu_act, w, ord_j)
    mu_act <- st$mu
    bound <- st$bound
    g_changed <- FALSE
    if (!fix_g) {
      w_old <- w
      w <- pmax(colMeans(st$Pr), 1e-15)
      w <- w / sum(w)
      g_changed <- max(abs(w - w_old)) > 0
      if (g_changed) bound <- bound + .veb_weight_adj(st$Pr, w, w_old)
    }
    trace <- c(trace, bound)
    if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
        max(abs(mu_act - mu_prev)) <= tol * max(max(abs(mu_act)), max(s_tilde))) {
      conv <- TRUE
      break
    }
  }

  if (!fix_g && g_changed) {
    st <- estep_nsm(mu_act, w, seq_len(k))
    mu_act <- st$mu
    bound <- st$bound
    trace[length(trace)] <- bound
  }

  if (!fix_g && any(sd_grid == 0) && ll_mode >= bound) {
    w_zero <- numeric(L); w_zero[which(sd_grid == 0)[1L]] <- 1
    g_out <- .veb_normmix_g(w_zero, mode, sd_grid)
    return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                g = g_out, elbo = ll_mode, trace = c(trace, ll_mode), n_iter = length(trace),
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL,
                converged = conv))
  }

  lfsr_act <- .veb_normmix_lfsr(st$Pr, st$Mc, st$Vc, sd_grid, mode)
  g_out <- if (fix_g) g_init else .veb_normmix_g(w, mode, sd_grid)
  sampler_fn <- if (need_sampler) {
    Pr <- st$Pr; Mc <- st$Mc; Vc <- st$Vc; md <- mode
    function(ns) {
      out <- matrix(md, ns, k)
      for (j in seq_len(k)) {
        comp_j <- sample.int(L, ns, replace = TRUE, prob = Pr[j, ])
        nz <- sd_grid[comp_j] > 0
        if (any(nz)) {
          cj <- comp_j[nz]
          out[nz, j] <- md + stats::rnorm(sum(nz), Mc[j, cj], sqrt(Vc[j, cj]))
        }
      }
      out
    }
  } else NULL

  list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_act,
       g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
       sampler_act = sampler_fn, converged = conv,
       comp = list(w = st$Pr, m = st$Mc, v = st$Vc))
}

## Exact Variational EM for point_exponential and scale_exponential
.veb_fit_exp_family <- function(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                                c0, ll_mode, family, mode, scale, g_init, g_norm,
                                fix_g, is_diag, init, ridge, maxiter, tol, need_sampler,
                                inf_j = NULL, warm_restart = TRUE) {
  k <- length(a_act)
  s_tilde <- 1 / sqrt(a_act)
  mu0 <- if (fix_g && is_diag) rep(0, k) else if (init == "ridge") pmax(.veb_ridge_solve(G_act, b_act, ridge), 0) else rep(0, k)
  if (is.null(inf_j)) inf_j <- rep(TRUE, k)
  mu0[!inf_j] <- 0
  tau_min <- 1e-10 * min(s_tilde)
  eff_maxiter <- if (fix_g && is_diag) 1L else maxiter
  conv <- fix_g && is_diag

  if (identical(family, "point_exponential")) {
    scale_fixed <- !identical(scale, "estimate")
    if (fix_g) {
      pos_w <- g_norm$w[-1L] > 0
      if (sum(pos_w) > 1L) {
        stop("For `prior_family = \"point_exponential\"` with `fix_g = TRUE`, `g_init` must have at most one positive exponential scale with positive weight.", call. = FALSE)
      }
      pi0 <- g_norm$pi0
      tau <- if (any(pos_w)) g_norm$grid[pos_w] else g_norm$grid[1L]
      if (pi0 >= 1) {
        return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                    g = g_init, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                    sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
      }
    } else {
      warm_null <- !is.null(g_norm) && g_norm$pi0 >= 1 - if (warm_restart) 0.5 / k else 0
      pi0 <- if (!is.null(g_norm)) .veb_warm_pi0(g_norm$pi0, k, warm_restart) else 0.5
      if (scale_fixed) {
        if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
          stop("For point_exponential, `scale` must be \"estimate\" or a positive scalar.", call. = FALSE)
        }
        tau <- as.numeric(scale)
      } else if (!is.null(g_norm) && isTRUE(g_norm$has_grid) && !warm_null) {
        tau <- max(.veb_expmix_tau_init(g_norm), tau_min)
      } else {
        mu0_i <- mu0[inf_j]
        tau <- max(if (any(mu0_i > 0)) mean(mu0_i[mu0_i > 0]) else 0,
                   mean(pmax(b_act[inf_j] / a_act[inf_j], 0)), mean(s_tilde[inf_j]))
      }
    }

    log_sqrt_2pi <- 0.5 * log(2 * pi)
    log_s_tilde <- log(s_tilde)
    s_tilde2 <- s_tilde^2
    G_cols <- lapply(seq_len(k), function(j) G_act[, j])
    fwd_seq <- seq_len(k)
    rev_seq <- rev(fwd_seq)

    mu_act <- mu0
    r_g <- b_act - as.vector(G_act %*% mu_act)
    va_v <- numeric(k); q0_v <- numeric(k); zl_v <- numeric(k); nkl_v <- numeric(k)
    h1_v <- numeric(k); v1_v <- numeric(k)
    trace <- numeric(eff_maxiter)
    n_tr <- 0L
    g_changed <- FALSE
    bound <- -Inf

    for (it in seq_len(eff_maxiter)) {
      mu_prev <- mu_act
      ord_j <- if (it %% 2L == 1L) fwd_seq else rev_seq
      log_pi0 <- if (pi0 > 0) log(pi0) else -Inf
      log_1mp <- if (pi0 < 1) log1p(-pi0) else -Inf
      log_tau <- log(tau)
      inv_tau <- 1 / tau
      for (j in ord_j) {
        mu_old <- mu_act[j]; z_j <- mu_old + r_g[j] / a_act[j]
        s_j <- s_tilde[j]; s_j2 <- s_tilde2[j]; log_sj <- log_s_tilde[j]
        z_std <- z_j / s_j
        base_ll <- -log_sqrt_2pi - 0.5 * z_std * z_std
        r_val <- s_j * inv_tau
        tt <- r_val - z_std
        if (tt < 5) {
          lp <- stats::pnorm(tt, lower.tail = FALSE, log.p = TRUE)
          lr <- lp + log_sqrt_2pi + 0.5 * tt * tt
          lam <- exp(-lr)
          h1 <- lam - tt
          v1 <- 1 - lam * h1
          if (v1 < 0) v1 <- 0
          ll_exp <- 0.5 * (r_val - 2 * z_std) * r_val + lp - log_tau
        } else {
          cf <- 0
          for (kk in 30L:2L) cf <- kk / (tt + cf)
          h1 <- 1 / (tt + cf)
          v1 <- h1 * (cf - h1)
          if (v1 < 0) v1 <- 0
          ll_exp <- base_ll - log(tt + h1) - log_tau
        }
        lw0 <- log_pi0 + base_ll - log_sj
        lw1 <- log_1mp + ll_exp
        mx <- if (lw0 >= lw1) lw0 else lw1
        logm <- mx + log(exp(lw0 - mx) + exp(lw1 - mx))
        p1 <- exp(lw1 - logm); q0 <- 1 - p1
        pm_j <- p1 * s_j * h1
        ## Cancellation-free total variance: s_j^2 * (p1 * v1 + p1 * q0 * h1^2)
        pv_j <- s_j2 * p1 * (v1 + q0 * (h1 * h1))
        nkl_v[j] <- logm + log_sqrt_2pi + log_sj + 0.5 * ((z_j - pm_j)^2 + pv_j) / s_j2
        if (pm_j != mu_old) {
          r_g <- r_g - G_cols[[j]] * (pm_j - mu_old)
          mu_act[j] <- pm_j
        }
        va_v[j] <- pv_j; q0_v[j] <- q0; zl_v[j] <- z_j; h1_v[j] <- h1; v1_v[j] <- v1
      }
      ## Refresh r_g periodically to avoid drift and evaluate exact data term
      r_g <- b_act - as.vector(G_act %*% mu_act)
      fit_obs <- as.vector(Phi_obs_act %*% mu_act)
      bound <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
      g_changed <- FALSE
      if (!fix_g) {
        pi0_old <- pi0; tau_old <- tau
        pi0 <- min(max(mean(q0_v), 1e-8), 1 - 1e-8)
        s1 <- sum(1 - q0_v)
        if (!scale_fixed && s1 > 1e-12) {
          tau <- max(sum(mu_act) / s1, tau_min)
        }
        g_changed <- (pi0 != pi0_old) || (tau != tau_old)
        if (g_changed) {
          adj <- q0_v * log(pi0 / pi0_old) +
            (1 - q0_v) * log((1 - pi0) / (1 - pi0_old)) -
            (1 - q0_v) * log(tau / tau_old) - mu_act * (1 / tau - 1 / tau_old)
          bound <- bound + sum(adj)
        }
      }
      n_tr <- it
      trace[it] <- bound
      if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
          max(abs(mu_act - mu_prev)) <= tol * max(max(abs(mu_act)), max(s_tilde))) {
        conv <- TRUE
        break
      }
    }
    trace <- trace[seq_len(n_tr)]

    if (!fix_g && g_changed) {
      log_pi0 <- if (pi0 > 0) log(pi0) else -Inf
      log_1mp <- if (pi0 < 1) log1p(-pi0) else -Inf
      log_tau <- log(tau)
      inv_tau <- 1 / tau
      for (j in fwd_seq) {
        mu_old <- mu_act[j]; z_j <- mu_old + r_g[j] / a_act[j]
        s_j <- s_tilde[j]; s_j2 <- s_tilde2[j]; log_sj <- log_s_tilde[j]
        z_std <- z_j / s_j
        base_ll <- -log_sqrt_2pi - 0.5 * z_std * z_std
        r_val <- s_j * inv_tau
        tt <- r_val - z_std
        if (tt < 5) {
          lp <- stats::pnorm(tt, lower.tail = FALSE, log.p = TRUE)
          lr <- lp + log_sqrt_2pi + 0.5 * tt * tt
          lam <- exp(-lr)
          h1 <- lam - tt
          v1 <- 1 - lam * h1
          if (v1 < 0) v1 <- 0
          ll_exp <- 0.5 * (r_val - 2 * z_std) * r_val + lp - log_tau
        } else {
          cf <- 0
          for (kk in 30L:2L) cf <- kk / (tt + cf)
          h1 <- 1 / (tt + cf)
          v1 <- h1 * (cf - h1)
          if (v1 < 0) v1 <- 0
          ll_exp <- base_ll - log(tt + h1) - log_tau
        }
        lw0 <- log_pi0 + base_ll - log_sj
        lw1 <- log_1mp + ll_exp
        mx <- if (lw0 >= lw1) lw0 else lw1
        logm <- mx + log(exp(lw0 - mx) + exp(lw1 - mx))
        p1 <- exp(lw1 - logm); q0 <- 1 - p1
        pm_j <- p1 * s_j * h1
        pv_j <- s_j2 * p1 * (v1 + q0 * (h1 * h1))
        nkl_v[j] <- logm + log_sqrt_2pi + log_sj + 0.5 * ((z_j - pm_j)^2 + pv_j) / s_j2
        if (pm_j != mu_old) {
          r_g <- r_g - G_cols[[j]] * (pm_j - mu_old)
          mu_act[j] <- pm_j
        }
        va_v[j] <- pv_j; q0_v[j] <- q0; zl_v[j] <- z_j; h1_v[j] <- h1; v1_v[j] <- v1
      }
      fit_obs <- as.vector(Phi_obs_act %*% mu_act)
      bound <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
      trace[length(trace)] <- bound
    }
    st <- list(va = va_v, q0 = q0_v, zl = zl_v, h1 = h1_v, v1 = v1_v)

    if (!fix_g && ll_mode >= bound) {
      g_out <- .expmix_g(c(1, 0), tau, mode)
      return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                  g = g_out, elbo = ll_mode, trace = c(trace, ll_mode), n_iter = length(trace),
                  sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL,
                  converged = conv))
    }

    g_out <- if (fix_g) g_init else .expmix_g(c(pi0, 1 - pi0), tau, mode)
    lfsr_out <- .veb_expmix_lfsr(cbind(st$q0, 1 - st$q0), st$zl, s_tilde, tau, mode)
    sampler_fn <- if (need_sampler) {
      p1_s <- 1 - st$q0; zl <- st$zl; st_sd <- s_tilde; tau_s <- tau; md <- mode
      function(ns) {
        out <- matrix(md, ns, k)
        for (j in seq_len(k)) {
          nz <- stats::runif(ns) < p1_s[j]
          if (any(nz)) {
            tj <- rep(st_sd[j] / tau_s - zl[j] / st_sd[j], sum(nz))
            out[nz, j] <- md + st_sd[j] * .expmix_sample_trunc_norm(tj)
          }
        }
        out
      }
    } else NULL
    return(list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_out,
                g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
                sampler_act = sampler_fn, converged = conv,
                comp = .veb_exp_comp2(st$q0, s_tilde * st$h1, (s_tilde^2) * st$v1)))
  }

  ## scale_exponential
  if (fix_g) {
    grid <- g_norm$grid
    w <- g_norm$w
  } else if (!identical(scale, "estimate")) {
    if (!is.numeric(scale) || any(!is.finite(scale)) || any(scale <= 0)) {
      stop("For scale_exponential, `scale` must be \"estimate\" or a vector of positive scales.", call. = FALSE)
    }
    grid <- sort(unique(as.numeric(scale)))
    w <- c(0.5, rep(0.5 / length(grid), length(grid)))
  } else if (!is.null(g_norm) && isTRUE(g_norm$has_grid)) {
    ## Warm-start grid, extended as in ebnm_scale_exponential() so that warm
    ## starts can neither truncate the prior nor keep a stale lower end.
    z_est <- pmax(b_act / a_act, mu0, 0)[inf_j]
    reach <- max(z_est)
    lo <- min(s_tilde) / 10
    ext <- .expmix_extend_grid(g_norm$grid, g_norm$w, lo = lo, reach = reach,
                               hi = max(2 * reach, lo * sqrt(2)), mult = sqrt(2))
    grid <- ext$grid
    w <- .veb_warm_weights(ext$pi, TRUE, k, warm_restart)
  } else {
    grid <- .expmix_default_scale(pmax(b_act / a_act, mu0, 0)[inf_j], s_tilde, mode = 0)
    w <- c(0.5, rep(0.5 / length(grid), length(grid)))
  }
  L <- length(grid) + 1L

  if (fix_g && w[1L] >= 1) {
    return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                g = g_init, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
  }

  estep_se <- function(mu_v, w_v, ord_j = seq_len(k)) {
    log_w <- ifelse(w_v > 0, log(w_v), -Inf)
    r_g <- b_act - as.vector(G_act %*% mu_v)
    va_v <- numeric(k); zl_v <- numeric(k); nkl_v <- numeric(k)
    Pr <- matrix(0, k, L); Hm <- matrix(0, k, L - 1L); Vm <- matrix(0, k, L - 1L)
    for (j in ord_j) {
      mu_old <- mu_v[j]; z_j <- mu_old + r_g[j] / a_act[j]; s_j <- s_tilde[j]
      cmp <- .expmix_components(z_j, s_j, mode = 0, scale = grid)
      lw <- log_w + as.numeric(cmp$ll[1L, ])
      mx <- max(lw); logm <- mx + log(sum(exp(lw - mx)))
      phi <- exp(lw - logm)
      h_vec <- as.numeric(cmp$h[1L, ]); v_vec <- as.numeric(cmp$v[1L, ])
      hbar <- sum(phi[-1L] * h_vec)
      pm_j <- s_j * hbar
      ## Cancellation-free total variance: E[Var(Z|l)] + Var(E[Z|l])
      vz <- sum(phi[-1L] * v_vec) + phi[1L] * (hbar^2) + sum(phi[-1L] * ((h_vec - hbar)^2))
      pv_j <- (s_j^2) * vz
      nkl_v[j] <- logm + 0.5 * (log(2 * pi * s_j^2) + ((z_j - pm_j)^2 + pv_j) / (s_j^2))
      if (pm_j != mu_old) {
        r_g <- r_g - G_act[, j] * (pm_j - mu_old)
        mu_v[j] <- pm_j
      }
      va_v[j] <- pv_j; Pr[j, ] <- phi; zl_v[j] <- z_j; Hm[j, ] <- h_vec; Vm[j, ] <- v_vec
    }
    fit_obs <- as.vector(Phi_obs_act %*% mu_v)
    bnd <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
    list(mu = mu_v, va = va_v, Pr = Pr, zl = zl_v, Hm = Hm, Vm = Vm,
         neg_kl = nkl_v, bound = bnd)
  }

  mu_act <- mu0
  trace <- numeric(0)
  g_changed <- FALSE
  st <- NULL

  for (it in seq_len(eff_maxiter)) {
    mu_prev <- mu_act
    ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
    st <- estep_se(mu_act, w, ord_j)
    mu_act <- st$mu
    bound <- st$bound
    g_changed <- FALSE
    if (!fix_g) {
      w_old <- w
      w <- pmax(colMeans(st$Pr), 1e-15)
      w <- w / sum(w)
      g_changed <- max(abs(w - w_old)) > 0
      if (g_changed) bound <- bound + .veb_weight_adj(st$Pr, w, w_old)
    }
    trace <- c(trace, bound)
    if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
        max(abs(mu_act - mu_prev)) <= tol * max(max(abs(mu_act)), max(s_tilde))) {
      conv <- TRUE
      break
    }
  }

  if (!fix_g && g_changed) {
    st <- estep_se(mu_act, w, seq_len(k))
    mu_act <- st$mu
    bound <- st$bound
    trace[length(trace)] <- bound
  }

  if (!fix_g && ll_mode >= bound) {
    w_zero <- c(1, rep(0, length(grid)))
    g_out <- .expmix_g(w_zero, grid, mode)
    return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                g = g_out, elbo = ll_mode, trace = c(trace, ll_mode), n_iter = length(trace),
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL,
                converged = conv))
  }

  g_out <- if (fix_g) g_init else .expmix_g(w, grid, mode)
  lfsr_out <- .veb_expmix_lfsr(st$Pr, st$zl, s_tilde, grid, mode)
  sampler_fn <- if (need_sampler) {
    Pr <- st$Pr; zl <- st$zl; st_sd <- s_tilde; gr <- grid; md <- mode
    function(ns) {
      out <- matrix(md, ns, k)
      for (j in seq_len(k)) {
        cj <- sample.int(L, ns, replace = TRUE, prob = Pr[j, ])
        nz <- cj > 1L
        if (any(nz)) {
          tj <- st_sd[j] / gr[cj[nz] - 1L] - zl[j] / st_sd[j]
          out[nz, j] <- md + st_sd[j] * .expmix_sample_trunc_norm(tj)
        }
      }
      out
    }
  } else NULL

  ## Continuous part of each q_j: the exponential components' truncated normals,
  ## summarized by their mean and variance (for the curve lfsr only).
  w_r <- 1 - st$Pr[, 1L]
  P_r <- st$Pr[, -1L, drop = FALSE]
  h_r <- ifelse(w_r > 0, rowSums(P_r * st$Hm) / w_r, 0)
  v_r <- ifelse(w_r > 0, rowSums(P_r * (st$Vm + (st$Hm - h_r)^2)) / w_r, 0)
  list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_out,
       g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
       sampler_act = sampler_fn, converged = conv,
       comp = .veb_exp_comp2(st$Pr[, 1L], s_tilde * h_r, (s_tilde^2) * v_r))
}

#' Variational empirical Bayes linear regression (`veb_reg`)
#'
#' @description
#' Fits the known-variance empirical Bayes multiple linear regression model
#' \deqn{x_i = (\Phi \theta)_i + \varepsilon_i, \quad \varepsilon_i \sim N(0, s_i^2), \quad \theta_j \stackrel{\mathrm{iid}}{\sim} g \in \mathcal{G}}
#' via exact mean-field variational EM \eqn{q(\theta) = \prod_{j=1}^d q_j(\theta_j)}
#' (Kim, Wang, Carbonetto & Stephens, 2024). Updating each coordinate
#' \eqn{q_j(\theta_j)} reduces to a closed-form scalar empirical Bayes
#' normal-means (EBNM) posterior on partial residuals, and updating \eqn{g}
#' maximizes \eqn{\mathcal{F}_{\mathrm{VEB}}(q, g)} in closed form.
#'
#' The interface mirrors [ebnm::ebnm()]: `veb_reg()` returns an object of class
#' `c("veb_reg", "ebnm", "list")` whose `posterior` reports marginal moments of
#' the linear predictor \eqn{\ell = \Phi \theta} on the observation grid (so
#' `veb_reg()` is directly compatible with `flashier` as a structured-EBNM
#' solver), while `coef` reports the variational posterior moments of the basis
#' coefficients \eqn{\theta = (\theta_1, \dots, \theta_d)^\top}.
#'
#' @param x Numeric observation vector of length \eqn{T = \mathrm{nrow}(\Phi)}.
#'   Entries where `s = Inf` may be `NA`.
#' @param s Numeric vector of standard errors (or a positive scalar). `s = Inf`
#'   marks unobserved entries, which contribute zero weight to the likelihood
#'   and are interpolated through \eqn{\Phi \theta}.
#' @param Phi Numeric (or `Matrix`) design/basis matrix of dimension
#'   \eqn{T \times d}.
#' @param prior_family Exact variational-EM prior family for the regression
#'   coefficients \eqn{\theta_j}: one of `"point_normal"`, `"point_exponential"`,
#'   `"normal_scale_mixture"` (aliases `"scale_normal"`, `"ash"`),
#'   `"scale_exponential"`, or `"normal"`.
#' @param mode Finite numeric scalar giving the prior mode (default `0`; ignored
#'   when `fix_g = TRUE`, where `g_init` specifies the prior).
#' @param scale Either `"estimate"` (default) or positive prior scale(s)
#'   (ignored when `fix_g = TRUE`): a positive scalar for `"point_normal"`,
#'   `"normal"` and `"point_exponential"`, or a grid of scales for
#'   `"normal_scale_mixture"` (a point mass at the mode is always added) and
#'   `"scale_exponential"`.
#' @param g_init Optional initial prior object (`"normalmix"` or `"gammamix"`).
#'   Required when `fix_g = TRUE`. With `fix_g = FALSE` it only supplies
#'   starting values (mixture weights and scales or grid); the prior mode is
#'   always `mode`, so a `g_init` centred elsewhere is re-centred at `mode`, and
#'   a fixed `scale` takes precedence over the scales of `g_init`.
#' @param fix_g Logical; if `TRUE`, hold `g_init` fixed and run only the
#'   variational E-step.
#' @param output Character vector of requested outputs, following
#'   [ebnm::ebnm_output_default()] and [ebnm::ebnm_output_all()].
#' @param init Initialization strategy for active coefficients: `"ridge"`
#'   (default, diagonally preconditioned ridge WLS as recommended by Kim et al.,
#'   2024, Appendix C.2) or `"zero"`.
#' @param ridge Relative ridge penalty used when `init = "ridge"` (default
#'   `0.05`).
#' @param maxiter Maximum number of variational EM iterations (a positive
#'   integer, default `100L`).
#' @param tol Relative convergence tolerance (default `1e-7`).
#' @param ... Additional arguments passed to [ebnm::ebnm()] or
#'   [ebnm_scale_exponential()] on orthogonal designs (diagonal observed Gram
#'   matrix) when `fix_g = FALSE`; ignored otherwise.
#'
#' @return An object of class `c("veb_reg", "ebnm", "list")` containing (as
#'   requested by `output`):
#'   \itemize{
#'     \item `data`: data frame with columns `x` and `s`.
#'     \item `posterior`: data frame of curve/predictor moments on
#'       \eqn{\ell = \Phi \theta} (`mean`, `sd`, `second_moment`, `lfsr`).
#'       The local false sign rate
#'       \eqn{P(\ell_i = 0) + \min\{P(\ell_i > 0), P(\ell_i < 0)\}} is
#'       computed under the factorized variational posterior. It is exact for
#'       rows of \eqn{\Phi} with one non-zero entry, for rows whose non-zero
#'       entries share a sign under a sign-constrained prior (exponential
#'       families with `mode >= 0`), and for the normal families whenever a row
#'       has at most 4096 combinations of posterior mixture components.
#'       Otherwise each coefficient's posterior is reduced to fewer components
#'       (its point mass kept exactly, neighbouring components merged by moment
#'       matching; exponential-family posteriors always become a point mass plus
#'       one normal); for rows with more than 11 non-zero entries the
#'       coefficients that contribute least variance are combined into one term
#'       whose joint point mass is exact and whose continuous part is a normal
#'       with matching mean and variance.
#'     \item `coef`: data frame of coefficient moments on \eqn{\theta} (`mean`,
#'       `sd`, `second_moment`, `lfsr`).
#'     \item `fitted_g`: estimated (or fixed) 1-D prior \eqn{\hat{g}}.
#'     \item `log_likelihood`: variational lower bound (ELBO), of class
#'       `"logLik"`, with `df` the number of estimated prior parameters (0 when
#'       `fix_g = TRUE`).
#'     \item `posterior_sampler`: function `function(nsamp)` drawing `nsamp x T`
#'       variational posterior samples of \eqn{\ell = \Phi \theta} (when
#'       `"posterior_sampler" %in% output`).
#'     \item `diagnostics`: list with `elbo_trace`, `n_iter`, `ll_zero`, and
#'       `converged` (`FALSE` when variational EM stopped at `maxiter`).
#'   }
#'
#' @references
#' Kim, Y., Wang, W., Carbonetto, P., & Stephens, M. (2024). A flexible
#' empirical Bayes approach to multiple linear regression, and connections with
#' penalized regression. *Journal of Machine Learning Research*, 25(185), 1--59.
#'
#' @examples
#' set.seed(1)
#' t_grid <- seq(0, 1, length.out = 100)
#' B <- bspline_basis(t_grid, df = 15)
#' truth <- 2 * exp(-60 * (t_grid - 0.4)^2)
#' x <- truth + rnorm(100, sd = 0.25)
#' fit_nn <- veb_reg(x, s = 0.25, Phi = B, prior_family = "point_exponential")
#' fit_pn <- veb_reg(x, s = 0.25, Phi = B, prior_family = "point_normal")
#'
#' @export
veb_reg <- function(x,
                    s = 1,
                    Phi,
                    prior_family = c(
                      "point_normal", "point_exponential",
                      "normal_scale_mixture", "scale_normal", "ash",
                      "scale_exponential", "normal"
                    ),
                    mode = 0,
                    scale = "estimate",
                    g_init = NULL,
                    fix_g = FALSE,
                    output = ebnm::ebnm_output_default(),
                    init = c("ridge", "zero"),
                    ridge = 0.05,
                    maxiter = 100L,
                    tol = 1e-7,
                    ...) {
  init <- match.arg(init)
  prior_family <- match.arg(prior_family)
  if (prior_family %in% c("scale_normal", "ash")) prior_family <- "normal_scale_mixture"
  if (is.null(output)) output <- ebnm::ebnm_output_default()
  if (!is.character(output) || !all(output %in% ebnm::ebnm_output_all())) {
    stop("Invalid argument to `output`. See ebnm::ebnm_output_all() for the valid outputs.",
         call. = FALSE)
  }
  if (inherits(g_init, "ebnm")) g_init <- g_init$fitted_g
  .veb_check_controls(maxiter, tol, ridge)
  if (inherits(Phi, "Matrix")) Phi <- as.matrix(Phi)
  if (!is.matrix(Phi) || !is.numeric(Phi) || nrow(Phi) < 1L || ncol(Phi) < 1L || any(!is.finite(Phi))) {
    stop("`Phi` must be a non-empty finite numeric matrix.", call. = FALSE)
  }
  T_n <- nrow(Phi); d <- ncol(Phi)
  x <- as.numeric(x)
  if (length(x) != T_n) {
    stop("`length(x)` (", length(x), ") must equal `nrow(Phi)` (", T_n, ").", call. = FALSE)
  }
  if (!is.numeric(s) || !(length(s) %in% c(1L, T_n))) {
    stop("`s` must be a positive scalar or have the same length as `x`.", call. = FALSE)
  }
  s <- rep(as.numeric(s), length.out = T_n)
  if (anyNA(s) || any(s <= 0)) {
    stop("`s` must be positive (with `Inf` allowed for unobserved entries).", call. = FALSE)
  }
  obs <- is.finite(s)
  if (!any(obs)) {
    stop("At least one entry of `s` must be finite.", call. = FALSE)
  }
  if (any(!is.finite(x[obs]))) {
    stop("Observed entries `x[is.finite(s)]` must be finite.", call. = FALSE)
  }
  if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
    stop("`fix_g` must be TRUE or FALSE.", call. = FALSE)
  }
  if (fix_g && is.null(g_init)) {
    stop("`fix_g = TRUE` requires `g_init`.", call. = FALSE)
  }
  if (!fix_g && (!is.numeric(mode) || length(mode) != 1L || !is.finite(mode))) {
    stop("`mode` must be a single finite numeric scalar.", call. = FALSE)
  }
  if (!fix_g) .veb_check_scale(prior_family, scale)

  is_exp_fam <- prior_family %in% c("point_exponential", "scale_exponential")
  g_norm <- if (!is.null(g_init)) {
    if (is_exp_fam) .veb_normalize_expmix_g(g_init) else .veb_normalize_normmix_g(g_init, prior_family, fix_g)
  } else NULL
  md <- if (fix_g) g_norm$mode else as.numeric(mode)

  x_obs <- x[obs]; s_obs <- s[obs]; w_obs <- 1 / (s_obs^2)
  Phi_obs <- Phi[obs, , drop = FALSE]
  c0 <- -0.5 * sum(log(2 * pi * s_obs^2))
  ll_zero <- c0 - 0.5 * sum(w_obs * x_obs^2)

  G <- crossprod(Phi_obs, Phi_obs * w_obs)
  G <- 0.5 * (G + t(G))
  g_diag <- diag(G)
  active <- which(g_diag > 0 & is.finite(1 / g_diag))
  need_sampler <- "posterior_sampler" %in% output

  ## Degenerate case: all columns of Phi vanish on observed locations
  if (length(active) == 0L) {
    g_deg <- if (fix_g) g_init else .veb_degenerate_g(prior_family, md, scale, g_norm)
    pr_deg <- .veb_prior_summary(g_deg)
    mu <- rep(pr_deg$mean, d); va <- rep(pr_deg$var, d); lf_c <- rep(pr_deg$lfsr, d)
    pm <- as.vector(Phi %*% mu); pv <- pmax(as.vector((Phi^2) %*% va), 0)
    ret <- list()
    if ("data" %in% output) ret$data <- .expmix_df(list(x = x, s = s))
    if (any(c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr") %in% output)) {
      post <- list()
      if ("posterior_mean" %in% output) post$mean <- pm
      if ("posterior_sd" %in% output) post$sd <- sqrt(pv)
      if ("posterior_second_moment" %in% output) post$second_moment <- pm^2 + pv
      if ("lfsr" %in% output) {
        post$lfsr <- .veb_curve_lfsr(Phi, md, rep(list(.veb_prior_components(g_deg)), d),
                                     lf_c, pr_deg$nonneg, pr_deg$nonpos)
      }
      ret$posterior <- .expmix_df(post)
    }
    ret$coef <- .expmix_df(list(mean = mu, sd = sqrt(pmax(va, 0)),
                                second_moment = mu^2 + pmax(va, 0), lfsr = lf_c))
    if ("fitted_g" %in% output) ret$fitted_g <- g_deg
    if ("log_likelihood" %in% output) {
      ret$log_likelihood <- structure(ll_zero, class = "logLik",
                                      df = .veb_df(prior_family, g_deg, scale, fix_g),
                                      nobs = sum(obs))
    }
    if (need_sampler) {
      Phi_mat <- Phi; g_s <- g_deg
      ret$posterior_sampler <- function(nsamp) {
        .veb_sample_prior(g_s, nsamp, d) %*% t(Phi_mat)
      }
    }
    ret$diagnostics <- list(elbo_trace = ll_zero, n_iter = 0L, ll_zero = ll_zero,
                            converged = TRUE)
    return(structure(ret, class = c("veb_reg", "ebnm", "list")))
  }

  G_act <- G[active, active, drop = FALSE]
  a_act <- diag(G_act)
  Phi_obs_act <- Phi_obs[, active, drop = FALSE]
  is_diagonal <- .veb_is_diagonal_gram(G_act, a_act, tol = 1e-12)
  inf_act <- .veb_informative_cols(Phi_obs_act, Phi[, active, drop = FALSE])
  k_act <- length(a_act)
  ## A warm start on the boundary of the mixture weights is fitted twice: from
  ## g_init as given and restarted inside the simplex (which escapes a boundary
  ## where VEB-EM would creep); the higher ELBO is kept, so a warm start never
  ## ends below the fit from g_init itself (e.g. in flashier's backfit).
  warm_both <- !fix_g && .veb_warm_at_boundary(prior_family, g_norm, k_act)

  x_obs_star <- if (md == 0) x_obs else x_obs - md * rowSums(Phi_obs_act)
  b_act <- as.vector(crossprod(Phi_obs_act, w_obs * x_obs_star))
  ll_mode <- if (md == 0) ll_zero else c0 - 0.5 * sum(w_obs * (x_obs_star^2))

  ## On orthogonal designs with `fix_g = FALSE`, exact 1-D `ebnm` /
  ## `ebnm_scale_exponential` maximizes the decoupled marginal likelihood
  ## directly in one call (for every mode: shifting x and the mode together is
  ## an exact reparametrization). When `fix_g = TRUE`, our native 1-sweep
  ## E-step is already exact, cancellation-free, and handles arbitrary
  ## component order and nonzero modes uniformly.
  diag_ebnm <- is_diagonal && !fix_g
  res <- NULL

  if (diag_ebnm) {
    ## Estimate the 1-D prior g_hat via exact decoupled `ebnm` / `ebnm_scale_exponential`,
    ## then evaluate posterior moments, ELBO, lfsr, and sampler via our 1-sweep
    ## cancellation-free native E-step (avoiding upstream `m2 - mean^2` loss at tiny `s`).
    ## The 1-D solver gets the same prior mode (`md`) and fixed scale as the
    ## iterative path; g_init only supplies starting weights and scales.
    b_raw <- as.vector(crossprod(Phi_obs_act, w_obs * x_obs))
    z_orth <- b_raw / a_act
    s_orth <- 1 / sqrt(a_act)
    fit_diag <- function(restart) {
      g_in_1d <- .veb_diag_g_init(prior_family, g_norm, md, scale, k_act, restart)
      ## Same grids as the iterative path: a fixed ash grid gets the point mass,
      ## and default grids are built as there (from the informative columns).
      sc_1d <- if (identical(prior_family, "normal_scale_mixture") && !identical(scale, "estimate")) {
        sort(unique(c(0, as.numeric(scale))))
      } else if (identical(prior_family, "normal_scale_mixture") && is.null(g_in_1d)) {
        .veb_default_sd_grid(abs(z_orth - md)[inf_act], s_orth)
      } else if (identical(prior_family, "scale_exponential") && identical(scale, "estimate") &&
                 is.null(g_in_1d)) {
        .expmix_default_scale(pmax(z_orth - md, 0)[inf_act], s_orth, mode = 0)
      } else scale
      out_1d <- c("fitted_g", "log_likelihood")
      if (identical(prior_family, "scale_exponential")) {
        ebnm_scale_exponential(x = z_orth, s = s_orth, mode = md, scale = sc_1d,
                               g_init = g_in_1d, fix_g = FALSE, output = out_1d, ...)
      } else if (identical(prior_family, "normal_scale_mixture") && !is.null(g_in_1d)) {
        ## ebnm takes the mode and the grid from g_init here (also passing
        ## `mode`/`scale` would only trigger its "ignored" warning).
        ebnm::ebnm(x = z_orth, s = s_orth, prior_family = prior_family,
                   g_init = g_in_1d, fix_g = FALSE, output = out_1d, ...)
      } else {
        ebnm::ebnm(x = z_orth, s = s_orth, prior_family = prior_family, mode = md,
                   scale = sc_1d, g_init = g_in_1d, fix_g = FALSE, output = out_1d, ...)
      }
    }
    ## The weight problems of the mixture families are convex (mixsqp), so
    ## only the parametric families need the second start.
    restarts <- if (warm_both && prior_family %in% c("point_normal", "point_exponential")) {
      c(FALSE, TRUE)
    } else TRUE
    fits_1d <- lapply(restarts, fit_diag)
    fit_1d <- fits_1d[[which.max(vapply(fits_1d, function(f) as.numeric(f$log_likelihood), numeric(1)))]]
    g_hat <- fit_1d$fitted_g
    g_hat_norm <- if (is_exp_fam) .veb_normalize_expmix_g(g_hat) else .veb_normalize_normmix_g(g_hat, prior_family, TRUE)
    if (isTRUE(all.equal(g_hat_norm$mode, md))) {
      res <- if (is_exp_fam) {
        .veb_fit_exp_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                            c0, ll_mode, prior_family, md, scale, g_hat, g_hat_norm,
                            TRUE, TRUE, init, ridge, 1L, tol, need_sampler)
      } else {
        .veb_fit_normal_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                               c0, ll_mode, prior_family, md, scale, g_hat, g_hat_norm,
                               TRUE, TRUE, init, ridge, 1L, tol, need_sampler)
      }
      res$n_iter <- 1L
      res$converged <- TRUE
    }
  }

  if (is.null(res)) {
    fit_native <- function(restart) {
      if (is_exp_fam) {
        .veb_fit_exp_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                            c0, ll_mode, prior_family, md, scale, g_init, g_norm,
                            fix_g, is_diagonal, init, ridge, as.integer(maxiter), tol, need_sampler,
                            inf_j = inf_act, warm_restart = restart)
      } else {
        .veb_fit_normal_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                               c0, ll_mode, prior_family, md, scale, g_init, g_norm,
                               fix_g, is_diagonal, init, ridge, as.integer(maxiter), tol, need_sampler,
                               inf_j = inf_act, warm_restart = restart)
      }
    }
    if (warm_both) {
      r_given <- fit_native(FALSE)
      r_restart <- fit_native(TRUE)
      res <- if (r_restart$elbo > r_given$elbo) r_restart else r_given
    } else {
      res <- fit_native(TRUE)
    }
  }
  res$mu_act <- md + res$mu_act

  pr_sum <- .veb_prior_summary(res$g)
  mu <- rep(pr_sum$mean, d)
  va <- rep(pr_sum$var, d)
  lfsr_coef <- rep(pr_sum$lfsr, d)
  mu[active] <- res$mu_act
  va[active] <- res$va_act
  lfsr_coef[active] <- res$lfsr_act

  pm <- as.vector(Phi %*% mu)
  pv <- pmax(as.vector((Phi^2) %*% va), 0)

  ret <- list()
  if ("data" %in% output) {
    ret$data <- .expmix_df(list(x = x, s = s))
  }
  want_post <- intersect(output, c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr"))
  if (length(want_post) > 0L) {
    post <- list()
    if ("posterior_mean" %in% output) post$mean <- pm
    if ("posterior_sd" %in% output) post$sd <- sqrt(pv)
    if ("posterior_second_moment" %in% output) post$second_moment <- pm^2 + pv
    if ("lfsr" %in% output) {
      comps <- rep(list(.veb_prior_components(res$g)), d)
      comps[active] <- .veb_comp_rows(res$comp, length(active))
      post$lfsr <- .veb_curve_lfsr(Phi, md, comps, lfsr_coef, pr_sum$nonneg, pr_sum$nonpos)
    }
    ret$posterior <- .expmix_df(post)
  }

  pv_c <- pmax(va, 0)
  ret$coef <- .expmix_df(list(
    mean = mu,
    sd = sqrt(pv_c),
    second_moment = mu^2 + pv_c,
    lfsr = lfsr_coef
  ))

  if ("fitted_g" %in% output) {
    ret$fitted_g <- res$g
  }
  if ("log_likelihood" %in% output) {
    ret$log_likelihood <- structure(res$elbo, class = "logLik",
                                    df = .veb_df(prior_family, res$g, scale, fix_g),
                                    nobs = sum(obs))
  }
  if (need_sampler) {
    inact <- setdiff(seq_len(d), active)
    smp_act <- res$sampler_act
    g_fit <- res$g
    Phi_mat <- Phi
    ret$posterior_sampler <- function(nsamp) {
      Theta <- matrix(0, nsamp, d)
      if (length(inact) > 0L) {
        Theta[, inact] <- .veb_sample_prior(g_fit, nsamp, length(inact))
      }
      Theta[, active] <- smp_act(nsamp)
      Theta %*% t(Phi_mat)
    }
  }
  ret$diagnostics <- list(elbo_trace = res$trace, n_iter = res$n_iter, ll_zero = ll_zero,
                          converged = if (is.null(res$converged)) TRUE else res$converged)

  structure(ret, class = c("veb_reg", "ebnm", "list"))
}

#' Create a `flashier`-compatible structured-EBNM function from `veb_reg()`
#'
#' @description
#' Wraps [veb_reg()] with a fixed design matrix `Phi` into a closure
#' `function(x, s, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default())`
#' that can be passed directly to `flashier::flash()`, `flashier::flash_greedy()`,
#' or `flashier::flash_factors_init()`.
#'
#' @inheritParams veb_reg
#'
#' @return A function with signature `(x, s, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default())`.
#'
#' @export
veb_reg_generator <- function(Phi,
                              prior_family = "point_normal",
                              mode = 0,
                              scale = "estimate",
                              init = c("ridge", "zero"),
                              ridge = 0.05,
                              maxiter = 100L,
                              tol = 1e-7,
                              ...) {
  init <- match.arg(init)
  prior_family <- match.arg(prior_family, c("point_normal", "point_exponential",
                                            "normal_scale_mixture", "scale_normal", "ash",
                                            "scale_exponential", "normal"))
  if (inherits(Phi, "Matrix")) Phi <- as.matrix(Phi)
  if (!is.matrix(Phi) || !is.numeric(Phi) || nrow(Phi) < 1L || ncol(Phi) < 1L || any(!is.finite(Phi))) {
    stop("`Phi` must be a non-empty finite numeric matrix.", call. = FALSE)
  }
  .veb_check_controls(maxiter, tol, ridge)
  T_n <- nrow(Phi)
  force(prior_family); force(mode); force(scale)
  force(ridge); force(maxiter); force(tol)
  dots <- list(...)
  ## Sign of the curves for flashier's sign probe: non-negative for the
  ## exponential families with mode >= 0 on a non-negative basis.
  probe_nonneg <- prior_family %in% c("point_exponential", "scale_exponential") &&
    is.numeric(mode) && length(mode) == 1L && isTRUE(mode >= 0) && all(Phi >= 0)

  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    if (length(x) != T_n) {
      probe <- .veb_sign_probe(x, s, output, probe_nonneg)
      if (!is.null(probe)) return(probe)
      stop("`length(x)` (", length(x), ") must equal `nrow(Phi)` (", T_n, ").", call. = FALSE)
    }
    do.call(veb_reg, c(list(
      x = x, s = s, Phi = Phi, prior_family = prior_family,
      mode = mode, scale = scale, g_init = g_init, fix_g = fix_g,
      output = output, init = init, ridge = ridge,
      maxiter = maxiter, tol = tol
    ), dots))
  }
}
