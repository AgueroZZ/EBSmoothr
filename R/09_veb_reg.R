## Variational Empirical Bayes Linear Regression (veb_reg).
##
## Fits the known-variance normal linear regression model
##   x_i = (Phi %*% theta)_i + eps_i,   eps_i ~ N(0, s_i^2),
##   theta_j ~ iid g in G,
## via mean-field variational EM q(theta) = prod_j q_j(theta_j) following
## Kim, Wang, Carbonetto & Stephens (2024, JMLR 25(185): 1-59).
##
## Native closed-form variational EM backends are provided for:
##   - "point_normal", "normal", "normal_scale_mixture" (aliases "scale_normal", "ash")
##   - "point_exponential", "scale_exponential"
## All remaining `ebnm` prior families (e.g. "point_laplace", "generalized_binary",
## "unimodal*", "horseshoe", "npmle", "flat", "point_mass", or a custom
## `ebnm`-compatible function) are supported via a graph-colored generic `ebnm`
## CAVI backend.

.veb_ridge_solve <- function(G, b, ridge = 0.05) {
  k <- length(b)
  if (k == 0L) return(numeric(0))
  d <- diag(G)
  inv_sd <- 1 / sqrt(d)
  Gs <- (G * inv_sd) * rep(inv_sd, each = k)
  diag(Gs) <- diag(Gs) + ridge
  as.vector(inv_sd * solve(Gs, inv_sd * b))
}

.veb_is_diagonal_gram <- function(G_act, a_act, tol = 1e-12) {
  if (length(a_act) <= 1L) return(TRUE)
  off <- abs(G_act)
  diag(off) <- 0
  denom <- sqrt(outer(a_act, a_act))
  all(off <= tol * denom)
}

.veb_color_gram <- function(G, active, tol = 1e-12) {
  k <- length(active)
  if (k == 0L) return(list())
  if (k == 1L) return(list(active))
  G_act <- G[active, active, drop = FALSE]
  d <- diag(G_act)
  adj <- abs(G_act) > tol * sqrt(outer(d, d))
  diag(adj) <- FALSE
  colors <- integer(k)
  for (i in seq_len(k)) {
    nbrs <- which(adj[i, seq_len(i - 1L)])
    used <- if (length(nbrs)) colors[nbrs] else integer(0)
    c_val <- 1L
    while (c_val %in% used) c_val <- c_val + 1L
    colors[i] <- c_val
  }
  lapply(seq_len(max(colors)), function(c_val) active[colors == c_val])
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

## Normalize a "gammamix" with shape = 1 into canonical (scale[1] = 0, scale[-1] > 0)
.veb_normalize_expmix_g <- function(g) {
  if (!inherits(g, "gammamix") || any(g$shape != 1)) {
    stop("`g_init` must be a \"gammamix\" with all shapes equal to 1.", call. = FALSE)
  }
  w <- as.numeric(g$pi)
  sc <- as.numeric(g$scale)
  sh <- if (is.null(g$shift)) rep(0, length(w)) else rep(as.numeric(g$shift), length.out = length(w))
  if (length(unique(sh)) != 1L || any(sc < 0) || any(!is.finite(sc)) || any(!is.finite(w)) || any(w < 0)) {
    stop("`g_init` must have one common shift, non-negative scales, and non-negative weights.", call. = FALSE)
  }
  w <- w / sum(w)
  md <- sh[1L]
  w0 <- sum(w[sc == 0])
  pos <- which(sc > 0)
  if (length(pos) == 0L) {
    return(list(pi0 = 1, w = c(1, 0), grid = 1, mode = md, raw_g = g))
  }
  ord <- order(sc[pos])
  grid_u <- sc[pos[ord]]
  w_pos <- w[pos[ord]]
  ## Merge duplicate positive scales if any
  if (anyDuplicated(grid_u)) {
    ug <- unique(grid_u)
    w_pos <- vapply(ug, function(val) sum(w_pos[grid_u == val]), numeric(1))
    grid_u <- ug
  }
  list(pi0 = w0, w = c(w0, w_pos), grid = grid_u, mode = md, raw_g = g)
}

## Exact prior moments, sign support, and lfsr for unobserved coordinates (q_j^* = g)
.veb_prior_summary <- function(g, fallback_fn = NULL) {
  if (inherits(g, "normalmix")) {
    w <- as.numeric(g$pi); L <- length(w)
    m <- rep(as.numeric(g$mean), length.out = L)
    s <- rep(as.numeric(g$sd), length.out = L)
    mu <- sum(w * m); m2 <- sum(w * (m^2 + s^2)); v <- max(m2 - mu^2, 0)
    p_neg <- sum(w[s == 0 & m < 0]) +
      if (any(s > 0)) sum(w[s > 0] * stats::pnorm(0, mean = m[s > 0], sd = s[s > 0])) else 0
    p_pos <- sum(w[s == 0 & m > 0]) +
      if (any(s > 0)) sum(w[s > 0] * stats::pnorm(0, mean = m[s > 0], sd = s[s > 0], lower.tail = FALSE)) else 0
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(s[w > 0] == 0 & m[w > 0] >= 0)
    np <- all(s[w > 0] == 0 & m[w > 0] <= 0)
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = np, known = TRUE))
  }
  if (inherits(g, "gammamix")) {
    w <- as.numeric(g$pi); L <- length(w)
    sh <- if (is.null(g$shift)) rep(0, L) else rep(as.numeric(g$shift), length.out = L)
    sc <- rep(as.numeric(g$scale), length.out = L)
    a <- rep(as.numeric(g$shape), length.out = L)
    cm <- sh + a * sc; cv <- a * (sc^2)
    mu <- sum(w * cm); m2 <- sum(w * (cm^2 + cv)); v <- max(m2 - mu^2, 0)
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
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = FALSE, known = TRUE))
  }
  if (inherits(g, "laplacemix")) {
    w <- as.numeric(g$pi); L <- length(w)
    m <- rep(as.numeric(g$mean), length.out = L)
    sc <- rep(as.numeric(g$scale), length.out = L)
    mu <- sum(w * m); m2 <- sum(w * (m^2 + 2 * sc^2)); v <- max(m2 - mu^2, 0)
    p_neg <- 0; p_pos <- 0
    for (l in seq_len(L)) {
      if (w[l] == 0) next
      if (sc[l] == 0) {
        if (m[l] < 0) p_neg <- p_neg + w[l]
        if (m[l] > 0) p_pos <- p_pos + w[l]
      } else {
        pn_l <- if (m[l] >= 0) 0.5 * exp(-m[l] / sc[l]) else 1 - 0.5 * exp(m[l] / sc[l])
        p_neg <- p_neg + w[l] * pn_l
        p_pos <- p_pos + w[l] * (1 - pn_l)
      }
    }
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(sc[w > 0] == 0 & m[w > 0] >= 0)
    np <- all(sc[w > 0] == 0 & m[w > 0] <= 0)
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = np, known = TRUE))
  }
  if (inherits(g, "unimix")) {
    w <- as.numeric(g$pi); L <- length(w)
    lo <- pmin(as.numeric(g$a), as.numeric(g$b))
    hi <- pmax(as.numeric(g$a), as.numeric(g$b))
    cm <- 0.5 * (lo + hi); cv <- ((hi - lo)^2) / 12
    mu <- sum(w * cm); m2 <- sum(w * (cm^2 + cv)); v <- max(m2 - mu^2, 0)
    p_neg <- 0; p_pos <- 0
    for (l in seq_len(L)) {
      if (w[l] == 0) next
      if (hi[l] == lo[l]) {
        if (lo[l] < 0) p_neg <- p_neg + w[l]
        if (lo[l] > 0) p_pos <- p_pos + w[l]
      } else {
        p_neg <- p_neg + w[l] * min(max((0 - lo[l]) / (hi[l] - lo[l]), 0), 1)
        p_pos <- p_pos + w[l] * min(max((hi[l] - 0) / (hi[l] - lo[l]), 0), 1)
      }
    }
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(lo[w > 0] >= 0)
    np <- all(hi[w > 0] <= 0)
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = np, known = TRUE))
  }
  if (inherits(g, "tnormalmix")) {
    w <- as.numeric(g$pi); L <- length(w)
    m <- rep(as.numeric(g$mean), length.out = L)
    s <- rep(as.numeric(g$sd), length.out = L)
    lo <- rep(as.numeric(g$a), length.out = L)
    hi <- rep(as.numeric(g$b), length.out = L)
    cm <- numeric(L); cv <- numeric(L); p_neg <- 0; p_pos <- 0
    for (l in seq_len(L)) {
      if (w[l] == 0) next
      if (s[l] == 0 || lo[l] == hi[l]) {
        val <- if (s[l] == 0) m[l] else lo[l]
        cm[l] <- val; cv[l] <- 0
        if (val < 0) p_neg <- p_neg + w[l]
        if (val > 0) p_pos <- p_pos + w[l]
      } else {
        al <- (lo[l] - m[l]) / s[l]; bl <- (hi[l] - m[l]) / s[l]
        pa <- stats::pnorm(al); pb <- stats::pnorm(bl)
        Z <- max(pb - pa, 1e-300)
        da <- if (is.finite(al)) stats::dnorm(al) else 0
        db <- if (is.finite(bl)) stats::dnorm(bl) else 0
        ada <- if (is.finite(al)) al * da else 0
        bdb <- if (is.finite(bl)) bl * db else 0
        cm[l] <- m[l] + s[l] * (da - db) / Z
        cv[l] <- (s[l]^2) * max(1 + (ada - bdb) / Z - ((da - db) / Z)^2, 0)
        z0 <- (0 - m[l]) / s[l]
        p0 <- min(max((stats::pnorm(z0) - pa) / Z, 0), 1)
        p_neg <- p_neg + w[l] * p0
        p_pos <- p_pos + w[l] * (1 - p0)
      }
    }
    mu <- sum(w * cm); m2 <- sum(w * (cm^2 + cv)); v <- max(m2 - mu^2, 0)
    lfsr <- pmin(pmax(1 - max(p_neg, p_pos), 0), 1)
    nn <- all(ifelse(s[w > 0] == 0, m[w > 0] >= 0, lo[w > 0] >= 0))
    np <- all(ifelse(s[w > 0] == 0, m[w > 0] <= 0, hi[w > 0] <= 0))
    return(list(mean = mu, var = v, lfsr = lfsr, nonneg = nn, nonpos = np, known = TRUE))
  }
  if (!is.null(fallback_fn) && !is.null(g)) {
    fb <- tryCatch(
      fallback_fn(x = 0, s = Inf, g_init = g, fix_g = TRUE,
                  output = c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr")),
      error = function(e) NULL
    )
    if (!is.null(fb) && !is.null(fb$posterior)) {
      pm <- as.numeric(fb$posterior$mean[1L])
      pv <- if (!is.null(fb$posterior$sd)) as.numeric(fb$posterior$sd[1L])^2 else 0
      lf <- if (!is.null(fb$posterior$lfsr)) as.numeric(fb$posterior$lfsr[1L]) else NA_real_
      return(list(mean = pm, var = pv, lfsr = lf, nonneg = FALSE, nonpos = FALSE, known = TRUE))
    }
  }
  list(mean = 0, var = NA_real_, lfsr = NA_real_, nonneg = FALSE, nonpos = FALSE, known = FALSE)
}

## Sample `nsamp x m` iid draws directly from a fitted 1-D prior `g`
.veb_sample_prior <- function(g, nsamp, m, fallback_fn = NULL) {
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
  if (inherits(g, "laplacemix")) {
    w <- pmax(as.numeric(g$pi), 0); w <- w / sum(w); L <- length(w)
    mn <- rep(as.numeric(g$mean), length.out = L)
    sc <- rep(as.numeric(g$scale), length.out = L)
    cj <- sample.int(L, N, replace = TRUE, prob = w)
    vals <- mn[cj]
    nz <- which(sc[cj] > 0)
    if (length(nz)) {
      sgn <- ifelse(stats::runif(length(nz)) < 0.5, -1, 1)
      vals[nz] <- vals[nz] + sc[cj[nz]] * sgn * stats::rexp(length(nz))
    }
    return(matrix(vals, nsamp, m))
  }
  if (inherits(g, "unimix")) {
    w <- pmax(as.numeric(g$pi), 0); w <- w / sum(w); L <- length(w)
    lo <- pmin(as.numeric(g$a), as.numeric(g$b))
    hi <- pmax(as.numeric(g$a), as.numeric(g$b))
    cj <- sample.int(L, N, replace = TRUE, prob = w)
    vals <- ifelse(hi[cj] > lo[cj], stats::runif(N, min = lo[cj], max = hi[cj]), lo[cj])
    return(matrix(vals, nsamp, m))
  }
  if (inherits(g, "tnormalmix")) {
    w <- pmax(as.numeric(g$pi), 0); w <- w / sum(w); L <- length(w)
    mn <- rep(as.numeric(g$mean), length.out = L)
    sd <- rep(as.numeric(g$sd), length.out = L)
    lo <- rep(as.numeric(g$a), length.out = L)
    hi <- rep(as.numeric(g$b), length.out = L)
    cj <- sample.int(L, N, replace = TRUE, prob = w)
    vals <- mn[cj]
    nz <- which(sd[cj] > 0 & hi[cj] > lo[cj])
    if (length(nz)) {
      k_idx <- cj[nz]
      al <- (lo[k_idx] - mn[k_idx]) / sd[k_idx]
      bl <- (hi[k_idx] - mn[k_idx]) / sd[k_idx]
      pa <- stats::pnorm(al); pb <- stats::pnorm(bl)
      u <- pa + (pb - pa) * stats::runif(length(nz))
      z <- stats::qnorm(pmin(pmax(u, .Machine$double.eps), 1 - .Machine$double.eps))
      vals[nz] <- pmin(pmax(mn[k_idx] + sd[k_idx] * z, lo[k_idx]), hi[k_idx])
    }
    return(matrix(vals, nsamp, m))
  }
  if (!is.null(fallback_fn) && !is.null(g)) {
    fb <- tryCatch(
      fallback_fn(x = rep(0, m), s = rep(Inf, m), g_init = g, fix_g = TRUE, output = "posterior_sampler"),
      error = function(e) NULL
    )
    if (!is.null(fb) && is.function(fb$posterior_sampler)) {
      return(fb$posterior_sampler(nsamp))
    }
  }
  pr <- .veb_prior_summary(g)
  sd0 <- if (is.finite(pr$var) && pr$var > 0) sqrt(pr$var) else 0
  if (sd0 == 0) return(matrix(pr$mean, nsamp, m))
  matrix(stats::rnorm(N, pr$mean, sd0), nsamp, m)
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

## Exact coordinate-level lfsr for point/scale-exponential variational posterior
.veb_expmix_lfsr <- function(Phi_resp, z_last, s_tilde, grid, mode = 0) {
  k <- nrow(Phi_resp)
  if (mode == 0) return(pmin(pmax(Phi_resp[, 1L], 0), 1))
  if (mode > 0) return(rep(0, k))
  ## mode < 0: theta_j = mode + s_tilde[j] * Z, Z ~ N(-t_jl, 1) truncated to [0, Inf)
  c_cut <- (-mode) / s_tilde
  p_pos <- numeric(k)
  for (l in seq_along(grid)) {
    w_l <- Phi_resp[, l + 1L]
    tj <- s_tilde / grid[l] - z_last / s_tilde
    lp_num <- stats::pnorm(tj + c_cut, lower.tail = FALSE, log.p = TRUE)
    lp_den <- stats::pnorm(tj, lower.tail = FALSE, log.p = TRUE)
    p_pos <- p_pos + w_l * pmin(pmax(exp(lp_num - lp_den), 0), 1)
  }
  p_neg <- 1 - p_pos
  pmin(pmax(1 - pmax(p_pos, p_neg), 0), 1)
}

## Exact curve-level lfsr for l_i = sum_j Phi_{ij} theta_j under factorized q(theta)
.veb_curve_lfsr <- function(Phi, pm, pv, lfsr_coef, prior_nonneg = FALSE, prior_nonpos = FALSE) {
  T_n <- nrow(Phi)
  out <- numeric(T_n)
  psd <- sqrt(pmax(pv, 0))
  for (i in seq_len(T_n)) {
    row_i <- Phi[i, ]
    nz <- which(row_i != 0)
    if (length(nz) == 0L) {
      out[i] <- 1
    } else if (length(nz) == 1L) {
      out[i] <- lfsr_coef[nz[1L]]
    } else if ((prior_nonneg || prior_nonpos) && (all(row_i[nz] > 0) || all(row_i[nz] < 0))) {
      ## Same-signed non-zero sum of independent one-sided variables: 0 iff every active term is 0
      out[i] <- if (anyNA(lfsr_coef[nz])) NA_real_ else prod(pmin(pmax(lfsr_coef[nz], 0), 1))
    } else if (psd[i] > 0) {
      p_pos <- stats::pnorm(0, mean = pm[i], sd = psd[i], lower.tail = FALSE)
      p_neg <- stats::pnorm(0, mean = pm[i], sd = psd[i])
      out[i] <- pmin(pmax(1 - max(p_pos, p_neg), 0), 1)
    } else {
      out[i] <- if (pm[i] == 0) 1 else 0
    }
  }
  out
}

## Native Variational EM for normal, point_normal, and normal_scale_mixture
.veb_fit_normal_family <- function(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                                   c0, ll_mode, family, mode, scale, g_init, fix_g,
                                   init, ridge, maxiter, tol, need_sampler) {
  k <- length(a_act)
  s_tilde <- 1 / sqrt(a_act)
  s2_tilde <- 1 / a_act
  mu0 <- if (init == "ridge") .veb_ridge_solve(G_act, b_act, ridge) else rep(0, k)
  sigma2_min <- 1e-16 * min(s2_tilde)

  if (family %in% c("point_normal", "normal")) {
    is_pn <- identical(family, "point_normal")
    if (!is.null(g_init) && !inherits(g_init, "normalmix")) {
      stop("For ", family, ", `g_init` must be of class \"normalmix\".", call. = FALSE)
    }
    scale_fixed <- !identical(scale, "estimate")
    if (fix_g) {
      if (length(g_init$sd) == 1L) {
        pi0 <- if (g_init$sd[1L] == 0) 1 else 0
        sigma2 <- g_init$sd[1L]^2
      } else {
        pi0 <- g_init$pi[1L]
        sigma2 <- g_init$sd[2L]^2
      }
      if (pi0 >= 1 || sigma2 <= 0) {
        g_out <- if (fix_g) g_init else if (is_pn) .veb_normmix_g(c(1, 0), mode, c(0, 0)) else .veb_normmix_g(1, mode, 0)
        return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                    g = g_out, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                    sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
      }
    } else {
      pi0 <- if (!is_pn) 0 else if (!is.null(g_init) && length(g_init$pi) >= 2L) {
        min(max(g_init$pi[1L], 1e-8), 1 - 1e-8)
      } else 0.5
      if (scale_fixed) {
        if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
          stop("For ", family, ", `scale` must be \"estimate\" or a positive scalar.", call. = FALSE)
        }
        sigma2 <- as.numeric(scale)^2
      } else if (!is.null(g_init) && max(g_init$sd) > 0) {
        sigma2 <- max(g_init$sd)^2
      } else {
        sigma2 <- max(mean(mu0^2), mean((b_act / a_act)^2), mean(s2_tilde))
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
        nkl_v[j] <- logm + 0.5 * (log(2 * pi * v_j) + ((z_j - pm_j)^2 + pv_j) / v_j)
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

    for (it in seq_len(maxiter)) {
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
          max(abs(mu_act - mu_prev)) <= tol * (max(max(abs(mu_act)), max(s_tilde)))) break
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
                  sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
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
                sampler_act = sampler_fn))
  }

  ## normal_scale_mixture ("scale_normal", "ash")
  if (!is.null(g_init) && !inherits(g_init, "normalmix")) {
    stop("For normal_scale_mixture, `g_init` must be of class \"normalmix\".", call. = FALSE)
  }
  if (fix_g) {
    sd_grid <- as.numeric(g_init$sd)
    w <- as.numeric(g_init$pi)
  } else if (!identical(scale, "estimate")) {
    if (!is.numeric(scale) || any(!is.finite(scale)) || any(scale < 0) || all(scale == 0)) {
      stop("`scale` must be \"estimate\" or a numeric vector of non-negative scales (at least one > 0).", call. = FALSE)
    }
    sd_grid <- sort(unique(c(0, as.numeric(scale))))
    w <- rep(1 / length(sd_grid), length(sd_grid))
    w[1L] <- 0.5; w[-1L] <- 0.5 / (length(sd_grid) - 1L)
  } else if (!is.null(g_init)) {
    sd_grid <- as.numeric(g_init$sd)
    w <- pmax(as.numeric(g_init$pi), 1e-12); w <- w / sum(w)
  } else {
    sd_grid <- .veb_default_sd_grid(pmax(abs(b_act / a_act), abs(mu0)), s_tilde)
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
      pv_j <- max(sum(phi * (v_vec + m_vec^2)) - pm_j^2, 0)
      nkl_v[j] <- logm + 0.5 * (log(2 * pi * v_j) + ((z_j - pm_j)^2 + pv_j) / v_j)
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

  for (it in seq_len(maxiter)) {
    mu_prev <- mu_act
    ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
    st <- estep_nsm(mu_act, w, ord_j)
    mu_act <- st$mu
    bound <- st$bound
    g_changed <- FALSE
    if (!fix_g) {
      w_old <- pmax(w, 1e-300)
      w <- pmax(colMeans(st$Pr), 1e-15)
      w <- w / sum(w)
      g_changed <- max(abs(w - w_old)) > 0
      if (g_changed) bound <- bound + sum(st$Pr %*% log(w / w_old))
    }
    trace <- c(trace, bound)
    if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
          max(abs(mu_act - mu_prev)) <= tol * (max(max(abs(mu_act)), max(s_tilde)))) break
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
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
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
       sampler_act = sampler_fn)
}

## Native Variational EM for point_exponential and scale_exponential
.veb_fit_exp_family <- function(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                                c0, ll_mode, family, mode, scale, g_init, fix_g,
                                init, ridge, maxiter, tol, need_sampler) {
  k <- length(a_act)
  s_tilde <- 1 / sqrt(a_act)
  mu0 <- if (init == "ridge") pmax(.veb_ridge_solve(G_act, b_act, ridge), 0) else rep(0, k)
  tau_min <- 1e-10 * min(s_tilde)

  g_norm <- if (!is.null(g_init)) .veb_normalize_expmix_g(g_init) else NULL

  if (identical(family, "point_exponential")) {
    scale_fixed <- !identical(scale, "estimate")
    if (fix_g) {
      if (length(g_norm$grid) > 1L) {
        stop("For point_exponential with `fix_g = TRUE`, `g_init` must have at most one positive exponential scale.", call. = FALSE)
      }
      pi0 <- g_norm$pi0; tau <- g_norm$grid[1L]
      if (pi0 >= 1) {
        return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                    g = g_init, elbo = ll_mode, trace = ll_mode, n_iter = 0L,
                    sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
      }
    } else {
      pi0 <- if (!is.null(g_norm)) min(max(g_norm$pi0, 1e-8), 1 - 1e-8) else 0.5
      if (scale_fixed) {
        if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
          stop("For point_exponential, `scale` must be \"estimate\" or a positive scalar.", call. = FALSE)
        }
        tau <- as.numeric(scale)
      } else if (!is.null(g_norm) && g_norm$pi0 < 1) {
        tau <- max(g_norm$grid[1L], tau_min)
      } else {
        tau <- max(if (any(mu0 > 0)) mean(mu0[mu0 > 0]) else 0,
                   mean(pmax(b_act / a_act, 0)), mean(s_tilde))
      }
    }

    estep_pe <- function(mu_v, pi0_v, tau_v, ord_j = seq_len(k)) {
      r_g <- b_act - as.vector(G_act %*% mu_v)
      va_v <- numeric(k); q0_v <- numeric(k); zl_v <- numeric(k); nkl_v <- numeric(k)
      for (j in ord_j) {
        mu_old <- mu_v[j]; z_j <- mu_old + r_g[j] / a_act[j]; s_j <- s_tilde[j]
        cmp <- .expmix_components(z_j, s_j, mode = 0, scale = tau_v)
        lw0 <- if (pi0_v > 0) log(pi0_v) + cmp$ll[1L, 1L] else -Inf
        lw1 <- if (pi0_v < 1) log1p(-pi0_v) + cmp$ll[1L, 2L] else -Inf
        mx <- max(lw0, lw1); logm <- mx + log(exp(lw0 - mx) + exp(lw1 - mx))
        p1 <- exp(lw1 - logm); pm_j <- p1 * s_j * cmp$h[1L, 1L]
        pv_j <- max(p1 * (s_j^2) * cmp$m2[1L, 1L] - pm_j^2, 0)
        nkl_v[j] <- logm + 0.5 * (log(2 * pi * s_j^2) + ((z_j - pm_j)^2 + pv_j) / (s_j^2))
        if (pm_j != mu_old) {
          r_g <- r_g - G_act[, j] * (pm_j - mu_old)
          mu_v[j] <- pm_j
        }
        va_v[j] <- pv_j; q0_v[j] <- 1 - p1; zl_v[j] <- z_j
      }
      fit_obs <- as.vector(Phi_obs_act %*% mu_v)
      bnd <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
      list(mu = mu_v, va = va_v, q0 = q0_v, zl = zl_v, neg_kl = nkl_v, bound = bnd)
    }

    mu_act <- mu0
    trace <- numeric(0)
    g_changed <- FALSE
    st <- NULL

    for (it in seq_len(maxiter)) {
      mu_prev <- mu_act
      ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
      st <- estep_pe(mu_act, pi0, tau, ord_j)
      mu_act <- st$mu
      bound <- st$bound
      g_changed <- FALSE
      if (!fix_g) {
        pi0_old <- pi0; tau_old <- tau
        pi0 <- min(max(mean(st$q0), 1e-8), 1 - 1e-8)
        s1 <- sum(1 - st$q0)
        if (!scale_fixed && s1 > 1e-12) {
          tau <- max(sum(mu_act) / s1, tau_min)
        }
        g_changed <- (pi0 != pi0_old) || (tau != tau_old)
        if (g_changed) {
          adj <- st$q0 * log(pi0 / pi0_old) +
            (1 - st$q0) * log((1 - pi0) / (1 - pi0_old)) -
            (1 - st$q0) * log(tau / tau_old) - mu_act * (1 / tau - 1 / tau_old)
          bound <- bound + sum(adj)
        }
      }
      trace <- c(trace, bound)
      if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
          max(abs(mu_act - mu_prev)) <= tol * (max(max(abs(mu_act)), max(s_tilde)))) break
    }

    if (!fix_g && g_changed) {
      st <- estep_pe(mu_act, pi0, tau, seq_len(k))
      mu_act <- st$mu
      bound <- st$bound
      trace[length(trace)] <- bound
    }

    if (!fix_g && ll_mode >= bound) {
      g_out <- .expmix_g(c(1, 0), tau, mode)
      return(list(mu_act = rep(0, k), va_act = rep(0, k), lfsr_act = rep(if (mode == 0) 1 else 0, k),
                  g = g_out, elbo = ll_mode, trace = c(trace, ll_mode), n_iter = length(trace),
                  sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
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
            tj <- st_sd[j] / tau_s - zl[j] / st_sd[j]
            logp <- stats::pnorm(tj, lower.tail = FALSE, log.p = TRUE) + log(stats::runif(sum(nz)))
            zp <- stats::qnorm(logp, lower.tail = FALSE, log.p = TRUE)
            out[nz, j] <- md + st_sd[j] * pmax(zp - tj, 0)
          }
        }
        out
      }
    } else NULL
    return(list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_out,
                g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
                sampler_act = sampler_fn))
  }

  ## scale_exponential
  if (fix_g) {
    grid <- g_norm$grid
    w <- g_norm$w
  } else if (!identical(scale, "estimate")) {
    if (!is.numeric(scale) || any(!is.finite(scale)) || any(scale <= 0)) {
      stop("For scale_exponential, `scale` must be \"estimate\" or a vector of positive scales.", call. = FALSE)
    }
    grid <- sort(as.numeric(scale))
    w <- c(0.5, rep(0.5 / length(grid), length(grid)))
  } else if (!is.null(g_norm)) {
    grid <- g_norm$grid
    w <- pmax(g_norm$w, 1e-12); w <- w / sum(w)
  } else {
    grid <- .expmix_default_scale(pmax(b_act / a_act, mu0, 0), s_tilde, mode = 0)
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
    Pr <- matrix(0, k, L)
    for (j in ord_j) {
      mu_old <- mu_v[j]; z_j <- mu_old + r_g[j] / a_act[j]; s_j <- s_tilde[j]
      cmp <- .expmix_components(z_j, s_j, mode = 0, scale = grid)
      lw <- log_w + as.numeric(cmp$ll[1L, ])
      mx <- max(lw); logm <- mx + log(sum(exp(lw - mx)))
      phi <- exp(lw - logm)
      pm_j <- s_j * sum(phi[-1L] * cmp$h[1L, ])
      pv_j <- max((s_j^2) * sum(phi[-1L] * cmp$m2[1L, ]) - pm_j^2, 0)
      nkl_v[j] <- logm + 0.5 * (log(2 * pi * s_j^2) + ((z_j - pm_j)^2 + pv_j) / (s_j^2))
      if (pm_j != mu_old) {
        r_g <- r_g - G_act[, j] * (pm_j - mu_old)
        mu_v[j] <- pm_j
      }
      va_v[j] <- pv_j; Pr[j, ] <- phi; zl_v[j] <- z_j
    }
    fit_obs <- as.vector(Phi_obs_act %*% mu_v)
    bnd <- c0 - 0.5 * (sum(w_obs * (x_obs_star - fit_obs)^2) + sum(a_act * va_v)) + sum(nkl_v)
    list(mu = mu_v, va = va_v, Pr = Pr, zl = zl_v, neg_kl = nkl_v, bound = bnd)
  }

  mu_act <- mu0
  trace <- numeric(0)
  g_changed <- FALSE
  st <- NULL

  for (it in seq_len(maxiter)) {
    mu_prev <- mu_act
    ord_j <- if (it %% 2L == 1L) seq_len(k) else rev(seq_len(k))
    st <- estep_se(mu_act, w, ord_j)
    mu_act <- st$mu
    bound <- st$bound
    g_changed <- FALSE
    if (!fix_g) {
      w_old <- pmax(w, 1e-300)
      w <- pmax(colMeans(st$Pr), 1e-15)
      w <- w / sum(w)
      g_changed <- max(abs(w - w_old)) > 0
      if (g_changed) bound <- bound + sum(st$Pr %*% log(w / w_old))
    }
    trace <- c(trace, bound)
    if (it > 1L && abs(bound - trace[it - 1L]) < tol * (1 + abs(bound)) &&
          max(abs(mu_act - mu_prev)) <= tol * (max(max(abs(mu_act)), max(s_tilde)))) break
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
                sampler_act = if (need_sampler) function(ns) matrix(mode, ns, k) else NULL))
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
          logp <- stats::pnorm(tj, lower.tail = FALSE, log.p = TRUE) + log(stats::runif(sum(nz)))
          zp <- stats::qnorm(logp, lower.tail = FALSE, log.p = TRUE)
          out[nz, j] <- md + st_sd[j] * pmax(zp - tj, 0)
        }
      }
      out
    }
  } else NULL

  list(mu_act = mu_act, va_act = st$va, lfsr_act = lfsr_out,
       g = g_out, elbo = bound, trace = trace, n_iter = length(trace),
       sampler_act = sampler_fn)
}

## Build a clean `ebnm` wrapper respecting family-specific `mode` / `scale` signatures
.veb_make_ebnm_fn <- function(prior_family, mode, scale, mode_missing, scale_missing, dots) {
  if (is.function(prior_family)) return(prior_family)
  fam <- prior_family
  md <- if (identical(fam, "generalized_binary") && mode_missing) "estimate" else mode
  sc <- if (identical(fam, "generalized_binary") && scale_missing) 0.2 else scale
  pass_mode <- !(fam %in% c("flat", "npmle"))
  pass_scale <- !(fam %in% c("flat", "point_mass"))

  function(x, s, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    args <- list(x = x, s = s, prior_family = fam, g_init = g_init, fix_g = isTRUE(fix_g), output = output)
    if (!isTRUE(fix_g)) {
      if (pass_mode) args$mode <- md
      if (pass_scale) args$scale <- sc
    }
    do.call(ebnm::ebnm, c(args, dots))
  }
}

## Generic colored-CAVI backend for arbitrary `ebnm` prior families or custom functions
.veb_fit_generic_ebnm <- function(G, active, a_act, b_act, x_obs, w_obs, Phi_obs_act,
                                  c0, ebnm_fn, g_init, fix_g,
                                  init, ridge, nonneg_hint, maxiter, tol, need_sampler) {
  k <- length(active)
  G_act <- G[active, active, drop = FALSE]
  s_tilde <- 1 / sqrt(a_act)
  groups_rel <- .veb_color_gram(G_act, seq_len(k))

  call_safe <- function(x_in, s_in, g_in, fg, want_sampler = FALSE) {
    if (isTRUE(fg) && !is.null(g_in)) {
      pm0 <- .veb_prior_summary(g_in)
      if (pm0$known && is.finite(pm0$var) && pm0$var == 0) {
        m0 <- pm0$mean; n_i <- length(x_in)
        return(list(
          pm = rep(m0, n_i), pv = rep(0, n_i), lfsr = rep(if (m0 == 0) 1 else 0, n_i),
          ll = sum(stats::dnorm(x_in, mean = m0, sd = s_in, log = TRUE)),
          fitted_g = g_in,
          sampler = if (want_sampler) function(ns) matrix(m0, ns, n_i) else NULL
        ))
      }
    }
    req <- c("posterior_mean", "posterior_sd", "posterior_second_moment",
             "lfsr", "fitted_g", "log_likelihood")
    if (want_sampler) req <- c(req, "posterior_sampler")
    fit <- suppressWarnings(
      ebnm_fn(x = as.numeric(x_in), s = as.numeric(s_in),
              g_init = g_in, fix_g = fg, output = req)
    )
    pm <- as.numeric(fit$posterior$mean)
    m2 <- if (!is.null(fit$posterior$second_moment)) {
      as.numeric(fit$posterior$second_moment)
    } else {
      pm^2 + as.numeric(fit$posterior$sd)^2
    }
    lfsr <- if (!is.null(fit$posterior$lfsr)) as.numeric(fit$posterior$lfsr) else rep(NA_real_, length(pm))
    list(pm = pm, pv = pmax(m2 - pm^2, 0), lfsr = lfsr,
         ll = as.numeric(fit$log_likelihood), fitted_g = fit$fitted_g,
         sampler = fit$posterior_sampler)
  }

  mu_act <- if (init == "ridge") .veb_ridge_solve(G_act, b_act, ridge) else rep(0, k)
  if (nonneg_hint) mu_act <- pmax(mu_act, 0)
  va_act <- rep(0, k); lfsr_act <- rep(NA_real_, k)

  g_curr <- if (fix_g || !is.null(g_init)) {
    g_init
  } else {
    call_safe(b_act / a_act, s_tilde, NULL, FALSE)$fitted_g
  }

  sweep_once <- function(mu_v, va_v, g_v, want_samplers = FALSE) {
    neg_kl <- numeric(length(groups_rel))
    samplers <- if (want_samplers) vector("list", length(groups_rel)) else NULL
    lfsr_v <- rep(NA_real_, k)
    for (ci in seq_along(groups_rel)) {
      idx <- groups_rel[[ci]]
      pred <- as.vector(G_act[idx, , drop = FALSE] %*% mu_v)
      z_c <- mu_v[idx] + (b_act[idx] - pred) / a_act[idx]
      res <- call_safe(z_c, s_tilde[idx], g_v, TRUE, want_sampler = want_samplers)
      mu_v[idx] <- res$pm; va_v[idx] <- res$pv; lfsr_v[idx] <- res$lfsr
      neg_kl[ci] <- res$ll + 0.5 * sum(log(2 * pi * s_tilde[idx]^2) +
                                         ((z_c - res$pm)^2 + res$pv) / s_tilde[idx]^2)
      if (want_samplers) samplers[[ci]] <- res$sampler
    }
    fit_obs <- as.vector(Phi_obs_act %*% mu_v)
    elbo <- c0 - 0.5 * (sum(w_obs * (x_obs - fit_obs)^2) + sum(a_act * va_v)) + sum(neg_kl)
    list(mu = mu_v, va = va_v, lfsr = lfsr_v, elbo = elbo, samplers = samplers)
  }

  st <- sweep_once(mu_act, va_act, g_curr)
  mu_act <- st$mu; va_act <- st$va; lfsr_act <- st$lfsr; elbo_curr <- st$elbo
  trace <- elbo_curr

  for (it in seq_len(maxiter)) {
    prev <- elbo_curr; mu_prev <- mu_act
    st <- sweep_once(mu_act, va_act, g_curr)
    mu_act <- st$mu; va_act <- st$va; lfsr_act <- st$lfsr; elbo_curr <- st$elbo
    if (!fix_g) {
      z_act <- mu_act + (b_act - as.vector(G_act %*% mu_act)) / a_act
      g_prop <- call_safe(z_act, s_tilde, NULL, FALSE)$fitted_g
      cand <- sweep_once(mu_act, va_act, g_prop)
      if (is.finite(cand$elbo) && cand$elbo >= elbo_curr - 1e-10) {
        g_curr <- g_prop; mu_act <- cand$mu; va_act <- cand$va
        lfsr_act <- cand$lfsr; elbo_curr <- cand$elbo
      }
    }
    trace <- c(trace, elbo_curr)
    elbo_conv <- if (is.finite(elbo_curr) && is.finite(prev)) {
      abs(elbo_curr - prev) < tol * (1 + abs(elbo_curr))
    } else TRUE
    if (elbo_conv && max(abs(mu_act - mu_prev)) <= tol * (max(max(abs(mu_act)), max(s_tilde)))) break
  }

  ## Check null-like prior strictly inside the prior family G via `ebnm_fn` itself
  if (!fix_g) {
    g_zero_cand <- tryCatch(call_safe(rep(0, k), s_tilde, NULL, FALSE)$fitted_g, error = function(e) NULL)
    if (!is.null(g_zero_cand)) {
      cand0 <- tryCatch(sweep_once(rep(0, k), rep(0, k), g_zero_cand), error = function(e) NULL)
      if (!is.null(cand0) && is.finite(cand0$elbo) && cand0$elbo > elbo_curr + 1e-12) {
        g_curr <- g_zero_cand
        mu_act <- cand0$mu; va_act <- cand0$va; lfsr_act <- cand0$lfsr
        elbo_curr <- cand0$elbo
        trace <- c(trace, elbo_curr)
      }
    }
  }

  sampler_fn <- if (need_sampler) {
    st_s <- sweep_once(mu_act, va_act, g_curr, want_samplers = TRUE)
    grps <- groups_rel; smps <- st_s$samplers
    function(ns) {
      out <- matrix(0, ns, k)
      for (ci in seq_along(grps)) out[, grps[[ci]]] <- smps[[ci]](ns)
      out
    }
  } else NULL

  list(mu_act = mu_act, va_act = va_act, lfsr_act = lfsr_act,
       g = g_curr, elbo = elbo_curr, trace = trace, n_iter = length(trace),
       sampler_act = sampler_fn)
}

#' Variational empirical Bayes linear regression (`veb_reg`)
#'
#' @description
#' Fits the known-variance empirical Bayes multiple linear regression model
#' \deqn{x_i = (\Phi \theta)_i + \varepsilon_i, \quad \varepsilon_i \sim N(0, s_i^2), \quad \theta_j \stackrel{\mathrm{iid}}{\sim} g \in \mathcal{G}}
#' via mean-field variational EM \eqn{q(\theta) = \prod_{j=1}^d q_j(\theta_j)}
#' (Kim, Wang, Carbonetto & Stephens, 2024). Updating each coordinate
#' \eqn{q_j(\theta_j)} reduces to a scalar empirical Bayes normal-means (EBNM)
#' problem on partial residuals.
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
#' @param prior_family Prior family for the regression coefficients
#'   \eqn{\theta_j}: either a character string naming a prior family—such as
#'   `"point_normal"`, `"point_exponential"`, `"normal_scale_mixture"` (or
#'   aliases `"scale_normal"`, `"ash"`), `"scale_exponential"`, `"normal"`,
#'   `"point_laplace"`, `"generalized_binary"`, `"unimodal"`,
#'   `"unimodal_symmetric"`, `"unimodal_nonnegative"`,
#'   `"unimodal_nonpositive"`, `"horseshoe"`, `"npmle"`, `"flat"`, or
#'   `"point_mass"`—or a custom `ebnm`-style function
#'   `function(x, s, g_init, fix_g, output)`.
#' @param mode Prior mode (numeric scalar, default `0`, or `"estimate"` for
#'   `ebnm` families supporting an estimated mode).
#' @param scale Either `"estimate"` (default) or positive prior scale(s).
#' @param g_init Optional initial prior object (e.g. `"normalmix"` or
#'   `"gammamix"` from a previous fit). Required when `fix_g = TRUE`.
#' @param fix_g Logical; if `TRUE`, hold `g_init` fixed and run only the
#'   variational E-step.
#' @param output Character vector of requested outputs, following
#'   [ebnm::ebnm_output_default()] and [ebnm::ebnm_output_all()].
#' @param init Initialization strategy for active coefficients: `"ridge"`
#'   (default, diagonally preconditioned ridge WLS as recommended by Kim et al.,
#'   2024, Appendix C.2) or `"zero"`.
#' @param ridge Relative ridge penalty used when `init = "ridge"` (default
#'   `0.05`).
#' @param maxiter Maximum number of variational EM iterations (default `100L`).
#' @param tol Relative ELBO convergence tolerance (default `1e-7`).
#' @param ... Additional arguments passed to [ebnm::ebnm()] when using a generic
#'   `ebnm` prior family.
#'
#' @return An object of class `c("veb_reg", "ebnm", "list")` containing (as
#'   requested by `output`):
#'   \itemize{
#'     \item `data`: data frame with columns `x` and `s`.
#'     \item `posterior`: data frame of curve/predictor moments on
#'       \eqn{\ell = \Phi \theta} (`mean`, `sd`, `second_moment`, `lfsr`).
#'     \item `coef`: data frame of coefficient moments on \eqn{\theta} (`mean`,
#'       `sd`, `second_moment`, `lfsr`).
#'     \item `fitted_g`: estimated (or fixed) 1-D prior \eqn{\hat{g}}.
#'     \item `log_likelihood`: variational lower bound (ELBO), of class
#'       `"logLik"`.
#'     \item `posterior_sampler`: function `function(nsamp)` drawing `nsamp x T`
#'       variational posterior samples of \eqn{\ell = \Phi \theta} (when
#'       `"posterior_sampler" %in% output`).
#'     \item `diagnostics`: list with `elbo_trace`, `n_iter`, and `ll_zero`.
#'   }
#'
#' @references
#' Kim, Y., Wang, W., Carbonetto, P., & Stephens, M. (2024). A flexible
#' empirical Bayes approach to multiple linear regression, and connections with
#' penalized regression. *Journal of Machine Learning Research*, 25(185), 1–59.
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
                      "normal_scale_mixture", "scale_normal", "scale_exponential",
                      "normal", "point_laplace", "generalized_binary",
                      "unimodal", "unimodal_symmetric", "unimodal_nonnegative",
                      "unimodal_nonpositive", "horseshoe", "npmle", "flat", "point_mass", "ash"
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
  mode_missing <- missing(mode)
  scale_missing <- missing(scale)
  init <- match.arg(init)
  if (is.null(output)) output <- ebnm::ebnm_output_default()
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

  custom_fn <- is.function(prior_family)
  if (!custom_fn) {
    prior_family <- match.arg(prior_family)
    if (prior_family %in% c("scale_normal", "ash")) prior_family <- "normal_scale_mixture"
  }
  dots <- list(...)
  generic_ebnm_fn <- if (custom_fn || !(prior_family %in% c("scale_exponential"))) {
    .veb_make_ebnm_fn(prior_family, mode, scale, mode_missing, scale_missing, dots)
  } else NULL

  x_obs <- x[obs]; s_obs <- s[obs]; w_obs <- 1 / (s_obs^2)
  Phi_obs <- Phi[obs, , drop = FALSE]
  c0 <- -0.5 * sum(log(2 * pi * s_obs^2))
  ll_zero <- c0 - 0.5 * sum(w_obs * x_obs^2)

  G <- crossprod(Phi_obs, Phi_obs * w_obs)
  G <- 0.5 * (G + t(G))
  g_diag <- diag(G)
  active <- which(g_diag > 0 & is.finite(1 / g_diag))
  need_sampler <- "posterior_sampler" %in% output

  native_families <- c("point_normal", "normal", "normal_scale_mixture",
                       "point_exponential", "scale_exponential")
  has_inf_sd <- fix_g && !is.null(g_init) && inherits(g_init, "normalmix") && any(!is.finite(g_init$sd))
  use_native <- !custom_fn && !has_inf_sd && (prior_family %in% native_families) &&
    (fix_g || (is.numeric(mode) && length(mode) == 1L && is.finite(mode)))

  if (!custom_fn && (prior_family %in% native_families) && !use_native && !identical(mode, "estimate")) {
    stop("`mode` must be a finite scalar (or \"estimate\" where supported).", call. = FALSE)
  }

  ## Degenerate case: all columns of Phi vanish on observed locations
  if (length(active) == 0L) {
    md <- if (is.numeric(mode) && length(mode) == 1L && is.finite(mode)) as.numeric(mode) else 0
    g_deg <- if (!is.null(g_init)) {
      g_init
    } else if (!custom_fn && prior_family %in% c("point_exponential", "scale_exponential")) {
      .expmix_g(c(1, 0), 1, md)
    } else if (!is.null(generic_ebnm_fn)) {
      tryCatch(generic_ebnm_fn(0, 1, fix_g = FALSE, output = "fitted_g")$fitted_g,
               error = function(e) .veb_normmix_g(1, md, 0))
    } else {
      .veb_normmix_g(1, md, 0)
    }
    pr_deg <- .veb_prior_summary(g_deg, generic_ebnm_fn)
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
        post$lfsr <- .veb_curve_lfsr(Phi, pm, pv, lf_c, pr_deg$nonneg, pr_deg$nonpos)
      }
      ret$posterior <- .expmix_df(post)
    }
    ret$coef <- .expmix_df(list(mean = mu, sd = sqrt(pmax(va, 0)),
                                second_moment = mu^2 + pmax(va, 0), lfsr = lf_c))
    if ("fitted_g" %in% output) ret$fitted_g <- g_deg
    if ("log_likelihood" %in% output) {
      ret$log_likelihood <- structure(ll_zero, class = "logLik", nobs = sum(obs))
    }
    if (need_sampler) {
      Phi_mat <- Phi; g_s <- g_deg; fb_s <- generic_ebnm_fn
      ret$posterior_sampler <- function(nsamp) {
        .veb_sample_prior(g_s, nsamp, d, fb_s) %*% t(Phi_mat)
      }
    }
    ret$diagnostics <- list(elbo_trace = ll_zero, n_iter = 0L, ll_zero = ll_zero)
    return(structure(ret, class = c("veb_reg", "ebnm", "list")))
  }

  G_act <- G[active, active, drop = FALSE]
  a_act <- diag(G_act)
  Phi_obs_act <- Phi_obs[, active, drop = FALSE]

  ## Fast exact decoupling when G_act is pairwise orthogonal
  is_diagonal <- .veb_is_diagonal_gram(G_act, a_act, tol = 1e-12)
  diag_eligible <- is_diagonal && !custom_fn && prior_family %in% c(
    "point_normal", "point_exponential", "normal_scale_mixture",
    "scale_exponential", "normal", "point_laplace", "generalized_binary",
    "unimodal", "unimodal_symmetric", "unimodal_nonnegative",
    "unimodal_nonpositive", "npmle", "flat", "point_mass"
  )
  ## Note: ebnm_point_exponential omits lfsr when mode != 0, and ebnm_scale_exponential
  ## requires 2+ components with scale[1] == 0; route those two cases to the native
  ## solver (which is also 1-step exact on diagonal G_act).
  if (diag_eligible && prior_family == "point_exponential") {
    md_chk <- if (fix_g && !is.null(g_init) && inherits(g_init, "gammamix") && !is.null(g_init$shift)) {
      g_init$shift[1L]
    } else mode
    if (!identical(as.numeric(md_chk), 0)) diag_eligible <- FALSE
  }
  if (diag_eligible && prior_family == "scale_exponential" && !is.null(g_init)) {
    if (!inherits(g_init, "gammamix") || g_init$scale[1L] != 0) diag_eligible <- FALSE
  }

  if (diag_eligible) {
    b_raw <- as.vector(crossprod(Phi_obs_act, w_obs * x_obs))
    z_orth <- b_raw / a_act
    s_orth <- 1 / sqrt(a_act)
    req <- c("posterior_mean", "posterior_sd", "posterior_second_moment",
             "lfsr", "fitted_g", "log_likelihood")
    if (need_sampler) req <- c(req, "posterior_sampler")
    fit_1d <- if (identical(prior_family, "scale_exponential")) {
      ebnm_scale_exponential(x = z_orth, s = s_orth, mode = mode, scale = scale,
                             g_init = g_init, fix_g = fix_g, output = req, ...)
    } else {
      suppressWarnings(generic_ebnm_fn(x = z_orth, s = s_orth, g_init = g_init,
                                       fix_g = fix_g, output = req))
    }
    mu_act <- as.numeric(fit_1d$posterior$mean)
    m2_act <- if (!is.null(fit_1d$posterior$second_moment)) {
      as.numeric(fit_1d$posterior$second_moment)
    } else {
      mu_act^2 + as.numeric(fit_1d$posterior$sd)^2
    }
    va_act <- pmax(m2_act - mu_act^2, 0)
    lfsr_act <- if (!is.null(fit_1d$posterior$lfsr)) {
      as.numeric(fit_1d$posterior$lfsr)
    } else {
      rep(NA_real_, length(active))
    }
    ll_1d_null <- -0.5 * sum(log(2 * pi * s_orth^2) + (z_orth / s_orth)^2)
    elbo_val <- ll_zero + (as.numeric(fit_1d$log_likelihood) - ll_1d_null)
    res <- list(
      mu_act = mu_act, va_act = va_act, lfsr_act = lfsr_act,
      g = fit_1d$fitted_g, elbo = elbo_val, trace = elbo_val, n_iter = 1L,
      sampler_act = fit_1d$posterior_sampler
    )
  } else if (use_native) {
    md <- if (fix_g && !is.null(g_init)) {
      if (inherits(g_init, "gammamix")) {
        if (is.null(g_init$shift)) 0 else as.numeric(g_init$shift[1L])
      } else {
        as.numeric(g_init$mean[1L])
      }
    } else {
      as.numeric(mode)
    }
    x_obs_star <- if (md == 0) x_obs else x_obs - md * rowSums(Phi_obs_act)
    b_act <- as.vector(crossprod(Phi_obs_act, w_obs * x_obs_star))
    ll_mode <- if (md == 0) ll_zero else c0 - 0.5 * sum(w_obs * (x_obs_star^2))

    res <- if (prior_family %in% c("point_exponential", "scale_exponential")) {
      .veb_fit_exp_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                          c0, ll_mode, prior_family, md, scale, g_init, fix_g,
                          init, ridge, as.integer(maxiter), tol, need_sampler)
    } else {
      .veb_fit_normal_family(G_act, a_act, b_act, x_obs_star, w_obs, Phi_obs_act,
                             c0, ll_mode, prior_family, md, scale, g_init, fix_g,
                             init, ridge, as.integer(maxiter), tol, need_sampler)
    }
    res$mu_act <- md + res$mu_act
  } else {
    b_act <- as.vector(crossprod(Phi_obs_act, w_obs * x_obs))
    nn_hint <- !custom_fn && (prior_family %in% c("unimodal_nonnegative", "generalized_binary"))
    res <- .veb_fit_generic_ebnm(G, active, a_act, b_act, x_obs, w_obs, Phi_obs_act,
                                 c0, generic_ebnm_fn, g_init, fix_g,
                                 init, ridge, nn_hint, as.integer(maxiter), tol, need_sampler)
  }

  pr_sum <- .veb_prior_summary(res$g, generic_ebnm_fn)
  inact_m <- if (pr_sum$known) pr_sum$mean else 0
  inact_v <- if (pr_sum$known && !is.na(pr_sum$var)) pr_sum$var else 0
  inact_lf <- if (pr_sum$known) pr_sum$lfsr else NA_real_

  mu <- rep(inact_m, d)
  va <- rep(inact_v, d)
  lfsr_coef <- rep(inact_lf, d)
  mu[active] <- res$mu_act
  va[active] <- res$va_act
  lfsr_coef[active] <- res$lfsr_act

  pm <- as.vector(Phi %*% mu)
  pv <- if (any(is.infinite(va))) {
    fin <- is.finite(va)
    pv_tmp <- if (any(fin)) pmax(as.vector((Phi[, fin, drop = FALSE]^2) %*% va[fin]), 0) else rep(0, T_n)
    inf_rows <- rowSums(Phi[, !fin, drop = FALSE] != 0) > 0
    pv_tmp[inf_rows] <- Inf
    pv_tmp
  } else {
    pmax(as.vector((Phi^2) %*% va), 0)
  }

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
      post$lfsr <- .veb_curve_lfsr(Phi, pm, pv, lfsr_coef, pr_sum$nonneg, pr_sum$nonpos)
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
    ret$log_likelihood <- structure(res$elbo, class = "logLik", nobs = sum(obs))
  }
  if (need_sampler) {
    inact <- setdiff(seq_len(d), active)
    smp_act <- res$sampler_act
    g_fit <- res$g; fb_fn <- generic_ebnm_fn
    Phi_mat <- Phi
    ret$posterior_sampler <- function(nsamp) {
      Theta <- matrix(0, nsamp, d)
      if (length(inact) > 0L) {
        Theta[, inact] <- .veb_sample_prior(g_fit, nsamp, length(inact), fb_fn)
      }
      Theta[, active] <- smp_act(nsamp)
      Theta %*% t(Phi_mat)
    }
  }
  ret$diagnostics <- list(elbo_trace = res$trace, n_iter = res$n_iter, ll_zero = ll_zero)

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
  mode_missing <- missing(mode)
  scale_missing <- missing(scale)
  init <- match.arg(init)
  if (inherits(Phi, "Matrix")) Phi <- as.matrix(Phi)
  if (!is.matrix(Phi) || !is.numeric(Phi) || nrow(Phi) < 1L || ncol(Phi) < 1L || any(!is.finite(Phi))) {
    stop("`Phi` must be a non-empty finite numeric matrix.", call. = FALSE)
  }
  T_n <- nrow(Phi)
  force(prior_family); force(mode); force(scale)
  force(ridge); force(maxiter); force(tol)
  dots <- list(...)

  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    if (length(x) != T_n) {
      if (length(x) == 3L && length(s) %in% c(1L, 3L)) {
        return(ebnm::ebnm_flat(x, s = s, output = if (is.null(output)) ebnm::ebnm_output_default() else output))
      }
      stop("`length(x)` (", length(x), ") must equal `nrow(Phi)` (", T_n, ").", call. = FALSE)
    }
    call_args <- list(
      x = x, s = s, Phi = Phi, prior_family = prior_family,
      g_init = g_init, fix_g = fix_g, output = output,
      init = init, ridge = ridge, maxiter = maxiter, tol = tol
    )
    if (!mode_missing) call_args$mode <- mode
    if (!scale_missing) call_args$scale <- scale
    do.call(veb_reg, c(call_args, dots))
  }
}
