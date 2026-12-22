#' Roxygen commands
#'
#' @useDynLib EBSmoothr
#' @importFrom methods as
#' @importFrom stats nlminb optim
#' @keywords internal
#' @noRd
dummy <- function() {
  return(NULL)
}

# ---- internal: link transforms and Gauss-Hermite moments ----

.softplus_stable <- function(x) {
  x_dim <- dim(x)
  x <- as.numeric(x)
  out <- numeric(length(x))
  pos <- x > 0
  out[pos] <- x[pos] + log1p(exp(-x[pos]))
  out[!pos] <- log1p(exp(x[!pos]))
  if (!is.null(x_dim)) dim(out) <- x_dim
  out
}

.sigmoid_stable <- function(x) {
  x_dim <- dim(x)
  x <- as.numeric(x)
  out <- numeric(length(x))
  pos <- x >= 0
  out[pos] <- 1 / (1 + exp(-x[pos]))
  exp_x <- exp(x[!pos])
  out[!pos] <- exp_x / (1 + exp_x)
  if (!is.null(x_dim)) dim(out) <- x_dim
  out
}

.inverse_softplus_stable <- function(y) {
  y_dim <- dim(y)
  y <- as.numeric(y)
  if (anyNA(y) || any(!is.finite(y)) || any(y <= 0)) {
    stop("`y` must contain positive finite values.")
  }
  out <- numeric(length(y))
  large <- y > 40
  out[large] <- y[large]
  out[!large] <- log(expm1(y[!large]))
  if (!is.null(y_dim)) dim(out) <- y_dim
  out
}

.positive_response_floor <- function(x, s = NULL) {
  x <- as.numeric(x)
  positive_x <- x[is.finite(x) & x > 0]
  floor0 <- if (length(positive_x)) {
    min(positive_x) / 2
  } else if (!is.null(s)) {
    positive_s <- as.numeric(s)[is.finite(as.numeric(s)) & as.numeric(s) > 0]
    if (length(positive_s)) min(positive_s) / 10 else 1e-6
  } else {
    1e-6
  }
  if (!is.finite(floor0) || floor0 <= 0) floor0 <- 1e-6
  as.numeric(floor0)
}

.response_mean_for_init <- function(x, s = NULL) {
  x <- as.numeric(x)
  if (is.null(s)) {
    return(as.numeric(mean(x)))
  }
  w <- 1 / (as.numeric(s)^2)
  as.numeric(stats::weighted.mean(x, w = w))
}

.response_eta_from_mean <- function(mu, x, s = NULL, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  mu <- as.numeric(mu)[1]
  if (identical(link, "identity")) {
    return(mu)
  }
  mu <- max(mu, .positive_response_floor(x, s = s))
  if (identical(link, "log")) {
    return(as.numeric(log(mu)))
  }
  as.numeric(.inverse_softplus_stable(mu))
}

.response_beta_init <- function(x, s = NULL, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  .response_eta_from_mean(
    mu = .response_mean_for_init(x, s = s),
    x = x,
    s = s,
    link = link
  )
}

.response_mean_from_eta <- function(eta, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  eta <- as.numeric(eta)
  if (identical(link, "identity")) {
    return(eta)
  }
  if (identical(link, "log")) {
    return(as.numeric(exp(eta)))
  }
  as.numeric(.softplus_stable(eta))
}

.response_raw_residual_scale <- function(x, eta, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  x <- as.numeric(x)
  eta <- as.numeric(eta)
  if (length(eta) == 1L) eta <- rep(eta, length(x))
  if (length(eta) != length(x)) {
    stop("`eta` must have length 1 or length(x).")
  }
  resid <- x - .response_mean_from_eta(eta, link = link)
  out <- stats::sd(resid)
  if (!is.finite(out) || out <= 0) {
    out <- sqrt(mean(resid^2))
  }
  if (!is.finite(out) || out <= 0) {
    out <- stats::sd(x)
  }
  if (!is.finite(out) || out <= 0) {
    out <- 1
  }
  as.numeric(out)
}

.gauss_hermite_rule_cache <- new.env(parent = emptyenv())

.gauss_hermite_rule <- function(n = 35L) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 2L) {
    stop("`n` must be an integer greater than 1.")
  }
  key <- as.character(n)
  cached <- .gauss_hermite_rule_cache[[key]]
  if (!is.null(cached)) return(cached)

  J <- matrix(0, nrow = n, ncol = n)
  offdiag <- sqrt(seq_len(n - 1L) / 2)
  J[cbind(seq_len(n - 1L), seq.int(2L, n))] <- offdiag
  J[cbind(seq.int(2L, n), seq_len(n - 1L))] <- offdiag
  eig <- eigen(J, symmetric = TRUE)
  ord <- order(eig$values)
  rule <- list(
    nodes = as.numeric(eig$values[ord]),
    weights = as.numeric(sqrt(pi) * eig$vectors[1L, ord]^2)
  )
  .gauss_hermite_rule_cache[[key]] <- rule
  rule
}

.softplus_gaussian_moments <- function(eta_mean, eta_var, quadrature_n = 35L) {
  eta_mean <- as.numeric(eta_mean)
  eta_var <- pmax(as.numeric(eta_var), 0)
  if (length(eta_mean) != length(eta_var)) {
    stop("`eta_mean` and `eta_var` must have the same length.")
  }

  mean <- .softplus_stable(eta_mean)
  var <- numeric(length(eta_mean))
  positive_var <- eta_var > 0
  if (!any(positive_var)) {
    return(list(mean = mean, var = var))
  }

  rule <- .gauss_hermite_rule(quadrature_n)
  normalizer <- sqrt(pi)
  for (i in which(positive_var)) {
    eta_draws <- eta_mean[i] + sqrt(2 * eta_var[i]) * rule$nodes
    values <- .softplus_stable(eta_draws)
    m1 <- sum(rule$weights * values) / normalizer
    m2 <- sum(rule$weights * values^2) / normalizer
    mean[i] <- m1
    var[i] <- max(m2 - m1^2, 0)
  }

  list(mean = as.numeric(mean), var = as.numeric(var))
}

.response_moments_from_eta <- function(eta_mean, eta_var, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  eta_mean <- as.numeric(eta_mean)
  eta_var <- pmax(as.numeric(eta_var), 0)
  if (identical(link, "identity")) {
    return(list(mean = eta_mean, var = eta_var))
  }
  if (identical(link, "log")) {
    mean <- exp(eta_mean + 0.5 * eta_var)
    var <- exp(2 * eta_mean + eta_var) * (exp(eta_var) - 1)
    return(list(mean = as.numeric(mean), var = as.numeric(var)))
  }
  .softplus_gaussian_moments(eta_mean, eta_var)
}

# ---- internal: argument validation and parameter fixing ----

.check_single_numeric <- function(z, nm) {
  if (!is.numeric(z) || length(z) != 1L || is.na(z)) {
    stop(nm, " must be a single non-NA numeric.")
  }
  as.numeric(z)
}

.check_optional_beta_vector <- function(beta,
                                        nm,
                                        expected_length = NULL,
                                        allow_null = TRUE) {
  if (is.null(beta)) {
    if (allow_null) return(NULL)
    stop(nm, " must not be NULL.")
  }
  if (!is.numeric(beta) || anyNA(beta)) {
    stop(nm, " must be a numeric vector with no NA.")
  }
  beta <- as.numeric(beta)
  if (!is.null(expected_length) && length(beta) != expected_length) {
    stop(nm, " must have length ", expected_length, ".")
  }
  beta
}

.normalize_known_s <- function(s, n) {
  if (!is.numeric(s) || !(length(s) == 1L || length(s) == n)) {
    stop("`s` must have length 1 or length(x).")
  }
  if (length(s) == 1L) s <- rep(s, n)
  s <- as.numeric(s)
  if (anyNA(s) || any(!is.finite(s)) || any(s <= 0)) {
    stop("All entries of `s` must be finite and > 0.")
  }
  s
}

.normalize_fix_params <- function(fix_params,
                                  allowed,
                                  fix_g = FALSE,
                                  fix_g_params = character(),
                                  nm = "fix_params") {
  if (is.null(fix_params)) {
    fix_params <- character()
  }
  if (!is.character(fix_params) || anyNA(fix_params)) {
    stop("`", nm, "` must be a character vector.")
  }
  invalid <- setdiff(fix_params, allowed)
  if (length(invalid) > 0L) {
    stop(
      "`", nm, "` contains unsupported value(s): ",
      paste(sprintf('"%s"', invalid), collapse = ", "),
      ". Allowed values are ",
      paste(sprintf('"%s"', allowed), collapse = ", "),
      "."
    )
  }
  if (isTRUE(fix_g)) {
    fix_params <- c(fix_params, fix_g_params)
  }
  unique(fix_params)
}

.resolve_fixed_beta_from_fix_params <- function(fix_params,
                                                beta_fixed = NULL,
                                                g_init = NULL,
                                                expected_length = NULL,
                                                beta_nm = "beta_fixed") {
  if (!("beta" %in% fix_params)) {
    return(beta_fixed)
  }
  if (!is.null(beta_fixed)) {
    return(.check_optional_beta_vector(
      beta_fixed,
      beta_nm,
      expected_length = expected_length,
      allow_null = FALSE
    ))
  }
  if (!is.null(g_init) && !is.null(g_init$beta)) {
    return(.check_optional_beta_vector(
      g_init$beta,
      "g_init$beta",
      expected_length = expected_length,
      allow_null = FALSE
    ))
  }
  stop("`fix_params = \"beta\"` requires `beta_fixed` or `g_init$beta`.")
}

# ---- internal: sparse SPD factorization cache and linear-algebra helpers ----

# Cache of symbolic Cholesky analyses keyed by sparsity pattern. Repeated
# factorizations of matrices with an identical pattern (Matern Q, Q_post, and
# Laplace H across hyperparameter evaluations) reuse the fill-reducing
# permutation and symbolic analysis via a numeric-only refactorization.
# CHOLMOD silently accepts a mismatched pattern in an update, so candidate
# entries are matched by exact (Dim, i, p) identity before reuse.
.spd_factor_cache <- new.env(parent = emptyenv())
.spd_factor_cache_next_id <- local({
  id <- 0L
  function() {
    id <<- id + 1L
    id
  }
})

.spd_factor_cache_max <- function() {
  max_entries <- getOption("EBSmoothr.spd_factor_cache_max", 30L)
  if (!is.numeric(max_entries) || length(max_entries) != 1L || is.na(max_entries) || max_entries < 1) {
    return(30L)
  }
  as.integer(max_entries)
}

.spd_factor_cache_lookup <- function(Q, perm) {
  key <- paste(Q@Dim[1L], length(Q@i), Q@uplo, perm, sep = "_")
  entries <- .spd_factor_cache[[key]]
  if (!is.null(entries)) {
    for (entry in entries) {
      if (identical(entry$i, Q@i) && identical(entry$p, Q@p)) {
        return(list(key = key, template = entry$template))
      }
    }
  }
  list(key = key, template = NULL)
}

.spd_factor_cache_n_entries <- function() {
  keys <- ls(.spd_factor_cache)
  if (!length(keys)) return(0L)
  sum(vapply(keys, function(k) length(.spd_factor_cache[[k]]), integer(1)))
}

.spd_factor_cache_evict_oldest <- function() {
  keys <- ls(.spd_factor_cache)
  if (!length(keys)) return(FALSE)

  oldest_key <- NULL
  oldest_idx <- NULL
  oldest_id <- Inf
  for (key in keys) {
    entries <- .spd_factor_cache[[key]]
    ids <- vapply(entries, function(entry) {
      if (is.null(entry$id)) -Inf else as.numeric(entry$id)
    }, numeric(1))
    idx <- which.min(ids)
    if (length(idx) && ids[[idx]] < oldest_id) {
      oldest_key <- key
      oldest_idx <- idx
      oldest_id <- ids[[idx]]
    }
  }

  if (is.null(oldest_key)) return(FALSE)
  entries <- .spd_factor_cache[[oldest_key]]
  entries[[oldest_idx]] <- NULL
  if (length(entries)) {
    .spd_factor_cache[[oldest_key]] <- entries
  } else {
    rm(list = oldest_key, envir = .spd_factor_cache)
  }
  TRUE
}

.spd_factor_cache_store <- function(key, Q, template) {
  while (.spd_factor_cache_n_entries() >= .spd_factor_cache_max()) {
    if (!.spd_factor_cache_evict_oldest()) break
  }
  .spd_factor_cache[[key]] <- c(
    .spd_factor_cache[[key]],
    list(list(i = Q@i, p = Q@p, template = template, id = .spd_factor_cache_next_id()))
  )
  invisible(NULL)
}

# Q + M for sparse symmetric matrices whose pattern does not change between
# hyperparameter evaluations (Matern Q plus A' W A). When every stored entry of
# M is also stored in Q, only Q's x-slot is updated; this gives the same values
# as the generic sum without its class and structure checks, which dominated
# small fits. Other inputs (e.g. a 2-d mesh whose stiffness entries vanish on
# right angles) use the generic sum.
.add_spd_same_pattern <- function(Q, M) {
  if (inherits(Q, "dsCMatrix") && inherits(M, "dsCMatrix") &&
      identical(Q@Dim, M@Dim) && identical(Q@uplo, M@uplo)) {
    if (identical(Q@p, M@p) && identical(Q@i, M@i)) {
      idx <- seq_along(M@x)
    } else {
      # Entry (i, j) as one number; double, since n^2 can exceed the integer range.
      n <- as.numeric(Q@Dim[1L])
      entry_key <- function(S) S@i + n * rep.int(seq_len(n) - 1, diff(S@p))
      idx <- match(entry_key(M), entry_key(Q))
    }
    if (!anyNA(idx)) {
      x <- Q@x
      x[idx] <- x[idx] + M@x
      Q@x <- x
      # Drop any cached factorization of the original Q.
      Q@factors <- list()
      return(Q)
    }
  }
  Matrix::forceSymmetric(Matrix::Matrix(Q + M, sparse = TRUE))
}

.factorize_spd <- function(Q, perm = TRUE) {
  if (inherits(Q, "ebsmooth_spd_factor")) {
    return(Q)
  }

  if (!inherits(Q, "Matrix")) Q <- Matrix::Matrix(Q, sparse = TRUE)
  Q <- Matrix::forceSymmetric(Q)
  if (!inherits(Q, "CsparseMatrix")) {
    Q <- as(Q, "CsparseMatrix")
  }

  cholQ <- NULL
  cacheable <- inherits(Q, "dsCMatrix")
  hit <- if (cacheable) .spd_factor_cache_lookup(Q, perm) else NULL
  if (!is.null(hit$template)) {
    cholQ <- Matrix::.updateCHMfactor(hit$template, Q, mult = 0)
  }
  if (is.null(cholQ)) {
    # super = NA lets CHOLMOD pick supernodal for 2D-mesh fill patterns
    # and simplicial for banded 1D.
    cholQ <- Matrix::Cholesky(Q, LDL = FALSE, perm = perm, super = NA)
    if (cacheable && inherits(cholQ, "CHMfactor")) {
      .spd_factor_cache_store(hit$key, Q, cholQ)
    }
  }

  logdet <- if (inherits(cholQ, "CHMfactor")) {
    as.numeric(Matrix::determinant(cholQ, logarithm = TRUE, sqrt = FALSE)$modulus)
  } else {
    R <- as(cholQ, "dtrMatrix")
    as.numeric(2 * sum(log(abs(Matrix::diag(R)))))
  }

  structure(
    list(
      matrix = Q,
      chol = cholQ,
      logdet = logdet,
      perm = perm
    ),
    class = "ebsmooth_spd_factor"
  )
}

.solve_spd_factor <- function(factor, rhs) {
  factor <- .factorize_spd(factor)
  Matrix::solve(factor$chol, rhs, system = "A")
}

.compute_diag_A_Qinv_At <- function(A, Q) {
  factor <- .factorize_spd(Q)
  A <- Matrix::Matrix(A, sparse = TRUE)
  V <- .solve_spd_factor(factor, Matrix::t(A))
  as.numeric(Matrix::rowSums(A * Matrix::t(V)))
}

.compute_logdet_spd <- function(Q) {
  .factorize_spd(Q)$logdet
}

# Draw `nsamp` samples from N(mu, Q^{-1}) reusing the cached CHOLMOD Cholesky
# factor P Q P^T = L L^T so Cov(P^T L^{-T} z) = P^T L^{-T} L^{-1} P = Q^{-1}.
.sample_spd_precision <- function(Q_or_factor, mu, nsamp) {
  nsamp <- .check_single_numeric(nsamp, "nsamp")
  if (!is.finite(nsamp) || nsamp < 1 || nsamp != floor(nsamp)) {
    stop("`nsamp` must be a positive integer.")
  }
  nsamp <- as.integer(nsamp)
  factor <- .factorize_spd(Q_or_factor)
  mu <- as.numeric(mu)
  d <- nrow(factor$matrix)
  if (length(mu) != d) {
    stop("Internal error: `mu` length does not match precision dimension.")
  }
  z <- matrix(stats::rnorm(d * nsamp), nrow = d, ncol = nsamp)
  if (inherits(factor$chol, "CHMfactor")) {
    v <- Matrix::solve(factor$chol, z, system = "Lt")
    w <- as.matrix(Matrix::solve(factor$chol, v, system = "Pt"))
  } else {
    R <- as.matrix(as(factor$chol, "dtrMatrix"))
    w <- backsolve(R, z)
  }
  t(w + mu)
}
