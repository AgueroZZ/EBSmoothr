# ---- helper: normalize locations and build mesh/A for d = 1 or 2 ----

.normalize_locations <- function(locations) {
  if (is.data.frame(locations)) locations <- as.matrix(locations)

  if (is.null(dim(locations))) {
    locations <- matrix(as.numeric(locations), ncol = 1)
  } else {
    locations <- as.matrix(locations)
    storage.mode(locations) <- "double"
  }

  if (!ncol(locations) %in% c(1L, 2L)) {
    stop("For Matern, `locations` must be a vector, an n x 1 matrix, or an n x 2 matrix.")
  }

  list(loc = locations, d = ncol(locations))
}

.default_penalty_range <- function(loc_mat) {
  if (ncol(loc_mat) == 1L) {
    rr <- range(loc_mat[, 1], finite = TRUE)
    out <- diff(rr) / 10
  } else {
    ranges <- apply(loc_mat, 2, function(z) diff(range(z, finite = TRUE)))
    out <- min(ranges) / 10
  }
  if (!is.finite(out) || out <= 0) out <- 1
  out
}

.check_matern_pql_inner_iter <- function(pql_inner_iter) {
  pql_inner_iter <- .check_single_numeric(pql_inner_iter, "pql_inner_iter")
  if (!is.finite(pql_inner_iter) || pql_inner_iter < 1 ||
      pql_inner_iter != floor(pql_inner_iter)) {
    stop("`pql_inner_iter` must be a positive integer for Fisher-PQL.")
  }
  as.integer(pql_inner_iter)
}

.build_mesh_A <- function(loc_mat, max.edge = NULL) {
  d <- ncol(loc_mat)

  if (d == 1L) {
    loc1 <- as.numeric(loc_mat[, 1])
    if (length(unique(loc1)) < 2L) {
      stop("Matern smoothing needs at least two distinct locations.", call. = FALSE)
    }
    mesh <- fmesher::fm_mesh_1d(loc = loc1)
    A <- fmesher::fm_basis(mesh, loc = loc1)
    return(list(mesh = mesh, A = Matrix::Matrix(A, sparse = TRUE)))
  }

  if (is.null(max.edge)) {
    ranges <- apply(loc_mat, 2, function(z) diff(range(z, finite = TRUE)))
    inner_edge <- min(ranges) / 10
    if (!is.finite(inner_edge) || inner_edge <= 0) inner_edge <- 1
    max.edge <- c(inner_edge, 3 * inner_edge)
  }
  if (length(max.edge) == 1L) max.edge <- c(max.edge, max.edge)
  if (length(max.edge) != 2L) stop("For d = 2, max.edge must be NULL, length-1, or length-2.")

  if (nrow(unique(loc_mat)) < 3L) {
    stop("Two-dimensional Matern smoothing needs at least three distinct locations.", call. = FALSE)
  }
  mesh <- fmesher::fm_mesh_2d_inla(loc = loc_mat, max.edge = max.edge)
  A <- fmesher::fm_basis(mesh, loc = loc_mat)
  list(mesh = mesh, A = Matrix::Matrix(A, sparse = TRUE))
}

.matern_tau_from_range_sigma <- function(range, sigma, alpha, d) {
  nu <- alpha - d / 2
  if (!is.finite(nu) || nu <= 0) {
    stop("`alpha` must satisfy alpha > d / 2 for the Matern SPDE parameterization.")
  }

  kappa <- sqrt(8 * nu) / range
  tau <- sqrt(
    gamma(nu) /
      (gamma(alpha) * (4 * pi)^(d / 2) * kappa^(2 * nu) * sigma^2)
  )

  list(kappa = kappa, tau = tau, nu = nu)
}

.matern_range_sigma_from_tau_kappa <- function(tau, kappa, alpha, d) {
  nu <- alpha - d / 2
  if (!is.finite(nu) || nu <= 0) {
    stop("`alpha` must satisfy alpha > d / 2 for the Matern SPDE parameterization.")
  }
  if (!is.finite(tau) || tau <= 0) stop("Matern tau must be positive.")
  if (!is.finite(kappa) || kappa <= 0) stop("Matern kappa must be positive.")

  range <- sqrt(8 * nu) / kappa
  sigma <- sqrt(
    gamma(nu) /
      (gamma(alpha) * (4 * pi)^(d / 2) * kappa^(2 * nu) * tau^2)
  )

  list(range = range, sigma = sigma, nu = nu)
}

# Legacy support: setups saved by EBSmoothr <= 0.2.6 carry an INLA
# `inla.spde2.matern` template here. Upgrade to the native FEM object so
# older setups continue working without INLA installed.
.matern_as_fem <- function(spde_template, mesh = NULL, alpha = NULL, d = NULL) {
  if (.is_matern_fem(spde_template)) return(spde_template)
  if (is.null(mesh) || is.null(alpha) || is.null(d)) {
    stop(
      "This `Matern_setup` object predates the native FEM backend and cannot be ",
      "upgraded in place. Rebuild it with `Matern_setup()`."
    )
  }
  .matern_fem_build(mesh = mesh, alpha = alpha, d = d)
}

.matern_precision_from_log_params <- function(spde_template, alpha, d, log_range, log_sigma) {
  ts <- .matern_tau_from_range_sigma(
    range = exp(log_range),
    sigma = exp(log_sigma),
    alpha = alpha,
    d = d
  )
  Q <- .matern_fem_precision(spde_template, kappa = ts$kappa, tau = ts$tau)

  list(
    Q = Q,
    Q_factor = .factorize_spd(Q),
    range = exp(log_range),
    sigma = exp(log_sigma),
    kappa = ts$kappa,
    tau = ts$tau
  )
}

.matern_resolve_log_range_max <- function(range_max, locations, mult = 20) {
  if (is.null(range_max)) {
    loc <- as.matrix(locations)
    diam <- sqrt(sum(apply(loc, 2, function(v) diff(range(v)))^2))
    return(if (is.finite(diam) && diam > 0) log(mult * diam) else Inf)
  }
  range_max <- .check_single_numeric(range_max, "range_max")
  if (!(range_max > 0)) stop("`range_max` must be positive (or Inf for no bound).")
  log(range_max)
}

.matern_centered_scale <- function(x, center, s = NULL, weights = NULL) {
  x <- as.numeric(x)
  center <- as.numeric(center)[1]
  resid <- x - center

  out <- if (!is.null(weights)) {
    w <- as.numeric(weights)
    if (length(w) != length(x) || anyNA(w) || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
      NA_real_
    } else {
      sqrt(sum(w * resid^2) / sum(w))
    }
  } else if (is.null(s)) {
    stats::sd(resid)
  } else {
    w <- 1 / (as.numeric(s)^2)
    sqrt(sum(w * resid^2) / sum(w))
  }

  if (!is.finite(out) || out <= 0) {
    out <- stats::sd(x)
  }
  if (!is.finite(out) || out <= 0) {
    out <- 1
  }
  as.numeric(out)
}

.matern_link_scale_observations <- function(x, s = NULL, link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  x <- as.numeric(x)
  if (identical(link, "identity")) {
    return(list(eta = x, deriv = rep(1, length(x))))
  }
  x_floored <- pmax(x, .positive_response_floor(x, s = s))
  if (identical(link, "log")) {
    eta <- log(x_floored)
    deriv <- x_floored
  } else {
    eta <- .inverse_softplus_stable(x_floored)
    deriv <- .sigmoid_stable(eta)
  }
  list(eta = as.numeric(eta), deriv = as.numeric(deriv), response = as.numeric(x_floored))
}

.resolve_matern_beta_init <- function(x,
                                      s = NULL,
                                      g_init = NULL,
                                      beta_fixed = NULL,
                                      link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  if (!is.null(beta_fixed)) {
    return(.check_single_numeric(beta_fixed, "beta_fixed"))
  }
  if (!is.null(g_init) && !is.null(g_init$beta)) {
    return(.check_optional_beta_vector(
      g_init$beta,
      "g_init$beta",
      expected_length = 1L,
      allow_null = FALSE
    ))
  }
  .response_beta_init(x, s = s, link = link)
}

.parse_matern_nugget <- function(nugget) {
  if (isFALSE(nugget)) {
    return(list(mode = "none", value = 0))
  }
  if (isTRUE(nugget)) {
    return(list(mode = "estimate", value = NA_real_))
  }
  if (is.numeric(nugget) && length(nugget) == 1L && is.finite(nugget) && nugget >= 0) {
    val <- as.numeric(nugget)
    if (val == 0) {
      return(list(mode = "none", value = 0))
    }
    return(list(mode = "fixed", value = val))
  }
  stop("`nugget` must be FALSE, TRUE, or a single non-negative finite number.")
}

.matern_g_nugget <- function(g) {
  if (is.null(g) || is.null(g$nugget)) {
    return(0)
  }
  val <- .check_single_numeric(g$nugget, "g$nugget")
  if (val < 0) {
    stop("`nugget` must be non-negative.")
  }
  as.numeric(val)
}

.resolve_matern_g_init <- function(x,
                                   s = NULL,
                                   g_init = NULL,
                                   beta_fixed = NULL,
                                   penalty_range0,
                                   link = c("identity", "softplus", "log")) {
  link <- match.arg(link)
  if (!is.null(g_init) && !is.null(g_init$beta_prec)) {
    stop("`g_init$beta_prec` is no longer supported in EBSmoothr 0.5.0; remove `beta_prec` from `Matern()`.")
  }
  beta_init <- .resolve_matern_beta_init(
    x = x,
    s = s,
    g_init = g_init,
    beta_fixed = beta_fixed,
    link = link
  )
  link_scale <- .matern_link_scale_observations(x, s = s, link = link)
  sigma_weights <- if (is.null(s)) NULL else (link_scale$deriv / as.numeric(s))^2
  sigma_data <- .matern_centered_scale(
    x = link_scale$eta,
    center = beta_init,
    weights = sigma_weights
  )
  noise_data <- .response_raw_residual_scale(x, eta = beta_init, link = link)

  theta_init <- if (!is.null(g_init) && !is.null(g_init$theta)) {
    .check_single_numeric(g_init$theta, "g_init$theta")
  } else {
    log(penalty_range0)
  }
  sigma_init_raw <- if (!is.null(g_init) && !is.null(g_init$sigma)) {
    .check_single_numeric(g_init$sigma, "g_init$sigma")
  } else {
    NULL
  }
  sigma_init <- if (!is.null(sigma_init_raw)) sigma_init_raw else sigma_data
  if (!is.finite(sigma_init) || sigma_init <= 0) {
    sigma_init <- sigma_data
  }

  nugget_init <- if (!is.null(g_init) && !is.null(g_init$nugget)) {
    .matern_g_nugget(g_init)
  } else {
    NULL
  }

  noise_sd_init <- noise_data
  if (!is.finite(noise_sd_init) || noise_sd_init <= 0) {
    noise_sd_init <- 1
  }

  list(
    theta_init = theta_init,
    sigma_init = sigma_init,
    sigma_init_raw = sigma_init_raw,
    nugget_init = nugget_init,
    beta_init = as.numeric(beta_init),
    noise_sd_init = as.numeric(noise_sd_init),
    sigma_data = as.numeric(sigma_data),
    g_init = Matern(
      theta = theta_init,
      sigma = if (!is.null(sigma_init_raw) && sigma_init_raw >= 0 && (!is.null(nugget_init) && nugget_init > 0)) sigma_init_raw else sigma_init,
      beta = beta_init,
      nugget = if (is.null(nugget_init)) 0 else nugget_init
    )
  )
}

.validate_matern_setup <- function(setup) {
  required_names <- c("locations", "d", "mesh", "A", "spde_template", "alpha", "max.edge", "penalty_range")
  missing_names <- setdiff(required_names, names(setup))
  if (length(missing_names) > 0L) {
    stop("`setup` is missing required Matern components: ", paste(missing_names, collapse = ", "), ".")
  }

  loc_mat <- as.matrix(setup$locations)
  if (!ncol(loc_mat) %in% c(1L, 2L)) {
    stop("`setup$locations` must be an n x 1 or n x 2 numeric matrix.")
  }

  if (!is.numeric(setup$alpha) || length(setup$alpha) != 1L || is.na(setup$alpha)) {
    stop("`setup$alpha` must be a single numeric value.")
  }
  if (setup$alpha <= setup$d / 2) {
    stop("`setup$alpha` must satisfy alpha > d / 2.")
  }

  setup$locations <- loc_mat
  setup$d <- as.integer(setup$d)
  setup$A <- Matrix::Matrix(setup$A, sparse = TRUE)
  if (nrow(setup$A) != nrow(loc_mat)) {
    stop("`setup$A` must have one row per location.")
  }
  setup$penalty_range <- as.numeric(setup$penalty_range)
  setup$alpha <- .check_matern_alpha(setup$alpha, setup$d)
  setup$spde_template <- .matern_as_fem(
    setup$spde_template,
    mesh = setup$mesh,
    alpha = setup$alpha,
    d = setup$d
  )
  class(setup) <- unique(c("Matern_setup", class(setup)))
  setup
}

.resolve_matern_setup <- function(locations = NULL,
                                  setup = NULL,
                                  max.edge = NULL,
                                  alpha = 2,
                                  suppress_warnings = TRUE,
                                  penalty_range = NULL) {
  if (is.null(setup)) {
    if (is.null(locations)) {
      stop("Either `locations` or `setup` must be supplied.")
    }
    out <- Matern_setup(
      locations = locations,
      max.edge = max.edge,
      alpha = if (is.null(alpha)) 2 else alpha,
      suppress_warnings = suppress_warnings
    )
  } else {
    if (!is.null(locations)) {
      stop("Supply either `locations` or `setup`, not both.")
    }
    if (!is.null(max.edge)) {
      stop("`max.edge` cannot be supplied when `setup` is provided.")
    }
    out <- .validate_matern_setup(setup)
    if (!is.null(alpha) && !isTRUE(all.equal(as.numeric(alpha), as.numeric(out$alpha)))) {
      stop("When `setup` is provided, `alpha` must match `setup$alpha`.")
    }
  }

  if (!is.null(penalty_range)) {
    if (!is.numeric(penalty_range) || length(penalty_range) != 1L || is.na(penalty_range) || penalty_range <= 0) {
      stop("`penalty_range` must be a single positive number (or NULL).")
    }
    out$penalty_range <- as.numeric(penalty_range)
  }

  out
}

#' Build reusable mesh/projector objects for Matern smoothing
#'
#' @description
#' Precomputes the location-dependent objects shared by the Matern smoothers:
#' the normalized location matrix, projector matrix \code{A}, mesh, SPDE
#' FEM basis, and a default penalty-range scale.
#'
#' @param locations Numeric vector, matrix, or data frame of one- or
#'   two-dimensional locations.
#' @param max.edge Optional mesh-resolution control passed to
#'   \code{fmesher::fm_mesh_2d_inla()}. Ignored in one dimension.
#' @param alpha Smoothness order for the SPDE representation (positive integer
#'   satisfying \code{alpha > d / 2}, up to 8).
#' @param suppress_warnings Logical scalar. If \code{TRUE}, suppresses warnings
#'   from mesh and FEM construction.
#'
#' @return A list of class \code{"Matern_setup"}.
#'
#' @examples
#' t <- seq(0, 1, length.out = 40)
#' setup <- Matern_setup(t)
#' dim(setup$A)
#'
#' @export
Matern_setup <- function(locations,
                         max.edge = NULL,
                         alpha = 2,
                         suppress_warnings = TRUE) {
  loc_info <- .normalize_locations(locations)
  loc_mat <- loc_info$loc
  d <- loc_info$d
  alpha <- .check_matern_alpha(alpha, d)

  meshA <- if (suppress_warnings) {
    suppressWarnings(.build_mesh_A(loc_mat, max.edge = max.edge))
  } else {
    .build_mesh_A(loc_mat, max.edge = max.edge)
  }

  fem <- if (suppress_warnings) {
    suppressWarnings(.matern_fem_build(mesh = meshA$mesh, alpha = alpha, d = d))
  } else {
    .matern_fem_build(mesh = meshA$mesh, alpha = alpha, d = d)
  }

  structure(
    list(
      locations = loc_mat,
      d = d,
      mesh = meshA$mesh,
      A = meshA$A,
      spde_template = fem,
      fem = fem,
      alpha = as.numeric(alpha),
      max.edge = max.edge,
      penalty_range = .default_penalty_range(loc_mat)
    ),
    class = c("Matern_setup", "list")
  )
}

#' Define the Matern GP Family
#'
#' @description Creates an object representing a stationary Matern prior,
#' parameterized by \code{theta = log(range)} and the latent-field marginal
#' standard deviation \code{sigma}.
#'
#' @details \code{sigma} is the marginal standard deviation of the stationary
#' SPDE solution. The one-dimensional mesh is not extended beyond the data, so
#' the SPDE has Neumann boundaries at the outermost locations, and the prior
#' standard deviation there is larger than \code{sigma} (about 1.4 \code{sigma}
#' for a range much shorter than the domain). When the range is comparable to or
#' longer than the domain the prior standard deviation exceeds \code{sigma}
#' everywhere (about 4.8 \code{sigma} at a range of 20 times the domain on the
#' unit interval).
#'
#' @param theta Numeric scalar. Log-transformed range parameter. Defaults to
#'   \code{NULL}.
#' @param sigma Numeric scalar. Latent-field marginal standard deviation on the
#'   natural scale. Must be positive when \code{nugget = 0}, and non-negative
#'   when \code{nugget > 0}. Defaults to \code{1}.
#' @param beta Optional scalar intercept state stored alongside the Matern
#'   hyperparameters. Defaults to \code{0}.
#' @param nugget Non-negative numeric scalar. Standard deviation of an optional
#'   independent white-noise (nugget) component added to the smooth Matern
#'   field. Defaults to \code{0}.
#'
#' @return An object of class \code{"Matern"}.
#'
#' @examples
#' g <- Matern(theta = log(0.25), sigma = 1.2)
#' g
#'
#' @export
Matern <- function(theta = NULL, sigma = 1, beta = 0, nugget = 0) {
  if (!is.null(theta)) {
    theta <- .check_single_numeric(theta, "theta")
  }
  nugget <- .check_single_numeric(nugget, "nugget")
  if (nugget < 0) {
    stop("`nugget` must be non-negative.")
  }
  sigma <- .check_single_numeric(sigma, "sigma")
  if (nugget == 0 && sigma <= 0) {
    stop("`sigma` must be positive.")
  }
  if (sigma < 0) {
    stop("`sigma` must be non-negative.")
  }

  beta <- .check_optional_beta_vector(beta, "beta", expected_length = 1L)

  structure(
    list(
      theta = theta,
      sigma = sigma,
      beta = beta,
      nugget = nugget
    ),
    class = "Matern"
  )
}
