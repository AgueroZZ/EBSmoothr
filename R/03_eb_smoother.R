# ---- internal: minimal print/summary helpers for eb_smoother_fit ----

.eb_smoother_num_obs <- function(x) {
  if (!is.null(x$data) && is.data.frame(x$data)) return(nrow(x$data))
  if (!is.null(x$posterior) && is.data.frame(x$posterior)) return(nrow(x$posterior))
  NA_integer_
}

.format_eb_smoother_number <- function(x, digits = 4) {
  x <- as.numeric(x)
  if (length(x) != 1L || !is.finite(x)) return("NA")
  format(signif(x, digits = digits), trim = TRUE, scientific = FALSE)
}

.format_eb_smoother_vector <- function(x, digits = 4, max_entries = 4L) {
  x <- as.numeric(x)
  if (!length(x)) return("numeric(0)")
  shown <- utils::head(x, max_entries)
  pieces <- vapply(shown, .format_eb_smoother_number, character(1), digits = digits)
  out <- paste(pieces, collapse = ", ")
  if (length(x) > max_entries) out <- paste0(out, ", ...")
  if (length(x) == 1L) out else paste0("c(", out, ")")
}

.eb_smoother_prior_parameters <- function(x) {
  if (is.null(x$fitted_g)) return(NULL)
  if (identical(x$family, "matern")) {
    out <- list(
      range = if (length(x$fitted_g$theta) == 1L && is.finite(x$fitted_g$theta)) exp(x$fitted_g$theta) else NA_real_,
      sigma = if (length(x$fitted_g$sigma) == 1L) as.numeric(x$fitted_g$sigma) else NA_real_
    )
    if (!is.null(x$fitted_g$nugget) && length(x$fitted_g$nugget) == 1L &&
        is.finite(x$fitted_g$nugget) && x$fitted_g$nugget > 0) {
      out$nugget <- as.numeric(x$fitted_g$nugget)
    }
    return(out)
  }
  if (identical(x$family, "lgp")) {
    return(list(scale = if (length(x$fitted_g$scale) == 1L) as.numeric(x$fitted_g$scale) else NA_real_))
  }
  NULL
}

.as_eb_smoother_fit <- function(fit, family, noise_mode, fitted_noise_sd) {
  out <- fit
  out$fitted_noise_sd <- if (length(fitted_noise_sd) == 0L) NA_real_ else as.numeric(fitted_noise_sd)
  out$family <- family
  out$noise_mode <- noise_mode
  class(out) <- c("eb_smoother_fit", "ebnm", "list")
  out
}

#' Print and summarize `eb_smoother_fit` objects
#'
#' @description
#' Compact print and summary methods for objects returned by [eb_smoother()].
#'
#' @param x An `eb_smoother_fit` or `summary.eb_smoother_fit` object.
#' @param object An `eb_smoother_fit` object returned by [eb_smoother()].
#' @param ... Currently unused.
#'
#' @return Input object invisibly for `print()` methods; a list of class
#'   `"summary.eb_smoother_fit"` for `summary()`.
#'
#' @name eb_smoother_fit_methods
NULL

#' @rdname eb_smoother_fit_methods
#' @export
print.eb_smoother_fit <- function(x, ...) {
  n_obs <- .eb_smoother_num_obs(x)
  prior <- .eb_smoother_prior_parameters(x)
  cat("Empirical-Bayes smoother fit\n")
  cat("  family: ", x$family, " (link = ", x$link, ", backend = ", x$backend, ")\n", sep = "")
  cat("  noise mode: ", x$noise_mode, "\n", sep = "")
  if (!is.null(x$beta_mode)) cat("  beta mode: ", x$beta_mode, "\n", sep = "")
  if (is.finite(n_obs)) cat("  observations: ", n_obs, "\n", sep = "")
  if (!is.null(prior) && length(prior)) {
    prior_text <- paste(sprintf("%s = %s", names(prior), vapply(prior, .format_eb_smoother_number, character(1))), collapse = ", ")
    cat("  fitted prior: ", prior_text, "\n", sep = "")
  }
  cat("  fitted beta: ", .format_eb_smoother_vector(x$fitted_beta), "\n", sep = "")
  if (is.finite(x$fitted_noise_sd)) {
    cat("  fitted noise SD: ", .format_eb_smoother_number(x$fitted_noise_sd), "\n", sep = "")
  }
  cat("  log-likelihood: ", .format_eb_smoother_number(x$log_likelihood), "\n", sep = "")
  invisible(x)
}

#' @rdname eb_smoother_fit_methods
#' @export
summary.eb_smoother_fit <- function(object, ...) {
  post_mean <- as.numeric(object$posterior$mean)
  post_sd <- sqrt(pmax(as.numeric(object$posterior$var), 0))
  probs <- c(0, 0.25, 0.5, 0.75, 1)
  nm <- c("min", "q25", "median", "q75", "max")
  out <- list(
    family = object$family,
    link = object$link,
    backend = object$backend,
    noise_mode = object$noise_mode,
    beta_mode = object$beta_mode,
    observations = .eb_smoother_num_obs(object),
    fitted_prior = .eb_smoother_prior_parameters(object),
    fitted_beta = object$fitted_beta,
    fitted_noise_sd = object$fitted_noise_sd,
    log_likelihood = as.numeric(object$log_likelihood),
    posterior = list(
      mean_quantiles = stats::setNames(as.numeric(stats::quantile(post_mean, probs = probs, names = FALSE)), nm),
      sd_quantiles = stats::setNames(as.numeric(stats::quantile(post_sd, probs = probs, names = FALSE)), nm)
    )
  )
  class(out) <- c("summary.eb_smoother_fit", "list")
  out
}

#' @rdname eb_smoother_fit_methods
#' @export
print.summary.eb_smoother_fit <- function(x, ...) {
  cat("Empirical-Bayes smoother summary\n")
  cat("  family: ", x$family, " (link = ", x$link, ", backend = ", x$backend, ")\n", sep = "")
  cat("  noise mode: ", x$noise_mode, "\n", sep = "")
  if (!is.null(x$beta_mode)) cat("  beta mode: ", x$beta_mode, "\n", sep = "")
  if (is.finite(x$observations)) cat("  observations: ", x$observations, "\n", sep = "")
  if (!is.null(x$fitted_prior) && length(x$fitted_prior)) {
    cat("  fitted prior: ",
        paste(sprintf("%s = %s", names(x$fitted_prior), vapply(x$fitted_prior, .format_eb_smoother_number, character(1))), collapse = ", "),
        "\n", sep = "")
  }
  cat("  fitted beta: ", .format_eb_smoother_vector(x$fitted_beta), "\n", sep = "")
  if (is.finite(x$fitted_noise_sd)) {
    cat("  fitted noise SD: ", .format_eb_smoother_number(x$fitted_noise_sd), "\n", sep = "")
  }
  cat("  log-likelihood: ", .format_eb_smoother_number(x$log_likelihood), "\n", sep = "")
  invisible(x)
}

# ---- exported: minimal high-level eb_smoother wrapper ----

#' Fit an empirical-Bayes smoother with known or learned noise
#'
#' @description
#' A lightweight front-end for the package's continuous Matern and L-GP
#' smoothers. When `s` is supplied, `eb_smoother()` delegates directly to
#' [ebnm_Matern_generator()] or [ebnm_LGP_generator()]. When `s = NULL`, it
#' jointly estimates a single common scalar observation noise standard deviation
#' (`fitted_noise_sd`) alongside the prior parameters.
#'
#' @param x Numeric vector of observations.
#' @param s Known observation standard errors (scalar or vector matching `x`),
#'   or `NULL` to estimate one common noise SD.
#' @param family Prior family: `"matern"` or `"lgp"`.
#' @param link Response link: `"identity"`, `"softplus"`, or `"log"`.
#' @param backend Inference backend (`"auto"` resolves to `"exact"` for
#'   `identity`, `"fisher_pql"` for Matern non-identity, `"laplace"` for L-GP
#'   `softplus`, and `"laplace_fisher"` for L-GP `log`).
#' @param locations Observation locations, used when `setup` is not supplied.
#' @param setup Precomputed [Matern_setup()] or [LGP_setup()] object.
#' @param g_init Optional initial/fixed prior state (`Matern()` or `LGP()`).
#' @param fix_g If `TRUE`, hold prior hyperparameters fixed at `g_init`.
#' @param beta_fixed Optional fixed intercept (Matern) or polynomial
#'   coefficients (L-GP).
#' @param intercept Matern only: if `FALSE` (default), fix intercept at `0`
#'   unless `beta_fixed` or `fix_params = "beta"` is supplied; if `TRUE`, estimate
#'   it by empirical Bayes. L-GP always estimates `beta` by empirical Bayes unless
#'   `beta_fixed` or `fix_params = "beta"` is given.
#' @param fix_params Character vector of parameters to hold fixed.
#' @param pql_inner_iter Maximum Fisher-PQL iterations for Matern non-identity.
#' @param range_max Upper bound on the Matern range (default `NULL`: 20x domain
#'   diameter).
#' @param restart Matern `backend = "exact"` only: whether to also try a cold
#'   start when `g_init` is provided.
#' @param nugget Matern `link = "identity"` with known `s` only: `FALSE`
#'   (default, no nugget), `TRUE` (estimate nugget SD by empirical Bayes), or a
#'   fixed non-negative finite nugget SD. Cannot be used when `s = NULL`.
#' @param alpha Smoothness order passed to [Matern_setup()] when building Matern
#'   setup from `locations` (default `2`).
#' @param max.edge Optional 2D mesh edge control when building Matern setup from
#'   `locations`.
#' @param suppress_warnings Logical; suppress mesh/FEM construction warnings.
#'
#' @return An object of class `c("eb_smoother_fit", "ebnm", "list")`.
#'
#' @examples
#' set.seed(1)
#' t <- seq(0, 1, length.out = 50)
#' x <- sin(2 * pi * t) + rnorm(length(t), sd = 0.2)
#' fit <- eb_smoother(x, s = NULL, family = "matern", locations = t)
#' print(fit)
#' summary(fit)
#'
#' @export
eb_smoother <- function(x,
                        s = NULL,
                        family = c("matern", "lgp"),
                        link = c("identity", "softplus", "log"),
                        backend = "auto",
                        locations = NULL,
                        setup = NULL,
                        g_init = NULL,
                        fix_g = FALSE,
                        beta_fixed = NULL,
                        intercept = FALSE,
                        fix_params = character(),
                        pql_inner_iter = 20L,
                        range_max = NULL,
                        restart = FALSE,
                        nugget = FALSE,
                        alpha = 2,
                        max.edge = NULL,
                        suppress_warnings = TRUE) {
  family <- match.arg(family)
  link <- match.arg(link)
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x))) {
    stop("`x` must be a non-empty vector of finite numeric values.")
  }
  x <- as.numeric(x)
  n <- length(x)
  if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
    stop("`fix_g` must be TRUE or FALSE.")
  }
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) {
    stop("`intercept` must be TRUE or FALSE.")
  }
  nugget_spec <- .parse_matern_nugget(nugget)
  if (!identical(nugget_spec$mode, "none") && !identical(family, "matern")) {
    stop("`nugget` is only supported for `family = \"matern\"`.")
  }

  s_known <- !is.null(s)
  if (!s_known && !identical(nugget_spec$mode, "none")) {
    stop("`nugget` cannot be used when `s = NULL` because it is unidentifiable from unknown observation noise.")
  }
  if (s_known) {
    s_vec <- .normalize_known_s(s, n)
    if (identical(family, "matern")) {
      gen <- ebnm_Matern_generator(
        locations = locations,
        setup = setup,
        max.edge = max.edge,
        alpha = if (missing(alpha) && !is.null(setup)) setup$alpha else alpha,
        suppress_warnings = suppress_warnings,
        backend = backend,
        pql_inner_iter = pql_inner_iter,
        link = link,
        intercept = intercept,
        range_max = range_max,
        restart = restart,
        nugget = nugget
      )
    } else {
      if (is.null(setup)) {
        if (is.null(locations)) stop("Either `locations` or `setup` must be supplied for `family = \"lgp\"`.")
        setup <- LGP_setup(t = as.numeric(locations), link = link)
      }
      gen <- ebnm_LGP_generator(LGP_setup = setup, link = link, backend = backend)
    }
    fit <- gen(x = x, s = s_vec, g_init = g_init, fix_g = fix_g, beta_fixed = beta_fixed, fix_params = fix_params)
    return(.as_eb_smoother_fit(
      fit = fit,
      family = family,
      noise_mode = "fixed",
      fitted_noise_sd = if (length(s) == 1L) as.numeric(s) else NA_real_
    ))
  }

  # Learned scalar noise SD (`s = NULL`)
  if (identical(family, "matern")) {
    backend_use <- .matern_resolve_backend(backend = backend, link = link)
    pql_inner_iter <- .check_matern_pql_inner_iter(pql_inner_iter)
    setup0 <- .resolve_matern_setup(
      locations = locations,
      setup = setup,
      max.edge = max.edge,
      alpha = if (missing(alpha) && !is.null(setup)) NULL else alpha,
      suppress_warnings = suppress_warnings
    )
    if (nrow(setup0$locations) != n) stop("The length of `x` must match the number of locations.")
    fix_params_use <- .normalize_fix_params(
      fix_params = fix_params,
      allowed = c("range", "sigma", "beta"),
      fix_g = fix_g,
      fix_g_params = c("range", "sigma")
    )
    .validate_matern_fixed_param_values(fix_params_use, g_init)

    if ("beta" %in% fix_params_use) {
      beta0_fixed <- .resolve_fixed_beta_from_fix_params(fix_params_use, beta_fixed = beta_fixed, g_init = g_init, expected_length = 1L)
      beta_mode <- "fixed"
    } else if (!is.null(beta_fixed)) {
      beta0_fixed <- .check_single_numeric(beta_fixed, "beta_fixed")
      beta_mode <- "fixed"
    } else if (isTRUE(intercept)) {
      beta0_fixed <- NULL
      beta_mode <- "empirical_bayes"
    } else {
      beta0_fixed <- 0
      beta_mode <- "fixed"
    }

    log_range_max0 <- .matern_resolve_log_range_max(range_max, setup0$locations)
    resolved_init <- .resolve_matern_g_init(
      x = x, s = NULL, g_init = g_init, beta_fixed = beta0_fixed,
      penalty_range0 = setup0$penalty_range, link = link
    )

    fit <- if (identical(backend_use, "exact")) {
      .fit_matern_exact_unknown_noise(
        x = x, A = setup0$A, spde_template = setup0$spde_template,
        alpha = setup0$alpha, d = setup0$d,
        theta_init = resolved_init$theta_init, sigma_init = resolved_init$sigma_init,
        noise_sd_init = resolved_init$noise_sd_init, beta_mode = beta_mode,
        beta_fixed = beta0_fixed, suppress_warnings = suppress_warnings,
        fix_g = fix_g, fix_params = fix_params_use, log_range_max = log_range_max0
      )
    } else if (identical(backend_use, "fisher_pql")) {
      .fit_matern_fisher_pql_exact_stepA(
        x = x, s = NULL, A = setup0$A, spde_template = setup0$spde_template,
        alpha = setup0$alpha, d = setup0$d,
        theta_init = resolved_init$theta_init, sigma_init = resolved_init$sigma_init,
        beta_init = resolved_init$beta_init, beta_mode = beta_mode,
        beta_fixed = beta0_fixed, link = link, learn_noise = TRUE,
        noise_sd_init = resolved_init$noise_sd_init, fix_g = fix_g,
        fix_params = fix_params_use, pql_inner_iter = pql_inner_iter,
        log_range_max = log_range_max0, suppress_warnings = suppress_warnings
      )
    } else {
      .fit_matern_laplace_tmb(
        x = x, s = NULL, A = setup0$A, spde_template = setup0$spde_template,
        alpha = setup0$alpha, d = setup0$d,
        theta_init = resolved_init$theta_init, sigma_init = resolved_init$sigma_init,
        beta_init = resolved_init$beta_init, beta_mode = beta_mode,
        beta_fixed = beta0_fixed, link = link, fix_g = fix_g,
        fix_params = fix_params_use, learn_noise = TRUE,
        noise_sd_init = resolved_init$noise_sd_init, log_range_max = log_range_max0
      )
    }
    fit$data <- data.frame(x = x, s = rep(fit$fitted_noise_sd, n))
    fit$mesh <- setup0$mesh
    fit$g_init <- resolved_init$g_init
    return(.as_eb_smoother_fit(fit = fit, family = "matern", noise_mode = "learned", fitted_noise_sd = fit$fitted_noise_sd))
  }

  # L-GP with learned scalar noise SD
  if (is.null(setup)) {
    if (is.null(locations)) stop("Either `locations` or `setup` must be supplied for `family = \"lgp\"`.")
    setup <- LGP_setup(t = as.numeric(locations), link = link)
  }
  .validate_lgp_setup(setup)
  if (nrow(setup$X) != n || nrow(setup$B) != n) stop("length(x) must match nrow(X) and nrow(B) in `setup`.")

  backend <- match.arg(backend, choices = c("auto", "exact", "laplace", "laplace_fisher"))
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

  fix_params_use <- .normalize_fix_params(fix_params = fix_params, allowed = c("scale", "beta"), fix_g = fix_g, fix_g_params = "scale")
  if ("scale" %in% fix_params_use && (is.null(g_init) || is.null(g_init$scale))) {
    stop("`fix_params = \"scale\"` requires `g_init$scale`.")
  }
  beta_fixed <- .resolve_fixed_beta_from_fix_params(fix_params = fix_params_use, beta_fixed = beta_fixed, g_init = g_init, expected_length = ncol(setup$X))

  fit <- if (identical(backend_use, "exact")) {
    .fit_lgp_exact(x = x, s = NULL, LGP_setup = setup, g_init = g_init, fix_g = fix_g, beta_fixed = beta_fixed, fix_params = fix_params_use, learn_noise = TRUE)
  } else if (identical(backend_use, "laplace_fisher") || length(fix_params_use) > 0L) {
    .fit_lgp_laplace_r(
      x = x, s = NULL, LGP_setup = setup, g_init = g_init, fix_g = fix_g,
      beta_fixed = beta_fixed, fix_params = fix_params_use, link = link,
      learn_noise = TRUE,
      laplace_curvature = if (identical(backend_use, "laplace_fisher")) "fisher" else "observed"
    )
  } else {
    .fit_lgp_laplace_tmb(
      x = x, s = NULL, LGP_setup = setup, g_init = g_init, fix_g = fix_g,
      beta_fixed = beta_fixed, link = link, learn_noise = TRUE
    )
  }
  .as_eb_smoother_fit(fit = fit, family = "lgp", noise_mode = "learned", fitted_noise_sd = fit$fitted_noise_sd)
}
