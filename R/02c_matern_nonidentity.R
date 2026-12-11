# ---- internal: Matern backend resolution and observation terms ----

.matern_resolve_backend <- function(backend, link) {
  backend <- match.arg(backend, choices = c("auto", "exact", "fisher_pql", "laplace"))
  if (identical(backend, "auto")) {
    return(if (identical(link, "identity")) "exact" else "fisher_pql")
  }
  if (identical(backend, "exact") && !identical(link, "identity")) {
    stop(
      "`backend = \"exact\"` is only available for `link = \"identity\"`; ",
      "use `backend = \"fisher_pql\"` or `backend = \"laplace\"` for non-identity links.",
      call. = FALSE
    )
  }
  if (identical(backend, "fisher_pql") && identical(link, "identity")) {
    stop(
      "`backend = \"fisher_pql\"` is only available for `link = \"softplus\"` or `link = \"log\"`.",
      call. = FALSE
    )
  }
  backend
}

.matern_observation_terms <- function(eta,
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
      stop("The log-link linear predictor overflowed during optimization.")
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
    stop("Non-finite observation terms in Matern Laplace objective.")
  }
  list(nll = as.numeric(nll), grad = as.numeric(grad), hess_diag = as.numeric(hess_diag), mu = mu)
}

# ---- internal: Fisher-PQL helpers ----

.matern_fisher_pql_link_values <- function(eta, link = c("softplus", "log")) {
  link <- match.arg(link)
  eta <- as.numeric(eta)
  if (identical(link, "log")) {
    if (any(eta > 40)) {
      stop("The log-link linear predictor overflowed during Fisher-PQL construction.")
    }
    mu <- exp(eta)
    deriv <- mu
  } else {
    mu <- .softplus_stable(eta)
    deriv <- .sigmoid_stable(eta)
  }
  if (any(!is.finite(mu)) || any(!is.finite(deriv))) {
    stop("Non-finite Fisher-PQL link values.")
  }
  list(mu = as.numeric(mu), deriv = as.numeric(deriv))
}

.matern_fisher_pql_pseudo_response <- function(x,
                                               eta,
                                               s = NULL,
                                               link = c("softplus", "log"),
                                               g_floor = 1e-6,
                                               max_floor_fraction = 0.5) {
  link <- match.arg(link)
  x <- as.numeric(x)
  eta <- as.numeric(eta)
  if (length(eta) != length(x)) {
    stop("Internal error: Fisher-PQL eta and x lengths differ.")
  }
  g_floor <- .check_single_numeric(g_floor, "g_floor")
  if (!is.finite(g_floor) || g_floor <= 0) {
    stop("`g_floor` must be positive for Fisher-PQL.")
  }

  vals <- .matern_fisher_pql_link_values(eta, link = link)
  floor_used <- vals$deriv < g_floor
  floor_fraction <- mean(floor_used)
  if (is.finite(floor_fraction) && floor_fraction > max_floor_fraction) {
    stop("Fisher-PQL derivative floor dominated the pseudo-response construction.")
  }

  deriv_eff <- pmax(vals$deriv, g_floor)
  z <- eta + (x - vals$mu) / deriv_eff
  noise_scale <- 1 / deriv_eff
  if (any(!is.finite(z)) || any(!is.finite(noise_scale))) {
    stop("Non-finite Fisher-PQL pseudo-response.")
  }

  out <- list(
    z = as.numeric(z),
    mu = vals$mu,
    deriv = vals$deriv,
    deriv_eff = as.numeric(deriv_eff),
    noise_scale = as.numeric(noise_scale),
    floor_fraction = as.numeric(floor_fraction)
  )
  if (!is.null(s)) {
    s_eff <- as.numeric(s) * out$noise_scale
    if (length(s_eff) != length(x) || anyNA(s_eff) || any(!is.finite(s_eff)) || any(s_eff <= 0)) {
      stop("Non-finite Fisher-PQL effective observation SD.")
    }
    out$s <- as.numeric(s_eff)
  }
  out
}

.matern_fisher_pql_reference_mode_at_params <- function(x,
                                                       s,
                                                       A,
                                                       spde_template,
                                                       alpha,
                                                       d,
                                                       log_range,
                                                       log_sigma,
                                                       beta_value,
                                                       link = c("softplus", "log"),
                                                       log_noise_sd = NULL,
                                                       pql_w_start = NULL,
                                                       pql_g_floor = 1e-6) {
  link <- match.arg(link)
  x <- as.numeric(x)
  A <- Matrix::Matrix(A, sparse = TRUE)
  n_obs <- length(x)
  n_spde <- ncol(A)
  if (is.null(pql_w_start)) pql_w_start <- rep(0, n_spde)
  beta_value <- .check_single_numeric(beta_value, "beta_value")
  eta_start <- as.numeric(A %*% as.numeric(pql_w_start)) + beta_value
  base_s <- if (is.null(log_noise_sd)) as.numeric(s) else rep(exp(log_noise_sd), n_obs)
  pseudo <- .matern_fisher_pql_pseudo_response(
    x = x, eta = eta_start, s = base_s, link = link, g_floor = pql_g_floor
  )
  precision <- .matern_precision_from_log_params(
    spde_template = spde_template, alpha = alpha, d = d,
    log_range = log_range, log_sigma = log_sigma
  )
  Q <- precision$Q
  w_prec_diag <- 1 / (pseudo$s^2)
  W <- Matrix::Diagonal(x = w_prec_diag)
  H <- Matrix::forceSymmetric(Q + Matrix::t(A) %*% W %*% A)
  rhs <- as.numeric(Matrix::t(A) %*% (w_prec_diag * (pseudo$z - beta_value)))
  w_mode <- as.numeric(.solve_spd_factor(.factorize_spd(H), rhs))

  list(mode = w_mode, w = w_mode, beta = beta_value, pseudo = pseudo)
}

# ---- internal: shared Laplace objective construction from fixed/EB mode ----

.matern_laplace_objective_from_mode <- function(x,
                                                s,
                                                A,
                                                spde_template,
                                                alpha,
                                                d,
                                                log_range,
                                                log_sigma,
                                                log_marginal,
                                                beta_mode,
                                                beta_fixed = NULL,
                                                beta_init = 0,
                                                link = c("identity", "softplus", "log"),
                                                laplace_curvature = c("observed", "fisher"),
                                                optA = NULL,
                                                mode_par,
                                                mode_source = "unknown",
                                                mode_convergence = NA_integer_,
                                                mode_message = NA_character_) {
  link <- match.arg(link)
  laplace_curvature <- match.arg(laplace_curvature)
  precision <- .matern_precision_from_log_params(
    spde_template = spde_template,
    alpha = alpha,
    d = d,
    log_range = log_range,
    log_sigma = log_sigma
  )
  Q <- precision$Q
  Q_factor <- precision$Q_factor
  n_spde <- ncol(A)

  mode_par <- as.numeric(mode_par)
  if (length(mode_par) != n_spde) {
    stop("The Matern latent-field mode does not match ncol(A).")
  }
  w_mode <- mode_par
  fitted_beta <- if (identical(beta_mode, "fixed")) {
    .check_single_numeric(beta_fixed, "beta_fixed")
  } else {
    as.numeric(beta_init)[1]
  }
  eta_mode <- as.numeric(A %*% w_mode) + fitted_beta

  obs <- .matern_observation_terms(
    eta = eta_mode, x = x, s = s, link = link, laplace_curvature = laplace_curvature
  )
  W_eta <- Matrix::Diagonal(x = obs$hess_diag)
  H <- Matrix::forceSymmetric(Matrix::Matrix(Q + Matrix::t(A) %*% W_eta %*% A, sparse = TRUE))
  H_factor <- .factorize_spd(H)

  log_prior <- 0.5 * Q_factor$logdet - 0.5 * n_spde * log(2 * pi) -
    0.5 * sum(w_mode * as.numeric(Q %*% w_mode))
  log_joint <- -obs$nll + log_prior

  eta_var <- pmax(.compute_diag_A_Qinv_At(A, H_factor), 0)
  response <- .response_moments_from_eta(eta_mode, eta_var, link = link)
  latent_var <- pmax(.compute_diag_A_Qinv_At(Matrix::Diagonal(n = n_spde), H_factor), 0)
  latent_sd <- sqrt(latent_var)
  q025 <- stats::qnorm(0.025)
  q975 <- stats::qnorm(0.975)

  log_marginal_use <- if (identical(laplace_curvature, "fisher")) {
    log_joint + 0.5 * n_spde * log(2 * pi) - 0.5 * H_factor$logdet
  } else {
    as.numeric(log_marginal)
  }

  precision$theta_log_range <- log_range
  precision$theta_log_sigma <- log_sigma

  list(
    log_marginal = as.numeric(log_marginal_use),
    mode = w_mode,
    precision = H,
    precision_factor = H_factor,
    fitted_beta = as.numeric(fitted_beta),
    post_mean_latent = as.numeric(w_mode),
    post_var_latent = latent_var,
    eta_mean = eta_mode,
    eta_var = eta_var,
    posterior = data.frame(
      mean = response$mean,
      sd = sqrt(pmax(response$var, 0)),
      var = response$var,
      second_moment = response$mean^2 + response$var
    ),
    posterior_spatial_field = data.frame(
      ID = seq_along(w_mode),
      mean = w_mode,
      sd = latent_sd,
      `0.025quant` = w_mode + q025 * latent_sd,
      `0.5quant` = w_mode,
      `0.975quant` = w_mode + q975 * latent_sd,
      mode = w_mode,
      kld = rep(0, length(w_mode)),
      var = latent_var,
      check.names = FALSE
    ),
    stats = precision,
    laplace_curvature = laplace_curvature,
    observed_stepA_log_marginal = as.numeric(log_marginal),
    tmb_mode_source = mode_source,
    inner_convergence = mode_convergence,
    inner_message = mode_message,
    outer_convergence = if (is.null(optA)) NA_integer_ else optA$convergence,
    outer_message = if (is.null(optA)) NA_character_ else optA$message
  )
}

.matern_laplace_fit_from_objective <- function(x,
                                               s,
                                               A,
                                               objective,
                                               beta_mode,
                                               link = c("identity", "softplus", "log"),
                                               fitted_noise_sd = NULL,
                                               laplace_implementation = "tmb",
                                               laplace_curvature = c("observed", "fisher"),
                                               extra_diagnostics = list()) {
  link <- match.arg(link)
  laplace_curvature <- match.arg(laplace_curvature)
  log_likelihood <- objective$log_marginal
  class(log_likelihood) <- "logLik"
  eta_var <- pmax(as.numeric(objective$eta_var), 0)

  posterior_sampler <- function(nsamp) {
    samps <- .sample_spd_precision(objective$precision_factor, objective$mode, nsamp)
    eta_s <- sweep(as.matrix(A %*% t(samps)), 1L, objective$fitted_beta, `+`)
    if (identical(link, "identity")) t(eta_s) else if (identical(link, "log")) t(exp(eta_s)) else t(.softplus_stable(eta_s))
  }

  out <- list(
    posterior = objective$posterior,
    posterior_eta = data.frame(
      mean = as.numeric(objective$eta_mean),
      sd = sqrt(eta_var),
      var = eta_var
    ),
    fitted_g = Matern(
      theta = objective$stats$theta_log_range,
      sigma = exp(objective$stats$theta_log_sigma),
      beta = objective$fitted_beta
    ),
    fitted_beta = objective$fitted_beta,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0(
      if (identical(laplace_curvature, "fisher")) "laplace_fisher_" else "laplace_",
      beta_mode
    ),
    posterior_sampler = posterior_sampler,
    posterior_spatial_field = objective$posterior_spatial_field,
    backend = "laplace",
    laplace_implementation = laplace_implementation,
    laplace_curvature = laplace_curvature,
    link = link,
    prior_family = paste0(
      link,
      "_Matern",
      if (identical(laplace_curvature, "fisher")) "_laplace_fisher" else "_laplace",
      if (is.null(fitted_noise_sd)) "" else "_learned_noise"
    ),
    laplace_diagnostics = c(list(
      laplace_implementation = laplace_implementation,
      laplace_curvature = laplace_curvature,
      inner_convergence = objective$inner_convergence,
      inner_message = objective$inner_message
    ), extra_diagnostics)
  )
  if (!is.null(fitted_noise_sd)) {
    out$fitted_noise_sd <- as.numeric(fitted_noise_sd)
  }
  out
}

# ---- internal: Matern Fisher-PQL fitters ----

.fit_matern_fisher_pql_exact_stepA <- function(x,
                                              s,
                                              A,
                                              spde_template,
                                              alpha,
                                              d,
                                              theta_init,
                                              sigma_init,
                                              beta_init,
                                              beta_mode,
                                              beta_fixed = NULL,
                                              link = c("softplus", "log"),
                                              learn_noise = FALSE,
                                              noise_sd_init = NULL,
                                              fix_g = FALSE,
                                              fix_params = character(),
                                              pql_inner_iter = 20L,
                                              pql_tol = 1e-4,
                                              pql_g_floor = 1e-6,
                                              log_range_max = Inf,
                                              suppress_warnings = TRUE) {
  link <- match.arg(link)
  pql_inner_iter <- .check_matern_pql_inner_iter(pql_inner_iter)
  pql_tol <- .check_single_numeric(pql_tol, "pql_tol")
  if (!is.finite(pql_tol) || pql_tol < 0) {
    stop("`pql_tol` must be non-negative for Fisher-PQL.")
  }
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "range", "sigma"))
  pql_g_floor <- .check_single_numeric(pql_g_floor, "pql_g_floor")
  if (!is.finite(pql_g_floor) || pql_g_floor <= 0) {
    stop("`pql_g_floor` must be positive for Fisher-PQL.")
  }
  if (isTRUE(learn_noise)) {
    noise_sd_init <- .check_single_numeric(noise_sd_init, "noise_sd_init")
    if (!is.finite(noise_sd_init) || noise_sd_init <= 0) {
      stop("`noise_sd_init` must be positive for learned-noise Fisher-PQL fits.")
    }
  }

  beta_start <- if (identical(beta_mode, "fixed")) {
    .check_single_numeric(beta_fixed, "beta_fixed")
  } else {
    as.numeric(beta_init)[1]
  }
  eta_current <- rep(beta_start, length(x))
  theta_current <- if ("range" %in% fix_params) as.numeric(theta_init) else min(as.numeric(theta_init), log_range_max)
  sigma_current <- as.numeric(sigma_init)
  beta_current <- beta_start
  noise_current <- noise_sd_init
  pql_floor_fraction <- rep(NA_real_, pql_inner_iter)
  pql_eta_change <- rep(NA_real_, pql_inner_iter)
  pql_stepA_log_marginals <- rep(NA_real_, pql_inner_iter)
  stepA_fit <- NULL
  pql_iters_run <- 0L

  for (pql_iter in seq_len(pql_inner_iter)) {
    pseudo <- .matern_fisher_pql_pseudo_response(
      x = x,
      eta = eta_current,
      s = if (isTRUE(learn_noise)) NULL else as.numeric(s),
      link = link,
      g_floor = pql_g_floor
    )
    pql_floor_fraction[pql_iter] <- pseudo$floor_fraction

    stepA_fit <- if (isTRUE(learn_noise)) {
      .fit_matern_exact_unknown_noise(
        x = pseudo$z,
        A = A,
        spde_template = spde_template,
        alpha = alpha,
        d = d,
        theta_init = theta_current,
        sigma_init = sigma_current,
        noise_sd_init = noise_current,
        beta_mode = beta_mode,
        beta_fixed = beta_fixed,
        suppress_warnings = suppress_warnings,
        fix_g = fix_g,
        fix_params = fix_params,
        noise_scale = pseudo$noise_scale,
        log_range_max = log_range_max
      )
    } else {
      .fit_matern_exact_known_noise(
        x = pseudo$z,
        s = pseudo$s,
        A = A,
        spde_template = spde_template,
        alpha = alpha,
        d = d,
        theta_init = theta_current,
        sigma_init = sigma_current,
        beta_mode = beta_mode,
        beta_fixed = beta_fixed,
        suppress_warnings = suppress_warnings,
        fix_g = fix_g,
        fix_params = fix_params,
        log_range_max = log_range_max
      )
    }

    pql_stepA_log_marginals[pql_iter] <- as.numeric(stepA_fit$log_likelihood)
    w_current <- as.numeric(stepA_fit$posterior_spatial_field$mean)
    beta_current <- as.numeric(stepA_fit$fitted_beta)
    eta_next <- as.numeric(A %*% w_current) + beta_current
    pql_eta_change[pql_iter] <- max(abs(eta_next - eta_current))
    eta_current <- eta_next
    theta_current <- as.numeric(stepA_fit$fitted_g$theta)
    sigma_current <- as.numeric(stepA_fit$fitted_g$sigma)
    if (isTRUE(learn_noise)) {
      noise_current <- as.numeric(stepA_fit$fitted_noise_sd)
    }
    pql_iters_run <- pql_iter
    if (pql_eta_change[pql_iter] <= pql_tol) break
  }

  pql_floor_fraction <- pql_floor_fraction[seq_len(pql_iters_run)]
  pql_eta_change <- pql_eta_change[seq_len(pql_iters_run)]
  pql_stepA_log_marginals <- pql_stepA_log_marginals[seq_len(pql_iters_run)]

  exact_diag <- stepA_fit$exact_optimization
  exact_convergence <- if (is.null(exact_diag$convergence)) NA_integer_ else as.integer(exact_diag$convergence)
  exact_message <- if (is.null(exact_diag$message)) "" else exact_diag$message
  optA <- list(convergence = exact_convergence, message = exact_message)

  pql_stepA_log_marginal <- as.numeric(stepA_fit$log_likelihood)
  fitted_log_range <- as.numeric(stepA_fit$fitted_g$theta)
  fitted_log_sigma <- log(as.numeric(stepA_fit$fitted_g$sigma))
  fitted_log_noise <- if (isTRUE(learn_noise)) log(as.numeric(stepA_fit$fitted_noise_sd)) else NULL
  fitted_s_original <- if (isTRUE(learn_noise)) rep(as.numeric(stepA_fit$fitted_noise_sd), length(x)) else as.numeric(s)
  fitted_beta_stepA <- as.numeric(stepA_fit$fitted_beta)
  mode_par <- as.numeric(stepA_fit$posterior_spatial_field$mean)

  objective <- .matern_laplace_objective_from_mode(
    x = as.numeric(x),
    s = as.numeric(fitted_s_original),
    A = A,
    spde_template = spde_template,
    alpha = alpha,
    d = d,
    log_range = fitted_log_range,
    log_sigma = fitted_log_sigma,
    log_marginal = NA_real_,
    beta_mode = beta_mode,
    beta_fixed = beta_fixed,
    beta_init = fitted_beta_stepA,
    link = link,
    laplace_curvature = "fisher",
    optA = optA,
    mode_par = mode_par,
    mode_source = "exact_fisher_pql_stepA",
    mode_convergence = exact_convergence,
    mode_message = exact_message
  )
  final_pseudo <- .matern_fisher_pql_pseudo_response(
    x = x, eta = objective$eta_mean, s = fitted_s_original, link = link, g_floor = pql_g_floor
  )
  exact_counts <- exact_diag$counts
  exact_outer_iterations <- if (!is.null(exact_counts) && "function" %in% names(exact_counts)) {
    as.integer(exact_counts[["function"]])
  } else {
    NA_integer_
  }
  pql_diagnostics <- list(
    converged = identical(exact_convergence, 0L),
    inner_iterations = as.integer(pql_iters_run),
    max_inner_iter = as.integer(pql_inner_iter),
    stepA_engine = "exact_gaussian",
    g_floor = as.numeric(pql_g_floor),
    tol = as.numeric(pql_tol),
    initial_floor_fraction = pql_floor_fraction[1L],
    stepA_floor_fraction = pql_floor_fraction[pql_iters_run],
    final_floor_fraction = final_pseudo$floor_fraction,
    eta_change = pql_eta_change,
    max_eta_change = pql_eta_change[pql_iters_run],
    eta_converged = pql_eta_change[pql_iters_run] <= pql_tol,
    final_effective_s_range = range(final_pseudo$s),
    outer_convergence = exact_convergence,
    outer_message = exact_message,
    outer_iterations = exact_outer_iterations,
    outer_evaluations = exact_counts,
    stepA_log_marginals = pql_stepA_log_marginals,
    mode_source = "exact_fisher_pql_stepA",
    exact_optimization = exact_diag
  )

  fit <- .matern_laplace_fit_from_objective(
    x = as.numeric(x),
    s = as.numeric(fitted_s_original),
    A = A,
    objective = objective,
    beta_mode = beta_mode,
    link = link,
    fitted_noise_sd = if (isTRUE(learn_noise)) as.numeric(stepA_fit$fitted_noise_sd) else NULL,
    laplace_implementation = "exact_fisher_pql",
    laplace_curvature = "fisher",
    extra_diagnostics = list(
      fisher_pql = pql_diagnostics,
      stepA_log_marginal = pql_stepA_log_marginal,
      original_at_fisher_pql_mode = as.numeric(objective$log_marginal),
      fitted_log_noise = if (isTRUE(learn_noise)) fitted_log_noise else NULL
    )
  )
  fit$backend <- "fisher_pql"
  fit$log_likelihood_semantics <- paste0("fisher_laplace_at_fisher_pql_mode_", beta_mode)
  fit$log_likelihood_fisher_pql_stepA <- as.numeric(pql_stepA_log_marginal)
  fit$log_likelihood_original_at_fisher_pql_mode <- as.numeric(fit$log_likelihood)
  fit$fisher_pql_diagnostics <- pql_diagnostics
  fit$fisher_pql_mode <- as.numeric(objective$mode)
  fit$fisher_pql_eta_mode <- as.numeric(objective$eta_mean)
  fit$fitted_s <- as.numeric(final_pseudo$s)
  fit$prior_family <- paste0(
    link,
    "_Matern_fisher_pql",
    if (isTRUE(learn_noise)) "_learned_noise" else ""
  )
  fit
}

# ---- internal: Matern TMB Laplace fitter ----

.matern_laplace_tmb_data <- function(x,
                                     s,
                                     A,
                                     spde_template,
                                     alpha,
                                     d,
                                     link = c("identity", "softplus", "log"),
                                     learn_noise = FALSE) {
  link <- match.arg(link)
  if (!.is_matern_fem(spde_template)) {
    stop("The Matern FEM object is missing; rebuild the setup with `Matern_setup()`.")
  }
  if (!identical(as.integer(round(alpha)), spde_template$alpha)) {
    stop("`alpha` does not match the alpha the Matern FEM basis was built for.")
  }
  fem_G <- lapply(
    spde_template$matrices,
    function(M) as(Matrix::Matrix(M, sparse = TRUE), "TsparseMatrix")
  )
  names(fem_G) <- NULL

  list(
    model_id = 1L,
    x = as.numeric(x),
    s = as.numeric(s),
    A = as(Matrix::Matrix(A, sparse = TRUE), "TsparseMatrix"),
    G = fem_G,
    fem_binom = as.numeric(spde_template$binom),
    matern_alpha = as.numeric(alpha),
    matern_d = as.integer(d),
    link_id = if (identical(link, "identity")) 0L else if (identical(link, "log")) 1L else 2L,
    learn_noise = if (isTRUE(learn_noise)) 1L else 0L
  )
}

.matern_tmb_named_value <- function(par, name, default) {
  idx <- which(names(par) == name)
  if (length(idx) == 0L) return(default)
  as.numeric(par[idx[1]])
}

.matern_laplace_tmb_extract_random_mode <- function(obj, n_spde) {
  mode <- obj$env$last.par.best
  if (is.null(mode)) return(NULL)
  w_idx <- which(names(mode) == "w")
  if (length(w_idx) != n_spde) return(NULL)
  out <- as.numeric(mode[w_idx])
  if (!all(is.finite(out))) return(NULL)
  out
}

.matern_laplace_tmb_invalid_reason <- function(fit) {
  if (inherits(fit, "error")) return(conditionMessage(fit))
  ll <- if (is.null(fit$log_likelihood)) NA_real_ else as.numeric(fit$log_likelihood)
  if (!length(ll) || !is.finite(ll[1])) {
    return("TMB Matern Laplace fit returned a non-finite log-likelihood.")
  }
  req <- c("mean", "var", "second_moment")
  if (is.null(fit$posterior) || !all(req %in% names(fit$posterior)) ||
      !all(vapply(fit$posterior[req], function(col) all(is.finite(col)), logical(1)))) {
    return("TMB Matern Laplace fit returned non-finite posterior moments.")
  }
  NULL
}

.fit_matern_laplace_tmb <- function(x,
                                    s = NULL,
                                    A,
                                    spde_template,
                                    alpha,
                                    d,
                                    theta_init,
                                    sigma_init,
                                    beta_init,
                                    beta_mode,
                                    beta_fixed = NULL,
                                    link = c("identity", "softplus", "log"),
                                    fix_g = FALSE,
                                    fix_params = character(),
                                    learn_noise = FALSE,
                                    noise_sd_init = NULL,
                                    log_range_max = Inf,
                                    dll = "EBSmoothr") {
  link <- match.arg(link)
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "range", "sigma"))
  if (isTRUE(learn_noise)) {
    noise_sd_init <- .check_single_numeric(noise_sd_init, "noise_sd_init")
    if (!is.finite(noise_sd_init) || noise_sd_init <= 0) {
      stop("`noise_sd_init` must be positive for learned-noise TMB Matern fits.")
    }
  }

  beta_start <- if (identical(beta_mode, "fixed")) {
    .check_single_numeric(beta_fixed, "beta_fixed")
  } else {
    as.numeric(beta_init)[1]
  }
  tmb_s <- if (isTRUE(learn_noise)) rep(1, length(x)) else as.numeric(s)
  tmbdat <- .matern_laplace_tmb_data(
    x = x, s = tmb_s, A = A, spde_template = spde_template,
    alpha = alpha, d = d, link = link, learn_noise = learn_noise
  )

  fix_range <- "range" %in% fix_params
  fix_sigma <- "sigma" %in% fix_params
  theta0 <- if (fix_range) as.numeric(theta_init) else min(as.numeric(theta_init), log_range_max)

  n_spde <- ncol(A)
  par0 <- list(
    log_range = theta0,
    log_sigma = log(as.numeric(sigma_init)),
    w = rep(0, n_spde),
    beta = as.numeric(beta_start),
    log_noise = if (isTRUE(learn_noise)) log(as.numeric(noise_sd_init)) else 0
  )

  mapA <- list()
  if (fix_range) mapA$log_range <- factor(NA)
  if (fix_sigma) mapA$log_sigma <- factor(NA)
  if (identical(beta_mode, "fixed")) mapA$beta <- factor(NA)
  if (!isTRUE(learn_noise)) mapA$log_noise <- factor(NA)

  objA <- TMB::MakeADFun(
    data = tmbdat,
    parameters = par0,
    random = "w",
    map = mapA,
    DLL = dll,
    silent = TRUE
  )

  if (length(objA$par) == 0L) {
    optA <- list(
      par = objA$par,
      value = as.numeric(objA$fn(objA$par)),
      convergence = 0L,
      message = "All hyperparameters fixed."
    )
  } else {
    lower <- rep(-Inf, length(objA$par))
    upper <- rep(Inf, length(objA$par))
    range_idx <- which(names(objA$par) == "log_range")
    sigma_idx <- which(names(objA$par) == "log_sigma")
    noise_idx <- which(names(objA$par) == "log_noise")
    if (length(range_idx) > 0L) {
      lower[range_idx] <- theta0 - log(1000)
      upper[range_idx] <- min(theta0 + log(1000), log_range_max)
    }
    if (length(sigma_idx) > 0L) {
      lower[sigma_idx] <- log(as.numeric(sigma_init)) - log(1000)
      upper[sigma_idx] <- log(as.numeric(sigma_init)) + log(1000)
    }
    if (length(noise_idx) > 0L) {
      lower[noise_idx] <- log(as.numeric(noise_sd_init)) - log(1000)
      upper[noise_idx] <- log(as.numeric(noise_sd_init)) + log(1000)
    }
    opt <- stats::nlminb(
      start = objA$par,
      objective = objA$fn,
      gradient = objA$gr,
      lower = lower,
      upper = upper,
      control = list(eval.max = 2000, iter.max = 2000)
    )
    if (!is.finite(opt$objective)) {
      stop("TMB Matern Laplace Step A failed with a non-finite objective.")
    }
    optA <- list(
      par = opt$par,
      value = as.numeric(opt$objective),
      convergence = as.integer(opt$convergence),
      message = as.character(opt$message)
    )
  }

  log_marginal <- -as.numeric(optA$value)
  fitted_log_range <- .matern_tmb_named_value(optA$par, "log_range", theta0)
  fitted_log_sigma <- .matern_tmb_named_value(optA$par, "log_sigma", log(as.numeric(sigma_init)))
  fitted_log_noise <- .matern_tmb_named_value(optA$par, "log_noise", par0$log_noise)
  fitted_s <- if (isTRUE(learn_noise)) rep(exp(fitted_log_noise), length(x)) else as.numeric(s)
  fitted_beta <- if (identical(beta_mode, "fixed")) {
    as.numeric(beta_start)
  } else {
    .matern_tmb_named_value(optA$par, "beta", as.numeric(beta_start))
  }

  mode_par <- .matern_laplace_tmb_extract_random_mode(objA, n_spde = n_spde)
  mode_source <- "last.par.best"
  mode_convergence <- optA$convergence
  mode_message <- optA$message

  if (is.null(mode_par) || !identical(as.integer(optA$convergence), 0L)) {
    parB <- list(
      log_range = fitted_log_range,
      log_sigma = fitted_log_sigma,
      w = if (is.null(mode_par)) rep(0, n_spde) else mode_par,
      beta = as.numeric(fitted_beta),
      log_noise = fitted_log_noise
    )
    mapB <- list(
      log_range = factor(NA),
      log_sigma = factor(NA),
      beta = factor(NA),
      log_noise = factor(NA)
    )
    objB <- TMB::MakeADFun(data = tmbdat, parameters = parB, map = mapB, DLL = dll, silent = TRUE)
    optB <- stats::nlminb(
      start = objB$par,
      objective = objB$fn,
      gradient = objB$gr,
      control = list(eval.max = 20000, iter.max = 20000)
    )
    if (is.finite(optB$objective)) {
      had_mode <- !is.null(mode_par)
      mode_par <- as.numeric(optB$par)
      mode_source <- if (had_mode) "stepB_refine" else "stepB_fallback"
      mode_convergence <- as.integer(optB$convergence)
      mode_message <- as.character(optB$message)
    } else if (is.null(mode_par)) {
      stop("TMB Matern Laplace Step B failed with a non-finite objective.")
    }
  }

  objective <- .matern_laplace_objective_from_mode(
    x = as.numeric(x),
    s = as.numeric(fitted_s),
    A = A,
    spde_template = spde_template,
    alpha = alpha,
    d = d,
    log_range = fitted_log_range,
    log_sigma = fitted_log_sigma,
    log_marginal = log_marginal,
    beta_mode = beta_mode,
    beta_fixed = beta_fixed,
    beta_init = fitted_beta,
    link = link,
    laplace_curvature = "observed",
    optA = optA,
    mode_par = mode_par,
    mode_source = mode_source,
    mode_convergence = mode_convergence,
    mode_message = mode_message
  )

  fit_out <- .matern_laplace_fit_from_objective(
    x = as.numeric(x),
    s = as.numeric(fitted_s),
    A = A,
    objective = objective,
    beta_mode = beta_mode,
    link = link,
    fitted_noise_sd = if (isTRUE(learn_noise)) exp(fitted_log_noise) else NULL,
    laplace_implementation = "tmb",
    laplace_curvature = "observed",
    extra_diagnostics = list(
      outer_convergence = objective$outer_convergence,
      outer_message = objective$outer_message,
      tmb_mode_source = objective$tmb_mode_source,
      stepA_log_marginal = log_marginal,
      fitted_log_noise = if (isTRUE(learn_noise)) fitted_log_noise else NULL
    )
  )
  reason <- .matern_laplace_tmb_invalid_reason(fit_out)
  if (!is.null(reason)) {
    stop("Matern TMB Laplace fit failed: ", reason, call. = FALSE)
  }
  fit_out
}

# ---- exported: ebnm_Matern_generator ----

#' Generate an `ebnm` function for Matern smoothing
#'
#' @description
#' Returns an \code{ebnm}-compatible function that fits a stationary Matern
#' smoother in one or two spatial dimensions via an SPDE finite-element
#' representation.
#'
#' Supply either \code{locations} (vector, matrix, or data frame with 1 or 2
#' columns) or a precomputed \code{setup} returned by
#' \code{\link{Matern_setup}}. For unknown observation standard errors, use
#' \code{\link{eb_smoother}} with \code{family = "matern"} and \code{s = NULL}.
#'
#' @details
#' For \code{link = "identity"}, \code{backend = "auto"} selects \code{"exact"}
#' (exact Gaussian inference via sparse Cholesky factorizations).
#' For \code{link = "softplus"} and \code{link = "log"}, \code{backend = "auto"}
#' selects \code{"fisher_pql"} (repeated pseudo-Gaussian exact Step A updates with
#' early stopping), while \code{backend = "laplace"} uses TMB's observed-Hessian
#' Laplace approximation.
#'
#' By default (\code{intercept = FALSE}), the scalar intercept \eqn{\beta_0} is
#' fixed at \code{0} for all links (zero-mean Matern prior, appropriate e.g. for
#' loadings/factors inside EBFDA). Set \code{intercept = TRUE} to estimate
#' \eqn{\beta_0} by empirical Bayes, or supply \code{beta_fixed} to fix it to a
#' specific value at fit time.
#'
#' @param locations Optional raw locations used to build the Matern mesh and
#'   projector matrix. Supply either \code{locations} or \code{setup}, not both.
#' @param setup Optional reusable object returned by \code{\link{Matern_setup}}.
#' @param max.edge Mesh maximum edge length (2D only).
#' @param alpha Smoothness order in the SPDE representation (positive integer
#'   with \code{alpha > d / 2}, up to 8).
#' @param suppress_warnings If \code{TRUE}, suppress mesh/FEM construction warnings.
#' @param penalty_range Initial range anchor used when \code{g_init$theta} is
#'   missing. Defaults to one-tenth of the spatial extent.
#' @param backend Backend choice: \code{"auto"}, \code{"exact"},
#'   \code{"fisher_pql"}, or \code{"laplace"}.
#' @param pql_inner_iter Maximum number of Fisher/PQL outer pseudo-Gaussian
#'   Step A updates (default \code{20}; stops early when the linear predictor
#'   change drops below \code{1e-4}).
#' @param link Response link: \code{"identity"}, \code{"softplus"}, or \code{"log"}.
#' @param intercept Logical; if \code{FALSE} (default), fix the scalar intercept
#'   \eqn{\beta_0 = 0} unless \code{beta_fixed} or \code{fix_params = "beta"} is
#'   supplied. If \code{TRUE}, estimate \eqn{\beta_0} by empirical Bayes.
#' @param range_max Upper bound on the Matern range searched by the optimizer
#'   (default \code{NULL}: 20 times the bounding-box diameter; \code{Inf} for no
#'   bound).
#' @param restart Logical; for \code{backend = "exact"}, when \code{g_init}
#'   supplies a range or sigma, also optimize from the cold start and keep the
#'   higher log marginal likelihood (default \code{FALSE}).
#' @param nugget Optional independent white-noise (nugget) component added to
#'   the Matern prior (\code{link = "identity"} and \code{backend = "exact"}
#'   only): \code{FALSE} (default, no nugget), \code{TRUE} (estimate the nugget
#'   standard deviation by empirical Bayes jointly with the Matern parameters),
#'   or a single non-negative finite number specifying a fixed nugget standard
#'   deviation.
#'
#' @return A function with signature
#'   \code{function(x, s, g_init = NULL, fix_g = FALSE, beta_fixed = NULL, fix_params = character(), output = NULL)}
#'   returning an object of class \code{c("list", "ebnm")}.
#'
#' @examples
#' set.seed(1)
#' t <- seq(0, 1, length.out = 50)
#' x <- sin(2 * pi * t) + rnorm(length(t), sd = 0.2)
#' ebnm_mat <- ebnm_Matern_generator(locations = t)
#' fit <- ebnm_mat(x, s = rep(0.2, length(t)))
#' fit$fitted_g
#'
#' @export
ebnm_Matern_generator <- function(locations = NULL,
                                  setup = NULL,
                                  max.edge = NULL,
                                  alpha = 2,
                                  suppress_warnings = TRUE,
                                  penalty_range = NULL,
                                  backend = c("auto", "exact", "fisher_pql", "laplace"),
                                  pql_inner_iter = 20L,
                                  link = c("identity", "softplus", "log"),
                                  intercept = FALSE,
                                  range_max = NULL,
                                  restart = FALSE,
                                  nugget = FALSE) {
  alpha_missing <- missing(alpha)
  backend <- match.arg(backend)
  link <- match.arg(link)
  pql_inner_iter <- .check_matern_pql_inner_iter(pql_inner_iter)
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) {
    stop("`intercept` must be TRUE or FALSE.")
  }
  if (!is.logical(restart) || length(restart) != 1L || is.na(restart)) {
    stop("`restart` must be TRUE or FALSE.")
  }
  nugget_spec <- .parse_matern_nugget(nugget)

  backend_use <- .matern_resolve_backend(backend = backend, link = link)
  if (!identical(nugget_spec$mode, "none") &&
      (!identical(link, "identity") || !identical(backend_use, "exact"))) {
    stop("`nugget` is currently supported only for `link = \"identity\"` with `backend = \"exact\"`.")
  }

  setup0 <- .resolve_matern_setup(
    locations = locations,
    setup = setup,
    max.edge = max.edge,
    alpha = if (alpha_missing) NULL else alpha,
    suppress_warnings = suppress_warnings,
    penalty_range = penalty_range
  )
  loc_mat <- setup0$locations
  d <- setup0$d
  alpha <- setup0$alpha
  mesh <- setup0$mesh
  A <- setup0$A
  spde_template <- setup0$spde_template
  penalty_range0 <- setup0$penalty_range
  log_range_max0 <- .matern_resolve_log_range_max(range_max, loc_mat)

  ebnm_Matern <- function(x,
                          s,
                          g_init = NULL,
                          fix_g = FALSE,
                          beta_fixed = NULL,
                          fix_params = character(),
                          output = NULL) {
    n <- nrow(loc_mat)
    if (length(x) != n) {
      if (length(s) == 3 && length(x) == 3) {
        return(ebnm::ebnm_flat(x))
      }
      stop("The length of x must equal the number of locations.")
    }
    if (anyNA(x) || any(!is.finite(x))) stop("`x` must contain only finite non-NA values.")
    s <- .normalize_known_s(s, n)
    if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
      stop("`fix_g` must be TRUE or FALSE.")
    }

    allowed_fix <- if (identical(nugget_spec$mode, "estimate")) {
      c("range", "sigma", "nugget", "beta")
    } else {
      c("range", "sigma", "beta")
    }
    fix_g_params <- if (identical(nugget_spec$mode, "estimate")) {
      c("range", "sigma", "nugget")
    } else {
      c("range", "sigma")
    }
    fix_params_use <- .normalize_fix_params(
      fix_params = fix_params,
      allowed = allowed_fix,
      fix_g = fix_g,
      fix_g_params = fix_g_params,
      nm = "fix_params"
    )
    .validate_matern_fixed_param_values(fix_params_use, g_init)

    if ("beta" %in% fix_params_use) {
      beta0_fixed <- .resolve_fixed_beta_from_fix_params(
        fix_params = fix_params_use,
        beta_fixed = beta_fixed,
        g_init = g_init,
        expected_length = 1L
      )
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

    resolved_init <- .resolve_matern_g_init(
      x = x,
      s = s,
      g_init = g_init,
      beta_fixed = beta0_fixed,
      penalty_range0 = penalty_range0,
      link = link
    )

    fit <- if (identical(backend_use, "exact")) {
      restart_par0 <- NULL
      if (isTRUE(restart) && !is.null(g_init) && (!is.null(g_init$theta) || !is.null(g_init$sigma))) {
        default_init <- .resolve_matern_g_init(
          x = x,
          s = s,
          g_init = NULL,
          beta_fixed = beta0_fixed,
          penalty_range0 = penalty_range0,
          link = link
        )
        restart_par0 <- c(log_range = default_init$theta_init, log_sigma = log(default_init$sigma_init))
      }
      .fit_matern_exact_known_noise(
        x = x,
        s = s,
        A = A,
        spde_template = spde_template,
        alpha = alpha,
        d = d,
        theta_init = resolved_init$theta_init,
        sigma_init = resolved_init$sigma_init,
        beta_mode = beta_mode,
        beta_fixed = beta0_fixed,
        suppress_warnings = suppress_warnings,
        fix_g = fix_g,
        fix_params = fix_params_use,
        log_range_max = log_range_max0,
        restart_par0 = restart_par0,
        nugget_mode = nugget_spec$mode,
        nugget_value = nugget_spec$value,
        nugget_init = resolved_init$nugget_init,
        sigma_init_raw = resolved_init$sigma_init_raw
      )
    } else if (identical(backend_use, "fisher_pql")) {
      .fit_matern_fisher_pql_exact_stepA(
        x = x,
        s = s,
        A = A,
        spde_template = spde_template,
        alpha = alpha,
        d = d,
        theta_init = resolved_init$theta_init,
        sigma_init = resolved_init$sigma_init,
        beta_init = resolved_init$beta_init,
        beta_mode = beta_mode,
        beta_fixed = beta0_fixed,
        link = link,
        learn_noise = FALSE,
        fix_g = fix_g,
        fix_params = fix_params_use,
        pql_inner_iter = pql_inner_iter,
        log_range_max = log_range_max0,
        suppress_warnings = suppress_warnings
      )
    } else {
      .fit_matern_laplace_tmb(
        x = x,
        s = s,
        A = A,
        spde_template = spde_template,
        alpha = alpha,
        d = d,
        theta_init = resolved_init$theta_init,
        sigma_init = resolved_init$sigma_init,
        beta_init = resolved_init$beta_init,
        beta_mode = beta_mode,
        beta_fixed = beta0_fixed,
        link = link,
        fix_g = fix_g,
        fix_params = fix_params_use,
        learn_noise = FALSE,
        log_range_max = log_range_max0
      )
    }

    fit$data <- data.frame(x = x, s = s)
    fit$mesh <- mesh
    fit$g_init <- resolved_init$g_init
    structure(fit, class = c("list", "ebnm"))
  }

  if (suppress_warnings) suppressWarnings(ebnm_Matern) else ebnm_Matern
}
