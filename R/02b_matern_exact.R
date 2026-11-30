# ---- internal: exact Gaussian Matern solver (link = "identity") ----

# Data-side sufficient statistics depend only on (x, s, A) and are computed once
# per hyperparameter optimization.
.exact_matern_data_stats <- function(x, s, A) {
  x <- as.numeric(x)
  s <- as.numeric(s)
  A <- Matrix::Matrix(A, sparse = TRUE)
  w_prec_diag <- 1 / (s^2)
  AtW <- Matrix::t(A) %*% Matrix::Diagonal(x = w_prec_diag)
  AtWA <- Matrix::forceSymmetric(Matrix::Matrix(AtW %*% A, sparse = TRUE))
  list(
    AtWA = AtWA,
    c_x = as.numeric(AtW %*% x),
    c_u = as.numeric(Matrix::rowSums(AtW)),
    sxx = sum(w_prec_diag * x^2),
    suu = sum(w_prec_diag),
    sxu = sum(w_prec_diag * x),
    logdet_D = sum(log(s^2))
  )
}

.scale_exact_matern_data_stats <- function(unit, noise_sd, n_obs) {
  inv <- 1 / noise_sd^2
  list(
    AtWA = unit$AtWA * inv,
    c_x = unit$c_x * inv,
    c_u = unit$c_u * inv,
    sxx = unit$sxx * inv,
    suu = unit$suu * inv,
    sxu = unit$sxu * inv,
    logdet_D = unit$logdet_D + 2 * n_obs * log(noise_sd)
  )
}

.exact_matern_sufficient_stats <- function(x, s, A, spde_template, alpha, d, log_range, log_sigma,
                                           data_stats = NULL) {
  if (any(!is.finite(c(log_range, log_sigma)))) {
    stop("All Matern hyperparameters must be finite.")
  }

  range <- exp(log_range)
  sigma <- exp(log_sigma)
  if (!is.finite(range) || range <= 0) stop("Matern range must be positive.")
  if (!is.finite(sigma) || sigma <= 0) stop("Matern sigma must be positive.")

  precision <- .matern_precision_from_log_params(
    spde_template = spde_template,
    alpha = alpha,
    d = d,
    log_range = log_range,
    log_sigma = log_sigma
  )
  Q <- precision$Q
  Q_factor <- precision$Q_factor

  if (is.null(data_stats)) {
    data_stats <- .exact_matern_data_stats(x = x, s = s, A = A)
  }

  Q_post <- Matrix::forceSymmetric(Matrix::Matrix(Q + data_stats$AtWA, sparse = TRUE))
  Q_post_factor <- .factorize_spd(Q_post)

  solve_post <- function(rhs) as.numeric(.solve_spd_factor(Q_post_factor, rhs))

  ## Quadratic forms v' Sigma^-1 v of Sigma = D + A Q^-1 A' in residual form:
  ## with w = Q_post^-1 A' W v and r = v - A w, v' Sigma^-1 v = r' W r + w' Q w,
  ## a sum of non-negative terms. (The difference v' W v - c' Q_post^-1 c
  ## cancels catastrophically for tiny s or large offsets.) x is centred at its
  ## weighted mean first, so the intercept enters only through moderate terms.
  x <- as.numeric(x)
  w_prec <- 1 / as.numeric(s)^2
  x_bar <- sum(w_prec * x) / sum(w_prec)
  x_c <- x - x_bar
  resid_form <- function(v, c_v) {
    w <- solve_post(c_v)
    list(w = w, r = v - as.numeric(A %*% w), Qw = as.numeric(Q %*% w))
  }
  rx <- resid_form(x_c, as.numeric(Matrix::crossprod(A, w_prec * x_c)))
  ru <- resid_form(rep(1, length(x)), data_stats$c_u)
  quad_xc <- sum(w_prec * rx$r^2) + sum(rx$w * rx$Qw)
  quad_u <- sum(w_prec * ru$r^2) + sum(ru$w * ru$Qw)
  cross_uxc <- sum(w_prec * ru$r * rx$r) + sum(ru$w * rx$Qw)

  ## Profiled (empirical Bayes) intercept: beta_hat = x_bar + delta_hat, and
  ## the profile quadratic form of x - beta_hat, again in residual form.
  if (is.finite(quad_u) && quad_u > 0) {
    delta_hat <- cross_uxc / quad_u
    r_e <- rx$r - delta_hat * ru$r
    w_e <- rx$w - delta_hat * ru$w
    quad_profile <- sum(w_prec * r_e^2) + sum(w_e * (rx$Qw - delta_hat * ru$Qw))
    beta_profile_hat <- x_bar + delta_hat
  } else {
    quad_profile <- NA_real_
    beta_profile_hat <- NA_real_
  }
  logdet_Sigma <- data_stats$logdet_D - Q_factor$logdet + Q_post_factor$logdet

  list(
    range = range,
    sigma = sigma,
    kappa = precision$kappa,
    tau = precision$tau,
    Q = Q,
    Q_factor = Q_factor,
    Q_post = Q_post,
    Q_post_factor = Q_post_factor,
    logdet_Sigma = as.numeric(logdet_Sigma),
    x_bar = as.numeric(x_bar),
    quad_xc = as.numeric(quad_xc),
    quad_u = as.numeric(quad_u),
    cross_uxc = as.numeric(cross_uxc),
    resid_x = rx,
    resid_u = ru,
    w_prec = w_prec,
    beta_profile_hat = as.numeric(beta_profile_hat),
    quad_profile = as.numeric(quad_profile),
    theta_log_range = as.numeric(log_range),
    theta_log_sigma = as.numeric(log_sigma)
  )
}

.exact_matern_loglik_fixed_beta <- function(stats, beta0, n_obs) {
  beta0 <- .check_single_numeric(beta0, "beta0")
  ## (x - beta0)' Sigma^-1 (x - beta0) in residual form, with x - beta0 =
  ## x_c - delta * 1 for delta = beta0 - x_bar.
  delta <- beta0 - stats$x_bar
  rx <- stats$resid_x
  ru <- stats$resid_u
  r_e <- rx$r - delta * ru$r
  w_e <- rx$w - delta * ru$w
  quad_fixed <- sum(stats$w_prec * r_e^2) + sum(w_e * (rx$Qw - delta * ru$Qw))
  as.numeric(-0.5 * (n_obs * log(2 * pi) + stats$logdet_Sigma + quad_fixed))
}

.exact_matern_loglik_profile_beta <- function(stats, n_obs) {
  if (!is.finite(stats$quad_u) || stats$quad_u <= 0) {
    stop("The generalized intercept precision is not positive.")
  }
  as.numeric(-0.5 * (n_obs * log(2 * pi) + stats$logdet_Sigma + stats$quad_profile))
}

.exact_matern_profile_objective <- function(x, s, A, spde_template, alpha, d, log_range, log_sigma,
                                            data_stats = NULL) {
  stats <- .exact_matern_sufficient_stats(
    x = x, s = s, A = A, spde_template = spde_template, alpha = alpha, d = d,
    log_range = log_range, log_sigma = log_sigma, data_stats = data_stats
  )
  list(
    log_marginal = .exact_matern_loglik_profile_beta(stats, n_obs = length(x)),
    fitted_beta = stats$beta_profile_hat,
    stats = stats
  )
}

.exact_matern_fixed_objective <- function(x, s, A, spde_template, alpha, d, log_range, log_sigma, beta0,
                                          data_stats = NULL) {
  beta0 <- .check_single_numeric(beta0, "beta0")
  stats <- .exact_matern_sufficient_stats(
    x = x, s = s, A = A, spde_template = spde_template, alpha = alpha, d = d,
    log_range = log_range, log_sigma = log_sigma, data_stats = data_stats
  )
  list(
    log_marginal = .exact_matern_loglik_fixed_beta(stats, beta0 = beta0, n_obs = length(x)),
    fitted_beta = beta0,
    stats = stats
  )
}

# Exact Gaussian log marginal likelihood upper bound: Sigma >= diag(s^2) in Loewner order
# implies loglik <= -n/2 log(2 pi) - sum(log(s)). Exceeding it signals a singular precision matrix.
.exact_matern_loglik_upper_bound <- function(s) {
  s <- as.numeric(s)
  -0.5 * length(s) * log(2 * pi) - sum(log(s))
}

.exact_matern_assert_loglik_valid <- function(value, s) {
  value <- as.numeric(value)
  if (length(value) != 1L || !is.finite(value)) {
    stop("The exact Matern objective is not finite at these hyperparameters.")
  }
  bound <- .exact_matern_loglik_upper_bound(s)
  slack <- sqrt(.Machine$double.eps) * max(1, abs(bound))
  if (value > bound + slack) {
    stop(
      "The exact Matern objective (", format(value, digits = 6), ") exceeds its ",
      "theoretical upper bound (", format(bound, digits = 6), "); the precision ",
      "matrix is numerically singular at these hyperparameters."
    )
  }
  invisible(TRUE)
}

.exact_matern_unknown_noise_s <- function(noise_sd, n, noise_scale = NULL) {
  if (is.null(noise_scale)) {
    return(rep(noise_sd, n))
  }

  noise_scale <- as.numeric(noise_scale)
  if (length(noise_scale) != n ||
      anyNA(noise_scale) ||
      any(!is.finite(noise_scale)) ||
      any(noise_scale <= 0)) {
    stop("`noise_scale` must be NULL or a positive finite numeric vector with length equal to `length(x)`.")
  }
  as.numeric(noise_sd * noise_scale)
}

.exact_matern_profile_objective_unknown_noise <- function(x,
                                                          A,
                                                          spde_template,
                                                          alpha,
                                                          d,
                                                          log_range,
                                                          log_sigma,
                                                          log_noise_sd,
                                                          noise_scale = NULL,
                                                          data_stats_unit = NULL) {
  if (!is.finite(log_noise_sd)) stop("`log_noise_sd` must be finite.")
  noise_sd <- exp(log_noise_sd)
  if (!is.finite(noise_sd) || noise_sd <= 0) stop("The learned observation noise SD must be positive.")

  s_eff <- .exact_matern_unknown_noise_s(noise_sd, length(x), noise_scale)
  objective <- .exact_matern_profile_objective(
    x = x, s = s_eff, A = A, spde_template = spde_template, alpha = alpha, d = d,
    log_range = log_range, log_sigma = log_sigma,
    data_stats = if (is.null(data_stats_unit)) NULL else .scale_exact_matern_data_stats(data_stats_unit, noise_sd, length(x))
  )
  objective$fitted_noise_sd <- as.numeric(noise_sd)
  objective$s <- s_eff
  if (!is.null(noise_scale)) objective$noise_scale <- as.numeric(noise_scale)
  objective
}

.exact_matern_fixed_objective_unknown_noise <- function(x,
                                                        A,
                                                        spde_template,
                                                        alpha,
                                                        d,
                                                        log_range,
                                                        log_sigma,
                                                        beta0,
                                                        log_noise_sd,
                                                        noise_scale = NULL,
                                                        data_stats_unit = NULL) {
  beta0 <- .check_single_numeric(beta0, "beta0")
  if (!is.finite(log_noise_sd)) stop("`log_noise_sd` must be finite.")
  noise_sd <- exp(log_noise_sd)
  if (!is.finite(noise_sd) || noise_sd <= 0) stop("The learned observation noise SD must be positive.")

  s_eff <- .exact_matern_unknown_noise_s(noise_sd, length(x), noise_scale)
  objective <- .exact_matern_fixed_objective(
    x = x, s = s_eff, A = A, spde_template = spde_template, alpha = alpha, d = d,
    log_range = log_range, log_sigma = log_sigma, beta0 = beta0,
    data_stats = if (is.null(data_stats_unit)) NULL else .scale_exact_matern_data_stats(data_stats_unit, noise_sd, length(x))
  )
  objective$fitted_noise_sd <- as.numeric(noise_sd)
  objective$s <- s_eff
  if (!is.null(noise_scale)) objective$noise_scale <- as.numeric(noise_scale)
  objective
}

.optimize_exact_matern_objective <- function(par0,
                                             safe_objective,
                                             eval_objective,
                                             failure_label,
                                             upper = NULL) {
  bounded <- !is.null(upper) && any(is.finite(upper[names(par0)]), na.rm = TRUE)
  if (bounded) {
    upper <- upper[names(par0)]
    upper[is.na(upper)] <- Inf
    names(upper) <- names(par0)
    clamp <- function(par) pmin(par, upper)
    par0 <- clamp(par0)
  } else {
    clamp <- identity
  }
  methods <- if (bounded) c("L-BFGS-B", "Nelder-Mead") else c("BFGS", "Nelder-Mead")
  last_message <- NULL

  for (method in methods) {
    opt <- tryCatch(
      if (identical(method, "L-BFGS-B")) {
        optim(par = par0, fn = safe_objective, method = method, upper = upper)
      } else {
        optim(par = par0, fn = function(par) safe_objective(clamp(par)), method = method)
      },
      error = function(e) e
    )
    if (inherits(opt, "error")) {
      last_message <- conditionMessage(opt)
      next
    }
    opt$par <- clamp(opt$par)
    if (!is.finite(opt$value) || opt$value >= 1e99) {
      last_message <- sprintf("%s optimization reached the finite penalty under method %s.", failure_label, method)
      next
    }

    objective_opt <- tryCatch(eval_objective(opt$par), error = function(e) e)
    if (inherits(objective_opt, "error")) {
      last_message <- conditionMessage(objective_opt)
      next
    }

    return(list(opt = opt, objective = objective_opt, method = method))
  }

  stop(failure_label, ": ", last_message)
}

.matern_fixed_log_param_names <- function(fix_params) {
  out <- character()
  if ("range" %in% fix_params) out <- c(out, "log_range")
  if ("sigma" %in% fix_params) out <- c(out, "log_sigma")
  out
}

.validate_matern_fixed_param_values <- function(fix_params, g_init) {
  if ("range" %in% fix_params && (is.null(g_init) || is.null(g_init$theta))) {
    stop("`fix_params = \"range\"` requires `g_init$theta`.")
  }
  if ("sigma" %in% fix_params && (is.null(g_init) || is.null(g_init$sigma))) {
    stop("`fix_params = \"sigma\"` requires `g_init$sigma`.")
  }
  invisible(TRUE)
}

.matern_optimize_or_eval_objective <- function(par0,
                                               fixed_names = character(),
                                               safe_objective,
                                               eval_objective,
                                               failure_label,
                                               upper = NULL) {
  if (is.null(names(par0)) || any(names(par0) == "")) {
    stop("Internal error: Matern optimizer parameters must be named.")
  }
  fixed_names <- intersect(unique(fixed_names), names(par0))
  free_names <- setdiff(names(par0), fixed_names)
  expand_par <- function(par_free) {
    out <- par0
    out[free_names] <- as.numeric(par_free)
    out
  }
  if (!length(free_names)) {
    return(list(opt = NULL, objective = eval_objective(par0), method = "fixed"))
  }
  opt_res <- .optimize_exact_matern_objective(
    par0 = par0[free_names],
    safe_objective = function(par_free) safe_objective(expand_par(par_free)),
    eval_objective = function(par_free) eval_objective(expand_par(par_free)),
    failure_label = failure_label,
    upper = if (is.null(upper)) NULL else upper[intersect(names(upper), free_names)]
  )
  opt_res$free_names <- free_names
  opt_res$fixed_names <- fixed_names
  opt_res
}

.matern_exact_optimization_diagnostics <- function(opt_res) {
  opt <- opt_res$opt
  if (is.null(opt)) {
    return(list(
      method = opt_res$method,
      convergence = 0L,
      message = "all exact Gaussian Matern hyperparameters fixed",
      counts = NULL,
      value = NA_real_,
      fixed_names = if (is.null(opt_res$fixed_names)) character() else opt_res$fixed_names,
      free_names = if (is.null(opt_res$free_names)) character() else opt_res$free_names
    ))
  }

  list(
    method = opt_res$method,
    restart_used = isTRUE(opt_res$restart_used),
    convergence = if (is.null(opt$convergence)) NA_integer_ else as.integer(opt$convergence),
    message = if (is.null(opt$message)) "" else as.character(opt$message),
    counts = opt$counts,
    value = as.numeric(opt$value),
    fixed_names = if (is.null(opt_res$fixed_names)) character() else opt_res$fixed_names,
    free_names = if (is.null(opt_res$free_names)) character() else opt_res$free_names
  )
}

.exact_matern_posterior_from_stats <- function(x, s, A, stats, beta0, log_marginal) {
  beta0 <- .check_single_numeric(beta0, "beta0")
  w_prec_diag <- 1 / (s^2)
  AtW <- Matrix::t(A) %*% Matrix::Diagonal(x = w_prec_diag)
  b <- as.numeric(AtW %*% as.numeric(x - beta0))
  Q_post_factor <- if (is.null(stats$Q_post_factor)) .factorize_spd(stats$Q_post) else stats$Q_post_factor
  m_w <- as.numeric(.solve_spd_factor(Q_post_factor, b))

  obs_mean <- as.numeric(beta0 + A %*% m_w)
  obs_var <- pmax(.compute_diag_A_Qinv_At(A, Q_post_factor), 0)
  latent_var <- pmax(.compute_diag_A_Qinv_At(Matrix::Diagonal(n = nrow(stats$Q_post)), Q_post_factor), 0)
  latent_sd <- sqrt(latent_var)

  q025 <- stats::qnorm(0.025)
  q975 <- stats::qnorm(0.975)
  posterior_spatial_field <- data.frame(
    ID = seq_along(m_w),
    mean = m_w,
    sd = latent_sd,
    `0.025quant` = m_w + q025 * latent_sd,
    `0.5quant` = m_w,
    `0.975quant` = m_w + q975 * latent_sd,
    mode = m_w,
    kld = rep(0, length(m_w)),
    var = latent_var,
    check.names = FALSE
  )

  list(
    log_marginal = as.numeric(log_marginal),
    fitted_g = Matern(theta = log(stats$range), sigma = stats$sigma, beta = beta0),
    fitted_beta = as.numeric(beta0),
    Q = stats$Q,
    Q_post = stats$Q_post,
    Q_post_factor = Q_post_factor,
    post_mean_latent = m_w,
    post_var_latent = latent_var,
    posterior = data.frame(
      mean = obs_mean,
      sd = sqrt(obs_var),
      var = obs_var,
      second_moment = obs_mean^2 + obs_var
    ),
    posterior_spatial_field = posterior_spatial_field,
    range = stats$range,
    sigma = stats$sigma,
    kappa = stats$kappa,
    tau = stats$tau
  )
}

.fit_matern_exact_known_noise <- function(x,
                                          s,
                                          A,
                                          spde_template,
                                          alpha,
                                          d,
                                          theta_init,
                                          sigma_init,
                                          beta_mode,
                                          beta_fixed = NULL,
                                          suppress_warnings = TRUE,
                                          fix_g = FALSE,
                                          fix_params = character(),
                                          log_range_max = Inf,
                                          restart_par0 = NULL) {
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "range", "sigma"))
  fixed_names <- .matern_fixed_log_param_names(fix_params)
  data_stats <- .exact_matern_data_stats(x = as.numeric(x), s = as.numeric(s), A = A)

  raw_eval_objective <- function(par) {
    if (identical(beta_mode, "empirical_bayes")) {
      .exact_matern_profile_objective(
        x = as.numeric(x), s = as.numeric(s), A = A, spde_template = spde_template,
        alpha = alpha, d = d, log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        data_stats = data_stats
      )
    } else if (identical(beta_mode, "fixed")) {
      .exact_matern_fixed_objective(
        x = as.numeric(x), s = as.numeric(s), A = A, spde_template = spde_template,
        alpha = alpha, d = d, log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        beta0 = beta_fixed, data_stats = data_stats
      )
    } else {
      stop("Unsupported `beta_mode`: ", beta_mode)
    }
  }

  eval_objective <- function(par) {
    if (suppress_warnings) suppressWarnings(raw_eval_objective(par)) else raw_eval_objective(par)
  }

  safe_objective <- function(par) {
    objective <- tryCatch(eval_objective(par), error = function(e) e)
    if (inherits(objective, "error")) return(1e100)
    -objective$log_marginal
  }

  par0 <- c(log_range = theta_init, log_sigma = log(sigma_init))
  run_opt <- function(start) .matern_optimize_or_eval_objective(
    par0 = start,
    fixed_names = fixed_names,
    safe_objective = safe_objective,
    eval_objective = eval_objective,
    failure_label = "Exact Matern optimization failed",
    upper = c(log_range = log_range_max)
  )
  opt_res <- tryCatch(run_opt(par0), error = function(e) e)

  free <- setdiff(names(par0), fixed_names)
  if (!is.null(restart_par0) && length(free)) {
    par_alt <- par0
    par_alt[free] <- as.numeric(restart_par0[free])
    if (any(abs(par_alt - par0) > 1e-8)) {
      opt_alt <- tryCatch(run_opt(par_alt), error = function(e) e)
      if (inherits(opt_res, "error") ||
          (!inherits(opt_alt, "error") && opt_alt$objective$log_marginal > opt_res$objective$log_marginal)) {
        opt_alt$restart_used <- TRUE
        opt_res <- opt_alt
      }
    }
  }
  if (inherits(opt_res, "error")) stop(opt_res)
  objective_opt <- opt_res$objective
  state <- .exact_matern_posterior_from_stats(
    x = as.numeric(x),
    s = as.numeric(s),
    A = A,
    stats = objective_opt$stats,
    beta0 = objective_opt$fitted_beta,
    log_marginal = objective_opt$log_marginal
  )

  log_likelihood <- state$log_marginal
  class(log_likelihood) <- "logLik"

  posterior_sampler <- function(nsamp) {
    samps_w <- .sample_spd_precision(state$Q_post_factor, state$post_mean_latent, nsamp)
    obs_samps <- t(as.matrix(A %*% t(samps_w)))
    sweep(obs_samps, 2L, state$fitted_beta, `+`)
  }

  list(
    posterior = state$posterior,
    fitted_g = state$fitted_g,
    fitted_beta = state$fitted_beta,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0("exact_", beta_mode),
    posterior_sampler = posterior_sampler,
    posterior_spatial_field = state$posterior_spatial_field,
    backend = "exact",
    link = "identity",
    prior_family = "identity_Matern",
    exact_optimization = .matern_exact_optimization_diagnostics(opt_res)
  )
}

.fit_matern_exact_unknown_noise <- function(x,
                                            A,
                                            spde_template,
                                            alpha,
                                            d,
                                            theta_init,
                                            sigma_init,
                                            noise_sd_init,
                                            beta_mode,
                                            beta_fixed = NULL,
                                            suppress_warnings = TRUE,
                                            fix_g = FALSE,
                                            fix_params = character(),
                                            noise_scale = NULL,
                                            log_range_max = Inf) {
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "range", "sigma"))
  fixed_names <- .matern_fixed_log_param_names(fix_params)
  if (!is.null(noise_scale)) {
    noise_scale <- .exact_matern_unknown_noise_s(1, length(x), noise_scale)
  }
  data_stats_unit <- .exact_matern_data_stats(
    x = as.numeric(x),
    s = if (is.null(noise_scale)) rep(1, length(x)) else noise_scale,
    A = A
  )

  raw_eval_objective <- function(par) {
    if (identical(beta_mode, "empirical_bayes")) {
      .exact_matern_profile_objective_unknown_noise(
        x = as.numeric(x), A = A, spde_template = spde_template, alpha = alpha, d = d,
        log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        log_noise_sd = par[["log_noise"]], noise_scale = noise_scale,
        data_stats_unit = data_stats_unit
      )
    } else if (identical(beta_mode, "fixed")) {
      .exact_matern_fixed_objective_unknown_noise(
        x = as.numeric(x), A = A, spde_template = spde_template, alpha = alpha, d = d,
        log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        beta0 = beta_fixed, log_noise_sd = par[["log_noise"]], noise_scale = noise_scale,
        data_stats_unit = data_stats_unit
      )
    } else {
      stop("Unsupported `beta_mode`: ", beta_mode)
    }
  }

  eval_objective <- function(par) {
    objective <- if (suppress_warnings) {
      suppressWarnings(raw_eval_objective(par))
    } else {
      raw_eval_objective(par)
    }
    .exact_matern_assert_loglik_valid(objective$log_marginal, objective$s)
    objective
  }

  safe_objective <- function(par) {
    objective <- tryCatch(eval_objective(par), error = function(e) e)
    if (inherits(objective, "error")) return(1e100)
    value <- -objective$log_marginal
    if (!is.finite(value)) return(1e100)
    value
  }

  par0 <- c(log_range = theta_init, log_sigma = log(sigma_init), log_noise = log(noise_sd_init))
  opt_res <- .matern_optimize_or_eval_objective(
    par0 = par0,
    fixed_names = fixed_names,
    safe_objective = safe_objective,
    eval_objective = eval_objective,
    failure_label = "Exact Matern learned-noise optimization failed",
    upper = c(log_range = log_range_max)
  )
  objective_opt <- opt_res$objective
  state <- .exact_matern_posterior_from_stats(
    x = as.numeric(x),
    s = as.numeric(objective_opt$s),
    A = A,
    stats = objective_opt$stats,
    beta0 = objective_opt$fitted_beta,
    log_marginal = objective_opt$log_marginal
  )
  state$fitted_noise_sd <- objective_opt$fitted_noise_sd
  state$fitted_s <- as.numeric(objective_opt$s)
  if (!is.null(noise_scale)) state$noise_scale <- as.numeric(noise_scale)

  log_likelihood <- state$log_marginal
  class(log_likelihood) <- "logLik"

  posterior_sampler <- function(nsamp) {
    samps_w <- .sample_spd_precision(state$Q_post_factor, state$post_mean_latent, nsamp)
    obs_samps <- t(as.matrix(A %*% t(samps_w)))
    sweep(obs_samps, 2L, state$fitted_beta, `+`)
  }

  list(
    posterior = state$posterior,
    fitted_g = state$fitted_g,
    fitted_beta = state$fitted_beta,
    fitted_noise_sd = state$fitted_noise_sd,
    fitted_s = state$fitted_s,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0("exact_", beta_mode),
    posterior_sampler = posterior_sampler,
    posterior_spatial_field = state$posterior_spatial_field,
    backend = "exact",
    link = "identity",
    prior_family = "identity_Matern_learned_noise",
    noise_scale = if (is.null(noise_scale)) NULL else as.numeric(noise_scale),
    exact_optimization = .matern_exact_optimization_diagnostics(opt_res)
  )
}
