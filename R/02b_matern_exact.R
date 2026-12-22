# ---- internal: exact Gaussian Matern solver (link = "identity") ----

# Data-side sufficient statistics depend only on (x, s, A) and are computed once
# per hyperparameter optimization.
.exact_matern_data_stats <- function(x, s, A) {
  x <- as.numeric(x)
  s <- as.numeric(s)
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  w_prec_diag <- 1 / (s^2)
  AtW <- Matrix::t(A) %*% Matrix::Diagonal(x = w_prec_diag)
  AtWA <- Matrix::forceSymmetric(AtW %*% A)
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

  Q_post <- .add_spd_same_pattern(Q, data_stats$AtWA)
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

# ---- internal: native banded evaluation (1-d) ----

# Same objective as .exact_matern_profile_objective() (beta0 = NULL) or
# .exact_matern_fixed_objective(), from banded factorizations in native code.
# `gradient` has the derivatives with respect to log_range, log_sigma, a
# variance added to every s_i^2 (nugget_var) and the log of a common factor of
# s (log_noise).
.exact_matern_band_eval <- function(band, x, s, log_range, log_sigma, beta0 = NULL, posterior = FALSE) {
  if (any(!is.finite(c(log_range, log_sigma)))) stop("All Matern hyperparameters must be finite.")
  range <- exp(log_range)
  sigma <- exp(log_sigma)
  if (!is.finite(range) || range <= 0) stop("Matern range must be positive.")
  if (!is.finite(sigma) || sigma <= 0) stop("Matern sigma must be positive.")
  ts <- .matern_tau_from_range_sigma(range = range, sigma = sigma, alpha = band$alpha, d = band$d)
  out <- .Call("ebs_matern_band", ts$kappa, ts$tau, ts$nu, band$binom, band$G, band$p, band$i, band$x,
               as.numeric(x), as.numeric(s), if (is.null(beta0)) NULL else as.numeric(beta0),
               posterior, PACKAGE = "EBSmoothr")
  if (is.null(out) || !is.finite(out$log_marginal)) {
    stop("A Matern precision matrix is not numerically positive definite at these hyperparameters.")
  }
  out$ts <- ts
  out
}

.exact_matern_band_objective <- function(band, x, s, log_range, log_sigma, beta0 = NULL) {
  out <- .exact_matern_band_eval(band, x, s, log_range, log_sigma, beta0)
  list(
    log_marginal = out$log_marginal,
    fitted_beta = if (is.null(beta0)) out$beta else beta0,
    gradient = c(log_range = out$grad[1L], log_sigma = out$grad[2L],
                 nugget_var = out$grad[3L], log_noise = out$grad[4L]),
    stats = list(
      band = band, range = exp(log_range), sigma = exp(log_sigma),
      kappa = out$ts$kappa, tau = out$ts$tau,
      theta_log_range = as.numeric(log_range), theta_log_sigma = as.numeric(log_sigma)
    )
  )
}

# Functions to minimize for optim(): the negative log marginal likelihood
# (1e100 where it cannot be evaluated) and, if `gradient` is given, its
# gradient. optim() asks for both at the same point, which is evaluated once.
.exact_matern_optim_functions <- function(eval_objective, gradient = NULL) {
  last_par <- NULL
  last <- NULL
  at <- function(par) {
    if (is.null(last_par) || !identical(par, last_par)) {
      last <<- tryCatch(eval_objective(par), error = function(e) e)
      last_par <<- par
    }
    last
  }
  list(
    fn = function(par) {
      objective <- at(par)
      if (inherits(objective, "error")) return(1e100)
      -objective$log_marginal
    },
    gr = if (is.null(gradient)) NULL else function(par) {
      objective <- at(par)
      out <- if (inherits(objective, "error")) NULL else tryCatch(-gradient(par, objective), error = function(e) NULL)
      if (is.null(out) || any(!is.finite(out))) return(0 * par)
      out[names(par)]
    }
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
                                             lower = NULL,
                                             upper = NULL,
                                             safe_gradient = NULL) {
  has_lower <- !is.null(lower) && any(is.finite(lower[names(par0)]), na.rm = TRUE)
  has_upper <- !is.null(upper) && any(is.finite(upper[names(par0)]), na.rm = TRUE)
  bounded <- has_lower || has_upper
  if (bounded) {
    lo <- rep(-Inf, length(par0))
    names(lo) <- names(par0)
    if (!is.null(lower)) {
      hit <- intersect(names(lower), names(par0))
      lo[hit] <- lower[hit]
      lo[is.na(lo)] <- -Inf
    }
    hi <- rep(Inf, length(par0))
    names(hi) <- names(par0)
    if (!is.null(upper)) {
      hit <- intersect(names(upper), names(par0))
      hi[hit] <- upper[hit]
      hi[is.na(hi)] <- Inf
    }
    clamp <- function(par) pmin(pmax(par, lo), hi)
    par0 <- clamp(par0)
  } else {
    lo <- NULL
    hi <- NULL
    clamp <- identity
  }
  methods <- if (bounded) c("L-BFGS-B", "Nelder-Mead") else c("BFGS", "Nelder-Mead")
  last_message <- NULL

  for (method in methods) {
    opt <- tryCatch(
      if (identical(method, "L-BFGS-B")) {
        optim(par = par0, fn = safe_objective, gr = safe_gradient, method = method, lower = lo, upper = hi)
      } else {
        suppressWarnings(optim(par = par0, fn = function(par) safe_objective(clamp(par)),
                               gr = if (identical(method, "BFGS")) safe_gradient else NULL, method = method))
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
  if ("nugget" %in% fix_params && (is.null(g_init) || is.null(g_init$nugget))) {
    stop("`fix_params = \"nugget\"` requires `g_init$nugget`.")
  }
  invisible(TRUE)
}

.matern_optimize_or_eval_objective <- function(par0,
                                               fixed_names = character(),
                                               safe_objective,
                                               eval_objective,
                                               failure_label,
                                               lower = NULL,
                                               upper = NULL,
                                               safe_gradient = NULL) {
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
    lower = if (is.null(lower)) NULL else lower[intersect(names(lower), free_names)],
    upper = if (is.null(upper)) NULL else upper[intersect(names(upper), free_names)],
    safe_gradient = if (is.null(safe_gradient)) NULL else {
      function(par_free) safe_gradient(expand_par(par_free))[free_names]
    }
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
  if (!is.null(stats$band)) {
    post <- .exact_matern_band_eval(stats$band, x, s, stats$theta_log_range, stats$theta_log_sigma,
                                    beta0 = beta0, posterior = TRUE)
    m_w <- post$latent_mean
    obs_mean <- post$obs_mean
    obs_var <- post$obs_var
    latent_var <- post$latent_var
    # Only posterior samples need the sparse factor.
    Q_post_factor <- NULL
    posterior_factor <- function() {
      if (is.null(Q_post_factor)) {
        Q <- .matern_fem_precision(stats$band$fem, kappa = stats$kappa, tau = stats$tau)
        Q_post_factor <<- .factorize_spd(.add_spd_same_pattern(Q, .exact_matern_data_stats(x, s, A)$AtWA))
      }
      Q_post_factor
    }
  } else {
    w_prec_diag <- 1 / (s^2)
    AtW <- Matrix::t(A) %*% Matrix::Diagonal(x = w_prec_diag)
    b <- as.numeric(AtW %*% as.numeric(x - beta0))
    Q_post_factor <- if (is.null(stats$Q_post_factor)) .factorize_spd(stats$Q_post) else stats$Q_post_factor
    posterior_factor <- function() Q_post_factor
    m_w <- as.numeric(.solve_spd_factor(Q_post_factor, b))

    obs_mean <- as.numeric(beta0 + A %*% m_w)
    obs_var <- pmax(.compute_diag_A_Qinv_At(A, Q_post_factor), 0)
    latent_var <- pmax(.compute_diag_A_Qinv_At(Matrix::Diagonal(n = nrow(stats$Q_post)), Q_post_factor), 0)
  }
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
    posterior_factor = posterior_factor,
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

.exact_matern_nugget_posterior <- function(x, s, f_mean, f_var, nugget_sd) {
  x <- as.numeric(x)
  s <- as.numeric(s)
  f_mean <- as.numeric(f_mean)
  f_var <- pmax(as.numeric(f_var), 0)
  v_nug <- as.numeric(nugget_sd)^2
  if (v_nug <= 0) {
    return(list(
      posterior = data.frame(
        mean = f_mean,
        sd = sqrt(f_var),
        var = f_var,
        second_moment = f_mean^2 + f_var
      ),
      alpha = rep(0, length(x)),
      one_minus_alpha = rep(1, length(x)),
      cond_var = rep(0, length(x))
    ))
  }
  ratio <- v_nug / (s^2)
  one_minus_alpha <- 1 / (1 + ratio)
  alpha <- ifelse(is.infinite(ratio), 1, ratio * one_minus_alpha)
  cond_var <- v_nug * one_minus_alpha
  theta_mean <- alpha * x + one_minus_alpha * f_mean
  theta_var <- pmax(cond_var + (one_minus_alpha^2) * f_var, 0)
  list(
    posterior = data.frame(
      mean = theta_mean,
      sd = sqrt(theta_var),
      var = theta_var,
      second_moment = theta_mean^2 + theta_var
    ),
    alpha = alpha,
    one_minus_alpha = one_minus_alpha,
    cond_var = cond_var
  )
}

.exact_matern_pure_nugget_objective <- function(x, s, nugget_sd, beta_mode, beta0 = NULL, log_range = 0) {
  x <- as.numeric(x)
  s <- as.numeric(s)
  nugget_sd <- as.numeric(nugget_sd)
  if (!is.finite(nugget_sd) || nugget_sd < 0) stop("Matern nugget SD must be non-negative and finite.")
  v_tot <- s^2 + nugget_sd^2
  w_eff <- 1 / v_tot
  if (identical(beta_mode, "empirical_bayes")) {
    fitted_beta <- sum(w_eff * x) / sum(w_eff)
  } else if (identical(beta_mode, "fixed")) {
    fitted_beta <- .check_single_numeric(beta0, "beta0")
  } else {
    stop("Unsupported `beta_mode`: ", beta_mode)
  }
  log_marginal <- -0.5 * sum(log(2 * pi * v_tot) + (x - fitted_beta)^2 * w_eff)
  list(
    log_marginal = as.numeric(log_marginal),
    fitted_beta = as.numeric(fitted_beta),
    pure_nugget = TRUE,
    log_range = as.numeric(log_range),
    range = exp(as.numeric(log_range)),
    sigma = 0,
    nugget = nugget_sd,
    s_eff = sqrt(v_tot),
    stats = NULL
  )
}

# Derivative of the pure-nugget log marginal likelihood in the nugget variance
# (the profiled intercept is stationary).
.exact_matern_pure_nugget_gradient <- function(x, obj) {
  w_eff <- 1 / obj$s_eff^2
  -0.5 * sum(w_eff - (w_eff * (as.numeric(x) - obj$fitted_beta))^2)
}

.exact_matern_eval_with_nugget <- function(x,
                                           s,
                                           A,
                                           spde_template,
                                           alpha,
                                           d,
                                           log_range,
                                           sigma,
                                           nugget_sd,
                                           beta_mode,
                                           beta_fixed = NULL,
                                           data_stats_eff = NULL,
                                           band = NULL) {
  if (any(!is.finite(c(log_range, sigma, nugget_sd)))) {
    stop("All Matern hyperparameters must be finite.")
  }
  if (sigma < 0 || nugget_sd < 0) {
    stop("Matern `sigma` and `nugget` must be non-negative.")
  }
  if (sigma == 0 && nugget_sd == 0) {
    stop("At least one of Matern `sigma` or `nugget` must be positive.")
  }
  if (sigma <= 0) {
    obj <- .exact_matern_pure_nugget_objective(
      x = x, s = s, nugget_sd = nugget_sd,
      beta_mode = beta_mode, beta0 = beta_fixed, log_range = log_range
    )
    .exact_matern_assert_loglik_valid(obj$log_marginal, s)
    return(obj)
  }
  s_eff <- sqrt(as.numeric(s)^2 + nugget_sd^2)
  obj <- if (!is.null(band) && beta_mode %in% c("empirical_bayes", "fixed")) {
    .exact_matern_band_objective(
      band, x = x, s = s_eff, log_range = log_range, log_sigma = log(sigma),
      beta0 = if (identical(beta_mode, "fixed")) .check_single_numeric(beta_fixed, "beta0") else NULL
    )
  } else if (identical(beta_mode, "empirical_bayes")) {
    .exact_matern_profile_objective(
      x = as.numeric(x), s = s_eff, A = A, spde_template = spde_template,
      alpha = alpha, d = d, log_range = log_range, log_sigma = log(sigma),
      data_stats = data_stats_eff
    )
  } else if (identical(beta_mode, "fixed")) {
    .exact_matern_fixed_objective(
      x = as.numeric(x), s = s_eff, A = A, spde_template = spde_template,
      alpha = alpha, d = d, log_range = log_range, log_sigma = log(sigma),
      beta0 = beta_fixed, data_stats = data_stats_eff
    )
  } else {
    stop("Unsupported `beta_mode`: ", beta_mode)
  }
  .exact_matern_assert_loglik_valid(obj$log_marginal, s)
  obj$pure_nugget <- FALSE
  obj$log_range <- as.numeric(log_range)
  obj$range <- exp(as.numeric(log_range))
  obj$sigma <- as.numeric(sigma)
  obj$nugget <- as.numeric(nugget_sd)
  obj$s_eff <- s_eff
  obj
}

.fit_matern_exact_known_noise_nugget <- function(x,
                                                 s,
                                                 A,
                                                 spde_template,
                                                 alpha,
                                                 d,
                                                 theta_init,
                                                 sigma_init,
                                                 sigma_init_raw = NULL,
                                                 nugget_mode = c("estimate", "fixed"),
                                                 nugget_value = 0,
                                                 nugget_init = NULL,
                                                 beta_mode,
                                                 beta_fixed = NULL,
                                                 suppress_warnings = TRUE,
                                                 fix_g = FALSE,
                                                 fix_params = character(),
                                                 log_range_max = Inf,
                                                 restart_par0 = NULL) {
  nugget_mode <- match.arg(nugget_mode)
  x <- as.numeric(x)
  s <- as.numeric(s)
  n_obs <- length(x)
  if (isTRUE(fix_g)) {
    fix_params <- unique(c(fix_params, "range", "sigma", "nugget"))
  }

  band <- .matern_band_setup(A, spde_template, alpha, d)
  eval_sn <- function(log_range, sigma, nugget_sd, data_stats_eff = NULL) {
    fn <- function() {
      .exact_matern_eval_with_nugget(
        x = x, s = s, A = A, spde_template = spde_template,
        alpha = alpha, d = d, log_range = log_range,
        sigma = sigma, nugget_sd = nugget_sd,
        beta_mode = beta_mode, beta_fixed = beta_fixed,
        data_stats_eff = data_stats_eff, band = band
      )
    }
    if (suppress_warnings) suppressWarnings(fn()) else fn()
  }

  nugget_is_fixed <- identical(nugget_mode, "fixed") || ("nugget" %in% fix_params)
  range_is_fixed <- "range" %in% fix_params
  sigma_is_fixed <- "sigma" %in% fix_params

  best_opt_res <- NULL
  best_obj <- NULL
  consider_obj <- function(cand_obj, cand_opt_res = NULL) {
    if (is.null(cand_obj) || !is.finite(cand_obj$log_marginal)) return(invisible(NULL))
    if (is.null(best_obj) || cand_obj$log_marginal > best_obj$log_marginal) {
      best_obj <<- cand_obj
      best_opt_res <<- cand_opt_res
    }
    invisible(NULL)
  }

  if (nugget_is_fixed) {
    nug_fixed <- if (identical(nugget_mode, "fixed")) as.numeric(nugget_value) else as.numeric(nugget_init)
    s_eff <- sqrt(s^2 + nug_fixed^2)
    data_stats_eff <- if (is.null(band)) .exact_matern_data_stats(x = x, s = s_eff, A = A)

    if (sigma_is_fixed && !is.null(sigma_init_raw) && sigma_init_raw == 0) {
      obj_pn <- eval_sn(min(theta_init, log_range_max), 0, nug_fixed)
      best_obj <- obj_pn
      best_opt_res <- list(opt = NULL, objective = obj_pn, method = "fixed",
                           fixed_names = c("log_range", "log_sigma", "nugget"), free_names = character())
    } else {
      eval_par <- function(par) {
        eval_sn(par[["log_range"]], exp(par[["log_sigma"]]), nug_fixed, data_stats_eff = data_stats_eff)
      }
      optim_fns <- .exact_matern_optim_functions(
        eval_par, if (!is.null(band)) function(par, obj) obj$gradient
      )
      fixed_names <- .matern_fixed_log_param_names(fix_params)
      sig0 <- if (!is.null(sigma_init_raw) && sigma_init_raw > 0) sigma_init_raw else sigma_init
      par0 <- c(log_range = theta_init, log_sigma = log(sig0))
      run_opt <- function(start) {
        .matern_optimize_or_eval_objective(
          par0 = start,
          fixed_names = fixed_names,
          safe_objective = optim_fns$fn,
          safe_gradient = optim_fns$gr,
          eval_objective = eval_par,
          failure_label = "Exact Matern (fixed nugget) optimization failed",
          upper = c(log_range = log_range_max)
        )
      }
      opt_res <- tryCatch(run_opt(par0), error = function(e) e)
      if (!inherits(opt_res, "error")) {
        consider_obj(opt_res$objective, opt_res)
      }
      if (!is.null(restart_par0) && length(setdiff(names(par0), fixed_names))) {
        par_alt <- par0
        free <- setdiff(names(par0), fixed_names)
        par_alt[free] <- as.numeric(restart_par0[free])
        if (any(abs(par_alt - par0) > 1e-8)) {
          opt_alt <- tryCatch(run_opt(par_alt), error = function(e) e)
          if (!inherits(opt_alt, "error")) {
            opt_alt$restart_used <- TRUE
            consider_obj(opt_alt$objective, opt_alt)
          }
        }
      }
      if (!sigma_is_fixed && nug_fixed > 0) {
        obj_pn <- tryCatch(eval_sn(min(theta_init, log_range_max), 0, nug_fixed), error = function(e) NULL)
        if (!is.null(obj_pn)) {
          consider_obj(obj_pn, list(opt = NULL, objective = obj_pn, method = "pure_nugget_boundary",
                                    fixed_names = fixed_names, free_names = setdiff(names(par0), fixed_names)))
        }
      }
      if (is.null(best_obj)) stop(opt_res)
    }
  } else if (sigma_is_fixed) {
    # Fixed smooth sigma, estimate nugget_var >= 0 (and range unless fixed)
    sig_fixed <- if (!is.null(sigma_init_raw)) as.numeric(sigma_init_raw) else as.numeric(sigma_init)
    nug0 <- if (!is.null(nugget_init) && is.finite(nugget_init) && nugget_init >= 0) nugget_init else 0.2 * sigma_init
    par0 <- c(log_range = theta_init, nugget_var = nug0^2)
    fixed_names <- if (range_is_fixed) "log_range" else character()
    eval_par <- function(par) {
      eval_sn(par[["log_range"]], sig_fixed, sqrt(max(par[["nugget_var"]], 0)))
    }
    optim_fns <- .exact_matern_optim_functions(eval_par, if (!is.null(band)) function(par, obj) {
      if (!isTRUE(obj$pure_nugget)) return(obj$gradient)
      c(log_range = 0, nugget_var = .exact_matern_pure_nugget_gradient(x, obj))
    })
    if (!is.null(nugget_init)) {
      init_obj <- tryCatch(eval_par(c(log_range = min(theta_init, log_range_max), nugget_var = nugget_init^2)),
                           error = function(e) NULL)
      if (!is.null(init_obj)) {
        consider_obj(init_obj, list(opt = NULL, objective = init_obj, method = "init_guard",
                                    fixed_names = fixed_names, free_names = setdiff(names(par0), fixed_names)))
      }
    }
    opt_res <- tryCatch(
      .matern_optimize_or_eval_objective(
        par0 = par0,
        fixed_names = fixed_names,
        safe_objective = optim_fns$fn,
        safe_gradient = optim_fns$gr,
        eval_objective = eval_par,
        failure_label = "Exact Matern (nugget) optimization failed",
        lower = c(log_range = -Inf, nugget_var = if (sig_fixed <= 0) 1e-16 else 0),
        upper = c(log_range = log_range_max, nugget_var = Inf)
      ),
      error = function(e) e
    )
    if (!inherits(opt_res, "error")) {
      consider_obj(opt_res$objective, opt_res)
    }
    if (is.null(best_obj)) stop(opt_res)
  } else {
    # Jointly estimate (log_range, log_sigma_tot, zeta in [0, 1])
    # sigma = sigma_tot * sqrt(1 - zeta), nugget = sigma_tot * sqrt(zeta)
    unpack_zeta <- function(par) {
      sig_tot <- exp(par[["log_sigma_tot"]])
      zeta <- min(max(par[["zeta"]], 0), 1)
      if (zeta >= 1 - 1e-12) {
        list(log_range = par[["log_range"]], sigma = 0, nugget_sd = sig_tot)
      } else if (zeta <= 1e-12) {
        list(log_range = par[["log_range"]], sigma = sig_tot, nugget_sd = 0)
      } else {
        list(log_range = par[["log_range"]], sigma = sig_tot * sqrt(1 - zeta), nugget_sd = sig_tot * sqrt(zeta))
      }
    }
    eval_par <- function(par) {
      u <- unpack_zeta(par)
      eval_sn(u$log_range, u$sigma, u$nugget_sd)
    }
    # Chain rule from (log_sigma, nugget_var) to (log_sigma_tot, zeta). At the
    # pure-nugget end the smooth part has no factorization, so its derivative is
    # taken just inside.
    optim_fns <- .exact_matern_optim_functions(eval_par, if (!is.null(band)) function(par, obj) {
      zeta <- min(max(par[["zeta"]], 0), 1)
      if (isTRUE(obj$pure_nugget)) {
        zeta <- 1 - 1e-6
        par[["zeta"]] <- zeta
        obj <- eval_par(par)
      }
      g <- obj$gradient
      var_tot <- exp(2 * par[["log_sigma_tot"]])
      c(
        log_range = g[["log_range"]],
        log_sigma_tot = g[["log_sigma"]] + 2 * zeta * var_tot * g[["nugget_var"]],
        zeta = var_tot * g[["nugget_var"]] - 0.5 * g[["log_sigma"]] / (1 - zeta)
      )
    })

    has_warm_nug <- !is.null(nugget_init) && !is.null(sigma_init_raw) &&
      is.finite(nugget_init) && is.finite(sigma_init_raw) &&
      (sigma_init_raw^2 + nugget_init^2 > 0)
    if (has_warm_nug) {
      sig_tot0 <- sqrt(sigma_init_raw^2 + nugget_init^2)
      zeta0 <- (nugget_init^2) / (sigma_init_raw^2 + nugget_init^2)
    } else {
      sig_tot0 <- sigma_init
      zeta0 <- 0.2
    }

    fixed_names <- if (range_is_fixed) "log_range" else character()
    par0 <- c(log_range = theta_init, log_sigma_tot = log(sig_tot0), zeta = zeta0)

    # Evaluate warm start directly so backfitting never decreases marginal log-likelihood.
    if (has_warm_nug) {
      par_warm <- par0
      par_warm[["log_range"]] <- min(par_warm[["log_range"]], log_range_max)
      obj_warm <- tryCatch(eval_par(par_warm), error = function(e) NULL)
      if (!is.null(obj_warm)) {
        consider_obj(obj_warm, list(opt = NULL, objective = obj_warm, method = "warm_init",
                                    fixed_names = fixed_names, free_names = setdiff(names(par0), fixed_names)))
      }
    }

    run_opt <- function(start) {
      .matern_optimize_or_eval_objective(
        par0 = start,
        fixed_names = fixed_names,
        safe_objective = optim_fns$fn,
        safe_gradient = optim_fns$gr,
        eval_objective = eval_par,
        failure_label = "Exact Matern (nugget) optimization failed",
        lower = c(log_range = -Inf, log_sigma_tot = -Inf, zeta = 0),
        upper = c(log_range = log_range_max, log_sigma_tot = Inf, zeta = 1)
      )
    }

    opt_res <- tryCatch(run_opt(par0), error = function(e) e)
    if (!inherits(opt_res, "error")) {
      consider_obj(opt_res$objective, opt_res)
    }

    # Exact 1D check on the pure-nugget boundary (zeta = 1, i.e., normal EBNM)
    # on cold starts or whenever the optimizer approached the pure-nugget side.
    cur_zeta <- if (is.null(best_obj)) 1 else {
      tv_cur <- best_obj$sigma^2 + best_obj$nugget^2
      if (tv_cur > 0) best_obj$nugget^2 / tv_cur else 1
    }
    if (!has_warm_nug || cur_zeta > 0.5 || !is.null(restart_par0)) {
      sc_ref <- max(sig_tot0, stats::sd(x), mean(s), 1e-3)
      lr_pn <- min(theta_init, log_range_max)
      pn_opt <- tryCatch(
        stats::optimize(
          f = function(lsig) {
            o <- tryCatch(eval_sn(lr_pn, 0, exp(lsig)), error = function(e) NULL)
            if (is.null(o) || !is.finite(o$log_marginal)) 1e100 else -o$log_marginal
          },
          interval = c(log(1e-8 * sc_ref), log(1e3 * sc_ref))
        ),
        error = function(e) NULL
      )
      if (!is.null(pn_opt) && is.finite(pn_opt$objective) && pn_opt$objective < 1e99) {
        obj_pn <- tryCatch(eval_sn(lr_pn, 0, exp(pn_opt$minimum)), error = function(e) NULL)
        if (!is.null(obj_pn)) {
          consider_obj(obj_pn, list(opt = NULL, objective = obj_pn, method = "pure_nugget_boundary",
                                    fixed_names = fixed_names, free_names = setdiff(names(par0), fixed_names)))
        }
      }
    }

    # On cold starts (or explicit restarts), if the optimizer landed on pure nugget,
    # also probe an interior smooth start once.
    if (!has_warm_nug && !is.null(best_obj) && isTRUE(best_obj$pure_nugget)) {
      par_sm <- c(log_range = theta_init, log_sigma_tot = log(sigma_init), zeta = 0.1)
      opt_sm <- tryCatch(run_opt(par_sm), error = function(e) e)
      if (!inherits(opt_sm, "error")) {
        opt_sm$restart_used <- TRUE
        consider_obj(opt_sm$objective, opt_sm)
      }
    }

    if (!is.null(restart_par0)) {
      par_alt <- c(
        log_range = if (range_is_fixed) theta_init else as.numeric(restart_par0[["log_range"]]),
        log_sigma_tot = as.numeric(restart_par0[["log_sigma"]]),
        zeta = 0.2
      )
      if (any(abs(par_alt - par0) > 1e-8)) {
        opt_alt <- tryCatch(run_opt(par_alt), error = function(e) e)
        if (!inherits(opt_alt, "error")) {
          opt_alt$restart_used <- TRUE
          consider_obj(opt_alt$objective, opt_alt)
        }
      }
    }

    if (is.null(best_obj)) stop(opt_res)
  }

  objective_opt <- best_obj
  nug_hat <- as.numeric(objective_opt$nugget)
  beta_hat <- as.numeric(objective_opt$fitted_beta)

  if (isTRUE(objective_opt$pure_nugget)) {
    f_mean <- rep(beta_hat, n_obs)
    f_var <- rep(0, n_obs)
    nug_post <- .exact_matern_nugget_posterior(x, s, f_mean, f_var, nug_hat)
    n_lat <- ncol(A)
    posterior_spatial_field <- data.frame(
      ID = seq_len(n_lat),
      mean = rep(0, n_lat),
      sd = rep(0, n_lat),
      `0.025quant` = rep(0, n_lat),
      `0.5quant` = rep(0, n_lat),
      `0.975quant` = rep(0, n_lat),
      mode = rep(0, n_lat),
      kld = rep(0, n_lat),
      var = rep(0, n_lat),
      check.names = FALSE
    )
    fitted_g <- Matern(theta = objective_opt$log_range, sigma = 0, beta = beta_hat, nugget = nug_hat)
    posterior_sampler <- function(nsamp) {
      matrix(
        stats::rnorm(nsamp * n_obs,
                     mean = rep(nug_post$posterior$mean, each = nsamp),
                     sd = rep(nug_post$posterior$sd, each = nsamp)),
        nrow = nsamp, ncol = n_obs
      )
    }
    smooth_post <- data.frame(
      mean = f_mean, sd = rep(0, n_obs), var = f_var, second_moment = f_mean^2
    )
    smoothness_val <- 0
  } else {
    state <- .exact_matern_posterior_from_stats(
      x = x,
      s = objective_opt$s_eff,
      A = A,
      stats = objective_opt$stats,
      beta0 = beta_hat,
      log_marginal = objective_opt$log_marginal
    )
    f_mean <- state$posterior$mean
    f_var <- state$posterior$var
    nug_post <- .exact_matern_nugget_posterior(x, s, f_mean, f_var, nug_hat)
    posterior_spatial_field <- state$posterior_spatial_field
    fitted_g <- Matern(theta = log(state$range), sigma = state$sigma, beta = beta_hat, nugget = nug_hat)
    posterior_sampler <- function(nsamp) {
      samps_w <- .sample_spd_precision(state$posterior_factor(), state$post_mean_latent, nsamp)
      f_samps <- sweep(t(as.matrix(A %*% t(samps_w))), 2L, state$fitted_beta, `+`)
      if (nug_hat <= 0) {
        return(f_samps)
      }
      cond_mean <- sweep(sweep(f_samps, 2L, nug_post$one_minus_alpha, `*`), 2L, nug_post$alpha * x, `+`)
      noise <- matrix(stats::rnorm(nsamp * n_obs), nrow = nsamp, ncol = n_obs)
      cond_mean + sweep(noise, 2L, sqrt(nug_post$cond_var), `*`)
    }
    smooth_post <- state$posterior
    tot_var <- state$sigma^2 + nug_hat^2
    smoothness_val <- if (tot_var > 0) state$sigma^2 / tot_var else NA_real_
  }

  log_likelihood <- as.numeric(objective_opt$log_marginal)
  class(log_likelihood) <- "logLik"

  list(
    posterior = nug_post$posterior,
    posterior_smooth = smooth_post,
    fitted_g = fitted_g,
    fitted_beta = beta_hat,
    nugget = nug_hat,
    smoothness = smoothness_val,
    beta_mode = beta_mode,
    log_likelihood = log_likelihood,
    log_likelihood_semantics = paste0("exact_", beta_mode),
    posterior_sampler = posterior_sampler,
    posterior_spatial_field = posterior_spatial_field,
    backend = "exact",
    link = "identity",
    prior_family = "identity_Matern",
    exact_optimization = .matern_exact_optimization_diagnostics(best_opt_res)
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
                                          restart_par0 = NULL,
                                          nugget_mode = "none",
                                          nugget_value = 0,
                                          nugget_init = NULL,
                                          sigma_init_raw = NULL) {
  if (!identical(nugget_mode, "none")) {
    return(.fit_matern_exact_known_noise_nugget(
      x = x, s = s, A = A, spde_template = spde_template,
      alpha = alpha, d = d,
      theta_init = theta_init, sigma_init = sigma_init,
      sigma_init_raw = sigma_init_raw,
      nugget_mode = nugget_mode, nugget_value = nugget_value,
      nugget_init = nugget_init,
      beta_mode = beta_mode, beta_fixed = beta_fixed,
      suppress_warnings = suppress_warnings,
      fix_g = fix_g, fix_params = fix_params,
      log_range_max = log_range_max,
      restart_par0 = restart_par0
    ))
  }
  if (isTRUE(fix_g)) fix_params <- unique(c(fix_params, "range", "sigma"))
  fixed_names <- .matern_fixed_log_param_names(fix_params)
  band <- .matern_band_setup(A, spde_template, alpha, d)
  data_stats <- if (is.null(band)) .exact_matern_data_stats(x = as.numeric(x), s = as.numeric(s), A = A)

  raw_eval_objective <- function(par) {
    if (!is.null(band) && beta_mode %in% c("empirical_bayes", "fixed")) {
      return(.exact_matern_band_objective(
        band, x = x, s = s, log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        beta0 = if (identical(beta_mode, "fixed")) .check_single_numeric(beta_fixed, "beta0") else NULL
      ))
    }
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

  optim_fns <- .exact_matern_optim_functions(
    eval_objective, if (!is.null(band)) function(par, obj) obj$gradient
  )

  par0 <- c(log_range = theta_init, log_sigma = log(sigma_init))
  run_opt <- function(start) .matern_optimize_or_eval_objective(
    par0 = start,
    fixed_names = fixed_names,
    safe_objective = optim_fns$fn,
    safe_gradient = optim_fns$gr,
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
    samps_w <- .sample_spd_precision(state$posterior_factor(), state$post_mean_latent, nsamp)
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
  band <- .matern_band_setup(A, spde_template, alpha, d)
  data_stats_unit <- if (is.null(band)) {
    .exact_matern_data_stats(
      x = as.numeric(x),
      s = if (is.null(noise_scale)) rep(1, length(x)) else noise_scale,
      A = A
    )
  }

  raw_eval_objective <- function(par) {
    if (!is.null(band) && beta_mode %in% c("empirical_bayes", "fixed")) {
      noise_sd <- exp(par[["log_noise"]])
      if (!is.finite(noise_sd) || noise_sd <= 0) stop("The learned observation noise SD must be positive.")
      s_eff <- .exact_matern_unknown_noise_s(noise_sd, length(x), noise_scale)
      objective <- .exact_matern_band_objective(
        band, x = x, s = s_eff, log_range = par[["log_range"]], log_sigma = par[["log_sigma"]],
        beta0 = if (identical(beta_mode, "fixed")) .check_single_numeric(beta_fixed, "beta0") else NULL
      )
      objective$fitted_noise_sd <- as.numeric(noise_sd)
      objective$s <- s_eff
      return(objective)
    }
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

  optim_fns <- .exact_matern_optim_functions(
    eval_objective, if (!is.null(band)) function(par, obj) obj$gradient
  )

  par0 <- c(log_range = theta_init, log_sigma = log(sigma_init), log_noise = log(noise_sd_init))
  opt_res <- .matern_optimize_or_eval_objective(
    par0 = par0,
    fixed_names = fixed_names,
    safe_objective = optim_fns$fn,
    safe_gradient = optim_fns$gr,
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
    samps_w <- .sample_spd_precision(state$posterior_factor(), state$post_mean_latent, nsamp)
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
