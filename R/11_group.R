#' Combine independent EBNM solvers for grouped observations
#'
#' Fit a separate prior in each group. Within a group the observations can
#' have a structured prior, for example a Matérn process on that group's
#' observation times. Groups need not be contiguous or have equal sizes.
#' No hyperparameters are pooled, even when the same solver is used throughout.
#'
#' @param group Vector of group labels, one per element of `x`. Labels are
#'   matched as character strings. Missing or empty labels are not allowed.
#' @param ebnm_fn An EBNM function, or a named list of functions keyed by
#'   group label. Each receives `x` and `s` in their original within-group
#'   order, plus `g_init`, `fix_g` and `output`. Set up group-specific
#'   locations in that same order.
#'
#' @return A function `function(x, s = 1, g_init = NULL, fix_g = FALSE,
#'   output = ebnm::ebnm_output_default())` suitable for `flashier`.
#'   Its `fitted_g` is a named list in order of first appearance, which can
#'   be passed back as `g_init`. Posterior summaries and draws follow the
#'   original observation order. Log likelihoods are summed. Standard errors
#'   may be scalar or observation-specific. Each solver determines which
#'   standard errors it supports. Missing local false sign rates are returned
#'   as `NA` for solvers that do not supply them.
#'
#' @examples
#' id <- rep(c("a", "b"), 4)
#' time <- c(0, 1, 2, 3, 4, 5, 7, 8)
#' solvers <- lapply(split(time, id), function(t) {
#'   ebnm_Matern_generator(locations = t, alpha = 2)
#' })
#' prior_L <- ebnm_group_generator(id, solvers)
#' fit <- prior_L(sin(time), s = 0.2)
#' fit$posterior$mean
#' # In flashier, use ebnm_fn = list(prior_L, ebnm::ebnm_point_laplace).
#' @export
ebnm_group_generator <- function(group, ebnm_fn) {
  if (!is.atomic(group) || !is.null(dim(group)) || !length(group) || anyNA(group)) {
    stop("`group` must be a nonempty vector without missing labels.")
  }
  group <- as.character(group)
  if (any(!nzchar(group))) stop("Empty group labels are not allowed.")
  ids <- unique(group)
  idx <- split(seq_along(group), factor(group, levels = ids))
  restore <- order(unlist(idx, use.names = FALSE))
  by_id <- function(z, what) {
    if (!is.list(z) || anyDuplicated(names(z)) || !setequal(names(z), ids)) {
      stop(what, " must be a named list with one entry per group.")
    }
    z[ids]
  }
  if (is.function(ebnm_fn)) {
    ebnm_fn <- rep(list(ebnm_fn), length(ids))
  } else {
    ebnm_fn <- by_id(ebnm_fn, "`ebnm_fn`")
    if (!all(vapply(ebnm_fn, is.function, logical(1)))) {
      stop("All elements of `ebnm_fn` must be functions.")
    }
  }

  function(x, s = 1, g_init = NULL, fix_g = FALSE, output = ebnm::ebnm_output_default()) {
    if (is.null(output)) output <- ebnm::ebnm_output_default()
    if (!is.character(output) || !all(output %in% ebnm::ebnm_output_all())) {
      stop("Invalid `output`. See ebnm::ebnm_output_all().")
    }
    n <- length(group)
    if (length(x) != n) {
      # flashier tests the signs of the prior on a three-element dummy vector.
      if (identical(as.numeric(x), c(-10, 0, 10)) && length(s) %in% c(1L, 3L) &&
          isTRUE(all(s == 1))) {
        # Only impose a sign constraint if every group has the same one.
        positive <- negative <- TRUE
        for (fn in ebnm_fn) {
          probe <- tryCatch(fn(x = x, s = rep(1, 3), output = output),
                            error = function(e) NULL)
          pm <- probe$posterior$mean
          if (!length(pm)) break
          positive <- positive && all(pm >= 0)
          negative <- negative && all(pm <= 0)
          if (!positive && !negative) break
        }
        if (length(pm) && (positive || negative)) return(probe)
        return(ebnm::ebnm_normal(x, s, output = output))
      }
      stop("Length of `x` must match `group`.")
    }
    if (!length(s) %in% c(1L, n)) stop("`s` must be scalar or match `group`.")
    if (!is.logical(fix_g) || length(fix_g) != 1L || is.na(fix_g)) {
      stop("`fix_g` must be TRUE or FALSE.")
    }
    if (fix_g && is.null(g_init)) stop("Supply `g_init` when fix_g = TRUE.")
    if (!is.null(g_init)) g_init <- by_id(g_init, "`g_init`")
    s <- rep_len(s, n)
    fits <- lapply(seq_along(ids), function(j) {
      i <- idx[[j]]
      tryCatch(
        ebnm_fn[[j]](x = x[i], s = s[i], g_init = g_init[[j]], fix_g = fix_g,
                     output = output),
        error = function(e) stop("Group ", ids[j], ": ", conditionMessage(e), call. = FALSE)
      )
    })
    names(fits) <- ids
    ans <- list()
    if ("data" %in% output) ans$data <- data.frame(x = x, s = s, group = group)
    fields <- c("posterior_mean", "posterior_sd", "posterior_second_moment", "lfsr")
    fields <- sub("^posterior_", "", intersect(fields, output))
    if (length(fields)) {
      post <- lapply(fields, function(field) {
        parts <- lapply(fits, function(fit) fit$posterior[[field]])
        if (field == "lfsr") {
          missing <- vapply(parts, is.null, logical(1))
          parts[missing] <- lapply(lengths(idx)[missing], function(k) rep(NA_real_, k))
        }
        if (any(lengths(parts) != lengths(idx))) {
          stop("Invalid or missing posterior field: ", field)
        }
        unlist(parts, use.names = FALSE)[restore]
      })
      names(post) <- fields
      ans$posterior <- as.data.frame(post)
      if (!is.null(names(x)) && !anyNA(names(x)) && !anyDuplicated(names(x))) {
        rownames(ans$posterior) <- names(x)
      }
    }
    if ("fitted_g" %in% output) ans$fitted_g <- lapply(fits, "[[", "fitted_g")
    if ("log_likelihood" %in% output) {
      ll <- lapply(fits, "[[", "log_likelihood")
      df <- lapply(ll, attr, "df")
      ans$log_likelihood <- structure(sum(vapply(ll, as.numeric, numeric(1))),
                                      class = "logLik", nobs = sum(is.finite(s)))
      if (all(lengths(df) == 1L)) attr(ans$log_likelihood, "df") <- sum(unlist(df))
    }
    if ("posterior_sampler" %in% output) {
      samplers <- lapply(fits, "[[", "posterior_sampler")
      if (!all(vapply(samplers, is.function, logical(1)))) {
        stop("All group solvers must supply a posterior sampler to sample jointly.")
      }
      ans$posterior_sampler <- function(nsamp) {
        draws <- do.call(cbind, lapply(samplers, function(fn) fn(nsamp)))
        draws <- draws[, restore, drop = FALSE]
        colnames(draws) <- names(x)
        draws
      }
    }
    ans$call <- match.call()
    structure(ans, class = c("ebnm", "list"))
  }
}
