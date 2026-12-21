#==============================================================================
# Fitting movement models (ctmm) with a check that the best fit was reached
#==============================================================================
# A movement model is fitted by searching for the parameter values that match
# the track best (the highest likelihood). A single search can stop too early
# without giving an error. These functions therefore:
#   1. start the search from several places and keep the best result;
#   2. fit OU and OUF models, each with a round or an oval home range;
#   3. compare the models with AICc;
#   4. check that the result really is at the top.
#
# Position error is taken from the error groups stored in the tracking object
# and is not estimated again.
#
# Main function: fit_ctmm_checked(). Needs the package ctmm.

# Parameters are searched on the log scale, except the angle of the oval.
# par is a named vector: major, minor, angle, tau_p, tau_v (oval home range)
# or major, tau_p, tau_v (round). OU models have no tau_v.
ctmm_from_par <- function(par, template) {
  if ("minor" %in% names(par)) {
    template$sigma <- ctmm:::covm(c(exp(par[["major"]]), exp(par[["minor"]]), par[["angle"]]), isotropic = FALSE)
    template$isotropic <- FALSE
  } else {
    template$sigma <- ctmm:::covm(exp(par[["major"]]), isotropic = TRUE)
    template$isotropic <- TRUE
  }
  template$tau <- c(position = exp(par[["tau_p"]]))
  if ("tau_v" %in% names(par)) template$tau <- c(template$tau, velocity = exp(par[["tau_v"]]))
  template
}

# Starting values from an existing model (a velocity timescale below 0.1 s is
# treated as 0.1 s, as the log of 0 does not exist)
par_from_ctmm <- function(model) {
  s <- model$sigma@par
  par <- c(major = log(s[["major"]]), minor = log(s[["minor"]]), angle = s[["angle"]], tau_p = log(model$tau[[1]]))
  if (length(model$tau) > 1) par <- c(par, tau_v = log(max(model$tau[[2]], 0.1)))
  par
}

# Log-likelihood of one set of parameter values (very low if they are impossible)
log_lik <- function(par, tel, template) {
  value <- tryCatch(suppressWarnings(ctmm::ctmm.loglike(tel, ctmm_from_par(par, template))),
                    error = function(e) NA_real_)
  if (is.finite(value)) value else -1e12
}

# Move each parameter a little both ways. At the top, no move can improve the
# fit. Returns the largest improvement found and the values that gave it.
nudge_test <- function(par, tel, template, step = 0.02) {
  here <- log_lik(par, tel, template)
  best <- list(gain = -Inf, par = par)
  for (name in names(par)) for (direction in c(-1, 1)) {
    moved <- par
    moved[[name]] <- moved[[name]] + direction * step
    gain <- log_lik(moved, tel, template) - here
    if (gain > best$gain) best <- list(gain = gain, par = moved)
  }
  best
}

# Search uphill from one starting point. If the nudge test still finds an
# improvement, search again from there (at most max_restarts times).
climb <- function(start, tel, template, tolerance = 0.1, max_restarts = 4) {
  # Added so that reltol below means: stop when a step gains under 0.001
  offset <- log_lik(start, tel, template) + 1000
  search <- function(par) {
    stats::optim(par, function(p) offset - log_lik(setNames(p, names(start)), tel, template),
                 method = "BFGS", control = list(maxit = 100, reltol = 1e-6, parscale = rep(0.1, length(par))))
  }
  # A failed search returns the point it started from
  safe_search <- function(par) {
    value <- offset - log_lik(par, tel, template)
    out <- tryCatch(search(par), error = function(e) NULL)
    if (is.null(out) || out$value > value) list(par = par, value = value) else out
  }
  current <- safe_search(start)
  for (i in 0:max_restarts) {
    par <- setNames(current$par, names(start))
    nudge <- nudge_test(par, tel, template)
    if (nudge$gain < tolerance || i == max_restarts) break
    current <- safe_search(nudge$par)
  }
  list(par = par, loglik = offset - current$value, nudge_gain = nudge$gain, restarts = i)
}

# Try all starting points for one model type. Returns the best search, and how
# many starting points ended within 0.5 log-likelihood units of it.
best_of_starts <- function(starts, tel, template) {
  runs <- lapply(starts, climb, tel = tel, template = template)
  loglik <- vapply(runs, `[[`, numeric(1), "loglik")
  best <- runs[[which.max(loglik)]]
  best$n_starts <- length(runs)
  best$n_agree <- sum(loglik > max(loglik) - 0.5)
  best$start_logliks <- loglik
  best
}

# Fit OU and OUF models to one track.
#   tel:    tracking object with calibrated position error
#   starts: named list of existing models to start from (may be empty)
# Returns the chosen model (an ordinary ctmm object), the comparison table, all
# searches, and the checks. checks$converged is TRUE only if every check passed.
fit_ctmm_checked <- function(tel, starts = list()) {
  guess <- ctmm::ctmm.guess(tel, CTMM = ctmm::ctmm(error = TRUE), interactive = FALSE)
  template <- guess
  template$error <- setNames(rep(1, nlevels(tel$class)), levels(tel$class))   # error as calibrated
  template$features <- NULL

  # Starting points for the oval OU model: existing models, the automatic
  # guess, and the first one with a smaller area and a shorter timescale
  points <- lapply(c(starts, list(guess = guess)), function(m) par_from_ctmm(m)[c("major", "minor", "angle", "tau_p")])
  shrunk <- points[[1]]
  shrunk[c("major", "minor", "tau_p")] <- shrunk[c("major", "minor", "tau_p")] + log(0.8)
  points$shrunk <- shrunk
  ou <- best_of_starts(points, tel, template)

  # OUF is OU plus a velocity timescale, so start from the fitted OU model.
  # Try several timescales (in seconds) and search from the best one (the two best
  # if any of them improves on OU), and from
  # any existing OUF model.
  tau_v <- c(0.1, 1, 3, 10, 30)
  trial <- vapply(tau_v, function(v) log_lik(c(ou$par, tau_v = log(v)), tel, template), numeric(1))
  n_trial <- if (max(trial) > ou$loglik + 1) 2 else 1
  ouf_points <- lapply(tau_v[order(-trial)[seq_len(n_trial)]], function(v) c(ou$par, tau_v = log(v)))
  ouf_points <- c(ouf_points, lapply(unname(Filter(function(m) length(m$tau) > 1 && m$tau[[2]] >= 0.1, starts)), par_from_ctmm))
  ouf <- best_of_starts(ouf_points, tel, template)

  # OU is OUF with a timescale of zero: if OUF found a higher point than OU,
  # check that OU does not improve from there as well
  ou_again <- climb(ouf$par[c("major", "minor", "angle", "tau_p")], tel, template)
  if (ou_again$loglik > ou$loglik + 0.5) ou[c("par", "loglik", "nudge_gain", "restarts")] <- ou_again

  # Round home ranges, from the oval ones
  round_start <- function(par) {
    out <- par[setdiff(names(par), c("minor", "angle"))]
    out[["major"]] <- (par[["major"]] + par[["minor"]]) / 2
    out
  }
  searches <- list("OU anisotropic error" = ou, "OUF anisotropic error" = ouf,
                   "OU error" = best_of_starts(list(round_start(ou$par)), tel, template),
                   "OUF error" = best_of_starts(list(round_start(ouf$par)), tel, template))

  # AICc: the fitted values plus the two coordinates of the centre
  n <- nrow(tel)
  comparison <- do.call(rbind, lapply(names(searches), function(name) {
    s <- searches[[name]]
    k <- length(s$par) + 2
    data.frame(model = name, loglik = s$loglik, k = k,
               AICc = 2 * k - 2 * s$loglik + 2 * k * (k + 1) / (2 * n - k - 1),
               tau_p_h = exp(s$par[["tau_p"]]) / 3600,
               tau_v_s = if ("tau_v" %in% names(s$par)) exp(s$par[["tau_v"]]) else NA_real_,
               nudge_gain = s$nudge_gain, n_starts = s$n_starts, n_agree = s$n_agree)
  }))
  comparison <- comparison[order(comparison$AICc), ]
  comparison$dAICc <- comparison$AICc - comparison$AICc[1]
  chosen <- comparison$model[1]

  # Ordinary ctmm object with confidence intervals, worked out at the best
  # values (maxit = 1: ctmm does not repeat the search)
  model <- ctmm::ctmm.fit(tel, ctmm_from_par(searches[[chosen]]$par, template), method = "ML",
                          control = list(maxit = 1))

  by_name <- function(name, column) comparison[comparison$model == name, column]
  cov_ok <- all(is.finite(model$COV)) && all(eigen(model$COV, symmetric = TRUE, only.values = TRUE)$values > 0)
  if (cov_ok && all(c("major", "minor") %in% rownames(model$COV))) {
    r <- stats::cov2cor(model$COV)
    cov_ok <- r["major", "minor"] > 0 && max(abs(r["angle", setdiff(rownames(r), "angle")])) < 0.95
  }
  checks <- data.frame(
    at_top          = max(comparison$nudge_gain[comparison$model %in% names(searches)[1:2]]) < 0.1,
    intervals_valid = cov_ok,
    ouf_not_worse   = ouf$loglik > ou$loglik - 0.5,
    starts_agree    = by_name("OU anisotropic error", "n_agree") >= 2,
    same_loglik     = abs(model$loglik - comparison$loglik[1]) < 0.5)
  checks$converged <- all(unlist(checks))
  list(model = model, comparison = comparison, searches = searches, checks = checks)
}
