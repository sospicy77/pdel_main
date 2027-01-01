# header ####################################################
# 'calibrate.R'

# Title: Joint calibration on resistant-strain frequency and disease incidence
# Description: Fits the model to both observation series at once, over one or
#   more site-years, by minimising a weighted sum of squared errors.

# R version: 4.2.1
# Script version: 1.0

# WHAT IS FITTED, AND WHY THESE
#   baserho   transmission rate, the scale of rho. Sets how fast the epidemic
#             runs, so it drives incidence; it also sets how much infection
#             there is for selection to act on.
#   beta      shape of the dose-response curve. With alphaMax fixed at 1 it
#             alone decides how much of the sensitive strain's infection a
#             given concentration removes, so it drives selection.
#   halfLife  how long each spray lasts in degree-days: the length of each
#             selection window.
#   kappa     the incidence module's scale: cumulative symptomatic area per
#             plant at which 63 % of the fruits carry a lesion.
#   theta     initial frequency of the resistant strain, fitted per site.
#             It has to be per site: Suwon 2024 opens at 21 % and Jeonju 2024
#             at 0 %, and nothing in a shared parameter can produce both.
#             A fitted 0 would freeze the resistant strain out for good,
#             there being no mutation term, so Jeonju is fitted on a log
#             scale with a floor rather than pinned at its observed zero,
#             which is a zero out of about 24 isolates, not an absence.
#
#   tL, tI and alphaMax are held at 110, 294 and 1: the first two are
#   measured quantities and alphaMax = 1 is the qualitative-resistance
#   assumption, not something this data can identify.
#
# WEIGHTING
#   Both series are proportions on 0-1, so squared errors are already
#   comparable and no scaling is needed to put them on one footing. Each
#   series contributes its MEAN squared error, not its sum, so a site-year
#   with six incidence readings and five frequency samplings does not weigh
#   the incidence side more heavily. w_ratio sets the balance between the two
#   series and defaults to 0.5, an equal split.

# Script start #################################################

# Which shared parameters a run fits is a choice, so it is an argument
# rather than a constant. The default leaves halfLife out: with beta free,
# the two are barely distinguishable from five sprays, and letting both go
# drove halfLife to 600 degree-days, about six weeks, which no measured
# half-life for pyraclostrobin supports. It is held at the literature value
# instead and beta carries the dose-response.
DEFAULT_SHARED <- c("baserho", "beta", "kappa", "shape")

# Parameters are optimised on the log scale: every one is positive, they
# span three orders of magnitude between them, and the optimiser then takes
# steps that are proportional rather than absolute.
packPars <- function(shared, theta, names = DEFAULT_SHARED) {
  c(log(unlist(shared[names])), log(theta))
}

unpackPars <- function(v, siteKeys, names = DEFAULT_SHARED, fixed = list()) {
  n <- length(names)
  shared <- as.list(exp(v[seq_len(n)]))
  names(shared) <- names
  for (nm in setdiff(base::names(fixed), names)) shared[[nm]] <- fixed[[nm]]
  theta <- exp(v[n + seq_along(siteKeys)])
  names(theta) <- siteKeys
  list(shared = shared, theta = theta)
}

# One site-year, simulated from a cached build.
predictSiteYear <- function(built, shared, theta, rootDir, times = NULL) {
  pars <- c(shared, list(theta = theta))
  runSiteYear(rootDir, built$obs$site, built$obs$year, pars = pars,
              built = built, times = times)
}

buildAll <- function(rootDir, siteYears, baserho = 1, verbose = FALSE) {
  builds <- list()
  for (sy in siteYears) {
    key <- paste(sy$site, sy$year, sep = "_")
    builds[[key]] <- buildSiteYear(rootDir, sy$site, sy$year,
                                   pars = list(baserho = baserho),
                                   verbose = verbose)
    if (verbose) message("built ", key)
  }
  builds
}

jointSSE <- function(v, builds, rootDir, w_ratio = 0.5, detail = FALSE,
                     shared_names = DEFAULT_SHARED, fixed = list()) {
  siteKeys <- names(builds)
  p <- tryCatch(unpackPars(v, siteKeys, shared_names, fixed),
                error = function(e) NULL)
  if (is.null(p)) return(1e6)

  if (p$shared$kappa <= 0 || p$shared$baserho <= 0) return(1e6)

  parts <- list(); total <- 0
  for (k in siteKeys) {
    r <- tryCatch(predictSiteYear(builds[[k]], p$shared, p$theta[[k]], rootDir),
                  error = function(e) NULL)
    if (is.null(r)) return(1e6)

    keep_r <- is.finite(r$ratio$obs) & is.finite(r$ratio$pred)
    keep_i <- is.finite(r$inci$obs)  & is.finite(r$inci$pred)
    if (!any(keep_r) || !any(keep_i)) return(1e6)

    mse_r <- mean((r$ratio$obs[keep_r] - r$ratio$pred[keep_r])^2)
    mse_i <- mean((r$inci$obs[keep_i]  - r$inci$pred[keep_i])^2)
    total <- total + w_ratio * mse_r + (1 - w_ratio) * mse_i
    parts[[k]] <- c(mse_ratio = mse_r, mse_inci = mse_i)
  }
  if (!is.finite(total)) return(1e6)
  if (detail) list(total = total, parts = parts, pars = p) else total
}

calibrateJoint <- function(rootDir, siteYears,
                           shared_names = DEFAULT_SHARED,
                           fixed = list(halfLife = 75),
                           start = list(baserho = 0.05, beta = 0.11,
                                        halfLife = 75, kappa = 300,
                                        shape = 1.5),
                           theta_start = NULL,
                           w_ratio = 0.5,
                           lower = list(baserho = 1e-4, beta = 1e-3,
                                        halfLife = 10, kappa = 1, shape = 0.2),
                           upper = list(baserho = 1, beta = 5,
                                        halfLife = 600, kappa = 1e5, shape = 8),
                           theta_lower = 1e-5, theta_upper = 0.8,
                           builds = NULL, verbose = TRUE, maxit = 500) {

  if (is.null(builds)) builds <- buildAll(rootDir, siteYears, baserho = 1,
                                          verbose = verbose)
  siteKeys <- names(builds)

  if (is.null(theta_start)) {
    theta_start <- vapply(siteKeys, function(k) {
      o <- builds[[k]]$obs$ratio
      max(min(o[is.finite(o)][1], 0.5), 0.01)
    }, numeric(1))
  }

  v0 <- packPars(start, theta_start[siteKeys], shared_names)
  lo <- c(log(unlist(lower[shared_names])), rep(log(theta_lower), length(siteKeys)))
  hi <- c(log(unlist(upper[shared_names])), rep(log(theta_upper), length(siteKeys)))

  fit <- optim(v0, jointSSE, builds = builds, rootDir = rootDir,
               w_ratio = w_ratio, shared_names = shared_names, fixed = fixed,
               method = "L-BFGS-B", lower = lo, upper = hi,
               control = list(maxit = maxit, factr = 1e9))

  d <- jointSSE(fit$par, builds, rootDir, w_ratio, detail = TRUE,
                shared_names = shared_names, fixed = fixed)
  list(fit = fit, pars = d$pars, parts = d$parts, objective = d$total,
       builds = builds, w_ratio = w_ratio, shared_names = shared_names,
       fixed = fixed)
}

# Goodness of fit, reported the way the project reports it.
gofStats <- function(obs, pred) {
  keep <- is.finite(obs) & is.finite(pred)
  o <- obs[keep]; p <- pred[keep]
  if (length(o) < 2) return(c(n = length(o), R2 = NA, CCC = NA, RMSE = NA))
  r2   <- suppressWarnings(cor(o, p)^2)
  ccc  <- 2 * cov(o, p) * (length(o) - 1) / length(o) /
          (var(o) * (length(o) - 1) / length(o) +
           var(p) * (length(o) - 1) / length(o) + (mean(o) - mean(p))^2)
  rmse <- sqrt(mean((o - p)^2))
  c(n = length(o), R2 = r2, CCC = ccc, RMSE = rmse)
}

reportFit <- function(res, rootDir) {
  siteKeys <- names(res$builds)
  allo_r <- allp_r <- allo_i <- allp_i <- numeric(0)
  for (k in siteKeys) {
    r <- predictSiteYear(res$builds[[k]], res$pars$shared, res$pars$theta[[k]], rootDir)
    cat("\n== ", k, " ==\n", sep = "")
    cat("resistant frequency\n")
    print(data.frame(date = r$ratio$date, dd = r$ratio$dd,
                     obs = round(r$ratio$obs, 3), pred = round(r$ratio$pred, 3)),
          row.names = FALSE)
    cat("disease incidence\n")
    print(data.frame(date = r$inci$date, dd = r$inci$dd,
                     obs = round(r$inci$obs, 3), pred = round(r$inci$pred, 3)),
          row.names = FALSE)
    allo_r <- c(allo_r, r$ratio$obs); allp_r <- c(allp_r, r$ratio$pred)
    allo_i <- c(allo_i, r$inci$obs);  allp_i <- c(allp_i, r$inci$pred)
    cat("  ratio    ", paste(names(gofStats(r$ratio$obs, r$ratio$pred)),
                             round(gofStats(r$ratio$obs, r$ratio$pred), 3),
                             sep = "=", collapse = "  "), "\n")
    cat("  incidence", paste(names(gofStats(r$inci$obs, r$inci$pred)),
                             round(gofStats(r$inci$obs, r$inci$pred), 3),
                             sep = "=", collapse = "  "), "\n")
  }
  cat("\n== pooled ==\n")
  cat("  ratio    ", paste(names(gofStats(allo_r, allp_r)),
                           round(gofStats(allo_r, allp_r), 3),
                           sep = "=", collapse = "  "), "\n")
  cat("  incidence", paste(names(gofStats(allo_i, allp_i)),
                           round(gofStats(allo_i, allp_i), 3),
                           sep = "=", collapse = "  "), "\n")
  invisible(list(ratio = data.frame(obs = allo_r, pred = allp_r),
                 inci  = data.frame(obs = allo_i, pred = allp_i)))
}
