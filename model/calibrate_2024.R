# header ####################################################
# 'calibrate_2024.R'

# Title: Joint calibration on Suwon 2024 and Jeonju 2024
# Description: Top-level script. Prepares the weather, fits the model to the
#   resistant-strain frequency and the disease incidence at the same time,
#   reports the fit, writes the figures and saves the fitted parameters.

#   Rscript calibrate_2024.R

# R version: 4.2.1
# Script version: 1.0

# See CALIBRATION.md for what is fitted and why the model needed three new
# modules before it could be.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

dirOut <- file.path(rootDir, "Output")
dir.create(dirOut, showWarnings = FALSE)

# --- 1. weather -----------------------------------------------------------
# Repairs the 15:00 export fault and writes Input/hourly_<site>_<year>.csv.
prepareAllWeather(rootDir)

# --- 2. the site-years the fit is made on ---------------------------------
siteYears <- list(list(site = "suwon",  year = 2024),
                  list(site = "jeonju", year = 2024))

# baserho scales relrho linearly, so one build per site serves every
# candidate value and the hourly risk is computed once.
builds <- buildAll(rootDir, siteYears, baserho = 1, verbose = TRUE)

# --- 3. fit ---------------------------------------------------------------
# Four starting points, Nelder-Mead, parameters on the log scale.
# Warm starts. The optimum was located once from a coarse grid over
# baserho 0.03-0.25, kappa 60-1200 and p 1-3; these are the two best points
# it found. Starting there keeps a re-run to a few minutes. To search again
# from cold, widen this table.
starts <- data.frame(baserho = c(0.142, 0.050),
                     kappa   = c(44.0,  300.0),
                     shape   = c(2.43,  1.50))

# beta is held at 0.11. Fitted freely it runs away: the objective is flat
# above about 0.3, where a 50 ppm spray already drives the sensitive strain's
# infection efficiency to 3e-7, and any larger value does the same thing.
# A free fit returned 36.9, which says nothing beyond "large". See
# CALIBRATION.md for the profile. 0.11 is the value the site runs used and
# costs 4.7 % in the objective.
FIXED <- list(halfLife = 75, beta = 0.11)

fitVariant <- function(tag, shared_names, fixed) {
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    v0 <- packPars(as.list(starts[i, ])[shared_names],
                   c(suwon_2024 = 0.16, jeonju_2024 = 0.05), shared_names)
    nm <- try(optim(v0, jointSSE, builds = builds, rootDir = rootDir,
                    w_ratio = 0.5, shared_names = shared_names, fixed = fixed,
                    method = "Nelder-Mead",
                    control = list(maxit = 400, reltol = 1e-10)), silent = TRUE)
    if (inherits(nm, "try-error")) next
    message(sprintf("  %s start %d: SSE = %.6f", tag, i, nm$value))
    if (is.null(best) || nm$value < best$value) best <- nm
  }
  best <- optim(best$par, jointSSE, builds = builds, rootDir = rootDir,
                w_ratio = 0.5, shared_names = shared_names, fixed = fixed,
                method = "Nelder-Mead",
                control = list(maxit = 800, reltol = 1e-10))
  list(tag = tag, value = best$value, par = best$par,
       pars = unpackPars(best$par, names(builds), shared_names, fixed),
       k = length(shared_names) + length(builds),
       shared_names = shared_names, fixed = fixed,
       builds = builds, w_ratio = 0.5)
}

variants <- list(
  poisson = fitVariant("poisson", c("baserho", "kappa"),
                       c(FIXED, list(shape = 1))),
  weibull = fitVariant("weibull", c("baserho", "kappa", "shape"), FIXED)
)

# --- 4. report ------------------------------------------------------------
n_obs <- sum(vapply(builds, function(b)
  length(b$obs$ratio) + length(b$obs$inci), integer(1)))

cat("\n================ model comparison ================\n")
for (v in variants) {
  # AICc on a Gaussian likelihood with the objective as the mean squared
  # error; it only ranks the two variants, it is not an absolute quantity.
  aic <- n_obs * log(v$value) + 2 * v$k +
         2 * v$k * (v$k + 1) / max(n_obs - v$k - 1, 1)
  cat(sprintf("%-10s SSE = %.6f  k = %2d  AICc = %7.2f\n",
              v$tag, v$value, v$k, aic))
}

best <- variants[[which.min(vapply(variants, function(v) v$value, numeric(1)))]]
cat("\nchosen:", best$tag, "\n")
cat("shared :", paste(names(unlist(best$pars$shared)),
                      signif(unlist(best$pars$shared), 4),
                      sep = " = ", collapse = "   "), "\n")
cat("theta  :", paste(names(best$pars$theta), signif(best$pars$theta, 4),
                      sep = " = ", collapse = "   "), "\n")

pooled <- reportFit(best, rootDir)

# --- 5. figures and saved fit ---------------------------------------------
plotSeries(best, rootDir, file = file.path(dirOut, "fit_2024_series.png"))
plotOneToOne(pooled,      file = file.path(dirOut, "fit_2024_oneToOne.png"))

saveRDS(list(variants = variants, best = best, pooled = pooled),
        file.path(dirOut, "fit_2024.rds"))
write.csv(data.frame(parameter = c(names(unlist(best$pars$shared)),
                                   paste0("theta_", names(best$pars$theta))),
                     value = c(unlist(best$pars$shared), best$pars$theta)),
          file.path(dirOut, "fit_2024_parameters.csv"), row.names = FALSE)

cat("\nwritten to", dirOut, "\n")
