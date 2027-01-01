# header ####################################################
# 'validate.R'

# Title: The 2024 fit applied to site-years it was not fitted to
# Description: Takes the parameters from calibrate_2024.R and runs them,
#   unchanged, on the other site-years that carry both observation series.

#   Rscript validate.R

# R version: 4.2.1
# Script version: 1.0

# theta cannot be carried over: it is the initial frequency of the resistant
# strain at that site in that season, and it differs by site by construction
# (Suwon 2024 opens at 21 %, Jeonju 2024 at 0 %). Each validation site-year
# therefore takes its own theta from its FIRST observed frequency, which is a
# measurement rather than a fitted quantity; everything else is held at the
# fitted values. Where that first value is 0 it is floored at 0.001, since a
# theta of exactly 0 freezes the resistant strain out for good.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

fitFile <- file.path(rootDir, "Output", "fit_2024.rds")
if (!file.exists(fitFile)) stop("run calibrate_2024.R first")
fit <- readRDS(fitFile)
shared <- fit$best$pars$shared

cat("parameters carried over:",
    paste(names(unlist(shared)), signif(unlist(shared), 4),
          sep = " = ", collapse = "   "), "\n")

candidates <- list(list(site = "busan",      year = 2024),
                   list(site = "cheongyang", year = 2024),
                   list(site = "chuncheon",  year = 2024),
                   list(site = "suwon",      year = 2025))

allo_r <- allp_r <- allo_i <- allp_i <- numeric(0)
for (sy in candidates) {
  key <- paste(sy$site, sy$year, sep = "_")
  b <- try(buildSiteYear(rootDir, sy$site, sy$year,
                         pars = c(shared, list(baserho = shared$baserho))),
           silent = TRUE)
  if (inherits(b, "try-error")) {
    cat("\n== ", key, ": skipped -- ", conditionMessage(attr(b, "condition")),
        sep = ""); next
  }
  th <- b$obs$ratio
  th <- if (is.null(th) || !any(is.finite(th))) 0.01 else max(th[is.finite(th)][1], 0.001)

  r <- runSiteYear(rootDir, sy$site, sy$year,
                   pars = c(shared, list(theta = th)), built = b)

  cat("\n== ", key, "  (theta from the first observation = ",
      signif(th, 3), ") ==\n", sep = "")
  if (any(is.finite(r$ratio$obs))) {
    cat("resistant frequency\n")
    print(data.frame(date = r$ratio$date, obs = round(r$ratio$obs, 3),
                     pred = round(r$ratio$pred, 3)), row.names = FALSE)
    cat("  ", paste(names(gofStats(r$ratio$obs, r$ratio$pred)),
                    round(gofStats(r$ratio$obs, r$ratio$pred), 3),
                    sep = "=", collapse = "  "), "\n")
    allo_r <- c(allo_r, r$ratio$obs); allp_r <- c(allp_r, r$ratio$pred)
  }
  if (any(is.finite(r$inci$obs))) {
    cat("disease incidence\n")
    print(data.frame(date = r$inci$date, obs = round(r$inci$obs, 3),
                     pred = round(r$inci$pred, 3)), row.names = FALSE)
    cat("  ", paste(names(gofStats(r$inci$obs, r$inci$pred)),
                    round(gofStats(r$inci$obs, r$inci$pred), 3),
                    sep = "=", collapse = "  "), "\n")
    allo_i <- c(allo_i, r$inci$obs); allp_i <- c(allp_i, r$inci$pred)
  }
}

cat("\n== pooled over the validation site-years ==\n")
cat("  frequency", paste(names(gofStats(allo_r, allp_r)),
                         round(gofStats(allo_r, allp_r), 3),
                         sep = "=", collapse = "  "), "\n")
cat("  incidence", paste(names(gofStats(allo_i, allp_i)),
                         round(gofStats(allo_i, allp_i), 3),
                         sep = "=", collapse = "  "), "\n")

plotOneToOne(list(ratio = data.frame(obs = allo_r, pred = allp_r),
                  inci  = data.frame(obs = allo_i, pred = allp_i)),
             file = file.path(rootDir, "Output", "validation_oneToOne.png"))
