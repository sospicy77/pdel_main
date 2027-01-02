# header ####################################################
# 'elasticity.R'

# Title: Elasticity of the calibrated model
# Description: Varies each parameter from 75 % to 125 % of the value it
#   takes after the joint calibration and reports the elasticity of two
#   predictions: the frequency of the resistant strain and the disease
#   incidence, both at the end of the season.

#   Rscript elasticity.R            # Suwon 2024 and Jeonju 2024
#   Rscript elasticity.R suwon 2024

# R version: 4.2.1
# Script version: 1.0

# elasticity = (dY / Y0) / (dP / P0), with dP = 1.25 P0 - 0.75 P0 = 0.5 P0
# and dY = Y(1.25 P0) - Y(0.75 P0). alphaMax is a fraction that cannot
# exceed 1, so it is varied from 75 % to 100 % and dP = 0.25 P0.

# Three of the parameters are rates whose reciprocal is what the model
# stores: delta = 1/tL, mu = 1/tI and nu = ln2/halfLife. Raising such a rate
# by a factor means dividing the stored quantity by it, which is what
# applyMult() below does. Reporting the elasticity of tL in place of delta
# would flip its sign and mislead.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

fitFile <- file.path(rootDir, "Output", "fit_2024.rds")
if (!file.exists(fitFile)) stop("run calibrate_2024.R first")
fit <- readRDS(fitFile)

sites <- if (length(args) >= 2) list(list(args[1], as.integer(args[2]))) else
         list(list("suwon", 2024), list("jeonju", 2024))

# name -> how a multiplier is applied to the parameter list
applyMult <- list(
  alphaMax = function(p, m) {p$alphaMax <- p$alphaMax * m; p},
  beta     = function(p, m) {p$beta     <- p$beta     * m; p},
  nu       = function(p, m) {p$halfLife <- p$halfLife / m; p},
  lambda   = function(p, m) {p$lambda   <- p$lambda   * m; p},
  F0       = function(p, m) {p$F0       <- p$F0       * m; p},
  theta    = function(p, m) {p$theta    <- p$theta    * m; p},
  delta    = function(p, m) {p$tL       <- p$tL       / m; p},
  mu       = function(p, m) {p$tI       <- p$tI       / m; p},
  A_I      = function(p, m) {p$area_ai  <- p$area_ai  * m; p},
  rho_base = function(p, m) {p$baserho  <- p$baserho  * m; p},
  kappa    = function(p, m) {p$kappa    <- p$kappa    * m; p},
  p_inc    = function(p, m) {p$shape    <- p$shape    * m; p}
)
LOW <- 0.75
UPP <- list(alphaMax = 1.00)        # everything else 1.25

prepareAllWeather(rootDir)

for (sy in sites) {
  site <- sy[[1]]; year <- sy[[2]]
  key  <- paste(site, year, sep = "_")

  base <- fit$best$pars$shared
  base$theta <- fit$best$pars$theta[[key]]
  b0 <- buildSiteYear(rootDir, site, year,
                      pars = c(base, list(baserho = base$baserho)))
  base$alphaMax <- b0$l_input$alphaMax
  base$lambda   <- b0$l_input$lambda
  base$F0       <- b0$l_input$F0
  base$tL       <- b0$l_input$tL
  base$tI       <- b0$l_input$tI
  base$area_ai  <- b0$l_input$area_ai

  # Four summaries, because the obvious one saturates. Incidence at the end
  # of the season is 1.000 at Suwon 2024 whatever most parameters do, so an
  # elasticity read there is a property of the ceiling, not of the model.
  # AUDPC over the season and the degree-days to half incidence both stay
  # inside the range where the model can still move.
  endOf <- function(pars) {
    # area_ai is baked into the build, so rebuild when it moves
    needsBuild <- !isTRUE(all.equal(pars$area_ai, base$area_ai))
    bb <- if (needsBuild) {
      bx <- b0; bx$l_input$area_ai <- pars$area_ai; bx
    } else b0
    r <- runSiteYear(rootDir, site, year, pars = pars, built = bb)
    n  <- nrow(r$m)
    ai <- bb$l_input$t_ai
    w  <- r$m$t >= ai
    t50 <- if (any(r$m$inci >= 0.5)) r$m$t[which(r$m$inci >= 0.5)[1]] else NA_real_
    c(freq = r$m$freq[n], inci = r$m$inci[n],
      audpc = mean(r$m$inci[w]), t50 = t50)
  }

  y0 <- endOf(base)
  cat("\n== ", key, " ==\n", sep = "")
  cat("  resistant frequency at the end of the season", round(y0[["freq"]], 4), "\n")
  cat("  disease incidence at the end of the season  ", round(y0[["inci"]], 4),
      if (y0[["inci"]] > 0.99) "  (saturated)" else "", "\n")
  cat("  mean incidence from inoculation to the end  ", round(y0[["audpc"]], 4), "\n")
  cat("  degree-days to half incidence               ", round(y0[["t50"]], 1), "\n\n")

  out <- data.frame()
  for (nm in names(applyMult)) {
    up <- if (!is.null(UPP[[nm]])) UPP[[nm]] else 1.25
    yl <- endOf(applyMult[[nm]](base, LOW))
    yu <- endOf(applyMult[[nm]](base, up))
    dP <- up - LOW
    el <- function(k) unname((yu[[k]] - yl[[k]]) / y0[[k]] / dP)
    out <- rbind(out, data.frame(parameter = nm, freq = el("freq"),
                                 inci = el("inci"), audpc = el("audpc"),
                                 t50 = el("t50")))
  }
  rnd <- function(d) d %>% mutate(across(where(is.numeric), ~round(.x, 3)))

  cat("ranked by |elasticity| for the resistant-strain frequency\n")
  print(rnd(out[order(-abs(out$freq)), ]), row.names = FALSE)
  cat("\nranked by |elasticity| for mean disease incidence (AUDPC)\n")
  print(rnd(out[order(-abs(out$audpc)), ]), row.names = FALSE)

  write.csv(out, file.path(rootDir, "Output", paste0("elasticity_", key, ".csv")),
            row.names = FALSE)
}
