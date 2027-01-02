# header ####################################################
# 'validate_suwon2025.R'

# Title: The 2024 fit tested on Suwon 2025
# Description: Takes the parameters estimated in calibrate_2024.R, applies
#   them unchanged to the Suwon 2025 season, and reports both observation
#   series: a table of observed against predicted at every reading, the
#   goodness-of-fit statistics, and a four-panel figure (the two series
#   against degree-days, and the two 1:1 plots).

#   Rscript validate_suwon2025.R

# R version: 4.2.1
# Script version: 1.0

# Nothing is re-estimated here. The one quantity that cannot be carried over
# is theta, the initial frequency of the resistant strain, which is a
# property of that field in that season; it is taken from the FIRST observed
# frequency of 2025, a measurement rather than a fitted value.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

SITE <- "suwon"; YEAR <- 2025

fitFile <- file.path(rootDir, "Output", "fit_2024.rds")
if (!file.exists(fitFile)) stop("run calibrate_2024.R first")
fit    <- readRDS(fitFile)
shared <- fit$best$pars$shared

cat("== parameters carried over unchanged from the 2024 calibration ==\n")
cat(paste(names(unlist(shared)), signif(unlist(shared), 4),
          sep = " = ", collapse = "   "), "\n\n")

prepareAllWeather(rootDir)

built <- buildSiteYear(rootDir, SITE, YEAR,
                       pars = c(shared, list(baserho = shared$baserho)))

th_obs <- built$obs$ratio
th <- if (is.null(th_obs) || !any(is.finite(th_obs))) 0.01 else
        max(th_obs[is.finite(th_obs)][1], 0.001)

r <- runSiteYear(rootDir, SITE, YEAR,
                 pars = c(shared, list(theta = th)), built = built)

cat("== Suwon 2025 ==\n")
cat("  sampling dates       ", format(min(built$obs$sampling)), "to",
    format(max(built$obs$sampling)), "\n")
cat("  artificial inoculation at", built$l_input$t_ai, "degree-days\n")
cat("  end of season at        ", built$l_input$t_end, "degree-days\n")
sp <- built$dd_spray
cat("  fungicide applications  ", length(sp), "at",
    paste(round(sp), collapse = ", "), "degree-days\n")
cat("  theta from the first observation =", signif(th, 3), "\n\n")

showSeries <- function(d, label) {
  cat(label, "\n")
  print(data.frame(date = format(d$date), degree_days = round(d$dd),
                   observed = round(d$obs, 3), predicted = round(d$pred, 3),
                   residual = round(d$pred - d$obs, 3)), row.names = FALSE)
  g <- gofStats(d$obs, d$pred)
  cat("  ", paste(names(g), round(g, 4), sep = " = ", collapse = "   "), "\n\n")
  invisible(g)
}
g_r <- showSeries(r$ratio, "resistant-strain frequency")
g_i <- showSeries(r$inci,  "disease incidence")

# figure ----------------------------------------------------------------
outPng <- file.path(rootDir, "Output", "validation_suwon2025.png")
png(outPng, width = 9, height = 8.4, units = "in", res = 200)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.4, 2.6, 1.2),
          mgp = c(2.5, 0.7, 0), las = 1)

for (what in c("ratio", "inci")) {
  d   <- r[[what]]
  sim <- if (what == "ratio") r$m$freq else r$m$inci
  lab <- if (what == "ratio") "resistant strain frequency" else "disease incidence"
  plot(r$m$t, sim, type = "l", lwd = 2, col = "#1f6feb", ylim = c(0, 1),
       xlab = "degree-days (base 11.1 C)", ylab = lab,
       main = paste("Suwon 2025 -", lab))
  if (!all(is.na(d$sd))) {
    arrows(d$dd, pmax(d$obs - d$sd, 0), d$dd, pmin(d$obs + d$sd, 1),
           angle = 90, code = 3, length = 0.03, col = "grey45")
  }
  points(d$dd, d$obs, pch = 21, bg = "white", col = "black", cex = 1.25)
  points(d$dd, d$pred, pch = 4, col = "#1f6feb", cex = 1.1)
  if (length(sp) > 0) abline(v = sp, lty = 3, col = "grey65")
  g <- gofStats(d$obs, d$pred)
  legend("topleft", bty = "n", cex = 0.85,
         legend = c(sprintf("R2 = %.3f", g[["R2"]]),
                    sprintf("CCC = %.3f", g[["CCC"]]),
                    sprintf("RMSE = %.3f", g[["RMSE"]])))
  if (what == "ratio") {
    legend("topright", bty = "n", cex = 0.85,
           legend = c("simulated", "observed", "simulated at reading"),
           lty = c(1, NA, NA), pch = c(NA, 21, 4), lwd = c(2, NA, NA),
           col = c("#1f6feb", "black", "#1f6feb"), pt.bg = "white")
  }
}
for (what in c("ratio", "inci")) {
  d   <- r[[what]]
  lab <- if (what == "ratio") "resistant strain frequency" else "disease incidence"
  plot(d$obs, d$pred, pch = 21, bg = "white", col = "black", cex = 1.3,
       xlim = c(0, 1), ylim = c(0, 1), xlab = paste("observed", lab),
       ylab = paste("predicted", lab), main = paste("Suwon 2025 -", lab))
  abline(0, 1, lwd = 1.5)
  g <- gofStats(d$obs, d$pred)
  legend("topleft", bty = "n", cex = 0.85,
         legend = c(sprintf("n = %d", g[["n"]]),
                    sprintf("R2 = %.3f", g[["R2"]]),
                    sprintf("CCC = %.3f", g[["CCC"]]),
                    sprintf("RMSE = %.3f", g[["RMSE"]])))
}
par(op); dev.off()
cat("figure written to", outPng, "\n")

write.csv(
  rbind(data.frame(series = "resistant strain frequency",
                   date = format(r$ratio$date), degree_days = round(r$ratio$dd),
                   observed = r$ratio$obs, predicted = r$ratio$pred),
        data.frame(series = "disease incidence",
                   date = format(r$inci$date), degree_days = round(r$inci$dd),
                   observed = r$inci$obs, predicted = r$inci$pred)),
  file.path(rootDir, "Output", "validation_suwon2025.csv"), row.names = FALSE)
