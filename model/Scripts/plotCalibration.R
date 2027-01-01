# header ####################################################
# 'plotCalibration.R'

# Title: Figures for the joint calibration
# Description: Two figures. plotSeries() puts observed and predicted
#   resistant-strain frequency and disease incidence against degree-days,
#   one row per site-year. plotOneToOne() puts every prediction against its
#   observation on a 1:1 plot, one panel per series.

# R version: 4.2.1
# Script version: 1.0

# Base graphics only, so the figures do not depend on a plotting package
# being installed alongside the model.

# Script start #################################################

plotSeries <- function(res, rootDir, file = NULL, width = 9, height = 4.2) {
  keys <- names(res$builds)
  if (!is.null(file)) png(file, width = width, height = height * length(keys),
                          units = "in", res = 200)
  op <- par(mfrow = c(length(keys), 2), mar = c(4.2, 4.4, 2.6, 1.2),
            mgp = c(2.5, 0.7, 0), las = 1)
  on.exit({par(op); if (!is.null(file)) dev.off()}, add = TRUE)

  for (k in keys) {
    r <- predictSiteYear(res$builds[[k]], res$pars$shared, res$pars$theta[[k]],
                         rootDir)
    for (what in c("ratio", "inci")) {
      d   <- r[[what]]
      sim <- if (what == "ratio") r$m$freq else r$m$inci
      lab <- if (what == "ratio") "resistant strain frequency" else "disease incidence"

      plot(r$m$t, sim, type = "l", lwd = 2, col = "#1f6feb",
           ylim = c(0, 1), xlab = "degree-days (base 11.1 C)", ylab = lab,
           main = paste(sub("_", " ", k), "-", lab))
      if (!all(is.na(d$sd))) {
        arrows(d$dd, pmax(d$obs - d$sd, 0), d$dd, pmin(d$obs + d$sd, 1),
               angle = 90, code = 3, length = 0.03, col = "grey45")
      }
      points(d$dd, d$obs, pch = 21, bg = "white", col = "black", cex = 1.25)
      points(d$dd, d$pred, pch = 4, col = "#1f6feb", cex = 1.1)
      sp <- res$builds[[k]]$l_input$v_tSpray_dd
      if (!is.null(sp)) abline(v = sp, lty = 3, col = "grey65")
      g <- gofStats(d$obs, d$pred)
      legend("topleft", bty = "n", cex = 0.85,
             legend = c(sprintf("R2 = %.3f", g[["R2"]]),
                        sprintf("CCC = %.3f", g[["CCC"]]),
                        sprintf("RMSE = %.3f", g[["RMSE"]])))
      if (k == keys[1] && what == "ratio") {
        legend("bottomright", bty = "n", cex = 0.85,
               legend = c("simulated", "observed", "simulated at reading"),
               lty = c(1, NA, NA), pch = c(NA, 21, 4), lwd = c(2, NA, NA),
               col = c("#1f6feb", "black", "#1f6feb"), pt.bg = "white")
      }
    }
  }
  invisible(TRUE)
}

plotOneToOne <- function(pooled, file = NULL, width = 8, height = 4.2) {
  if (!is.null(file)) png(file, width = width, height = height,
                          units = "in", res = 200)
  op <- par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.6, 1.2),
            mgp = c(2.5, 0.7, 0), las = 1, pty = "s")
  on.exit({par(op); if (!is.null(file)) dev.off()}, add = TRUE)

  for (nm in c("ratio", "inci")) {
    d <- pooled[[nm]]
    lab <- if (nm == "ratio") "resistant strain frequency" else "disease incidence"
    plot(d$obs, d$pred, xlim = c(0, 1), ylim = c(0, 1), pch = 21, bg = "#1f6feb",
         col = "black", cex = 1.2, xlab = paste("observed", lab),
         ylab = paste("predicted", lab), main = lab)
    abline(0, 1, lwd = 1.5)
    g <- gofStats(d$obs, d$pred)
    legend("topleft", bty = "n", cex = 0.9,
           legend = c(sprintf("n = %d", g[["n"]]),
                      sprintf("R2 = %.3f", g[["R2"]]),
                      sprintf("CCC = %.3f", g[["CCC"]]),
                      sprintf("RMSE = %.3f", g[["RMSE"]])))
  }
  invisible(TRUE)
}
