# header ####################################################
# 'estimated_wetness_sites.R'

# Title: Cheongyang and Chuncheon 2024 on estimated leaf wetness
# Description: Runs the two site-years whose wetness sensors were found
#   faulty and whose lwet column was removed at source, and plots the
#   simulation against the observations for both series.

#   python3 -I make_weather_from_workbook.py <workbook.xlsx>
#   Rscript estimated_wetness_sites.R

# R version: 4.2.1
# Script version: 1.0

# Wetness comes from the rule in make_weather_from_workbook.py, RH >= 90 %
# or raining, the rule that agrees best with the seven sound sensors. The
# nearby station supplied for each site is drawn alongside, as a second
# reading of the same weather; it carries no wetness either, so the same
# rule was applied to it by make_proxy_weather.py.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

SITES <- c("cheongyang", "chuncheon"); YEAR <- 2024
fit    <- readRDS(file.path(rootDir, "Output", "fit_2024.rds"))
shared <- fit$best$pars$shared
prepareAllWeather(rootDir, verbose = FALSE)

runOn <- function(site, wf) {
  o  <- loadObservations(rootDir, site, YEAR)
  th <- max(o$ratio[is.finite(o$ratio)][1], 0.001)
  b  <- buildSiteYear(rootDir, site, YEAR,
                      pars = c(shared, list(baserho = shared$baserho)),
                      use_read_dates = FALSE, weather_file = wf)
  list(r = suppressWarnings(runSiteYear(rootDir, site, YEAR,
         pars = c(shared, list(theta = th)), built = b)), b = b, theta = th)
}

all <- list(); gof <- data.frame(); tabs <- list()
for (s in SITES) {
  rec <- list("on-site" = NULL,
              "proxy station" = file.path("Input",
                 sprintf("hourly_%sProxy_%d.csv", s, YEAR)))
  fits <- lapply(rec, function(wf) runOn(s, wf))
  all[[s]] <- fits
  cat(sprintf("\n== %s %d: theta %.3f, inoculation %d dd, sprays at %s dd, ends %d dd ==\n",
              s, YEAR, fits[[1]]$theta, fits[[1]]$b$l_input$t_ai,
              paste(round(fits[[1]]$b$dd_spray), collapse = ", "),
              fits[[1]]$b$l_input$t_end))
  for (what in c("ratio", "inci")) {
    tb <- data.frame(dd = round(fits[[1]]$r[[what]]$dd),
                     date = as.character(fits[[1]]$r[[what]]$date),
                     observed = round(fits[[1]]$r[[what]]$obs, 3))
    for (nm in names(rec)) tb[[nm]] <- round(fits[[nm]]$r[[what]]$pred, 3)
    cat(if (what == "ratio") "\n-- resistant-strain frequency --\n" else
        "\n-- disease incidence --\n")
    print(tb, row.names = FALSE)
    tabs[[paste(s, what)]] <- cbind(site = s, series = what, tb)
    for (nm in names(rec))
      gof <- rbind(gof, data.frame(site = s, series = what, record = nm,
               t(gofStats(fits[[nm]]$r[[what]]$obs, fits[[nm]]$r[[what]]$pred))))
  }
}
cat("\n== goodness of fit ==\n"); print(gof, digits = 3, row.names = FALSE)
write.csv(do.call(rbind, tabs),
          file.path(rootDir, "Output", "estimated_wetness_sites.csv"), row.names = FALSE)
write.csv(gof, file.path(rootDir, "Output", "estimated_wetness_sites_gof.csv"),
          row.names = FALSE)

# --- figure -------------------------------------------------------------
png(file.path(rootDir, "Output", "estimated_wetness_sites.png"),
    width = 9, height = 8.4, units = "in", res = 220)
op <- par(mfrow = c(2, 2), mar = c(4.3, 4.6, 2.8, 0.8), mgp = c(2.5, 0.7, 0),
          las = 1, cex = 0.85)
cols <- c("on-site" = "#1f6feb", "proxy station" = "#d1561b")
lt   <- c("on-site" = 1, "proxy station" = 4)
for (s in SITES) for (what in c("freq", "inci")) {
  fits <- all[[s]]
  o  <- fits[[1]]$r[[if (what == "freq") "ratio" else "inci"]]
  sd <- if (what == "freq") NULL else fits[[1]]$r$inci$sd
  plot(NA, xlim = c(0, max(fits[[1]]$r$m$t)), ylim = c(0, 1),
       xlab = "Degree-days from transplanting",
       ylab = if (what == "freq") "Frequency of the resistant strain" else
              "Disease incidence",
       main = sprintf("%s%s %d", toupper(substring(s, 1, 1)), substring(s, 2), YEAR))
  mtext("leaf wetness estimated as RH >= 90 % or raining",
        side = 3, line = 0.25, cex = 0.66, col = "grey40")
  abline(v = fits[[1]]$b$l_input$t_ai, col = "grey88", lty = 3)
  abline(v = fits[[1]]$b$dd_spray, col = "grey88", lty = 3)
  for (nm in names(fits))
    lines(fits[[nm]]$r$m$t, fits[[nm]]$r$m[[what]], col = cols[nm],
          lty = lt[nm], lwd = 2.1)
  if (!is.null(sd) && any(is.finite(sd)))
    suppressWarnings(arrows(o$dd, pmax(o$obs - sd, 0), o$dd, pmin(o$obs + sd, 1),
                            angle = 90, code = 3, length = 0.03, col = "grey45"))
  points(o$dd, o$obs, pch = 21, bg = "white", col = "black", cex = 1.3)
  legend("topleft", bty = "n", cex = 0.76,
         legend = c("observed", paste(names(fits), "weather")),
         pch = c(21, NA, NA), pt.bg = c("white", NA, NA),
         lty = c(NA, lt[names(fits)]), lwd = c(NA, 2.1, 2.1),
         col = c("black", cols[names(fits)]))
}
par(op); dev.off()
cat("\nwritten: Output/estimated_wetness_sites.{png,csv} and the gof CSV\n")
