# header ####################################################
# 'proxy_compare.R'

# Title: Cheongyang and Chuncheon 2024 on a nearby station's record
# Description: Compares the on-site weather of the two suspect site-years
#   with the proxy station supplied for each, and runs the model on three
#   weather records: the on-site sensor, leaf wetness estimated from the
#   on-site humidity, and the proxy station.

#   python3 -I make_proxy_weather.py <Y25O011.xlsx> <Y25O004.xlsx>
#   Rscript proxy_compare.R

# R version: 4.2.1
# Script version: 1.0

# The proxy carries no leaf wetness, so wetness is estimated from it with
# the same rule used on the on-site humidity, RH >= 90 % or raining, the
# rule that agrees best with the seven sound sensors. Each proxy file was
# trimmed to the window its on-site record covers, so degree-days start
# where they did.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

SITES <- c("cheongyang", "chuncheon"); YEAR <- 2024
raw <- function(n) {
  d <- read.csv(file.path(rootDir, "Input", "raw_hourly", paste0(n, ".csv")),
                stringsAsFactors = FALSE)
  for (k in c("prec","temp","rhum","lwet")) d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
  d[is.na(d)] <- 0
  d
}

# --- how do the two records compare? -----------------------------------
cmp <- do.call(rbind, lapply(SITES, function(s) {
  on <- raw(paste0(s, "_", YEAR)); px <- raw(paste0(s, "Proxy_", YEAR))
  est <- as.numeric(on$rhum >= 90 | on$prec > 0.1)
  data.frame(site = s,
             record = c("on-site", "proxy"),
             hours = c(nrow(on), nrow(px)),
             mean_temp = c(mean(on$temp), mean(px$temp)),
             rain_mm = c(sum(on$prec), sum(px$prec)),
             rain_hours = c(sum(on$prec > 0.1), sum(px$prec > 0.1)),
             max_RH = c(max(on$rhum), max(px$rhum)),
             hours_RH95 = c(sum(on$rhum >= 95), sum(px$rhum >= 95)),
             wet_pct_sensor = c(100 * mean(on$lwet), NA),
             wet_pct_estimated = c(100 * mean(est), 100 * mean(px$lwet)))
}))
cat("== on-site against proxy ==\n"); print(cmp, digits = 4, row.names = FALSE)

# --- run the model on each record --------------------------------------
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

all <- list(); gof <- data.frame()
for (s in SITES) {
  rec <- list(
    "on-site sensor"   = NULL,
    "on-site humidity" = file.path("Input", sprintf("hourly_%s_%d_rh.csv", s, YEAR)),
    "proxy station"    = file.path("Input", sprintf("hourly_%sProxy_%d.csv", s, YEAR)))
  fits <- lapply(rec, function(wf) runOn(s, wf))
  all[[s]] <- fits
  cat(sprintf("\n== %s %d (theta %.3f, sprays at %s dd, season ends %d dd) ==\n",
              s, YEAR, fits[[1]]$theta,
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
    for (nm in names(rec))
      gof <- rbind(gof, data.frame(site = s, series = what, record = nm,
               t(gofStats(fits[[nm]]$r[[what]]$obs, fits[[nm]]$r[[what]]$pred))))
  }
}
cat("\n== goodness of fit ==\n"); print(gof, digits = 3, row.names = FALSE)
write.csv(gof, file.path(rootDir, "Output", "proxy_compare_gof.csv"), row.names = FALSE)
write.csv(cmp, file.path(rootDir, "Output", "proxy_compare_weather.csv"), row.names = FALSE)

# --- figure -------------------------------------------------------------
png(file.path(rootDir, "Output", "proxy_compare.png"),
    width = 9, height = 8.4, units = "in", res = 220)
op <- par(mfrow = c(2, 2), mar = c(4.3, 4.6, 2.6, 0.8), mgp = c(2.5, 0.7, 0),
          las = 1, cex = 0.85)
cols <- c("on-site sensor" = "grey55", "on-site humidity" = "#d1561b",
          "proxy station" = "#1f6feb")
lt   <- c("on-site sensor" = 2, "on-site humidity" = 4, "proxy station" = 1)
for (s in SITES) for (what in c("freq", "inci")) {
  fits <- all[[s]]
  o <- fits[[1]]$r[[if (what == "freq") "ratio" else "inci"]]
  plot(NA, xlim = c(0, max(fits[[1]]$r$m$t)), ylim = c(0, 1),
       xlab = "Degree-days from transplanting",
       ylab = if (what == "freq") "Frequency of the resistant strain" else
              "Disease incidence",
       main = sprintf("%s%s %d", toupper(substring(s,1,1)), substring(s,2), YEAR))
  abline(v = fits[[1]]$b$l_input$t_ai, col = "grey88", lty = 3)
  for (nm in names(fits))
    lines(fits[[nm]]$r$m$t, fits[[nm]]$r$m[[what]], col = cols[nm],
          lty = lt[nm], lwd = 2.1)
  points(o$dd, o$obs, pch = 21, bg = "white", col = "black", cex = 1.3)
  legend(if (what == "freq") "topleft" else "bottomright", bty = "n", cex = 0.74,
         legend = c("observed", names(fits)),
         pch = c(21, NA, NA, NA), pt.bg = c("white", NA, NA, NA),
         lty = c(NA, lt[names(fits)]), lwd = c(NA, 2.1, 2.1, 2.1),
         col = c("black", cols[names(fits)]))
}
par(op); dev.off()
cat("\nwritten: Output/proxy_compare.{png} and the two CSVs\n")
