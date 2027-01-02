# header ####################################################
# 'chuncheon_rh.R'

# Title: A site-year with leaf wetness estimated from humidity
# Description: The leaf wetness sensor at Chuncheon 2024 under-reports
#   (Rscript weather_check.R), but its humidity record looks sound: RH
#   reaches 100 %, 464 hours sit at or above 95 %, and 82 % of raining
#   hours are at or above 90 %. This script estimates leaf wetness from
#   humidity and rain instead, and re-runs the site-year.

#   Rscript chuncheon_rh.R [site year]       default: chuncheon 2024

# R version: 4.2.1
# Script version: 1.0

# CHOOSING THE THRESHOLD
#   The threshold is not picked to suit Chuncheon. It is chosen on the
#   SEVEN site-years whose sensor behaves, as the rule whose hour-by-hour
#   agreement with their sensors is highest, and only then applied here.
#   That keeps it a reconstruction of the missing measurement rather than
#   a free parameter fitted to the result.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

SOUND <- c("busan_2023","busan_2024","jeonju_2023","jeonju_2024",
           "suwon_2023","suwon_2024","suwon_2025")
a <- commandArgs(trailingOnly = TRUE)
TARGET_SITE <- if (length(a) >= 1) a[1] else "chuncheon"
TARGET_YEAR <- if (length(a) >= 2) as.integer(a[2]) else 2024

rawOf <- function(key) {
  f <- file.path(rootDir, "Input", "raw_hourly", paste0(key, ".csv"))
  d <- read.csv(f, stringsAsFactors = FALSE)
  d$prec <- suppressWarnings(as.numeric(d$prec))
  d$rhum <- suppressWarnings(as.numeric(d$rhum))
  d$lwet <- suppressWarnings(as.numeric(d$lwet))
  d$prec[is.na(d$prec) | d$prec > 1000] <- 0     # the suwon_2023 sentinel
  d$rhum[is.na(d$rhum)] <- 0
  d$lwet[is.na(d$lwet)] <- 0
  d
}

surrogate <- function(d, thr, use_rain) {
  as.numeric(d$rhum >= thr | (use_rain & d$prec > 0.1))
}

# --- which rule reproduces the sound sensors best? ---------------------
grid <- expand.grid(thr = seq(80, 95, by = 1), rain = c(TRUE, FALSE))
sound <- lapply(SOUND, rawOf); names(sound) <- SOUND
score <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  agr <- vapply(sound, function(d)
           mean(surrogate(d, grid$thr[i], grid$rain[i]) == d$lwet), numeric(1))
  bias <- vapply(sound, function(d)
           mean(surrogate(d, grid$thr[i], grid$rain[i])) - mean(d$lwet), numeric(1))
  data.frame(threshold = grid$thr[i], with_rain = grid$rain[i],
             agreement = mean(agr), worst_site = min(agr),
             mean_bias_in_wet_fraction = mean(bias))
}))
score <- score[order(-score$agreement), ]
cat("-- rules ranked by hourly agreement with the seven sound sensors --\n")
print(head(score, 8), digits = 3, row.names = FALSE)
best <- score[1, ]
cat(sprintf("\nchosen: RH >= %d%%%s  (agreement %.3f, worst site %.3f, wet-fraction bias %+.3f)\n",
            best$threshold, if (best$with_rain) " or raining" else "",
            best$agreement, best$worst_site, best$mean_bias_in_wet_fraction))

# --- build a weather file for the target with the estimated wetness ----
key <- paste(TARGET_SITE, TARGET_YEAR, sep = "_")
d   <- rawOf(key)
est <- surrogate(d, best$threshold, best$with_rain)
cat(sprintf("\n%s: sensor %.1f%% of hours wet, estimate %.1f%%\n",
            key, 100 * mean(d$lwet), 100 * mean(est)))

tmp <- d; tmp$lwet <- est
rawTmp <- file.path(rootDir, "Input", "raw_hourly", "_rhtmp.csv")
outTmp <- file.path("Input", paste0("hourly_", key, "_rh.csv"))
write.csv(tmp, rawTmp, row.names = FALSE)
src <- read.csv(rawTmp, stringsAsFactors = FALSE)
src <- repairWeather(src, verbose = FALSE)
ts  <- as.POSIXct(src$datetime, tz = "UTC")
prep <- data.frame(year = as.integer(format(ts, "%Y")),
                   mon  = as.integer(format(ts, "%m")),
                   day  = as.integer(format(ts, "%d")),
                   hour = as.integer(format(ts, "%H")),
                   temp = suppressWarnings(as.numeric(src$temp)),
                   lwet = suppressWarnings(as.numeric(src$lwet)))
prep$temp[is.na(prep$temp)] <- 0; prep$lwet[is.na(prep$lwet)] <- 0
write.csv(prep, file.path(rootDir, outTmp), row.names = FALSE)
unlink(rawTmp)

# --- run it, sensor record and estimate side by side -------------------
fit    <- readRDS(file.path(rootDir, "Output", "fit_2024.rds"))
shared <- fit$best$pars$shared
prepareAllWeather(rootDir, verbose = FALSE)

obs <- loadObservations(rootDir, TARGET_SITE, TARGET_YEAR)
th  <- max(obs$ratio[is.finite(obs$ratio)][1], 0.001)

runWith <- function(wf) {
  b <- buildSiteYear(rootDir, TARGET_SITE, TARGET_YEAR,
                     pars = c(shared, list(baserho = shared$baserho)),
                     use_read_dates = FALSE, weather_file = wf)
  suppressWarnings(runSiteYear(rootDir, TARGET_SITE, TARGET_YEAR,
                               pars = c(shared, list(theta = th)), built = b))
}
rSensor <- runWith(NULL)
rEst    <- runWith(outTmp)

show <- function(r, what, label) {
  x <- r[[what]]
  data.frame(source = label, dd = round(x$dd), date = as.character(x$date),
             observed = round(x$obs, 3), predicted = round(x$pred, 3))
}
cat("\n== resistant-strain frequency ==\n")
print(cbind(show(rSensor, "ratio", "sensor")[, -1],
            sensor = round(rSensor$ratio$pred, 3),
            estimate = round(rEst$ratio$pred, 3))[, c("dd","date","observed","sensor","estimate")],
      row.names = FALSE)
cat("\n== disease incidence ==\n")
print(cbind(show(rSensor, "inci", "sensor")[, -1],
            sensor = round(rSensor$inci$pred, 3),
            estimate = round(rEst$inci$pred, 3))[, c("dd","date","observed","sensor","estimate")],
      row.names = FALSE)

gof <- function(r) rbind(
  data.frame(series = "frequency", t(gofStats(r$ratio$obs, r$ratio$pred))),
  data.frame(series = "incidence", t(gofStats(r$inci$obs, r$inci$pred))))
bEst <- buildSiteYear(rootDir, TARGET_SITE, TARGET_YEAR,
                      pars = c(shared, list(baserho = shared$baserho)),
                      use_read_dates = FALSE, weather_file = outTmp)
cat(sprintf("\nsprays at %s dd; inoculation %d dd; season ends %d dd\n",
            paste(round(bEst$dd_spray), collapse = ", "),
            bEst$l_input$t_ai, bEst$l_input$t_end))
cat("\n-- with the sensor record --\n");   print(gof(rSensor), digits = 3, row.names = FALSE)
cat("\n-- with the estimate --\n");        print(gof(rEst),    digits = 3, row.names = FALSE)

# --- what starting frequency would the observations need? -------------
# With five applications from 18 days after inoculation, a field starting
# at theta = 0.001 should have had almost no disease. It had 0.98. The
# scan asks what initial frequency would reconcile the two.
cat("\n-- initial resistant frequency against the two endpoints --\n")
scan <- do.call(rbind, lapply(c(0.001, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8), function(t0) {
  b <- buildSiteYear(rootDir, TARGET_SITE, TARGET_YEAR,
                     pars = c(shared, list(baserho = shared$baserho)),
                     use_read_dates = FALSE, weather_file = outTmp)
  r <- suppressWarnings(runSiteYear(rootDir, TARGET_SITE, TARGET_YEAR,
                                    pars = c(shared, list(theta = t0)), built = b))
  data.frame(theta = t0, final_frequency = tail(r$m$freq, 1),
             final_incidence = tail(r$m$inci, 1))
}))
print(scan, digits = 3, row.names = FALSE)
cat(sprintf("observed at the last assessment: frequency %.3f, incidence %.3f\n",
            tail(rEst$ratio$obs[is.finite(rEst$ratio$obs)], 1),
            tail(rEst$inci$obs[is.finite(rEst$inci$obs)], 1)))

write.csv(data.frame(
  series = c(rep("frequency", nrow(rEst$ratio)), rep("incidence", nrow(rEst$inci))),
  dd = round(c(rEst$ratio$dd, rEst$inci$dd)),
  date = as.character(c(rEst$ratio$date, rEst$inci$date)),
  observed = c(rEst$ratio$obs, rEst$inci$obs),
  pred_sensor = c(rSensor$ratio$pred, rSensor$inci$pred),
  pred_estimate = c(rEst$ratio$pred, rEst$inci$pred)),
  file.path(rootDir, sprintf("Output/%s_%d_rh.csv", TARGET_SITE, TARGET_YEAR)), row.names = FALSE)

# --- figure ------------------------------------------------------------
png(file.path(rootDir, sprintf("Output/%s_%d_rh.png", TARGET_SITE, TARGET_YEAR)),
    width = 9, height = 4.6, units = "in", res = 220)
op <- par(mfrow = c(1, 2), mar = c(4.3, 4.5, 3.0, 0.8), mgp = c(2.5, 0.7, 0),
          las = 1, cex = 0.85)
sub <- sprintf("leaf wetness estimated as RH >= %d%%%s", best$threshold,
               if (best$with_rain) " or raining" else "")
pan <- function(what, o, ylab, main) {
  plot(NA, xlim = range(c(rSensor$m$t)), ylim = c(0, 1),
       xlab = "Degree-days from transplanting", ylab = ylab, main = main)
  mtext(sub, side = 3, line = 0.2, cex = 0.62, col = "grey40")
  abline(v = rSensor$l_input$t_ai, col = "grey88", lty = 3)
  lines(rSensor$m$t, rSensor$m[[what]], col = "grey55", lwd = 2, lty = 2)
  lines(rEst$m$t,    rEst$m[[what]],    col = "#1f6feb", lwd = 2.2)
  points(o$dd, o$obs, pch = 21, bg = "white", col = "black", cex = 1.3)
  legend("topleft", bty = "n", cex = 0.78,
         legend = c("observed", "sensor record", "estimated wetness"),
         pch = c(21, NA, NA), pt.bg = c("white", NA, NA),
         lty = c(NA, 2, 1), lwd = c(NA, 2, 2.2),
         col = c("black", "grey55", "#1f6feb"))
}
ttl <- paste0(toupper(substring(TARGET_SITE, 1, 1)), substring(TARGET_SITE, 2),
              " ", TARGET_YEAR)
pan("freq", rEst$ratio, "Frequency of the resistant strain", ttl)
pan("inci", rEst$inci,  "Disease incidence",                 ttl)
par(op); dev.off()
cat(sprintf("\nwritten: Output/%s_%d_rh.{csv,png} and %s\n", TARGET_SITE, TARGET_YEAR, outTmp))
