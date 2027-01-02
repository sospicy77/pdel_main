# header ####################################################
# 'incidence_allsites.R'

# Title: Every site-year with a disease incidence assessment, paired
# Description: Runs the calibrated model on every site-year for which
#   disease incidence was assessed, pairs the final observed incidence with
#   the simulated one, and writes the paired set, the observation list and a
#   scatter plot. The companion of resistance_allsites.R.

#   Rscript incidence_allsites.R

# R version: 4.2.1
# Script version: 1.0

# WHERE THE PAIR IS TAKEN
#   For the four site-years whose whole season is trusted (Suwon, Jeonju and
#   Busan 2024, Suwon 2025) that date is the last assessment. For every other
#   site-year the pair is taken on the DATE THE RESISTANT-STRAIN PAIR WAS
#   TAKEN ON, read from Output/resistance_allsites_paired.csv, so that the
#   two scatters describe the same moment of the same season. That date is
#   the one of the highest observed frequency, which is not in general the
#   date of the highest observed incidence: at Chuncheon 2024 it is three
#   weeks earlier. Run resistance_allsites.R first.

# WHAT IS LEFT OUT, AND WHY
#   cheongyangR, jeonjuR and suwonR 2024 are the resistant-CULTIVAR plots.
#   The growth curve, the inoculated area, rho and the incidence link were
#   all estimated on the susceptible cultivar, so the model does not apply
#   to them. They are in the observation list, not in the pairs.
#   No incidence was assessed in 2023.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

fitFile <- file.path(rootDir, "Output", "fit_2024.rds")
if (!file.exists(fitFile)) stop("run calibrate_2024.R first")
shared       <- readRDS(fitFile)$best$pars$shared
fitted_theta <- readRDS(fitFile)$best$pars$theta

FULL_SEASON <- c("suwon_2024", "jeonju_2024", "busan_2024", "suwon_2025")
EXCLUDE     <- c("cheongyangR", "jeonjuR", "suwonR")   # resistant cultivar

ratioFile <- file.path(rootDir, "Output", "resistance_allsites_paired.csv")
if (!file.exists(ratioFile)) stop("run resistance_allsites.R first: ", ratioFile)
ratioPair <- read.csv(ratioFile, stringsAsFactors = FALSE)
ratioDate <- setNames(ratioPair$paired_date, ratioPair$site_year)

prepareAllWeather(rootDir)

tab  <- read.csv(file.path(rootDir, "Input", "obs_total_info.csv"),
                 stringsAsFactors = FALSE)
have <- unique(tab[tab$valuename == "diseaseIncidence", c("year", "site")])
have <- have[order(have$year, have$site), ]
num  <- function(x) as.numeric(sub("^num", "", x))

pick <- function(site, year, what) {
  r <- tab[tab$valuename == what & tab$site == site & tab$year == year, ]
  r[order(num(r$num)), "value"]
}

# Which assessment is the pair taken at? The one falling on the
# resistant-strain pairing date, for every site-year alike.
pairIndex <- function(key, obsv, dts) {
  d <- ratioDate[[key]]
  if (is.null(d) || is.na(d))
    stop(key, " has no resistant-strain pair to synchronise with")
  j <- which(as.character(dts) == d & is.finite(obsv))
  if (!length(j))
    stop(key, ": no incidence assessment on ", d,
         ", the date the resistant-strain pair was taken on")
  max(j)
}

runOne <- function(site, year, rule) {
  key <- paste(site, year, sep = "_")
  o <- try(loadObservations(rootDir, site, year), silent = TRUE)
  if (inherits(o, "try-error")) return(conditionMessage(attr(o, "condition")))
  dts  <- if (is.null(o$read)) o$sampling else o$read
  n    <- min(length(o$inci), length(dts))
  obsv <- o$inci[seq_len(n)]; dts <- dts[seq_len(n)]

  j <- pairIndex(key, obsv, dts)

  # real reading dates where they can be used; Chuncheon 2024's last one
  # falls past the end of its own weather record, so fall back there
  b <- try(buildSiteYear(rootDir, site, year,
                         pars = c(shared, list(baserho = shared$baserho))),
           silent = TRUE)
  read_dates <- TRUE
  if (inherits(b, "try-error")) {
    read_dates <- FALSE
    b <- try(buildSiteYear(rootDir, site, year,
                           pars = c(shared, list(baserho = shared$baserho)),
                           use_read_dates = FALSE), silent = TRUE)
    if (inherits(b, "try-error")) return(conditionMessage(attr(b, "condition")))
    # dd_read now holds the sampling dates, so label the pair with those
    dts <- o$sampling[seq_len(n)]
  }

  dd_pair <- b$dd_read[j]
  b$l_input$t_end <- round(dd_pair)          # run only as far as the pair

  rr <- as.numeric(pick(site, year, "resistantRatio"))
  th <- if (key %in% names(fitted_theta)) fitted_theta[[key]] else
        if (length(rr) && is.finite(rr[1])) max(rr[1], 0.001) else 0.001
  r <- suppressWarnings(runSiteYear(rootDir, site, year,
                                    pars = c(shared, list(theta = th)), built = b))

  data.frame(site = site, year = year, site_year = key, rule = rule,
             assessments = n, paired_assessment = j,
             paired_date = as.character(dts[j]), degree_days = round(dd_pair),
             reading_dates = if (read_dates) "as recorded" else "sampling dates used",
             theta = th, observed = obsv[j], simulated = r$m$inci[nrow(r$m)],
             residual = r$m$inci[nrow(r$m)] - obsv[j])
}

paired <- data.frame(); allobs <- data.frame()

for (i in seq_len(nrow(have))) {
  site <- have$site[i]; year <- have$year[i]
  key  <- paste(site, year, sep = "_")
  inc  <- as.numeric(pick(site, year, "diseaseIncidence"))
  rd   <- pick(site, year, "readDate")
  if (!length(rd)) rd <- pick(site, year, "samplingDate")
  dts  <- if (length(rd) >= length(inc)) rd[seq_len(length(inc))] else
          c(rd, rep(NA, length(inc) - length(rd)))

  rule <- if (key %in% FULL_SEASON)
            "resistant-strain pairing date (= last)" else
            "resistant-strain pairing date"
  keep <- if (site %in% EXCLUDE) max(which(is.finite(inc))) else
          tryCatch(pairIndex(key, inc, dts), error = function(e) NA_integer_)
  if (is.na(keep)) keep <- max(which(is.finite(inc)))

  # the observation list stops at the assessment the site-year is paired at
  allobs <- rbind(allobs, data.frame(
    site = site, year = year, assessment = seq_len(keep),
    date = dts[seq_len(keep)], observed_incidence = inc[seq_len(keep)]))

  if (site %in% EXCLUDE) {
    cat(sprintf("%-18s not simulated: resistant-cultivar plot\n", key)); next
  }
  r <- runOne(site, year, rule)
  if (is.character(r)) { cat(sprintf("%-18s not simulated: %s\n", key, r)); next }
  paired <- rbind(paired, r)
  cat(sprintf("%-18s %-16s n=%d  pair #%d (%s, %d dd)  obs %.3f  sim %.3f\n",
              key, rule, r$assessments, r$paired_assessment, r$paired_date,
              r$degree_days, r$observed, r$simulated))
}

g <- gofStats(paired$observed, paired$simulated)
cat(sprintf("\n== all paired site-years ==\n  n = %d   R2 = %.3f   CCC = %.3f   RMSE = %.3f\n",
            g[["n"]], g[["R2"]], g[["CCC"]], g[["RMSE"]]))

# Cheongyang and Chuncheon 2024 report leaf wetness for 8 % and 5 % of
# hours against 28-36 % everywhere else. Infection risk accrues only in wet
# hours, so their epidemics barely start and the two points sit on the
# floor. The set without them is reported beside the whole set.
WET_SUSPECT <- c("cheongyang_2024", "chuncheon_2024")
sub <- paired[!paired$site_year %in% WET_SUSPECT, ]
gs  <- gofStats(sub$observed, sub$simulated)
cat(sprintf("  without Cheongyang and Chuncheon: n = %d   R2 = %.3f   CCC = %.3f   RMSE = %.3f\n",
            gs[["n"]], gs[["R2"]], gs[["CCC"]], gs[["RMSE"]]))

stats <- data.frame(
  statistic = c("n","R2","CCC","RMSE",
                "n (without Cheongyang and Chuncheon)",
                "R2 (without Cheongyang and Chuncheon)",
                "CCC (without Cheongyang and Chuncheon)",
                "RMSE (without Cheongyang and Chuncheon)"),
  value = c(g[["n"]], g[["R2"]], g[["CCC"]], g[["RMSE"]],
            gs[["n"]], gs[["R2"]], gs[["CCC"]], gs[["RMSE"]]))

write.csv(paired, file.path(rootDir,"Output","incidence_allsites_paired.csv"), row.names = FALSE)
write.csv(allobs, file.path(rootDir,"Output","incidence_allsites_observations.csv"), row.names = FALSE)
write.csv(stats,  file.path(rootDir,"Output","incidence_allsites_stats.csv"), row.names = FALSE)

# scatter ---------------------------------------------------------------
# One fill for every point: which pairing rule a site-year followed is in
# the workbook, not on the figure.
png(file.path(rootDir,"Output","incidence_allsites_scatter.png"),
    width = 6.8, height = 6.8, units = "in", res = 220)
op <- par(mar = c(4.4, 4.6, 2.6, 1.2), mgp = c(2.6, 0.7, 0), las = 1)
# One symbol per year, fixed, so the two scatters can be read side by side:
# 2023 a circle, 2024 a square, 2025 a triangle, whichever years a figure
# happens to hold.
YEAR_PCH <- c("2023" = 21, "2024" = 22, "2025" = 24)
yrs  <- sort(unique(paired$year))
pchs <- unname(YEAR_PCH[as.character(paired$year)])
ypch <- unname(YEAR_PCH[as.character(yrs)])
plot(paired$observed, paired$simulated, xlim = c(0,1.02), ylim = c(0,1.02),
     pch = pchs, bg = "#1f6feb", col = "black", cex = 1.7,
     xlab = "observed disease incidence",
     ylab = "simulated disease incidence",
     main = "Every site-year with an incidence assessment")
abline(0, 1, lwd = 1.6)
# Four of the six points sit on top of one another in the top-right
# corner, so those are labelled on a leader line instead of beside the mark.
cl <- paired$observed > 0.85 & paired$simulated > 0.85
if (any(!cl))
  text(paired$observed[!cl], paired$simulated[!cl],
       labels = paired$site_year[!cl],
       pos = ifelse(paired$observed[!cl] > 0.55, 2, 4),
       offset = 0.65, cex = 0.66, col = "grey25")
if (any(cl)) {
  k  <- which(cl)[order(-paired$simulated[cl])]
  ly <- 1.00 - seq_along(k) * 0.052
  segments(0.795, ly, paired$observed[k], paired$simulated[k],
           col = "grey65", lwd = 0.8)
  text(0.785, ly, labels = paired$site_year[k], adj = c(1, 0.5),
       cex = 0.66, col = "grey25")
}
legend("topleft", bty = "n", cex = 0.85, y.intersp = 1.15,
       legend = c(sprintf("n = %d", g[["n"]]),
                  sprintf("R2 = %.3f", g[["R2"]]),
                  sprintf("CCC = %.3f", g[["CCC"]]),
                  sprintf("RMSE = %.3f", g[["RMSE"]]),
                  "",
                  "without Cheongyang and Chuncheon,",
                  "whose leaf wetness record is suspect:",
                  sprintf("n = %d, R2 = %.3f, CCC = %.3f, RMSE = %.3f",
                          gs[["n"]], gs[["R2"]], gs[["CCC"]], gs[["RMSE"]])))
legend(x = 0.02, y = 0.55, bty = "n", cex = 0.8, y.intersp = 1.2,
       legend = c(paste(yrs), "1:1"),
       pch    = c(ypch, NA),
       pt.bg  = c(rep("#1f6feb", length(yrs)), NA),
       pt.cex = 1.3,
       lty    = c(rep(NA, length(yrs)), 1),
       col    = c(rep("black", length(yrs)), "black"))
par(op); dev.off()
cat("\nwritten: Output/incidence_allsites_{paired,observations,stats}.csv and _scatter.png\n")
