# header ####################################################
# 'resistance_allsites.R'

# Title: Every site-year with a resistant-strain frequency, paired
# Description: Runs the calibrated model on every site-year for which the
#   frequency of the resistant strain was assessed, pairs the final observed
#   frequency with the simulated one, and writes the paired set, the full
#   observation list and a scatter plot.

#   Rscript resistance_allsites.R

# R version: 4.2.1
# Script version: 1.0

# WHERE THE PAIR IS TAKEN
#   For the four site-years whose whole season is trusted (Suwon, Jeonju and
#   Busan 2024, Suwon 2025) the pair is also the last assessment, because
#   For every other site-year the model is run only as far as the date of the
#   HIGHEST observed frequency and the pair is taken there, so that the late
#   drops seen at several sites, which a model without mutation, migration or
#   a fitness penalty cannot produce, do not enter the comparison. Where the
#   maximum falls on the last assessment the two rules coincide, which is
#   the case at all four.

# WHAT IS LEFT OUT, AND WHY
#   jeonjuR and suwonR 2024 are the resistant-CULTIVAR plots. The growth
#   curve, the inoculated area and rho were all estimated on the susceptible
#   cultivar, so running this model on them would not test it. They are in
#   the workbook, marked, but not simulated.
#   Chuncheon 2023 has six assessments in the source workbook but no hourly
#   weather, so it cannot be run and is not in the observation list either.

# THETA, AND WHY TWO VARIANTS ARE REPORTED
#   theta is an initial condition, not a process parameter, and the model is
#   sensitive to it. Two rules are run. "manuscript" is what Sections 3.2 and
#   3.3 use: the value fitted jointly at the two calibration sites, the first
#   observed frequency everywhere else. "uniform" takes the first observed
#   frequency everywhere. They differ only at Suwon and Jeonju 2024, and they
#   differ a great deal at Jeonju, whose first observation is zero: floored at
#   0.001 it is fifty times below the fitted 0.0489. That is a property of the
#   data, not of the model, and both are reported rather than one chosen.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

fitFile <- file.path(rootDir, "Output", "fit_2024.rds")
if (!file.exists(fitFile)) stop("run calibrate_2024.R first")
shared <- readRDS(fitFile)$best$pars$shared

# Every site-year is now paired at its maximum observed frequency. The four
# that were calibrated or validated over the whole season reach their maximum
# at the last assessment anyway, so nothing about their pair changes; they are
# kept in this vector only to label the rule they fall under.
FULL_SEASON <- c("suwon_2024", "jeonju_2024", "busan_2024", "suwon_2025")

prepareAllWeather(rootDir)

obsFile <- file.path(rootDir, "Input", "obs_total_info.csv")
tab <- read.csv(obsFile, stringsAsFactors = FALSE)
have <- unique(tab[tab$valuename == "resistantRatio", c("year", "site")])
have <- have[order(have$year, have$site), ]

EXCLUDE <- c("jeonjuR", "suwonR")          # resistant-cultivar plots
fitted_theta <- readRDS(fitFile)$best$pars$theta

# --- the observation list is a FILE, not something this script derives.
# --- Input/resistant_ratio_observations.csv is the record as the project
# --- keeps it: each site-year runs to the assessment it is paired at, and
# --- suwonR 2024 is left out. Input/obs_total_info.csv stays the full raw
# --- record and is still what the model is driven from.
obsListFile <- file.path(rootDir, "Input", "resistant_ratio_observations.csv")
if (!file.exists(obsListFile)) stop("missing ", obsListFile)
allobs <- read.csv(obsListFile, stringsAsFactors = FALSE)

runOne <- function(site, year, rule, thetaRule) {
  key <- paste(site, year, sep = "_")
  o <- try(loadObservations(rootDir, site, year), silent = TRUE)
  if (inherits(o, "try-error")) return(conditionMessage(attr(o, "condition")))
  n <- min(length(o$ratio), length(o$sampling))
  obsv <- o$ratio[seq_len(n)]; dts <- o$sampling[seq_len(n)]
  j <- which.max(replace(obsv, !is.finite(obsv), -Inf))

  b <- try(buildSiteYear(rootDir, site, year,
                         pars = c(shared, list(baserho = shared$baserho)),
                         use_read_dates = FALSE), silent = TRUE)
  if (inherits(b, "try-error")) return(conditionMessage(attr(b, "condition")))

  dd_pair <- b$dd_sampling[j]
  b$l_input$t_end <- round(dd_pair)       # run only as far as the paired date

  th <- if (thetaRule == "manuscript" && key %in% names(fitted_theta))
          fitted_theta[[key]] else max(obsv[is.finite(obsv)][1], 0.001)
  r <- suppressWarnings(runSiteYear(rootDir, site, year,
                                    pars = c(shared, list(theta = th)), built = b))
  data.frame(site = site, year = year, site_year = key, rule = rule,
             assessments = n, paired_assessment = j,
             paired_date = as.character(dts[j]), degree_days = round(dd_pair),
             theta = th,
             theta_source = if (thetaRule == "manuscript" &&
                                key %in% names(fitted_theta))
                              "fitted in calibration" else "first observation",
             observed = obsv[j], simulated = r$m$freq[nrow(r$m)],
             residual = r$m$freq[nrow(r$m)] - obsv[j])
}

collect <- function(thetaRule) {
  out <- data.frame()
  for (i in seq_len(nrow(have))) {
    site <- have$site[i]; year <- have$year[i]
    key  <- paste(site, year, sep = "_")
    if (site %in% EXCLUDE) {
      if (thetaRule == "manuscript")
        cat(sprintf("%-16s not simulated: resistant-cultivar plot\n", key))
      next
    }
    rule <- if (key %in% FULL_SEASON) "maximum observed (= last)" else
            "maximum observed"
    r <- runOne(site, year, rule, thetaRule)
    if (is.character(r)) {
      if (thetaRule == "manuscript") cat(sprintf("%-16s not simulated: %s\n", key, r))
      next
    }
    out <- rbind(out, r)
    if (thetaRule == "manuscript")
      cat(sprintf("%-16s %-16s n=%d  pair #%d (%s)  theta %.4f (%s)  obs %.3f  sim %.3f\n",
                  key, rule, r$assessments, r$paired_assessment, r$paired_date,
                  r$theta, r$theta_source, r$observed, r$simulated))
  }
  out
}

paired  <- collect("manuscript")
paired2 <- collect("uniform")

# Does the pair agree with the observation list?
for (i in seq_len(nrow(paired))) {
  k <- allobs$site == paired$site[i] & allobs$year == paired$year[i] &
       allobs$assessment == paired$paired_assessment[i]
  if (!any(k)) {
    warning("assessment ", paired$paired_assessment[i], " of ", paired$site_year[i],
            " is not in ", basename(obsListFile)); next
  }
  if (!isTRUE(all.equal(as.numeric(allobs$observed_ratio[k])[1],
                        paired$observed[i], tolerance = 1e-4)))
    warning(paired$site_year[i], ": observation list has ",
            allobs$observed_ratio[k][1], ", the run paired ", paired$observed[i])
}
inList <- paste(allobs$site, allobs$year, sep = "_")
miss <- setdiff(paired$site_year, inList)
if (length(miss)) warning("paired but not in the observation list: ",
                          paste(miss, collapse = ", "))

g <- gofStats(paired$observed, paired$simulated)
lmfit <- lm(simulated ~ observed, data = paired)
cf <- summary(lmfit)$coefficients
bias <- mean(paired$simulated - paired$observed)
mae  <- mean(abs(paired$simulated - paired$observed))
# is the relationship distinguishable from the 1:1 line?
t_slope <- (cf["observed","Estimate"] - 1) / cf["observed","Std. Error"]
t_icept <- (cf["(Intercept)","Estimate"] - 0) / cf["(Intercept)","Std. Error"]
dfree   <- df.residual(lmfit)
p_slope <- 2 * pt(abs(t_slope), dfree, lower.tail = FALSE)
p_icept <- 2 * pt(abs(t_icept), dfree, lower.tail = FALSE)

cat("\n== all paired site-years ==\n")
cat(sprintf("  n = %d   R2 = %.3f   CCC = %.3f   RMSE = %.3f   MAE = %.3f   bias = %+.3f\n",
            g[["n"]], g[["R2"]], g[["CCC"]], g[["RMSE"]], mae, bias))
cat(sprintf("  slope = %.3f (SE %.3f, P = %.3f against 1)   intercept = %+.3f (SE %.3f, P = %.3f against 0)\n",
            cf["observed","Estimate"], cf["observed","Std. Error"], p_slope,
            cf["(Intercept)","Estimate"], cf["(Intercept)","Std. Error"], p_icept))

stats <- data.frame(
  statistic = c("n","R2","CCC","RMSE","MAE","mean bias","regression slope",
                "slope SE","P(slope = 1)","regression intercept","intercept SE",
                "P(intercept = 0)"),
  value = c(g[["n"]], g[["R2"]], g[["CCC"]], g[["RMSE"]], mae, bias,
            cf["observed","Estimate"], cf["observed","Std. Error"], p_slope,
            cf["(Intercept)","Estimate"], cf["(Intercept)","Std. Error"], p_icept))

g2 <- gofStats(paired2$observed, paired2$simulated)
cat(sprintf("\n  with the first observation as theta everywhere: n = %d   R2 = %.3f   CCC = %.3f   RMSE = %.3f\n",
            g2[["n"]], g2[["R2"]], g2[["CCC"]], g2[["RMSE"]]))
stats <- rbind(stats, data.frame(
  statistic = c("uniform theta: R2","uniform theta: CCC","uniform theta: RMSE"),
  value = c(g2[["R2"]], g2[["CCC"]], g2[["RMSE"]])))

write.csv(paired2, file.path(rootDir,"Output","resistance_allsites_paired_uniformTheta.csv"), row.names = FALSE)
write.csv(paired,  file.path(rootDir,"Output","resistance_allsites_paired.csv"), row.names = FALSE)
write.csv(allobs,  file.path(rootDir,"Output","resistance_allsites_observations.csv"), row.names = FALSE)
write.csv(stats,   file.path(rootDir,"Output","resistance_allsites_stats.csv"), row.names = FALSE)

# scatter ---------------------------------------------------------------
# One fill for every point: which of the two pairing rules a site-year
# followed is in the workbook, not on the figure.
png(file.path(rootDir,"Output","resistance_allsites_scatter.png"),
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
     xlab = "observed frequency of the resistant strain",
     ylab = "simulated frequency of the resistant strain",
     main = "Every site-year with a resistant-strain assessment")
abline(0, 1, lwd = 1.6)
# The least-squares line is not drawn: the slope and intercept are reported
# to the console and written to the stats CSV, and a line without them on
# the figure is only decoration. The 1:1 line is what the figure is about.
lpos <- ifelse(paired$observed > 0.55, 2, 4)
lpos[paired$site_year == "suwon_2024"] <- 1      # clear of busan_2024
text(paired$observed, paired$simulated, labels = paired$site_year,
     pos = lpos, offset = 0.65, cex = 0.66, col = "grey25")
legend("topleft", bty = "n", cex = 0.85, y.intersp = 1.15,
       legend = c(sprintf("n = %d", g[["n"]]),
                  sprintf("R2 = %.3f", g[["R2"]]),
                  sprintf("CCC = %.3f", g[["CCC"]]),
                  sprintf("RMSE = %.3f", g[["RMSE"]])))
legend(x = 0.02, y = 0.66, bty = "n", cex = 0.8, y.intersp = 1.2,
       legend = c(paste(yrs), "1:1"),
       pch    = c(ypch, NA),
       pt.bg  = c(rep("#1f6feb", length(yrs)), NA),
       pt.cex = 1.3,
       lty    = c(rep(NA, length(yrs)), 1),
       col    = c(rep("black", length(yrs)), "black"))
par(op); dev.off()
cat("\nwritten: Output/resistance_allsites_{paired,observations,stats}.csv and _scatter.png\n")
