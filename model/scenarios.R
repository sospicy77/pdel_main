# header ####################################################
# 'scenarios.R'

# Title: Dose and application-number scenarios on the calibrated model
# Description: Runs the calibrated model on Suwon 2024 with the dose and
#   the number of pyraclostrobin applications varied, and draws the four
#   panels of Fig. 8: the frequency of the resistant strain and disease
#   incidence, against degree-days, for each scenario.

#   Rscript scenarios.R [site year]          default: suwon 2024

# R version: 4.2.1
# Script version: 1.0

# The season's own schedule is the 1x, four-application reference. Doses
# are multiples of the 50 ug/mL that was applied; the eight-application
# schedule spreads eight sprays evenly between the first and the last of
# the four real spray dates, on the degree-day scale.

# Script start #################################################
suppressPackageStartupMessages({library(deSolve); library(dplyr)})

rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

a <- commandArgs(trailingOnly = TRUE)
site <- if (length(a) >= 1) a[1] else "suwon"
year <- if (length(a) >= 2) as.integer(a[2]) else 2024
key  <- paste(site, year, sep = "_")

fit    <- readRDS(file.path(rootDir, "Output", "fit_2024.rds"))
shared <- fit$best$pars$shared
theta  <- if (key %in% names(fit$best$pars$theta)) fit$best$pars$theta[[key]] else 0.01

prepareAllWeather(rootDir)
built <- buildSiteYear(rootDir, site, year,
                       pars = c(shared, list(baserho = shared$baserho)))
dd_spray <- built$dd_spray
cat(sprintf("%s: theta %.4f, sprays at %s dd, season ends %d dd\n",
            key, theta, paste(round(dd_spray), collapse = ", "),
            built$l_input$t_end))

# Recompute the fungicide series for an arbitrary schedule and dose, on the
# same degree-day grid the model integrates over.
concSeries <- function(l_input, dd_at, dose) {
  t_end <- l_input$t_end
  v <- rep(0, t_end + 1)                       # index 1 is t = 0
  if (length(dd_at) && dose > 0) {
    nu <- log(2) / l_input$halfLife
    for (s in dd_at) {
      s <- round(s)
      if (s > t_end) next
      tt <- 0:(t_end - s)
      v[s + 1 + tt] <- v[s + 1 + tt] + dose * exp(-nu * tt)
    }
  }
  v
}

runScenario <- function(dd_at, dose) {
  b <- built
  b$l_input$theta <- theta
  l_output <- list(v_conc = concSeries(b$l_input, dd_at, dose))
  y0 <- c(b$l_input$v_initialValues, 0)       # Cs, the eighth state
  m <- as.data.frame(lsoda(y0, 0:b$l_input$t_end, odeModel_fit, parms = NA,
                           l_input = b$l_input, l_output = l_output))
  colnames(m) <- c("t", "A", "H", "Ls", "Is", "Lr", "Ir", "D", "Cs")
  lesion <- m$Ls + m$Is + m$Lr + m$Ir
  m$freq <- ifelse(lesion > 0, (m$Lr + m$Ir) / lesion, NA_real_)  # NA before t_ai
  m$inci <- incidenceFromCumArea(m$Cs, shared$kappa, shape = shared$shape)
  m$conc <- l_output$v_conc[seq_len(nrow(m))]
  m
}

DOSE <- 50                                    # ug/mL, the applied rate
doses <- c(0, 0.5, 1, 2, 4)
eight <- seq(min(dd_spray), max(dd_spray), length.out = 8)
counts <- list("0"                 = numeric(0),
               "2 (early-middle)"  = dd_spray[c(1, 3)],
               "2 (middle-late)"   = dd_spray[c(2, 4)],
               "4 (as applied)"    = dd_spray,
               "8"                 = eight)

resDose  <- lapply(doses,  function(d) runScenario(dd_spray, DOSE * d))
resCount <- lapply(counts, function(s) runScenario(s, DOSE))
names(resDose) <- sprintf("%g x (%g ug/mL)", doses, DOSE * doses)

# Incidence saturates in every scenario at this site, so the degree-day at
# which half the fruit is diseased is reported with the endpoint: that is
# where the scenarios actually differ.
endOf <- function(m) {
  j <- which(m$inci >= 0.5)[1]
  c(freq = tail(m$freq, 1), inci = tail(m$inci, 1),
    dd_to_half = if (is.na(j)) NA_real_ else m$t[j])
}
tabD <- data.frame(scenario = names(resDose),
                   dose_ug_mL = DOSE * doses,
                   t(vapply(resDose, endOf, numeric(3))))
tabC <- data.frame(scenario = names(counts),
                   applications = vapply(counts, length, integer(1)),
                   t(vapply(resCount, endOf, numeric(3))))
rownames(tabD) <- rownames(tabC) <- NULL

cat("\n-- dose --\n"); print(tabD, digits = 3, row.names = FALSE)
cat("\n-- number of applications --\n"); print(tabC, digits = 3, row.names = FALSE)

write.csv(tabD, file.path(rootDir,"Output",sprintf("scenarios_%s_dose.csv", key)),
          row.names = FALSE)
write.csv(tabC, file.path(rootDir,"Output",sprintf("scenarios_%s_count.csv", key)),
          row.names = FALSE)

# The same scenarios from a low starting frequency. The calibrated theta
# for this site, 0.156, is already high enough that selection runs into
# its ceiling; 0.01 shows the same comparison with room to move.
theta_hi <- theta
theta <- 0.01
lowD <- lapply(doses,  function(d) runScenario(dd_spray, DOSE * d))
lowC <- lapply(counts, function(s) runScenario(s, DOSE))
low  <- rbind(
  data.frame(set = "dose", scenario = names(resDose),
             t(vapply(lowD, endOf, numeric(3)))),
  data.frame(set = "applications", scenario = names(counts),
             t(vapply(lowC, endOf, numeric(3)))))
rownames(low) <- NULL
cat("\n-- the same scenarios from theta = 0.01 --\n")
print(low, digits = 3, row.names = FALSE)
write.csv(low, file.path(rootDir,"Output",sprintf("scenarios_%s_theta0.01.csv", key)),
          row.names = FALSE)
theta <- theta_hi

# Fig. 8 ---------------------------------------------------------------
drawFig <- function(resDose, resCount, file, sub) {
  png(file, width = 7.5, height = 7.0, units = "in", res = 220)
  op <- par(mfrow = c(2, 2), mar = c(4.2, 4.4, 2.6, 0.8),
            mgp = c(2.5, 0.7, 0), las = 1, cex = 0.82)
  colD <- c("grey35", "#74add1", "#1f6feb", "#d1561b", "#7b1fa2")
  colC <- c("grey35", "#74add1", "#66bd63", "#1f6feb", "#d1561b")

  panel <- function(res, cols, what, ylab, main, leg, legpos) {
    plot(NA, xlim = c(built$l_input$t_ai, built$l_input$t_end), ylim = c(0, 1),
         xlab = "Degree-days from transplanting", ylab = ylab, main = main)
    mtext(sub, side = 3, line = 0.2, cex = 0.62, col = "grey40")
    abline(v = dd_spray, col = "grey85", lty = 3)
    for (i in seq_along(res)) lines(res[[i]]$t, res[[i]][[what]],
                                    col = cols[i], lwd = 2)
    legend(legpos, legend = leg, col = cols, lwd = 2, bty = "n", cex = 0.78)
  }
  panel(resDose,  colD, "freq", "Frequency of the resistant strain",
        "Dose", names(resDose), "topleft")
  panel(resCount, colC, "freq", "Frequency of the resistant strain",
        "Number of applications", names(counts), "topleft")
  panel(resDose,  colD, "inci", "Disease incidence", "Dose",
        names(resDose), "bottomright")
  panel(resCount, colC, "inci", "Disease incidence", "Number of applications",
        names(counts), "bottomright")
  par(op); dev.off()
}

names(lowD) <- names(resDose)
drawFig(resDose, resCount,
        file.path(rootDir, "Output", sprintf("scenarios_%s.png", key)),
        sprintf("initial resistant frequency %.3f, as calibrated", theta))
drawFig(lowD, lowC,
        file.path(rootDir, "Output", sprintf("scenarios_%s_theta0.01.png", key)),
        "initial resistant frequency 0.01")

cat(sprintf("\nwritten: Output/scenarios_%s.png, _theta0.01.png and three CSVs\n", key))
