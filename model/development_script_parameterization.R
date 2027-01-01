# header ####################################################
# 'development_script_parameterization.R'

# Title: Fitting the dose-response shape parameter (beta)
# Description: Sweeps beta, runs the model for one site-year and reports the
#   RMSE against the observed resistant frequencies.

# R version: 4.2.1
# Script version: 2.0

# FIX 2.0
#   [1] The model and the fungicide dynamics were mismatched. The script ran
#       odeModel_dev2(), the two-fungicide model, on an l_output built by the
#       single-fungicide getFungicideDynamics(), whose v_conc_low block is
#       commented out. v_conc_low came back NULL, alpha_low came back
#       zero-length, dLrdt came back zero-length and lsoda failed on a state
#       vector of the wrong size: the script could not run as handed over.
#       It now uses odeModel_dev_one(), the single-fungicide model, which is
#       what a pyraclostrobin-only fit calls for.
#   [2] daily_rho was written to the hard-coded l_input[[20]], which is
#       v_tSpray_low in the name vector, overwriting it. Now appended to the
#       first free slot, as runModelForSite() does.
#   [3] The inner sampling loop reused the counter 'i' of the beta loop.
#       Renamed to 'j' and 'k'.
#       The one-shot date conversion keyed on 'i == 1' moved out of the loop.
#   [4] Site, observations and thresholds were hard-coded Busan values mixed
#       with thresholds (2.5 / 1.0 / 0.21) that later runs no longer used.
#       They are arguments now, with the current values as defaults.
#   [5] thermal_risk is passed explicitly. See dateToDegreeDay.R.

# Usage:
#   rootDir <- getwd()
#   source(file.path(rootDir, "Scripts", "loadScripts.R"))
#   res <- fitBeta(rootDir, wthFile = "Input/hourly_busan_2023.csv",
#                  obs.freq = c(0.24, 0.792, 0.50, 0.857),
#                  obsDates = c("2023-07-25", "2023-08-01", "2023-08-06",
#                               "2023-08-16"))

# Script start #################################################

fitBeta <- function(rootDir,
                    wthFile,
                    obs.freq,
                    obsDates,
                    param = seq(0.01, 0.20, by = 0.005),
                    uprthshd = 2.4, dwnthshd = 0.8, baserho = 0.28,   # [4]
                    rho_shape = "logistic",
                    overrides = list()) {

  if (length(obs.freq) != length(obsDates)) {
    stop("fitBeta(): obs.freq and obsDates must be the same length.")
  }

  l_input  <- vector("list", 100)
  l_input[[1]] <- rootDir
  names(l_input)[1] <- "rootDir"
  l_input <- getUserInput_dev(l_input)

  for (nm in names(overrides)) l_input[[nm]] <- overrides[[nm]]

  thermal_risk <- thermalAnthrRisk(rootDir, wthFile,                   # [5]
                                   uprthshd = uprthshd, dwnthshd = dwnthshd,
                                   baserho = baserho, rho_shape = rho_shape)

  index <- min(which(is.na(names(l_input))))                           # [2]
  l_input[[index]] <- list(thermal_risk$relrho)
  names(l_input)[index] <- "daily_rho"

  # Dates to degree-days, once.                                        # [3]
  l_input$t_ai  <- dateToDegreeDay(l_input$t_ai,  "median", thermal_risk)
  l_input$t_end <- dateToDegreeDay(l_input$t_end, "max",    thermal_risk)

  sampling <- vapply(obsDates,
                     function(d) as.numeric(dateToDegreeDay(d, "max", thermal_risk)),
                     numeric(1))

  rmse <- NULL
  for (j in seq_along(param)) {                                        # [3]
    l_input$beta <- param[j]

    l_output <- vector("list", 100)
    l_output <- getFungicideDynamics(l_input, l_output, thermal_risk)

    m_out <- lsoda(l_input$v_initialValues, 0:l_input$t_end,
                   odeModel_dev_one,                                   # [1]
                   parms = NA, l_input = l_input, l_output = l_output)
    m_out <- as.data.frame(m_out)
    colnames(m_out) <- c("t", "A", "H", "Ls", "Is", "Lr", "Ir", "D")

    v_freq <- (m_out$Lr + m_out$Ir) /
              (m_out$Ls + m_out$Is + m_out$Lr + m_out$Ir)
    v_freq[is.na(v_freq)] <- 0
    v_freq <- round(v_freq, 3)

    sim.freq <- vapply(sampling, function(k) {                         # [3]
      idx <- min(max(round(k), 1L), length(v_freq))
      v_freq[idx]
    }, numeric(1))

    rmse <- rbind(rmse, c(l_input$beta,
                          round(sqrt(mean((obs.freq - sim.freq)^2)), 3),
                          obs.freq, sim.freq))
  }

  colnames(rmse) <- c("param", "rmse",
                      paste0("obs.", seq_along(obs.freq)),
                      paste0("sim.", seq_along(obs.freq)))
  rmse <- as.data.frame(rmse)
  rmse[order(rmse$rmse), ]
}
