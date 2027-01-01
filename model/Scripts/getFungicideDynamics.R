# header ####################################################
# 'getFungicideDynamics.R'

# Title: -
# Author: Peter Hobbelen, Wageningen Bioveterinary Research
#         Kwang-Hyung Kim, Seoul National University

# Description: Fungicide concentration (ppm) on the pepper fruit surface over
#   a growing season, for a user defined spray programme. dC/dt = -nu*C.

# R version: 4.2.1
# Script version: 2.0

# FIX 2.0
#   [1] thermal_risk is passed through to dateToDegreeDay() instead of being
#       left to a global lookup. Without it the spray dates of one site could
#       be converted against another site's weather. See dateToDegreeDay.R.
#   [2] A spray falling after t_end used to be dropped in silence, so a wrong
#       date in the spray programme left no trace. It now warns.
#   [3] The single-fungicide and two-fungicide versions share one core, so
#       they cannot drift apart. getFungicideDynamics() fills v_conc only;
#       getFungicideDynamics2() also fills v_conc_low, which odeModel_dev2()
#       requires. Pairing dev2 with the single version yields a NULL
#       v_conc_low and an lsoda failure, which is how the parameterisation
#       script used to break.

# Input:
#   l_input, l_output, thermal_risk
# Output:
#   l_output, with v_conc (and v_conc_low for the '2' variant)

# Script start #################################################

# Concentration over time for one spray programme.
sprayConcentration <- function(v_tSpray, v_dose, t_end, halfLife, thermal_risk,
                               label = "fungicide") {

  if (is.null(v_tSpray) || length(v_tSpray) == 0) {
    return(rep(0, length(0:t_end)))
  }
  if (length(v_dose) < length(v_tSpray)) {
    stop("getFungicideDynamics(): fewer doses than spray dates for ", label, ".")
  }

  for (i in seq_along(v_tSpray)) {
    v_tSpray[i] <- dateToDegreeDay(v_tSpray[i], "median", thermal_risk)   # [1]
  }
  v_tSpray <- as.numeric(v_tSpray)

  nu <- -log(0.5) / halfLife

  m_conc <- array(0, dim = c(length(v_tSpray), length(0:t_end)))
  for (i in seq_along(v_tSpray)) {
    if (v_tSpray[i] <= t_end) {
      m_conc[i, (v_tSpray[i] + 1):(t_end + 1)] <-
        v_dose[i] * exp(-nu * (0:(t_end - v_tSpray[i])))
    } else {
      warning("getFungicideDynamics(): ", label, " spray ", i,    # [2]
              " falls at ", v_tSpray[i], " degree-days, after t_end (",
              t_end, "); it contributes nothing. Check the spray dates.")
    }
  }

  colSums(m_conc)
}

getFungicideDynamics <- function(l_input, l_output, thermal_risk) {

  v_conc <- sprayConcentration(l_input$v_tSpray, l_input$v_dose,
                               l_input$t_end, l_input$halfLife, thermal_risk,
                               label = "high-risk")
  l_output[[1]] <- v_conc
  names(l_output)[1] <- "v_conc"

  return(l_output)
}

# Two fungicides. Required by odeModel_dev2(), which reads v_conc_low.
getFungicideDynamics2 <- function(l_input, l_output, thermal_risk) {

  l_output <- getFungicideDynamics(l_input, l_output, thermal_risk)

  v_conc_low <- sprayConcentration(l_input$v_tSpray_low, l_input$v_dose_low,
                                   l_input$t_end, l_input$halfLife,
                                   thermal_risk, label = "low-risk")
  l_output[[2]] <- v_conc_low
  names(l_output)[2] <- "v_conc_low"

  return(l_output)
}
