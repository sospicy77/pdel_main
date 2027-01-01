# header ####################################################
# 'odeModel_dev_no_resistant_strain.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Description: ODEs for a sensitive population only, as a reference run
#   against odeModel_dev_one(). theta plays no part here.

# R version: 4.2.1
# Script version: 3.0

# Pair with: getFungicideDynamics()  (v_conc only)
# NOTE: this variant returns FIVE derivatives, for the five state variables
#   A, H, Ls, Is, D. Call lsoda with a five-element initial vector, e.g.
#   l_input$v_initialValues[c(1, 2, 3, 4, 7)]; the seven-element vector used
#   for the other two models does not fit it.
#   It also used to read daily_rho at [t+1] while the others read [t], one
#   degree-day apart, so the runs were not comparable. Fixed in
#   odeModelHelpers.R.

# Script start #################################################
odeModel_dev_no_resistant_strain = function(t, y, parms, l_input, l_output) {

  A <- y[1]; H <- y[2]
  Ls <- y[3]; Is <- y[4]
  D  <- y[5]

  tL <- l_input$tL; tI <- l_input$tI
  area_ai <- l_input$area_ai

  rho   <- rhoAt(t, l_input$daily_rho, l_input$t_ai)
  F     <- inoculumAt(t, l_input$F0, l_input$lambda, l_input$t_ai)
  alpha <- alphaAt(t, l_output$v_conc, l_input$alphaMax, l_input$beta)

  growth <- fruitGrowthAt(t, l_input)

  dAdt  <- growth
  dHdt  <- growth - alpha * rho * Is * (H / A)
  dLsdt <- alpha * rho * Is * (H / A) + alpha * rho * F * (H / A) - (1 / tL) * Ls
  dIsdt <- (1 / tL) * Ls + area_ai * F - (1 / tI) * Is
  dDdt  <- (1 / tI) * Is

  return(list(c(dAdt, dHdt, dLsdt, dIsdt, dDdt)))
}
