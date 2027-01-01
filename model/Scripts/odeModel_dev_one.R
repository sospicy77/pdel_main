# header ####################################################
# 'odeModel_dev_one.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Description: ODEs for ONE fungicide. The sensitive strain loses infection
#   efficiency in proportion to the concentration; the resistant strain is
#   unaffected, the G143A mutation being qualitative. This is the variant the
#   current site runs use (runModelForSite.R).

# R version: 4.2.1
# Script version: 3.0

# Pair with: getFungicideDynamics()  (v_conc only)
# See odeModelHelpers.R for the indexing and growth-curve fixes.

# Script start #################################################
odeModel_dev_one = function(t, y, parms, l_input, l_output) {

  A <- y[1]; H <- y[2]
  Ls <- y[3]; Is <- y[4]
  Lr <- y[5]; Ir <- y[6]
  D  <- y[7]

  tL <- l_input$tL; tI <- l_input$tI
  theta <- l_input$theta
  area_ai <- l_input$area_ai

  rho   <- rhoAt(t, l_input$daily_rho, l_input$t_ai)
  F     <- inoculumAt(t, l_input$F0, l_input$lambda, l_input$t_ai)
  alpha <- alphaAt(t, l_output$v_conc, l_input$alphaMax, l_input$beta)

  growth <- fruitGrowthAt(t, l_input)

  dAdt  <- growth

  dHdt  <- growth - alpha * rho * Is * (H / A) - rho * Ir * (H / A)

  dLsdt <- alpha * rho * Is * (H / A) +
           alpha * rho * (1 - theta) * F * (H / A) - (1 / tL) * Ls

  dIsdt <- (1 / tL) * Ls + area_ai * (1 - theta) * F - (1 / tI) * Is

  dLrdt <- rho * Ir * (H / A) + rho * theta * F * (H / A) - (1 / tL) * Lr

  dIrdt <- (1 / tL) * Lr + area_ai * theta * F - (1 / tI) * Ir

  dDdt  <- (1 / tI) * Is + (1 / tI) * Ir

  return(list(c(dAdt, dHdt, dLsdt, dIsdt, dLrdt, dIrdt, dDdt)))
}
