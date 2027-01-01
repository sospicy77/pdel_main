# header ####################################################
# 'odeModel_dev2.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Description: ODEs for TWO fungicides applied together: a high-risk product
#   the resistant strain escapes, and a low-risk product that acts on both
#   strains. The resistant strain therefore carries alpha_low, and the
#   sensitive strain carries whichever of the two reduces infection
#   efficiency more.
#   This is NOT the single-fungicide model: for that use odeModel_dev_one().

# R version: 4.2.1
# Script version: 3.0

# Pair with: getFungicideDynamics2()  (v_conc AND v_conc_low)
#   Pairing this model with the single-fungicide getFungicideDynamics() leaves
#   v_conc_low NULL, which made alpha_low zero-length, made dLrdt zero-length,
#   and made lsoda fail on a state vector of the wrong size. The guard below
#   now says so in plain words instead.

# Script start #################################################
odeModel_dev2 = function(t, y, parms, l_input, l_output) {

  if (is.null(l_output$v_conc_low)) {
    stop("odeModel_dev2() needs v_conc_low: build l_output with ",
         "getFungicideDynamics2(), or switch to odeModel_dev_one() for a ",
         "single fungicide.")
  }

  A <- y[1]; H <- y[2]
  Ls <- y[3]; Is <- y[4]
  Lr <- y[5]; Ir <- y[6]
  D  <- y[7]

  tL <- l_input$tL; tI <- l_input$tI
  theta <- l_input$theta
  area_ai <- l_input$area_ai

  rho <- rhoAt(t, l_input$daily_rho, l_input$t_ai)
  F   <- inoculumAt(t, l_input$F0, l_input$lambda, l_input$t_ai)

  alpha      <- alphaAt(t, l_output$v_conc,     l_input$alphaMax, l_input$beta)
  alpha_low  <- alphaAt(t, l_output$v_conc_low, l_input$alphaMax, l_input$beta)
  alpha_high <- min(alpha, alpha_low)

  growth <- fruitGrowthAt(t, l_input)

  dAdt  <- growth

  dHdt  <- growth - alpha_high * rho * Is * (H / A) -
           alpha_low * rho * Ir * (H / A)

  dLsdt <- alpha_high * rho * Is * (H / A) +
           alpha_high * rho * (1 - theta) * F * (H / A) - (1 / tL) * Ls

  dIsdt <- (1 / tL) * Ls + area_ai * (1 - theta) * F - (1 / tI) * Is

  dLrdt <- alpha_low * rho * Ir * (H / A) +
           alpha_low * rho * theta * F * (H / A) - (1 / tL) * Lr

  dIrdt <- (1 / tL) * Lr + area_ai * theta * F - (1 / tI) * Ir

  dDdt  <- (1 / tI) * Is + (1 / tI) * Ir

  return(list(c(dAdt, dHdt, dLsdt, dIsdt, dLrdt, dIrdt, dDdt)))
}
