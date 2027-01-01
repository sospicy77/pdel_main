# header ####################################################
# 'odeModel_fit.R'

# Title: ODEs for the jointly fitted model
# Description: odeModel_dev_one() with one state variable added: Cs, the
#   cumulative symptomatic fruit area, which the incidence module needs.

# R version: 4.2.1
# Script version: 1.0

# WHAT IS NEW, AND WHY
#   The seven-state model carries only the STANDING lesion area. Area leaves
#   Is and Ir into D when the infectious period ends, so any quantity built
#   from the standing area can fall. Observed incidence cannot fall: a fruit
#   scored as diseased stays diseased for the rest of the season.
#
#   Cs accumulates the rate at which latent area becomes visible and never
#   decreases:
#       dCs/dt = (Ls + Lr)/tL + area_ai * F
#   The two terms are exactly those that enter Is and Ir, so Cs is the
#   integral of the symptom-appearance flux and nothing is counted twice. The
#   latent period enters it for free, which is what puts the lag between
#   infection and a fruit being scored.
#
#   Everything else is odeModel_dev_one() unchanged, so a run with the same
#   parameters gives the same A, H, Ls, Is, Lr, Ir and D as before; Cs is
#   carried alongside and changes nothing upstream of it.
#
#   One optional term is added: l_input$fitnessCost, the proportional penalty
#   the G143A mutation carries in the absence of fungicide. The resistant
#   strain infects at (1 - fitnessCost) * rho. It defaults to 0, which is
#   exactly the behaviour of odeModel_dev_one(), so it changes nothing unless
#   a calibration asks for it. It exists because without a cost the resistant
#   strain can only ever gain ground, and a field series that plateaus below
#   100 % has nothing else in this model to explain it.
#
# Pair with: getFungicideDynamics() (v_conc only) and an eight-element
#   initial vector, Cs starting at 0.

# Script start #################################################
odeModel_fit = function(t, y, parms, l_input, l_output) {

  A  <- y[1]; H  <- y[2]
  Ls <- y[3]; Is <- y[4]
  Lr <- y[5]; Ir <- y[6]
  D  <- y[7]; Cs <- y[8]

  tL <- l_input$tL; tI <- l_input$tI
  theta <- l_input$theta
  area_ai <- l_input$area_ai
  cost <- if (is.null(l_input$fitnessCost)) 0 else l_input$fitnessCost
  rho_r_mult <- 1 - cost

  rho   <- rhoAt(t, l_input$daily_rho, l_input$t_ai)
  F     <- inoculumAt(t, l_input$F0, l_input$lambda, l_input$t_ai)
  alpha <- alphaAt(t, l_output$v_conc, l_input$alphaMax, l_input$beta)

  growth <- fruitGrowthAt(t, l_input)

  dAdt  <- growth

  dHdt  <- growth - alpha * rho * Is * (H / A) - rho_r_mult * rho * Ir * (H / A)

  dLsdt <- alpha * rho * Is * (H / A) +
           alpha * rho * (1 - theta) * F * (H / A) - (1 / tL) * Ls

  dIsdt <- (1 / tL) * Ls + area_ai * (1 - theta) * F - (1 / tI) * Is

  dLrdt <- rho_r_mult * rho * Ir * (H / A) +
           rho_r_mult * rho * theta * F * (H / A) - (1 / tL) * Lr

  dIrdt <- (1 / tL) * Lr + area_ai * theta * F - (1 / tI) * Ir

  dDdt  <- (1 / tI) * Is + (1 / tI) * Ir

  dCsdt <- (1 / tL) * (Ls + Lr) + area_ai * F

  return(list(c(dAdt, dHdt, dLsdt, dIsdt, dLrdt, dIrdt, dDdt, dCsdt)))
}
