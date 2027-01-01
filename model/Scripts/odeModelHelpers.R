# header ####################################################
# 'odeModelHelpers.R'

# Title: -
# Description: Pieces shared by the three ODE variants, so that a change to
#   the time indexing or the growth curve applies to all of them.

# R version: 4.2.1
# Script version: 1.0

# FIX, against the three hand-copied ODE files this replaces:
#   [1] Time indexing disagreed. daily_rho was read as [t] in odeModel_dev2
#       and odeModel_dev_one but as [t+1] in the no-resistant-strain variant,
#       one degree-day apart, so the variants could not be compared. Element i
#       of relrho is degree-day i, so [t] is the correct alignment and is used
#       everywhere now.
#   [2] lsoda evaluates at non-integer t. rho was truncated by '[t]' while
#       alpha was rounded by 'round(t+1)', i.e. the same instant was read two
#       different ways. Both now round t, and both indices are clamped, since
#       an index past the end of the vector returned NA and poisoned the
#       solver with NaN.
#   [3] The logistic growth curve was written out with literal constants in
#       all three files (Amax 1723.074, b 1074.385, c 0.0129), so l_input$Amax
#       was never read and editing it changed nothing. The constants now come
#       from l_input, whose defaults are those same numbers: behaviour is
#       unchanged, but the input is live.

# Script start #################################################

# Transmission rate at time t; zero before artificial inoculation.
rhoAt <- function(t, daily_rho, t_ai) {
  if (t < t_ai) return(0)
  v <- daily_rho[[1]]
  i <- min(max(round(t), 1L), length(v))          # [1][2]
  val <- v[i]
  if (is.na(val)) 0 else val
}

# Infectious area contributed by the artificial inoculation, decaying at
# rate lambda from t_ai.
inoculumAt <- function(t, F0, lambda, t_ai) {
  if (t < t_ai) return(0)
  F0 * exp(-lambda * (t - t_ai + 1))
}

# Proportional reduction of infection efficiency at the concentration held
# at time t.
alphaAt <- function(t, v_conc, alphaMax, beta) {
  i <- min(max(round(t) + 1L, 1L), length(v_conc))   # [2]
  conc <- v_conc[i]
  if (is.na(conc)) conc <- 0
  1 - alphaMax * (1 - exp(-beta * conc))
}

# d(total fruit area)/dt, logistic. [3]
fruitGrowthAt <- function(t, l_input) {
  Amax <- if (is.null(l_input$Amax)) 1723.074 else l_input$Amax
  b    <- if (is.null(l_input$b_growth)) 1074.385 else l_input$b_growth
  cc   <- if (is.null(l_input$c_growth)) 0.0129 else l_input$c_growth
  (Amax * b * cc * exp(-cc * t)) / (1 + b * exp(-cc * t))^2
}
