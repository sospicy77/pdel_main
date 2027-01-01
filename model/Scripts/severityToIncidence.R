# header ####################################################
# 'severityToIncidence.R'

# Title: -
# Description: Converts between disease severity (diseased fraction of the
#   fruit area) and disease incidence (diseased fraction of the fruits),
#   through a complementary log-log link on incidence and a square-root
#   transform on severity:
#       sqrt(severity) = alpha + beta * log(-log(1 - incidence))

# R version: 4.2.1
# Script version: 3.0

# FIX 3.0
#   [1] min_incidence is a parameter instead of a hard-wired 0.01. The old
#       line 'incidence[severity <= 0.001] <- 0.01' put a one-percent floor
#       under every prediction, so a no-spray run could not fall to zero
#       incidence. The default keeps the old value; pass 0 to remove it.
#   [2] alpha and beta are honoured as arguments (an earlier version
#       reassigned them internally) and their origin is recorded below.
#   [3] The negative branch is still clipped before squaring, which is what
#       stopped zero incidence from mapping to a severity of 0.484.
#
# OPEN: alpha = 0.559 and beta = 0.109 are empirical constants of unrecorded
#   origin. Every predicted incidence in the model rests on them. Recover the
#   data they were fitted to, or refit them, and write the source here.
#
# NOTE: the two functions are inverse only away from the clipped ends. A
#   round trip through min_incidence or through the negative-branch clip does
#   not return the value it started from.

# Script start #################################################

convert_severity_to_incidence = function(severity, alpha = 0.559, beta = 0.109,
                                         min_incidence = 0.01) {
  severity      <- pmax(severity, 1e-5)
  sqrt_sev      <- sqrt(severity)
  cll_incidence <- (sqrt_sev - alpha) / beta
  incidence     <- 1 - exp(-exp(cll_incidence))
  incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)
  if (!is.null(min_incidence) && min_incidence > 0) {            # [1]
    incidence[severity <= 0.001] <- min_incidence
  } else {
    incidence[severity <= 0.001] <- 0
  }
  return(incidence)
}

convert_incidence_to_severity = function(incidence, alpha = 0.559, beta = 0.109) {
  incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)
  cll_incidence <- log(-log(1 - incidence))
  sqrt_sev      <- alpha + beta * cll_incidence
  sqrt_sev      <- pmax(sqrt_sev, 0)                              # [3]
  severity      <- pmax(sqrt_sev^2, 0)
  return(severity)
}
