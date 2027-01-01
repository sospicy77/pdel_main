# header ####################################################
# 'incidenceModule.R'

# Title: Disease incidence from cumulative symptomatic area
# Description: Converts the model's cumulative symptomatic fruit area into
#   the proportion of fruits carrying at least one lesion.

# R version: 4.2.1
# Script version: 1.0

# WHY THIS REPLACES severityToIncidence.R IN THE FITTED MODEL
#   The old route was severity -> incidence through
#       sqrt(severity) = alpha + beta * log(-log(1 - incidence))
#   with alpha = 0.559 and beta = 0.109, two empirical constants of
#   unrecorded origin that no field data in this project fixes. Three things
#   were wrong with it for fitting:
#     1. Severity was computed from the standing lesion area, which falls
#        when lesions stop being infectious, so predicted incidence could
#        fall too. Observed incidence never falls: a fruit once diseased
#        stays diseased.
#     2. It had a hard floor of 0.01, so an untreated run could not reach
#        zero.
#     3. Its two constants were fixed, so incidence could not be fitted at
#        all; it was whatever the severity happened to be, pushed through a
#        curve nobody could check.
#
#   This module instead takes the CUMULATIVE symptomatic area Cs, which the
#   fitted ODE carries as a state variable (dCs/dt is the rate at which
#   latent area becomes visible), and assumes lesions fall at random over the
#   fruits of a plant. The proportion of fruits with at least one lesion is
#   then the complement of the zero term of a Poisson distribution:
#
#       I(t) = 1 - exp(-Cs(t) / kappa)
#
#   kappa (cm^2 per plant) is the cumulative symptomatic area at which a
#   fraction 1 - 1/e = 63 % of the fruits carry a lesion. It equals the mean
#   lesion area times the number of fruits on the plant, so it is one
#   parameter, it has a meaning that can be checked against a ruler, and
#   because Cs only rises, I(t) only rises. It saturates at 1 on its own.
#
#   aggregation = k switches to the negative-binomial form, for lesions
#   clustered rather than random:
#       I(t) = 1 - (1 + Cs / (kappa * k))^(-k)
#   k -> Inf recovers the Poisson form. Smaller k means more clustering and
#   so lower incidence for the same lesion area.
#
#   shape = p stretches the exponent:
#       I(t) = 1 - exp(-(Cs / kappa)^p)
#   p = 1 is the Poisson form again. Both the Poisson and the
#   negative-binomial links are concave in Cs, so they rise fastest at the
#   very start; the observed series at Suwon 2024 instead sits near 5 % for
#   three weeks and then climbs steeply, which is a sigmoid. p > 1 produces
#   that: it says that while lesions are few they fall on fruits that already
#   carry one, so early lesion area buys less incidence than random placement
#   would, and the curve only turns up once the fruits begin to be filled.

# Script start #################################################

incidenceFromCumArea <- function(Cs, kappa, aggregation = Inf, shape = 1) {
  Cs <- pmax(Cs, 0)
  if (!is.finite(aggregation)) {
    1 - exp(-(Cs / kappa)^shape)
  } else {
    if (!isTRUE(all.equal(shape, 1))) {
      stop("incidenceFromCumArea(): give either aggregation or shape, not both.")
    }
    1 - (1 + Cs / (kappa * aggregation))^(-aggregation)
  }
}

# The inverse, for putting observed incidence on the model's area scale.
cumAreaFromIncidence <- function(incidence, kappa, aggregation = Inf, shape = 1) {
  incidence <- pmin(pmax(incidence, 0), 1 - 1e-12)
  if (!is.finite(aggregation)) {
    kappa * (-log(1 - incidence))^(1 / shape)
  } else {
    kappa * aggregation * ((1 - incidence)^(-1 / aggregation) - 1)
  }
}
