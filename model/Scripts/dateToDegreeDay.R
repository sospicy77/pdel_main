# header ####################################################
# 'dateToDegreeDay.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University

# Description: Convert a calendar date to degree-days using a thermal_risk
#   table produced by thermalAnthrRisk().

# R version: 4.2.1
# Script version: 2.0

# FIX 2.0: thermal_risk is now an argument.
#   It used to be read as a free variable. R resolves a free variable in the
#   environment where the function was DEFINED (the global environment after
#   source()), never in the caller's frame, so a thermal_risk held locally by
#   a caller such as runModelForSite() was invisible here: the lookup either
#   failed, or silently found a leftover global from an earlier site and
#   converted the dates against the wrong weather. Passing it in is the only
#   way to make per-site runs independent.

# Input:
#   date         a calendar date, "YYYY-MM-DD"
#   time         "max" or "median"
#   thermal_risk the data frame returned by thermalAnthrRisk(), with columns
#                year, mon, day, dd
# Output:
#   degree-days (numeric, length 1)

# Script start #################################################
dateToDegreeDay = function(date, time, thermal_risk) {

  if (missing(thermal_risk) || is.null(thermal_risk)) {
    stop("dateToDegreeDay(): supply thermal_risk explicitly; it is no longer ",
         "taken from the global environment (see FIX 2.0 in this file).")
  }
  if (!all(c("year", "mon", "day", "dd") %in% colnames(thermal_risk))) {
    stop("dateToDegreeDay(): thermal_risk needs columns year, mon, day, dd.")
  }

  if (time == "max") {
    imsi = as.Date(date) - 1
    yr = as.numeric(substr(imsi, 1, 4))
    month_ = as.numeric(substr(imsi, 6, 7))
    dy = as.numeric(substr(imsi, 9, 10))
  } else {
    yr = as.numeric(substr(date, 1, 4))
    month_ = as.numeric(substr(date, 6, 7))
    dy = as.numeric(substr(date, 9, 10))
  }

  dds = thermal_risk %>%
    filter(year == yr & mon == month_ & day == dy) %>%
    select(dd)

  if (nrow(dds) == 0) {
    stop("dateToDegreeDay(): ", as.character(date),
         " is not covered by the weather data supplied in thermal_risk.")
  }

  if (time == "max") {
    degreeday = max(dds)
  } else {
    degreeday = round((max(dds) + min(dds)) / 2)
  }

  return(degreeday)
}
