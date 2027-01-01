# header ####################################################
# 'thermalAnthrRisk.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University
#         Jeong-Hyeon Byeon, Seoul National University
#         Jin-Yong Jung, Seoul National University

# Description: Hourly weather -> degree-days and pepper anthracnose infection
#   risk, returned per degree-day together with the transmission rate (relrho).

# R version: 4.2.1
# Script version: 2.0

# FIX 2.0, against the three near-identical copies this file used to hold
#   (thermalAnthrRisk, _VA, _VA_multi), which differed only in whether the
#   weather arrived as a path or a data frame and in whether its month column
#   was called 'month' or 'mon'. They are now thin wrappers over one core, so
#   a fix lands in all three.
#
#   [1] Operator precedence in the degree-day fill loop.
#       'floor(prev) + 1 : floor(cur)' parses as 'floor(prev) + (1:floor(cur))'
#       because ':' binds tighter than '+', so the written range ran far past
#       the current day. Later iterations happened to overwrite the overshoot,
#       which is why results looked right; it was correct by accident.
#       Now '(floor(prev) + 1):floor(cur)', with a guard for an empty range.
#   [2] The piecewise 'effir' was computed and never used: a patch replaced it
#       with a logistic relrho. Both are kept and selected by rho_shape, so the
#       choice is explicit rather than dead code. Default "logistic" reproduces
#       the behaviour of the patched script.
#   [3] The leaf-wetness rule is a parameter. A commented-out branch used to
#       read Suwon with 'lwet >= 4' and everything else with 'lwet == 1'; it
#       was disabled, so every site is now read as 'lwet == 1'. If a site
#       records leaf wetness on another scale its wet hours are wrong, so the
#       rule has to be stated by the caller rather than buried here.
#       OPEN: confirm the lwet scale of each weather file.
#   [4] Degree-days have no upper temperature cut-off: hot hours keep
#       accumulating linearly. Unchanged in behaviour, now settable by tmax_dd
#       (NA = no cut-off, as before).

# Input:
#   wth        path to an hourly weather csv (relative to rootDir), or a data
#              frame of hourly weather
#   uprthshd   upper threshold of accumulated infection risk
#   dwnthshd   lower threshold of accumulated infection risk
#   baserho    transmission rate at saturation
# Output:
#   data frame, one row per degree-day: dd, accir, ir, year, mon, day, effir,
#   relrho

# Script start #################################################

# Core ---------------------------------------------------------------------
thermalAnthrRiskCore = function(hwth,
                                uprthshd, dwnthshd, baserho,
                                rho_shape = c("logistic", "piecewise"),
                                k_rho = 1.2,
                                wet_rule = function(lwet) as.numeric(lwet == 1),
                                tbase = 11.1,
                                tmax_dd = NA) {

  rho_shape <- match.arg(rho_shape)

  # Accept either 'mon' or 'month' as the month column, and work with 'mon'.
  if (!("mon" %in% colnames(hwth)) && ("month" %in% colnames(hwth))) {
    hwth <- hwth %>% rename(mon = month)
  }
  for (needed in c("year", "mon", "day", "temp")) {
    if (!(needed %in% colnames(hwth))) {
      stop("thermalAnthrRisk(): the weather data has no '", needed, "' column.")
    }
  }

  rslt <- hwth %>%
    mutate(BW = 0, IR = 0, ACCDRH = 0, ACCIR = 0, acdd = 0)

  # ___leaf wetness -------------------------------------------------------
  if (!("wet" %in% colnames(rslt))) {
    if (!("lwet" %in% colnames(rslt))) {
      stop("thermalAnthrRisk(): the weather data has neither 'wet' nor 'lwet'.")
    }
    rslt <- rslt %>% mutate(wet = wet_rule(lwet))
  }

  # ___degree-days --------------------------------------------------------
  if (!("dd" %in% colnames(rslt))) {
    rslt <- rslt %>%
      mutate(dd = ifelse(temp >= tbase,
                         (pmin(temp, if (is.na(tmax_dd)) Inf else tmax_dd)
                          - tbase) / 24,
                         0))
  }

  # ___infection risk -----------------------------------------------------
  # IR accrues only in wet hours; six accumulated dry hours reset it.
  rslt$BW <- -0.659 * rslt$temp + 25.108
  rslt$IR <- ifelse(rslt$wet > 0, rslt$wet / rslt$BW, 0)

  n <- nrow(rslt)
  accdrh <- numeric(n); accir <- numeric(n); acdd <- numeric(n)
  for (i in seq_len(n)) {
    prev_drh <- if (i == 1) 0 else accdrh[i - 1]
    accdrh[i] <- if (rslt$wet[i] > 0) 0 else prev_drh + 1

    prev_air <- if (i == 1) 0 else accir[i - 1]
    accir[i] <- if (accdrh[i] >= 6) 0 else prev_air + rslt$IR[i]

    acdd[i] <- (if (i == 1) 0 else acdd[i - 1]) + rslt$dd[i]
  }
  rslt$ACCDRH <- accdrh; rslt$ACCIR <- accir; rslt$acdd <- acdd

  options(dplyr.summarise.inform = FALSE)
  dd_imsi <- rslt %>%
    group_by(year, mon, day) %>%
    summarise(d.acdd = max(acdd), d.accir = max(ACCIR), d.ir = sum(IR)) %>%
    ungroup() %>%
    arrange(year, mon, day)

  dd_rslt <- data.frame(dd = seq(1, floor(max(dd_imsi$d.acdd))),
                        accir = NA, ir = NA, year = NA, mon = NA, day = NA)

  for (i in seq_len(nrow(dd_imsi))) {
    target_dd <- floor(dd_imsi$d.acdd[i])
    if (i == 1) {
      target_range <- seq_len(target_dd)
    } else {
      from <- floor(dd_imsi$d.acdd[i - 1]) + 1   # [1] parenthesised
      target_range <- if (from > target_dd) integer(0) else from:target_dd
    }
    if (length(target_range) > 0) {
      dd_rslt[dd_rslt$dd %in% target_range,
              c("accir", "ir", "year", "mon", "day")] <-
        dd_imsi[i, c("d.accir", "d.ir", "year", "mon", "day")]
    }
  }

  # ___transmission rate --------------------------------------------------
  # [2] piecewise: the linear normalisation between the two thresholds.
  #     logistic: the smooth replacement, centred on the upper threshold.
  dd_rslt$effir <- 0
  above <- !is.na(dd_rslt$accir) & dd_rslt$accir > dwnthshd
  dd_rslt$effir[above] <- dd_rslt$accir[above] - dwnthshd
  dd_rslt$effir[dd_rslt$effir >= uprthshd - dwnthshd] <- uprthshd - dwnthshd

  if (rho_shape == "piecewise") {
    dd_rslt$relrho <- baserho / (uprthshd - dwnthshd) * dd_rslt$effir
  } else {
    dd_rslt$relrho <- baserho / (1 + exp(-k_rho * (dd_rslt$accir - uprthshd)))
  }
  dd_rslt$relrho[is.na(dd_rslt$accir) | dd_rslt$accir <= dwnthshd] <- 0

  return(dd_rslt)
}

# Wrappers -----------------------------------------------------------------
# Weather read from a file under rootDir.
thermalAnthrRisk = function(rootDir, wth, uprthshd, dwnthshd, baserho, ...) {
  hwth <- read.csv(file = paste(rootDir, "/", wth, sep = ""), header = TRUE)
  thermalAnthrRiskCore(hwth, uprthshd, dwnthshd, baserho, ...)
}

# Kept for callers that used the '_VA' name; identical to the above.
thermalAnthrRisk_VA = thermalAnthrRisk

# Weather passed in as a data frame.
thermalAnthrRisk_VA_multi = function(rootDir, wth, uprthshd, dwnthshd, baserho, ...) {
  thermalAnthrRiskCore(wth, uprthshd, dwnthshd, baserho, ...)
}
