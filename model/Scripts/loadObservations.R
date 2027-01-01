# header ####################################################
# 'loadObservations.R'

# Title: Field observations, one tidy source
# Description: Reads Input/obs_total_info.csv, the long-format file that
#   carries dates, fruit counts, resistant-strain frequencies and disease
#   incidences for every site-year, and returns one site-year as a list.

# R version: 4.2.1
# Script version: 1.0

# WHY THIS EXISTS
#   The earlier pipeline read three wide files (dateInfo.csv, numFruit.csv,
#   obs_freq_inci.csv) and relied on their ROW ORDER: row 1 of a site's block
#   was the inoculation date, row 2 the sprays, and so on, and in
#   obs_freq_inci.csv row 1 was the resistant frequency and row 2 the
#   incidence. A site-year missing one of those rows, as the 2023 sites are
#   missing readDate, silently shifted everything below it. The long file
#   keys each value by name, so nothing depends on order.
#
#   Note the unit change: obs_freq_inci.csv held resistant frequencies as
#   percentages (20.556) and obs_total_info.csv holds them as fractions
#   (0.20556). The standard deviations are percentage points in both and are
#   divided by 100 here, so everything this function returns is a fraction.

# Which dates carry which observation, as the field record has it:
#   resistantRatio   <- samplingDate  (lesions collected for allele-specific PCR)
#   diseaseIncidence <- readDate      (fruits scored in the field)

# Script start #################################################

loadObservations <- function(rootDir, site, year,
                             file = file.path(rootDir, "Input", "obs_total_info.csv")) {
  if (!file.exists(file)) stop("loadObservations(): no such file: ", file)
  obs <- read.csv(file, header = TRUE, stringsAsFactors = FALSE)
  obs <- obs[obs$year == year & obs$site == site, , drop = FALSE]
  if (nrow(obs) == 0) stop("loadObservations(): nothing for ", site, " ", year)

  pick <- function(what, numeric = FALSE) {
    r <- obs[obs$valuename == what, , drop = FALSE]
    if (nrow(r) == 0) return(NULL)
    r <- r[order(as.numeric(sub("^num", "", r$num))), ]
    v <- r$value
    if (numeric) as.numeric(v) else v
  }

  out <- list(
    site      = site,
    year      = year,
    t_ai      = pick("artificialInoculationDate"),
    t_end     = pick("endDate"),
    spray     = pick("fungicideTreatmentDate"),
    sampling  = pick("samplingDate"),
    read      = pick("readDate"),
    nFruit    = pick("numFruit", numeric = TRUE),
    ratio     = pick("resistantRatio", numeric = TRUE),
    # NULL / 100 is numeric(0), not NULL, and a zero-length column then
    # breaks the data frames downstream. Cheongyang and Chuncheon 2024 carry
    # no standardDeviation_rRatio, so the guard is needed, not hypothetical.
    ratio_sd  = { v <- pick("standardDeviation_rRatio", numeric = TRUE)
                  if (is.null(v)) NULL else v / 100 },
    inci      = pick("diseaseIncidence", numeric = TRUE),
    inci_sd   = pick("standardDeviation_Inci", numeric = TRUE)
  )

  for (nm in c("t_ai", "t_end", "sampling", "nFruit")) {
    if (is.null(out[[nm]])) stop("loadObservations(): ", site, " ", year,
                                 " has no ", nm, ".")
  }
  # A site-year with no spray dates is run as untreated rather than refused:
  # Cheongyang and Chuncheon 2024 carry incidence and frequency but no spray
  # record, and an untreated epidemic is a useful check on the disease side.
  if (is.null(out$spray)) {
    message("loadObservations(): ", site, " ", year,
            " has no fungicideTreatmentDate; run as untreated.")
    out$spray <- character(0)
  }
  if (!is.null(out$ratio) && !is.null(out$sampling) &&
      length(out$ratio) != length(out$sampling)) {
    warning("loadObservations(): ", site, " ", year, " has ", length(out$ratio),
            " resistant frequencies for ", length(out$sampling), " sampling dates.")
  }
  if (!is.null(out$inci) && !is.null(out$read) &&
      length(out$inci) != length(out$read)) {
    warning("loadObservations(): ", site, " ", year, " has ", length(out$inci),
            " incidences for ", length(out$read), " reading dates.")
  }
  out
}
