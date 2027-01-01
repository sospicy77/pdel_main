# header ####################################################
# 'prepareWeather.R'

# Title: Hourly weather, read and repaired
# Description: Reads a raw hourly weather sheet exported from
#   '2024_2025_..._v4.xlsx' (Input/raw_hourly/<site>_<year>.csv) and returns
#   the columns the risk module needs: year, mon, day, hour, temp, lwet.

# R version: 4.2.1
# Script version: 1.0

# WHY THIS EXISTS
#   Every one of the nine raw sheets carries the same export fault: on most
#   days the 15:00 record is stamped 00:00 of the NEXT day. It is recognisable
#   because the row sits in the file between 14:00 and 16:00 of its own day,
#   and because the day then holds two midnight records and no 15:00 record.
#   Counts of affected days: suwon 2023 155, jeonju 2023 112, busan 2023 111,
#   suwon 2024 87, jeonju 2024 119, busan 2024 94, cheongyang 2024 94,
#   chuncheon 2024 93, suwon 2025 119.
#
#   Left alone it costs the model an hour of afternoon weather a day and
#   doubles a midnight hour, which shifts both the degree-day total and the
#   count of wet hours. Dropping the duplicate is not enough: that throws the
#   15:00 observation away. repairWeather() puts the row back at 15:00 of the
#   day it belongs to, using its position in the file, and reports what it
#   moved.

# Script start #################################################

repairWeather <- function(df, verbose = TRUE) {
  stopifnot(all(c("datetime") %in% names(df)))
  ts <- as.POSIXct(df$datetime, tz = "UTC")
  n  <- length(ts)

  is_midnight <- format(ts, "%H:%M") == "00:00"
  moved <- 0L

  for (i in which(is_midnight)) {
    if (i == 1L || i == n) next
    prev_h <- format(ts[i - 1], "%H")
    next_h <- format(ts[i + 1], "%H")
    same_day_before <- format(ts[i - 1], "%Y-%m-%d") != format(ts[i], "%Y-%m-%d")
    if (prev_h == "14" && next_h == "16" && same_day_before) {
      ts[i] <- ts[i - 1] + 3600        # 15:00 of the preceding day
      moved <- moved + 1L
    }
  }

  if (verbose && moved > 0L) {
    message("repairWeather(): moved ", moved,
            " midnight records back to 15:00 of the preceding day.")
  }

  df$datetime <- ts
  dups <- duplicated(df$datetime)
  if (any(dups)) {
    warning("repairWeather(): ", sum(dups),
            " duplicated timestamps remain and were dropped.")
    df <- df[!dups, , drop = FALSE]
  }
  df[order(df$datetime), , drop = FALSE]
}

prepareWeather <- function(rootDir, site, year, verbose = TRUE) {
  f <- file.path(rootDir, "Input", "raw_hourly", paste0(site, "_", year, ".csv"))
  if (!file.exists(f)) stop("prepareWeather(): no such file: ", f)

  df <- read.csv(f, header = TRUE, stringsAsFactors = FALSE)
  if (verbose) message("prepareWeather(): ", site, " ", year, ", ", nrow(df), " rows read.")
  df <- repairWeather(df, verbose = verbose)

  ts  <- df$datetime
  out <- data.frame(
    year = as.numeric(format(ts, "%Y")),
    mon  = as.numeric(format(ts, "%m")),
    day  = as.numeric(format(ts, "%d")),
    hour = as.numeric(format(ts, "%H")),
    temp = suppressWarnings(as.numeric(df$temp)),
    lwet = suppressWarnings(as.numeric(df$lwet))
  )

  nb <- sum(is.na(out$temp))
  if (nb > 0) stop("prepareWeather(): ", nb, " missing temperatures in ", f)
  out$lwet[is.na(out$lwet)] <- 0

  out
}

# Writes Input/hourly_<site>_<year>.csv for every raw sheet, in the shape the
# rest of the pipeline reads.
prepareAllWeather <- function(rootDir, verbose = TRUE) {
  raw <- list.files(file.path(rootDir, "Input", "raw_hourly"), pattern = "[.]csv$")
  for (f in raw) {
    key  <- sub("[.]csv$", "", f)
    site <- sub("_[0-9]{4}$", "", key)
    year <- sub("^.*_", "", key)
    df   <- prepareWeather(rootDir, site, year, verbose = verbose)
    out  <- file.path(rootDir, "Input", paste0("hourly_", site, "_", year, ".csv"))
    write.csv(df, out, row.names = FALSE)
    if (verbose) message("  -> ", basename(out), ": ", nrow(df), " hours, ",
                         sum(df$lwet == 1), " wet.")
  }
  invisible(TRUE)
}
