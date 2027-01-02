# header ####################################################
# 'weather_check.R'

# Title: Leaf wetness sanity check on the raw hourly weather
# Description: For every file in Input/raw_hourly, reports how often the
#   leaf wetness sensor read wet, how often it read wet while it was
#   raining, how often while the air was saturated, how often at night,
#   and what a rain-or-high-humidity surrogate would have given instead.
#   A working sensor reads wet in nearly every raining hour and for a
#   large share of night hours; one that does not is under-reporting.

#   Rscript weather_check.R

# R version: 4.2.1
# Script version: 1.0

# Script start #################################################
rootDir <- normalizePath(".")
dir <- file.path(rootDir, "Input", "raw_hourly")

out <- do.call(rbind, lapply(sort(list.files(dir, "\\.csv$")), function(f) {
  d  <- read.csv(file.path(dir, f), stringsAsFactors = FALSE)
  lw <- as.integer(d$lwet); pr <- d$prec; rh <- d$rhum
  hr <- as.integer(substr(d$datetime, 12, 13))
  rain <- pr > 0.1; sat <- rh >= 95; night <- hr < 7 | hr >= 21
  data.frame(
    site_year      = sub("\\.csv$", "", f),
    hours          = length(lw),
    wet_pct        = 100 * mean(lw),
    rain_hours     = sum(rain),
    wet_given_rain = if (any(rain)) 100 * mean(lw[rain]) else NA,
    wet_given_sat  = if (any(sat))  100 * mean(lw[sat])  else NA,
    wet_at_night   = 100 * mean(lw[night]),
    surrogate_pct  = 100 * mean(rh >= 90 | rain))
}))
print(out, digits = 3, row.names = FALSE)
write.csv(out, file.path(rootDir, "Output", "weather_check.csv"), row.names = FALSE)
cat("\nwritten: Output/weather_check.csv\n")
