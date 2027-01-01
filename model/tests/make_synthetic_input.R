# 'make_synthetic_input.R'
# Builds tests/_sandbox: a throw-away copy of the model with synthetic weather
# and input files, so that smoke_test.R can run the real pipeline, loadScripts
# included, without touching the project's own Input/ directory.
# The sandbox is regenerated from scratch on every run and is git-ignored.

modelDir <- normalizePath("..")
sandbox  <- file.path(normalizePath("."), "_sandbox")
unlink(sandbox, recursive = TRUE)
dir.create(file.path(sandbox, "Input"), recursive = TRUE, showWarnings = FALSE)

invisible(file.copy(file.path(modelDir, "Scripts"), sandbox, recursive = TRUE))
for (f in c("getUserInput_dev.R", "runModelForSite.R",
            "development_script_parameterization.R")) {
  invisible(file.copy(file.path(modelDir, f), sandbox, overwrite = TRUE))
}

setwd(sandbox)
set.seed(1)

# Hourly weather, 1 Jun - 31 Aug 2023. Jeonju is given a warmer season than
# Suwon on purpose, so that the two sites differ in degree-days and a run
# that leaked one site's weather into the other would show up.
days <- seq(as.Date("2023-06-01"), as.Date("2023-08-31"), by = "day")
h <- expand.grid(hour = 0:23, date = days)
h$year <- as.numeric(format(h$date, "%Y"))
h$mon  <- as.numeric(format(h$date, "%m"))
h$day  <- as.numeric(format(h$date, "%d"))
doy <- as.numeric(h$date - as.Date("2023-01-01"))
h$temp <- 24 + 5 * sin(2 * pi * (h$hour - 9) / 24) +
               3 * sin(2 * pi * (doy - 100) / 365) + rnorm(nrow(h), 0, 1)
h$lwet <- as.numeric(h$hour %in% c(0:6, 21:23) & (doy %% 5 < 2))
h <- h[, c("year", "mon", "day", "hour", "temp", "lwet")]
write.csv(h, "Input/hourly_suwon_2023.csv", row.names = FALSE)
h$temp <- h$temp + 4
write.csv(h, "Input/hourly_jeonju_2023.csv", row.names = FALSE)

# dateInfo: five rows per site-year; columns 4:9 are value1..value6.
mk <- function(site) data.frame(
  year = 2023, site = site, label = c("inoc", "spray", "obs", "end", "disread"),
  value1 = c("2023-07-04", "2023-07-19", "2023-07-13", "2023-08-16", "2023-07-13"),
  value2 = c(NA, "2023-07-24", "2023-07-24", NA, "2023-07-24"),
  value3 = c(NA, "2023-08-01", "2023-08-01", NA, "2023-08-01"),
  value4 = c(NA, "2023-08-08", "2023-08-08", NA, "2023-08-08"),
  value5 = c(NA, NA, NA, NA, "2023-08-14"),
  value6 = c(NA, NA, NA, NA, NA), stringsAsFactors = FALSE)
write.csv(rbind(mk("suwon"), mk("jeonju")), "Input/dateInfo.csv", row.names = FALSE)

write.csv(data.frame(year = 2023, site = c("suwon", "jeonju"),
                     number = c(375, 275)),
          "Input/numFruit.csv", row.names = FALSE)

# obs_freq_inci: rows are freq mean, incidence mean, freq SD, incidence SD.
# The first resistant frequency is 5 %, not the default 1 %, so that the
# use_observed_theta switch has something to show.
mko <- function(site) data.frame(
  year = 2023, site = site, what = c("freq", "inci", "freqSD", "inciSD"),
  value1 = c(5, 0.02, 0.5, 0.01), value2 = c(24, 0.10, 5, 0.02),
  value3 = c(50, 0.25, 7, 0.03),  value4 = c(79, 0.45, 8, 0.04),
  value5 = c(86, 0.60, 6, 0.05),  value6 = c(90, 0.70, 5, 0.05),
  stringsAsFactors = FALSE)
o <- rbind(mko("suwon"), mko("jeonju"))
o <- rbind(o, o[rep(1, 31 - nrow(o)), ])   # the pipeline slices rows 1:31
write.csv(o, "Input/obs_freq_inci.csv", row.names = FALSE)

cat("sandbox ready:", sandbox, "\n")
