# header ####################################################
# 'runSiteYear.R'

# Title: One site-year of the fitted model
# Description: Builds the inputs for one site-year from Input/, runs
#   odeModel_fit(), and returns the simulation together with the predictions
#   at the dates the field observations were made.

# R version: 4.2.1
# Script version: 1.0

# Compared with runModelForSite(), which is kept for the original wide-file
# pipeline, this function:
#   - reads the long observation file through loadObservations(), so nothing
#     depends on row order;
#   - reads weather through the repaired Input/hourly_<site>_<year>.csv;
#   - runs the eight-state model and derives incidence from cumulative
#     symptomatic area, not from standing severity;
#   - takes every fitted parameter as an argument, so a calibrator can vary
#     them without touching a file.

# Script start #################################################

# use_read_dates = FALSE ignores the reading dates and scores incidence on
# the sampling dates instead. It exists for Chuncheon 2024, whose last
# reading date, 2024-08-08, falls after its own end of season and past the
# end of its weather record, so that dateToDegreeDay() refuses it and the
# whole site-year is lost even when only the resistant frequency is wanted.
# weather_file overrides Input/hourly_<site>_<year>.csv, for running a
# site-year on a repaired or surrogate weather record without disturbing
# the observations, which are still looked up by site and year.
buildSiteYear <- function(rootDir, site, year, pars = list(), verbose = FALSE,
                          use_read_dates = TRUE, weather_file = NULL) {

  obs <- loadObservations(rootDir, site, year)

  l_input <- vector("list", 120)
  l_input[[1]] <- rootDir; names(l_input)[1] <- "rootDir"
  l_input <- getUserInput_dev(l_input)

  # Fixed structure for these runs.
  l_input$alphaMax <- 1
  l_input$tL       <- 110
  l_input$tI       <- 294
  # area_ai is the artificially inoculated lesion area PER PLANT, in the
  # same cm2-per-plant units as A(t), whose Amax of 1723 cm2 is the summed
  # fruit surface of one plant. The divisor is therefore a count of
  # plants, not of fruits: the key in obs_total_info.csv reads "numFruit"
  # but holds the number of seedlings the inoculated area was spread over,
  # which is what the manuscript describes. Do not read it as a fruit
  # count. 161.594 cm2 is the total inoculated area, carried over as a
  # constant from the original getUserInput_dev.R; it does not vary by
  # site-year, so it assumes every plot received the same total.
  l_input$area_ai  <- 161.594 / obs$nFruit[1]

  # Fitted parameters, with the defaults of getUserInput_dev() behind them.
  for (nm in intersect(names(pars),
                       c("theta", "beta", "halfLife", "lambda", "F0",
                         "tL", "tI", "alphaMax", "Amax", "b_growth",
                         "c_growth", "area_ai", "fitnessCost"))) {
    l_input[[nm]] <- pars[[nm]]
  }

  wth <- if (is.null(weather_file)) {
    file.path("Input", paste0("hourly_", site, "_", year, ".csv"))
  } else weather_file
  if (!file.exists(file.path(rootDir, wth))) {
    stop("buildSiteYear(): ", wth, " is missing. Run prepareAllWeather() first.")
  }

  thermal_risk <- thermalAnthrRisk(
    rootDir, wth,
    uprthshd  = if (is.null(pars$uprthshd)) 2.4 else pars$uprthshd,
    dwnthshd  = if (is.null(pars$dwnthshd)) 0.8 else pars$dwnthshd,
    baserho   = if (is.null(pars$baserho))  0.28 else pars$baserho,
    rho_shape = if (is.null(pars$rho_shape)) "logistic" else pars$rho_shape,
    k_rho     = if (is.null(pars$k_rho)) 1.2 else pars$k_rho)

  index <- min(which(is.na(names(l_input))))
  l_input[[index]] <- list(thermal_risk$relrho)
  names(l_input)[index] <- "daily_rho"

  dd <- function(d, how = "median") dateToDegreeDay(d, how, thermal_risk)

  l_input$t_ai     <- dd(obs$t_ai[1])
  l_input$t_end    <- dd(obs$t_end[1], "max")
  l_input$v_tSpray <- obs$spray
  l_input$v_dose   <- if (is.null(pars$dose)) rep(50, length(obs$spray)) else pars$dose

  dd_sampling <- vapply(obs$sampling, function(d) as.numeric(dd(d)), numeric(1))
  dd_read     <- if (is.null(obs$read) || !use_read_dates) dd_sampling else
                 vapply(obs$read, function(d) as.numeric(dd(d)), numeric(1))

  # Degree-days of the applications, for plotting. l_input$v_tSpray holds
  # calendar dates; getFungicideDynamics() converts them internally, so until
  # now nothing exposed them on the degree-day axis and the figures drew no
  # spray lines (abline(v = NULL) fails silently).
  dd_spray <- if (length(obs$spray) == 0) numeric(0) else
              vapply(obs$spray, function(d) as.numeric(dd(d)), numeric(1))

  list(l_input = l_input, thermal_risk = thermal_risk, obs = obs,
       dd_sampling = dd_sampling, dd_read = dd_read, dd_spray = dd_spray,
       baserho = if (is.null(pars$baserho)) 0.28 else pars$baserho)
}

# times: the degree-days lsoda reports at. The default is every degree-day to
# t_end, and the calibration uses it. "obs" asks for the observation times
# only; it is about 15 % faster but lsoda then takes larger internal steps,
# which moved the predicted frequency by up to 0.017 in a test against the
# full grid -- a fifth of the fitted RMSE. Too much to trade for the time, so
# the objective keeps the full grid and this option is here for quick looks.
runSiteYear <- function(rootDir, site, year, pars = list(), built = NULL,
                        verbose = FALSE, times = NULL) {

  if (is.null(built)) built <- buildSiteYear(rootDir, site, year, pars, verbose)
  l_input      <- built$l_input
  thermal_risk <- built$thermal_risk
  obs          <- built$obs

  # Parameters that do not change the weather can be applied to a cached build.
  for (nm in intersect(names(pars), c("theta", "beta", "halfLife", "lambda",
                                      "F0", "tL", "tI", "alphaMax",
                                      "fitnessCost"))) {
    l_input[[nm]] <- pars[[nm]]
  }

  # baserho scales relrho linearly in both rho shapes, so a build made at one
  # value can be reused at another without recomputing the hourly risk. This
  # is what lets a calibrator vary baserho cheaply.
  if (!is.null(pars$baserho) && !is.null(built$baserho) &&
      !isTRUE(all.equal(pars$baserho, built$baserho))) {
    l_input$daily_rho <- list(l_input$daily_rho[[1]] *
                              (pars$baserho / built$baserho))
  }

  l_output <- vector("list", 100)
  l_output <- getFungicideDynamics(l_input, l_output, thermal_risk)

  y0 <- c(l_input$v_initialValues, 0)      # the eighth state, Cs, starts at 0
  tt <- if (is.null(times)) {
    0:l_input$t_end
  } else if (identical(times, "obs")) {
    sort(unique(round(c(0, built$dd_sampling, built$dd_read, l_input$t_end))))
  } else {
    times
  }
  m <- lsoda(y0, tt, odeModel_fit, parms = NA,
             l_input = l_input, l_output = l_output)
  m <- as.data.frame(m)
  colnames(m) <- c("t", "A", "H", "Ls", "Is", "Lr", "Ir", "D", "Cs")

  # Before the artificial inoculation every lesion compartment is exactly
  # zero, so the frequency is 0/0. It is left NA rather than filled with a
  # zero, which a plot would draw as a real observation of no resistance
  # and which made the curve appear to leap from 0 to theta at t_ai. The
  # leap is the first defined value, not a burst of selection.
  lesion <- m$Ls + m$Is + m$Lr + m$Ir
  m$freq <- ifelse(lesion > 0, (m$Lr + m$Ir) / lesion, NA_real_)

  kappa <- if (is.null(pars$kappa)) 60 else pars$kappa
  aggr  <- if (is.null(pars$aggregation)) Inf else pars$aggregation
  shp   <- if (is.null(pars$shape)) 1 else pars$shape
  m$inci <- incidenceFromCumArea(m$Cs, kappa, aggr, shp)

  idx_t  <- pmin(pmax(round(m$t), 1L), length(l_output$v_conc))
  m$conc <- l_output$v_conc[idx_t]
  m$rho  <- thermal_risk$relrho[pmin(idx_t, length(thermal_risk$relrho))]

  # Match on the reported degree-day, not on the row number: with a reduced
  # output grid the two are no longer the same.
  at <- function(dd_vec, col) {
    idx <- vapply(round(dd_vec), function(d) which.min(abs(m$t - d)), integer(1))
    m[[col]][idx]
  }

  pred_ratio <- at(built$dd_sampling, "freq")
  pred_inci  <- at(built$dd_read,     "inci")

  # A site-year can carry fewer observations than dates, or none at all, and
  # it is still worth simulating. Pad rather than refuse.
  fit_len <- function(v, n) {
    if (is.null(v) || length(v) == 0) return(rep(NA_real_, n))
    if (length(v) < n) return(c(v, rep(NA_real_, n - length(v))))
    v[seq_len(n)]
  }
  n_r <- length(built$dd_sampling); n_i <- length(built$dd_read)

  list(
    m = m,
    l_input = l_input,
    obs = obs,
    ratio = data.frame(dd = built$dd_sampling, date = obs$sampling,
                       obs = fit_len(obs$ratio, n_r), pred = pred_ratio,
                       sd = fit_len(obs$ratio_sd, n_r)),
    inci  = data.frame(dd = built$dd_read,
                       date = if (is.null(obs$read) ||
                                  length(obs$read) != length(built$dd_read))
                                obs$sampling else obs$read,
                       obs = fit_len(obs$inci, n_i), pred = pred_inci,
                       sd = fit_len(obs$inci_sd, n_i))
  )
}
