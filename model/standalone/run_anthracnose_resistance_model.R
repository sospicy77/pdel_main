# ============================================================================
#  run_anthracnose_resistance_model.R
#
#  A fungicide-resistance model for pepper anthracnose (Colletotrichum
#  scovillei), complete and standalone. Put this file in the same folder as
#
#      scatter_model_inputs_2023_2025.xlsx
#      scatter_weather_2023_2025.xlsx
#
#  and run
#
#      Rscript run_anthracnose_resistance_model.R
#
#  It reads both workbooks, runs every site-year in them, prints the
#  observed and simulated values side by side, and writes
#
#      model_run_results.csv          one row per site-year
#      model_run_timeseries.csv       the whole trajectory of every run
#      model_run_scatter.png          the two scatter figures
#
#  Nothing else is needed: no other script, no other data file. The only
#  package required is deSolve; readxl or openxlsx is used to open the
#  workbooks.
#
#      install.packages(c("deSolve", "readxl"))
#
#  The model follows Hobbelen et al. (2011, Plant Pathology 60:304-313),
#  moved from a foliar cereal pathogen to one that infects the fruit, with
#  the infection-risk submodel of Ahn et al. (2008) driving its infection
#  rate and a disease-incidence module added. Every equation it uses is
#  written out below, and every number it uses comes from the workbooks.
#
#  TO TRY SOMETHING OF YOUR OWN, see "THINGS TO VARY" at the foot of the
#  file. Nothing in the model is hidden in a second file.
# ============================================================================

suppressPackageStartupMessages(library(deSolve))

INPUTS  <- "scatter_model_inputs_2023_2025.xlsx"
WEATHER <- "scatter_weather_2023_2025.xlsx"

# ---------------------------------------------------------------------------
#  0. Reading the workbooks
# ---------------------------------------------------------------------------
readSheet <- function(path, sheet) {
  if (requireNamespace("readxl", quietly = TRUE)) {
    d <- as.data.frame(readxl::read_excel(path, sheet = sheet,
                                          .name_repair = "minimal"))
  } else if (requireNamespace("openxlsx", quietly = TRUE)) {
    d <- openxlsx::read.xlsx(path, sheet = sheet)
  } else {
    stop("Install readxl or openxlsx to open the workbooks:\n",
         '  install.packages("readxl")')
  }
  # Dates can arrive as POSIXct; keep them as plain yyyy-mm-dd text.
  for (j in seq_along(d))
    if (inherits(d[[j]], c("POSIXct", "Date")))
      d[[j]] <- format(d[[j]], "%Y-%m-%d")
  d
}

sheetNames <- function(path) {
  if (requireNamespace("readxl", quietly = TRUE)) readxl::excel_sheets(path)
  else openxlsx::getSheetNames(path)
}

param <- function(tbl, name) {
  v <- tbl$value[tbl$parameter == name]
  if (!length(v)) stop("model_parameters has no row named '", name, "'")
  as.numeric(v[1])
}

# ---------------------------------------------------------------------------
#  1. Degree-days
#
#      dd_hour = (T - T_base) / 24   when T >= T_base, else 0
#
#  accumulated from the first hour of the weather record. T_base is 11.1 degC
#  and there is no upper cut-off, so development keeps accruing linearly at
#  high temperature. The weather sheets already carry this column; it is
#  recomputed here so that the script works on weather you supply yourself.
# ---------------------------------------------------------------------------
degreeDays <- function(temp, tbase = 11.1) {
  cumsum(ifelse(temp >= tbase, (temp - tbase) / 24, 0))
}

# ---------------------------------------------------------------------------
#  2. Infection rate rho, from temperature and leaf wetness
#     (Ahn et al. 2008, as used here)
#
#      BW  = -0.659 * T + 25.108        hours of wetness needed to infect
#      IR  = wet / BW                   in a wet hour; 0 in a dry one
#      AIR = running sum of IR, reset to zero after 6 accumulated dry hours
#
#  Each calendar day contributes its maximum AIR. That daily value is then
#  carried across the degree-days the day spans, and mapped to an infection
#  rate by a logistic curve centred on the upper threshold:
#
#      rho = rho_base / (1 + exp(-k_rho * (AIR_day - AIR_up)))
#
#  and held at zero while AIR_day is at or below the lower threshold. rho is
#  constant within a degree-day, and is zero before the inoculation.
# ---------------------------------------------------------------------------
infectionRate <- function(w, rho_base, air_low, air_up, k_rho, tbase = 11.1) {

  dd_hour <- ifelse(w$temp >= tbase, (w$temp - tbase) / 24, 0)
  acdd    <- cumsum(dd_hour)

  wet <- as.numeric(w$lwet == 1)
  BW  <- -0.659 * w$temp + 25.108
  IR  <- ifelse(wet > 0, wet / BW, 0)

  n <- nrow(w); accdrh <- numeric(n); accir <- numeric(n)
  for (i in seq_len(n)) {
    accdrh[i] <- if (wet[i] > 0) 0 else (if (i == 1) 0 else accdrh[i - 1]) + 1
    accir[i]  <- if (accdrh[i] >= 6) 0 else (if (i == 1) 0 else accir[i - 1]) + IR[i]
  }

  day   <- sprintf("%04d-%02d-%02d", w$year, w$mon, w$day)
  keys  <- unique(day)                      # the record is chronological
  d_acdd  <- tapply(acdd,  day, max)[keys]
  d_accir <- tapply(accir, day, max)[keys]

  ndd <- floor(max(d_acdd))
  out <- rep(NA_real_, ndd)                 # AIR carried onto the dd grid
  for (i in seq_along(keys)) {
    upto <- floor(d_acdd[i])
    from <- if (i == 1) 1L else floor(d_acdd[i - 1]) + 1L
    if (from <= upto) out[from:upto] <- d_accir[i]
  }

  rho <- rho_base / (1 + exp(-k_rho * (out - air_up)))
  rho[is.na(out) | out <= air_low] <- 0
  rho
}

# ---------------------------------------------------------------------------
#  3. Fungicide concentration
#
#      C(t) = sum over applications i of  D_i * exp(-nu * (t - t_i))
#
#  for t >= t_i, with nu = ln(2) / t_half. An application after the end of
#  the run is ignored. The vector returned is indexed by degree-day, from 0.
# ---------------------------------------------------------------------------
concentration <- function(spray_dd, dose, t_end, half_life) {
  v <- rep(0, t_end + 1)
  if (!length(spray_dd)) return(v)
  nu <- log(2) / half_life
  for (i in seq_along(spray_dd)) {
    ti <- spray_dd[i]
    if (ti > t_end) { warning("an application at ", ti,
                              " dd falls after the end of the run"); next }
    k <- (ti + 1):(t_end + 1)
    v[k] <- v[k] + dose[i] * exp(-nu * (0:(t_end - ti)))
  }
  v
}

# ---------------------------------------------------------------------------
#  4. The driving functions at a given degree-day
# ---------------------------------------------------------------------------
# Logistic fruit growth, differentiated: dA/dt.
growthAt <- function(t, Amax, b, cc)
  (Amax * b * cc * exp(-cc * t)) / (1 + b * exp(-cc * t))^2

# The artificial inoculum, decaying from the inoculation.
inoculumAt <- function(t, F0, lambda, t_ai)
  if (t < t_ai) 0 else F0 * exp(-lambda * (t - t_ai + 1))

# The fungicide's effect on infection by the sensitive strain.
# alpha = 1 means no effect; alpha = 0 means infection is stopped.
alphaAt <- function(t, conc, alpha_max, beta) {
  i <- min(max(round(t) + 1L, 1L), length(conc))
  cval <- conc[i]; if (is.na(cval)) cval <- 0
  1 - alpha_max * (1 - exp(-beta * cval))
}

rhoAt <- function(t, rho, t_ai) {
  if (t < t_ai) return(0)
  i <- min(max(round(t), 1L), length(rho))
  v <- rho[i]; if (is.na(v)) 0 else v
}

# ---------------------------------------------------------------------------
#  5. The model
#
#   A   total fruit surface area of one plant          cm2 per plant
#   H   healthy fruit area                             cm2 per plant
#   Ls  latent area,     sensitive strain              cm2 per plant
#   Is  infectious area, sensitive strain              cm2 per plant
#   Lr  latent area,     resistant strain              cm2 per plant
#   Ir  infectious area, resistant strain              cm2 per plant
#   D   removed area                                   cm2 per plant
#   Cs  cumulative symptomatic area, for incidence     cm2 per plant
#
#  The fungicide multiplies the sensitive strain's infection terms and not
#  the resistant strain's; that difference is the whole of the selection.
#  There is no fitness cost and no mutation: the resistant strain is present
#  at the start at a frequency theta or not at all.
# ---------------------------------------------------------------------------
odeModel <- function(t, y, parms) {
  A <- y[1]; H <- y[2]; Ls <- y[3]; Is <- y[4]
  Lr <- y[5]; Ir <- y[6]; D <- y[7]; Cs <- y[8]
  p <- parms

  rho   <- rhoAt(t, p$rho, p$t_ai)
  F     <- inoculumAt(t, p$F0, p$lambda, p$t_ai)
  alpha <- alphaAt(t, p$conc, p$alpha_max, p$beta)
  g     <- growthAt(t, p$Amax, p$b_growth, p$c_growth)
  th    <- p$theta; AI <- p$area_ai

  dA  <- g
  dH  <- g - alpha * rho * Is * (H / A) - rho * Ir * (H / A)
  dLs <- alpha * rho * Is * (H / A) +
         alpha * rho * (1 - th) * F * (H / A) - Ls / p$tL
  dIs <- Ls / p$tL + AI * (1 - th) * F - Is / p$tI
  dLr <- rho * Ir * (H / A) + rho * th * F * (H / A) - Lr / p$tL
  dIr <- Lr / p$tL + AI * th * F - Ir / p$tI
  dD  <- Is / p$tI + Ir / p$tI
  dCs <- (Ls + Lr) / p$tL + AI * F

  list(c(dA, dH, dLs, dIs, dLr, dIr, dD, dCs))
}

# What the model is compared with.
#   frequency = (Lr + Ir) / (Ls + Is + Lr + Ir)
#   incidence = 1 - exp(-(Cs / kappa)^p)
# The frequency is undefined before the inoculation, when every lesion
# compartment is exactly zero; it is left NA rather than called zero.
frequencyOf <- function(m) {
  les <- m[, "Ls"] + m[, "Is"] + m[, "Lr"] + m[, "Ir"]
  ifelse(les > 0, (m[, "Lr"] + m[, "Ir"]) / les, NA_real_)
}
incidenceOf <- function(Cs, kappa, shape) 1 - exp(-(pmax(Cs, 0) / kappa)^shape)

# ---------------------------------------------------------------------------
#  6. One site-year
# ---------------------------------------------------------------------------
runSiteYear <- function(key, sy, sprays, weather, pars, verbose = TRUE) {

  r <- sy[sy$site_year == key, ]
  if (!nrow(r)) stop("no site-year called ", key)

  w <- weather[[key]]
  if (is.null(w)) stop("no weather sheet for ", key)

  t_end <- as.numeric(r$paired_degree_days)
  t_ai  <- as.numeric(r$inoculation_dd)

  rho <- infectionRate(w, pars$rho_base, pars$air_low, pars$air_up, pars$k_rho)
  if (length(rho) < t_end)
    stop(key, ": the weather reaches only ", length(rho),
         " degree-days but the run needs ", t_end)

  sp   <- sprays[sprays$site == r$site & sprays$year == r$year, ]
  sp   <- sp[order(sp$degree_days), ]
  conc <- concentration(as.numeric(sp$degree_days),
                        as.numeric(sp$dose_ug_per_mL), t_end, pars$half_life)

  parms <- c(pars, list(rho = rho, conc = conc, t_ai = t_ai,
                        theta = as.numeric(r$theta),
                        area_ai = as.numeric(r$area_ai_cm2_plant)))

  y0 <- c(A = 1, H = 1, Ls = 0, Is = 0, Lr = 0, Ir = 0, D = 0, Cs = 0)
  m  <- as.data.frame(lsoda(y = y0, times = 0:t_end, func = odeModel,
                            parms = parms))
  names(m)[1] <- "t"
  m$freq <- frequencyOf(as.matrix(m))
  m$inci <- incidenceOf(m$Cs, pars$kappa, pars$shape)
  m$conc <- conc[pmin(round(m$t) + 1L, length(conc))]
  m$rho  <- rho[pmin(pmax(round(m$t), 1L), length(rho))]
  m$rho[m$t < t_ai] <- 0

  if (verbose)
    cat(sprintf("%-16s t_ai %4.0f dd, %d application(s), run to %4.0f dd\n",
                key, t_ai, nrow(sp), t_end))
  m
}

# ---------------------------------------------------------------------------
#  7. Everything in the workbooks
# ---------------------------------------------------------------------------
main <- function() {

  for (f in c(INPUTS, WEATHER))
    if (!file.exists(f))
      stop(f, " is not in the working directory. Put both workbooks beside ",
           "this script, or edit INPUTS and WEATHER at the top.")

  sy     <- readSheet(INPUTS, "site_years")
  sprays <- readSheet(INPUTS, "spray_dates")
  obs_r  <- readSheet(INPUTS, "resistant_ratio")
  obs_i  <- readSheet(INPUTS, "disease_incidence")
  ptab   <- readSheet(INPUTS, "model_parameters")

  pars <- list(
    rho_base  = param(ptab, "rho_base"),
    kappa     = param(ptab, "kappa"),
    shape     = param(ptab, "shape"),
    half_life = param(ptab, "half-life"),
    beta      = param(ptab, "beta"),
    alpha_max = param(ptab, "alpha_max"),
    tL        = param(ptab, "latent period"),
    tI        = param(ptab, "infectious period"),
    Amax      = param(ptab, "maximum fruit area"),
    b_growth  = param(ptab, "growth b"),
    c_growth  = param(ptab, "growth c"),
    F0        = param(ptab, "initial infectious area"),
    lambda    = param(ptab, "inoculum decay"),
    air_low   = param(ptab, "AIR lower threshold"),
    air_up    = param(ptab, "AIR upper threshold"),
    k_rho     = param(ptab, "rho logistic steepness"))

  # the weather, one sheet per site-year, named <Site>_<year>
  weather <- list()
  for (s in setdiff(sheetNames(WEATHER), "README")) {
    w <- readSheet(WEATHER, s)
    bits <- strsplit(s, "_", fixed = TRUE)[[1]]
    weather[[paste0(tolower(bits[1]), "_", bits[2])]] <- w
  }

  cat("\n== running every site-year in the workbooks ==\n\n")
  res <- NULL; series <- NULL
  for (key in sy$site_year) {
    m <- runSiteYear(key, sy, sprays, weather, pars)
    r <- sy[sy$site_year == key, ]
    res <- rbind(res, data.frame(
      site_year = key,
      degree_days   = as.numeric(r$paired_degree_days),
      obs_frequency = as.numeric(r$obs_frequency),
      sim_frequency = tail(m$freq, 1),
      obs_incidence = as.numeric(r$obs_incidence),
      sim_incidence = tail(m$inci, 1),
      stringsAsFactors = FALSE))
    series <- rbind(series, cbind(site_year = key, m))
  }

  gof <- function(o, p) {
    k <- is.finite(o) & is.finite(p); o <- o[k]; p <- p[k]
    if (length(o) < 3) return(c(n = length(o), R2 = NA, CCC = NA, RMSE = NA))
    c(n = length(o),
      R2 = suppressWarnings(cor(o, p))^2,
      CCC = 2 * cov(o, p) * (length(o) - 1) / length(o) /
            (var(o) * (length(o) - 1) / length(o) +
             var(p) * (length(p) - 1) / length(p) + (mean(o) - mean(p))^2),
      RMSE = sqrt(mean((o - p)^2)))
  }

  cat("\n== observed against simulated, at the paired assessment ==\n\n")
  pr <- res
  for (j in 2:ncol(pr)) pr[[j]] <- round(as.numeric(pr[[j]]), 3)
  print(pr, row.names = FALSE)

  gf <- gof(res$obs_frequency, res$sim_frequency)
  gi <- gof(res$obs_incidence, res$sim_incidence)
  cat(sprintf("\n  frequency: n = %d  R2 = %.3f  CCC = %.3f  RMSE = %.3f\n",
              gf[["n"]], gf[["R2"]], gf[["CCC"]], gf[["RMSE"]]))
  cat(sprintf("  incidence: n = %d  R2 = %.3f  CCC = %.3f  RMSE = %.3f\n",
              gi[["n"]], gi[["R2"]], gi[["CCC"]], gi[["RMSE"]]))

  write.csv(res,    "model_run_results.csv",    row.names = FALSE)
  write.csv(series, "model_run_timeseries.csv", row.names = FALSE)

  yr   <- as.numeric(sub(".*_", "", res$site_year))
  pch  <- c("2023" = 21, "2024" = 22, "2025" = 24)[as.character(yr)]
  png("model_run_scatter.png", width = 11, height = 5.6, units = "in", res = 200)
  op <- par(mfrow = c(1, 2), mar = c(4.4, 4.6, 3.0, 1.2),
            mgp = c(2.6, 0.7, 0), las = 1)
  for (v in c("frequency", "incidence")) {
    o <- res[[paste0("obs_", v)]]; p <- res[[paste0("sim_", v)]]
    plot(o, p, xlim = c(0, 1.02), ylim = c(0, 1.02), pch = pch,
         bg = "#1f6feb", col = "black", cex = 1.7,
         xlab = paste("observed", v), ylab = paste("simulated", v),
         main = v)
    abline(0, 1, lwd = 1.6)
    g <- gof(o, p)
    legend("topleft", bty = "n", cex = 0.85,
           legend = c(sprintf("n = %d", g[["n"]]),
                      sprintf("R2 = %.3f", g[["R2"]]),
                      sprintf("CCC = %.3f", g[["CCC"]]),
                      sprintf("RMSE = %.3f", g[["RMSE"]])))
    legend("bottomright", bty = "n", cex = 0.8, legend = c(2023, 2024, 2025),
           pch = c(21, 22, 24), pt.bg = "#1f6feb", pt.cex = 1.3)
  }
  par(op); invisible(dev.off())

  cat("\nwritten: model_run_results.csv, model_run_timeseries.csv,",
      "model_run_scatter.png\n\n")
  invisible(list(results = res, series = series, pars = pars,
                 obs_ratio = obs_r, obs_incidence = obs_i))
}

# ============================================================================
#  THINGS TO VARY
#
#  Run the script once as it is; it should reproduce the two scatter figures.
#  Then, to experiment, source this file instead of running it and call the
#  pieces yourself. For example, to see what a different spray programme
#  would have done at Suwon 2024:
#
#      source("run_anthracnose_resistance_model.R")
#      out <- main()
#      sy     <- readSheet(INPUTS, "site_years")
#      sprays <- readSheet(INPUTS, "spray_dates")
#      wx     <- list(suwon_2024 = readSheet(WEATHER, "Suwon_2024"))
#
#      # twice the dose
#      sp2 <- sprays; sp2$dose_ug_per_mL <- sp2$dose_ug_per_mL * 2
#      m   <- runSiteYear("suwon_2024", sy, sp2, wx, out$pars)
#      tail(m[, c("t", "freq", "inci")], 1)
#
#      # no fungicide at all
#      m0 <- runSiteYear("suwon_2024", sy, sprays[0, ], wx, out$pars)
#
#  To change a parameter, edit the copy in out$pars and pass it in. To change
#  the initial resistant fraction, edit theta in the site_years sheet, or
#  override it in the data frame you pass as `sy`.
#
#  WHAT TO KEEP IN MIND
#
#  * theta is the resistant fraction at inoculation. Where the first
#    assessment found no resistant isolates it sits at a floor of 0.001, and
#    because the model has no mutation term it cannot rise from there by
#    itself. Where it was fitted (Suwon and Jeonju 2024) the fit used those
#    two site-years only; every other value in the workbook is an observation.
#  * A_I and F_0 enter only as their product, so they cannot be told apart.
#  * Cheongyang and Chuncheon 2024 carry estimated leaf wetness and assumed
#    spray dates; see the READMEs. Neither is reproduced by the model, and
#    they are in the workbooks so that can be seen, not because they fit.
#  * The degree-day scale has no upper temperature cut-off.
# ============================================================================

if (!interactive()) main()
