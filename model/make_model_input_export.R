# header ####################################################
# 'make_model_input_export.R'

# Title: Export the inputs behind the two scatter figures
# Author: Kwang-Hyung Kim's group, with Claude
# Note:
#   Writes one CSV per table into Output/model_input_export/, which
#   make_model_input_workbooks.py turns into two workbooks. Only the
#   site-years that appear in the scatters are exported, and within each
#   one only the assessments up to the pair, and only the sprays and
#   weather hours the run actually reaches.
# ###########################################################

suppressPackageStartupMessages({library(deSolve); library(dplyr)})
rootDir <- normalizePath(".")
source(file.path(rootDir, "Scripts", "loadScripts.R"))

OUT <- file.path(rootDir, "Output", "model_input_export")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

fit    <- readRDS(file.path(rootDir, "Output", "fit_2024.rds"))
shared <- fit$best$pars$shared
fitted_theta <- fit$best$pars$theta
prepareAllWeather(rootDir, verbose = FALSE)

rp <- read.csv(file.path(rootDir, "Output", "resistance_allsites_paired.csv"),
               stringsAsFactors = FALSE)
ip <- read.csv(file.path(rootDir, "Output", "incidence_allsites_paired.csv"),
               stringsAsFactors = FALSE)

siteyears <- rp[order(rp$year, rp$site), c("site", "year", "site_year")]

sy <- ratio_obs <- inci_obs <- spr <- NULL

for (i in seq_len(nrow(siteyears))) {
  site <- siteyears$site[i]; year <- siteyears$year[i]
  key  <- siteyears$site_year[i]

  keep_r <- rp$paired_assessment[rp$site_year == key]
  theta  <- rp$theta[rp$site_year == key]
  tsrc   <- rp$theta_source[rp$site_year == key]

  b <- buildSiteYear(rootDir, site, year,
                     pars = c(shared, list(baserho = shared$baserho,
                                           theta = theta)),
                     use_read_dates = FALSE)
  o <- b$obs
  dd_end <- round(b$dd_sampling[keep_r])

  # ---- one row per site-year -------------------------------------------
  ir <- ip[ip$site_year == key, ]
  sy <- rbind(sy, data.frame(
    site = site, year = year, site_year = key,
    inoculation_date   = as.character(o$t_ai),
    inoculation_dd     = b$l_input$t_ai,
    paired_date        = as.character(b$obs$sampling[keep_r]),
    paired_degree_days = dd_end,
    ratio_assessments     = keep_r,
    incidence_assessments = if (nrow(ir)) ir$paired_assessment else NA_integer_,
    plants             = o$nFruit[1],
    area_ai_cm2_plant  = round(b$l_input$area_ai, 4),
    theta              = theta,
    theta_source       = tsrc,
    obs_frequency      = rp$observed[rp$site_year == key],
    sim_frequency      = round(rp$simulated[rp$site_year == key], 4),
    obs_incidence      = if (nrow(ir)) ir$observed  else NA_real_,
    sim_incidence      = if (nrow(ir)) round(ir$simulated, 4) else NA_real_,
    stringsAsFactors = FALSE))

  # ---- the two observation series ---------------------------------------
  # They are separate surveys on separate dates. samplingDate carries the
  # isolate collections behind resistantRatio; readDate carries the disease
  # readings behind diseaseIncidence. At Suwon and Cheongyang 2024 the
  # incidence series has one reading more than the frequency series has
  # collections, so the two must never be lined up by position.
  gv <- function(v, k) if (is.null(v) || length(v) < k) NA else v[k]

  for (k in seq_len(keep_r))
    ratio_obs <- rbind(ratio_obs, data.frame(
      site = site, year = year, assessment = k,
      sampling_date   = as.character(gv(o$sampling, k)),
      degree_days     = round(gv(b$dd_sampling, k)),
      resistant_ratio = gv(o$ratio, k),
      resistant_ratio_sd = gv(o$ratio_sd, k),
      stringsAsFactors = FALSE))

  keep_i <- if (nrow(ir)) ir$paired_assessment else NA_integer_
  if (!is.na(keep_i)) {
    dd_r <- if (is.null(o$read)) b$dd_sampling else
            vapply(o$read, function(d)
                   as.numeric(dateToDegreeDay(d, "median", b$thermal_risk)),
                   numeric(1))
    rdate <- if (is.null(o$read)) o$sampling else o$read
    for (k in seq_len(keep_i))
      inci_obs <- rbind(inci_obs, data.frame(
        site = site, year = year, assessment = k,
        reading_date = as.character(gv(rdate, k)),
        degree_days  = round(gv(dd_r, k)),
        disease_incidence    = gv(o$inci, k),
        disease_incidence_sd = gv(o$inci_sd, k),
        stringsAsFactors = FALSE))
  }

  # ---- sprays the run reaches -------------------------------------------
  if (!is.null(o$spray)) {
    for (k in seq_along(o$spray)) {
      dd <- b$dd_spray[k]
      if (!is.finite(dd) || dd > dd_end) next
      spr <- rbind(spr, data.frame(
        site = site, year = year, application = k,
        date = as.character(o$spray[k]), degree_days = round(dd),
        dose_ug_per_mL = b$l_input$v_dose[k],
        active_ingredient = "pyraclostrobin", product = "Cabrio",
        stringsAsFactors = FALSE))
    }
  }

  # ---- weather the run reaches ------------------------------------------
  # thermal_risk holds one row per degree-day, not per hour, so the hourly
  # accumulation is redone here exactly as thermalAnthrRisk() does it:
  # (temp - 11.1) / 24 each hour, nothing below the base, no upper cut-off.
  w  <- read.csv(file.path(rootDir, "Input",
                           sprintf("hourly_%s_%d.csv", site, year)),
                 stringsAsFactors = FALSE)
  w$degree_days <- round(cumsum(ifelse(w$temp >= 11.1,
                                       (w$temp - 11.1) / 24, 0)), 3)
  # Whole calendar days only. The infection-risk submodel takes each day's
  # maximum accumulated risk, so a day cut in half would give a different
  # rho for the degree-days it covers. Keep every day up to and including
  # the one in which the run's last degree-day falls, and drop the rest.
  day_id  <- with(w, sprintf("%04d-%02d-%02d", year, mon, day))
  reached <- which(w$degree_days >= dd_end)
  last_day <- if (length(reached)) day_id[reached[1]] else tail(day_id, 1)
  w <- w[day_id <= last_day, c("year", "mon", "day", "hour",
                               "temp", "lwet", "degree_days")]
  write.csv(w, file.path(OUT, sprintf("weather_%s_%d.csv", site, year)),
            row.names = FALSE)
  cat(sprintf("%-16s pair #%d at %4d dd  | %d ratio, %s incidence, %d sprays, %d weather hours\n",
              key, keep_r, dd_end, keep_r,
              if (nrow(ir)) as.character(ir$paired_assessment) else "no",
              sum(spr$site == site & spr$year == year), nrow(w)))
}

write.csv(sy,   file.path(OUT, "site_years.csv"),  row.names = FALSE)
write.csv(ratio_obs, file.path(OUT, "resistant_ratio.csv"),   row.names = FALSE)
write.csv(inci_obs,  file.path(OUT, "disease_incidence.csv"), row.names = FALSE)
write.csv(spr,  file.path(OUT, "spray_dates.csv"), row.names = FALSE)

# ---- parameters ---------------------------------------------------------
b <- buildSiteYear(rootDir, "suwon", 2024,
                   pars = c(shared, list(baserho = shared$baserho)),
                   use_read_dates = FALSE)
li <- b$l_input
par <- rbind(
 data.frame(parameter="rho_base", symbol="rho_base", value=shared$baserho,
            unit="-", source="fitted on Suwon and Jeonju 2024"),
 data.frame(parameter="kappa", symbol="kappa", value=shared$kappa,
            unit="cm2 per plant", source="fitted on Suwon and Jeonju 2024"),
 data.frame(parameter="shape", symbol="p", value=shared$shape,
            unit="-", source="fitted on Suwon and Jeonju 2024"),
 data.frame(parameter="half-life", symbol="t_half", value=shared$halfLife,
            unit="degree-days", source="held; free fits ran to the bound"),
 data.frame(parameter="beta", symbol="beta", value=shared$beta,
            unit="mL per ug", source="held; the objective is flat above 0.3"),
 data.frame(parameter="alpha_max", symbol="alpha_max", value=li$alphaMax,
            unit="-", source="fixed structure"),
 data.frame(parameter="latent period", symbol="t_L", value=li$tL,
            unit="degree-days", source="fixed structure"),
 data.frame(parameter="infectious period", symbol="t_I", value=li$tI,
            unit="degree-days", source="fixed structure"),
 data.frame(parameter="maximum fruit area", symbol="A_max", value=li$Amax,
            unit="cm2 per plant", source="logistic fit to fruit growth"),
 data.frame(parameter="growth b", symbol="b", value=li$b_growth,
            unit="-", source="logistic fit to fruit growth"),
 data.frame(parameter="growth c", symbol="c", value=li$c_growth,
            unit="per degree-day", source="logistic fit to fruit growth"),
 data.frame(parameter="inoculated lesion area, total", symbol="-",
            value=161.594, unit="cm2 per plot",
            source="the same area inoculated at every plot"),
 data.frame(parameter="initial infectious area", symbol="F_0", value=li$F0,
            unit="cm2", source="fixed; only A_I x F_0 is identifiable"),
 data.frame(parameter="inoculum decay", symbol="lambda", value=li$lambda,
            unit="per degree-day", source="arbitrary constant, no source"),
 data.frame(parameter="fitness cost", symbol="-", value=0,
            unit="-", source="set to zero; not estimated"),
 data.frame(parameter="base temperature", symbol="T_base", value=11.1,
            unit="degC", source="degree-days accumulated hourly, no upper cut-off"),
 data.frame(parameter="AIR lower threshold", symbol="AIR_low", value=0.8,
            unit="-", source="Ahn et al. (2008), as used here"),
 data.frame(parameter="AIR upper threshold", symbol="AIR_up", value=2.4,
            unit="-", source="Ahn et al. (2008), as used here"),
 data.frame(parameter="rho logistic steepness", symbol="k_rho", value=1.2,
            unit="-", source="shape of the AIR-to-rho map"),
 data.frame(parameter="dry hours that reset AIR", symbol="-", value=6,
            unit="hours", source="Ahn et al. (2008)"),
 data.frame(parameter="dose per application", symbol="D", value=50,
            unit="ug per mL", source="pyraclostrobin, label rate"))
for (nm in names(fitted_theta))
  par <- rbind(par, data.frame(parameter=paste0("theta (", nm, ")"),
               symbol="theta", value=fitted_theta[[nm]], unit="-",
               source="fitted on Suwon and Jeonju 2024"))
write.csv(par, file.path(OUT, "model_parameters.csv"), row.names = FALSE)

# ---- state variables and their initial values ---------------------------
iv <- li$v_initialValues
sv <- data.frame(
  order = 1:8,
  state = c("A", "H", "Ls", "Is", "Lr", "Ir", "D", "Cs"),
  meaning = c("total fruit surface area of one plant",
              "healthy fruit area",
              "latent lesion area, sensitive strain",
              "infectious lesion area, sensitive strain",
              "latent lesion area, resistant strain",
              "infectious lesion area, resistant strain",
              "removed (post-infectious) lesion area",
              "cumulative symptomatic area, for incidence"),
  unit = rep("cm2 per plant", 8),
  initial_value = c(iv[1:7], 0),
  stringsAsFactors = FALSE)
write.csv(sv, file.path(OUT, "state_variables.csv"), row.names = FALSE)

cat(sprintf("\nwritten: %s\n", OUT))
