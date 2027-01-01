# header ####################################################
# 'getUserInput_dev.R'

# Title: Fungicide resistance modelling for chili pepper anthracnose
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Reference: https://doi.org/10.1111/j.1365-3059.2010.02380.x

# Description: Default values for every model input. Per-site values come
#   from Input/dateInfo.csv and Input/numFruit.csv through runModelForSite(),
#   which overrides what it needs.

# R version: 4.2.1
# Script version: 3.0

# FIX 3.0
#   [1] The logistic growth constants are inputs. They used to be written out
#       inside each ODE file, so Amax here (1725) was never read and editing
#       it changed nothing, while the ODEs ran on 1723.074. The defaults below
#       are the numbers the ODEs actually used, so results do not move.
#   [2] The blocks of per-site dates that were commented out here have been
#       dropped. They duplicated Input/dateInfo.csv and had gone stale: one
#       2024 Suwon spray list ended with a 2023 date. dateInfo.csv is the
#       single source for site dates.
#   [3] Values overridden by runModelForSite() are marked, since the two
#       files disagreed and the override is what the site runs used.

# Script start #################################################
getUserInput_dev = function(l_input) {

  # Directories and a name for the analysis, used in filenames
  nameDirOut   <- "Output"
  nameDirFig   <- "Figs"
  nameAnalysis <- "pyraclostrobin-anthracnose-chili_pepper"

  # Initial values of the state variables
  # NOTE: 'fruit area' is the area of the fruits of one plant, excluding the
  #       first fruit in the first Y branch, which is removed.
  A0  <- 1   # Total fruit area (cm^2)
  H0  <- 1   # Healthy fruit area (cm^2)
  Ls0 <- 0   # Latent area, sensitive strain (cm^2)
  Is0 <- 0   # Infectious area, sensitive strain (cm^2)
  Lr0 <- 0   # Latent area, resistant strain (cm^2)
  Ir0 <- 0   # Infectious area, resistant strain (cm^2)
  D0  <- 0   # Dead area (cm^2), after the infectious period
  v_initialValues <- c(A0, H0, Ls0, Is0, Lr0, Ir0, D0)

  # Fruit growth. NOTE: t is degree-days.                              # [1]
  Amax     <- 1723.074   # maximum fruit area (cm^2)
  b_growth <- 1074.385   # scaling factor, initial vs maximum area
  c_growth <- 0.0129     # growth rate of the fruit area (t^-1)

  # Artificially inoculated area per fruit (cm^2).
  # runModelForSite() recomputes this as 161.594 / number of fruits.
  area_ai <- 161.594 / 275

  # Dates. Defaults only; runModelForSite() takes these from dateInfo.csv. [2]
  t_ai       <- "2023-07-04"   # artificial inoculation
  t_1st_obs  <- "2023-07-13"
  t_2nd_obs  <- "2023-07-24"
  t_3rd_obs  <- "2023-08-01"
  t_4th_obs  <- "2023-08-08"
  t_end      <- "2023-08-16"   # one day after the last lesion sampling

  # Anthracnose. NOTE: t is degree-days.
  F0     <- 1      # infectious area on artificially inoculated fruits (cm^2)
  lambda <- 0.7    # rate of decrease of that area (t^-1); arbitrary constant,
                   # fast enough that the inoculation acts as a pulse
  theta  <- 0.01   # initial frequency of the resistant strain
  tL     <- 110    # length of the latent stage (t)        # [3] override: 110
  tI     <- 294    # length of the infectious stage (t)    # [3] override: 294

  # Pyraclostrobin. NOTE: t is degree-days.
  halfLife <- 75   # half-life (t).                        # [3] override: 75
                   # OPEN: 75 degree-days is what the site runs used; the
                   # earlier value here was 15*7 = 105, derived as a 7-day
                   # half-life at 15 degree-days per day (26.6 C July mean
                   # minus 11.1 C base). Record which is intended and why.
                   # https://doi.org/10.1016/j.ecoenv.2019.109445
  alphaMax <- 1    # maximum proportional reduction of infection efficiency
  beta     <- 0.11 # shape parameter of the dose-response curve
                   # [3] override: 0.11; this file used to hold 0.05

  # Spray programme
  # NOTE:
  # - dates are converted to degree-days later in the pipeline
  # - the last spray must fall before t_end, or it is skipped with a warning
  # - element i of the dates matches element i of the doses
  v_tSpray <- c("2023-07-19", "2023-07-24", "2023-08-01", "2023-08-08")
  v_dose   <- c(50, 50, 50, 50)   # doses (ppm)

  # Second, low-risk fungicide. Read only by getFungicideDynamics2() and
  # odeModel_dev2(); the single-fungicide runs ignore it.
  v_tSpray_low <- c("2023-07-04", "2023-07-18", "2023-08-07")
  v_dose_low   <- c(50, 50, 50)

  # Add the values to l_input
  addToList <- function(varName, l_input) {
    index <- min(which(is.na(names(l_input))))
    l_input[[index]] <- eval(parse(text = varName))
    names(l_input)[index] <- varName
    return(l_input)
  }

  v_varNames = c("nameDirOut", "nameDirFig", "nameAnalysis",
                 "v_initialValues",
                 "Amax", "b_growth", "c_growth", "area_ai",
                 "t_ai", "t_end",
                 "F0", "lambda", "theta", "tL", "tI",
                 "halfLife", "alphaMax", "beta",
                 "v_tSpray", "v_dose", "v_tSpray_low", "v_dose_low",
                 "t_1st_obs", "t_2nd_obs", "t_3rd_obs", "t_4th_obs")

  for (i in 1:length(v_varNames)) { l_input <- addToList(v_varNames[i], l_input) }

  return(l_input)
}
