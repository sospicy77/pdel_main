# header ####################################################
# 'runModelForSite.R'

# Title: -
# Description: Runs the whole pipeline for one site-year and returns the
#   simulation together with the observations lined up on it. Each call
#   builds its own l_input, l_output and thermal_risk, so sites can be run
#   one after another without interfering.

# R version: 4.2.1
# Script version: 2.0

# FIX 2.0
#   [1] thermal_risk is handed to dateToDegreeDay() and getFungicideDynamics()
#       instead of being left to a global lookup. Until now the local
#       thermal_risk built here was invisible to those functions, which read
#       whatever global one an earlier run had left behind: the independence
#       this file was written for did not hold. This is the fix that matters
#       most for multi-site runs.
#   [2] Severity counts the sensitive strain. It read
#           (Lr + Ir + D) / A
#       which leaves out Ls and Is, apparently copied from the numerator of
#       v_freq just above. Early in the season, when the sensitive strain
#       holds most of the lesion area, that understates severity badly, and
#       severity is what drives every predicted incidence. It now reads
#           (Ls + Is + Lr + Ir + D) / A
#       The old definition is available as severity_def = "resistant_only"
#       so the two can be compared.
#       THIS CHANGES RESULTS. Check it against the intended definition.
#   [3] theta was assigned after lsoda() had already run, so the observed
#       initial frequency was computed and then ignored, and every run used
#       the default 0.01. The assignment now happens before the solve and is
#       governed by use_observed_theta, which defaults to FALSE to keep the
#       old behaviour. Set it TRUE to use the observed value; results move.
#   [4] Each site gets its own l_output.

# Input:
#   rootDir, Site, Year, doses, and the two switches above
# Output:
#   list(l_input, thermal_risk, m_out, m_out2, m_output, ratio, inci)

# Script start #################################################
runModelForSite <- function(rootDir, Site, Year,
                            Dose1 = 50, Dose2 = 50, Dose3 = 50, Dose4 = 50,
                            severity_def = c("all_lesions", "resistant_only"),
                            use_observed_theta = FALSE,
                            rho_shape = "logistic") {

  severity_def <- match.arg(severity_def)

  l_input  <- vector("list", 100)
  l_output <- vector("list", 100)                                      # [4]
  l_input[[1]] <- rootDir
  names(l_input)[1] <- "rootDir"

  dateinfo <- read.csv(file = paste(rootDir, "/Input/dateInfo.csv", sep = ""),
                       header = TRUE) %>% select(1:9)
  numFruit <- read.csv(file = paste(rootDir, "/Input/numFruit.csv", sep = ""),
                       header = TRUE) %>% as.data.frame()

  dateinfo[, 4:9] <- lapply(dateinfo[, 4:9], function(col) {
    as.Date(col, format = "%Y-%m-%d")
  }) %>% as.data.frame()

  filtered_dateinfo <- subset(dateinfo, year == Year & site == Site)
  row.names(filtered_dateinfo) <- NULL
  filtered_numFruit <- subset(numFruit, year == Year & site == Site)
  row.names(filtered_numFruit) <- NULL

  if (nrow(filtered_dateinfo) == 0) {
    stop("runModelForSite(): dateInfo.csv has no rows for ", Site, " ", Year, ".")
  }
  if (nrow(filtered_numFruit) == 0) {
    stop("runModelForSite(): numFruit.csv has no rows for ", Site, " ", Year, ".")
  }

  wth <- paste0("Input/hourly_", Site, "_", Year, ".csv")

  l_input <- getUserInput_dev(l_input)

  l_input$area_ai    <- 161.594 / filtered_numFruit$number
  l_input$nameDirOut <- "Output_241006"
  l_input$t_ai       <- filtered_dateinfo$value1[1] %>% as.character()
  l_input$t_end      <- filtered_dateinfo$value1[4] %>% as.character()
  l_input$t_1st_obs  <- filtered_dateinfo$value1[3] %>% as.character()
  l_input$t_2nd_obs  <- filtered_dateinfo$value2[3] %>% as.character()
  l_input$t_3rd_obs  <- filtered_dateinfo$value3[3] %>% as.character()
  l_input$t_4th_obs  <- filtered_dateinfo$value4[3] %>% as.character()

  index <- min(which(is.na(names(l_input))))
  for (k in 1:5) {
    l_input[[index + k - 1]] <- filtered_dateinfo[[paste0("value", k)]][5] %>%
      as.character()
    names(l_input)[index + k - 1] <- paste0("t_dis_read_", k)
  }

  l_input$halfLife <- 75
  l_input$beta     <- 0.11
  l_input$tL       <- 110
  l_input$tI       <- 294

  spraytime <- filtered_dateinfo[2, 4:7]
  l_input$v_tSpray <- spraytime[!is.na(spraytime)] %>% as.character()
  l_input$v_dose   <- c(Dose1, Dose2, Dose3, Dose4)

  thermal_risk <- thermalAnthrRisk(rootDir, wth,
                                   uprthshd = 2.4, dwnthshd = 0.8,
                                   baserho = 0.28, rho_shape = rho_shape)

  index <- min(which(is.na(names(l_input))))
  l_input[[index]] <- list(thermal_risk$relrho)
  names(l_input)[index] <- "daily_rho"

  # Dates to degree-days, against THIS site's weather.                  # [1]
  for (nm in c("t_1st_obs", "t_2nd_obs", "t_3rd_obs", "t_4th_obs",
               "t_dis_read_1", "t_dis_read_2", "t_dis_read_3",
               "t_dis_read_4", "t_dis_read_5")) {
    l_input[[nm]] <- dateToDegreeDay(l_input[[nm]], "median", thermal_risk)
  }
  l_input$t_ai  <- dateToDegreeDay(l_input$t_ai,  "median", thermal_risk)
  l_input$t_end <- dateToDegreeDay(l_input$t_end, "max",    thermal_risk)

  # Observations, read before the solve so that theta can use them.     # [3]
  obsFreqInci <- read.csv(file = paste(rootDir, "/Input/obs_freq_inci.csv", sep = ""),
                          header = TRUE)
  obsFreqInci <- obsFreqInci[1:31, ] %>% as.data.frame()
  filtered_obsfreq <- subset(obsFreqInci, year == Year & site == Site)
  row.names(filtered_obsfreq) <- NULL
  if (nrow(filtered_obsfreq) == 0) {
    stop("runModelForSite(): obs_freq_inci.csv has no rows for ", Site, " ", Year, ".")
  }

  if (use_observed_theta) {
    l_input$theta <- filtered_obsfreq$value1[1] / 100
  }

  l_output <- getFungicideDynamics(l_input, l_output, thermal_risk)     # [1]

  m_out <- lsoda(l_input$v_initialValues, 0:l_input$t_end, odeModel_dev_one,
                 parms = NA, l_input = l_input, l_output = l_output)
  m_out <- as.data.frame(cbind(m_out, l_output$v_conc))
  colnames(m_out) <- c("t", "A", "H", "Ls", "Is", "Lr", "Ir", "D", "C")

  v_freq <- (m_out$Lr + m_out$Ir) /
            (m_out$Ls + m_out$Is + m_out$Lr + m_out$Ir)
  v_freq[is.na(v_freq)] <- 0

  v_sev <- switch(severity_def,                                         # [2]
    all_lesions    = (m_out$Ls + m_out$Is + m_out$Lr + m_out$Ir + m_out$D) / m_out$A,
    resistant_only = (m_out$Lr + m_out$Ir + m_out$D) / m_out$A)
  v_sev[is.na(v_sev)] <- 0

  m_out <- cbind(m_out, rho = thermal_risk$relrho[1:length(v_freq)],
                 freq = v_freq, sev = v_sev)

  m_out2 <- cbind(m_out,
                  latent = m_out$Ls + m_out$Lr,
                  infectious = m_out$Is + m_out$Ir)
  m_out2$incidence <- convert_severity_to_incidence(m_out2$sev)

  df_ratio <- data.frame(
    t = c(l_input$t_1st_obs, l_input$t_2nd_obs, l_input$t_3rd_obs,
          l_input$t_4th_obs, l_input$t_end),
    obs_ratio = c(filtered_obsfreq$value1[1], filtered_obsfreq$value2[1],
                  filtered_obsfreq$value3[1], filtered_obsfreq$value4[1],
                  filtered_obsfreq$value5[1]) / 100,
    SD_ratio  = c(filtered_obsfreq$value1[3], filtered_obsfreq$value2[3],
                  filtered_obsfreq$value3[3], filtered_obsfreq$value4[3],
                  filtered_obsfreq$value5[3]) / 100
  )

  df_inci <- data.frame(
    t = c(l_input$t_dis_read_1, l_input$t_dis_read_2, l_input$t_dis_read_3,
          l_input$t_dis_read_4, l_input$t_dis_read_5, l_input$t_end),
    obs_inci = c(filtered_obsfreq$value1[2], filtered_obsfreq$value2[2],
                 filtered_obsfreq$value3[2], filtered_obsfreq$value4[2],
                 filtered_obsfreq$value5[2], filtered_obsfreq$value6[2]),
    SD_inci  = c(filtered_obsfreq$value1[4], filtered_obsfreq$value2[4],
                 filtered_obsfreq$value3[4], filtered_obsfreq$value4[4],
                 filtered_obsfreq$value5[4], filtered_obsfreq$value6[4])
  )
  df_inci <- cbind(df_inci, est_sev = convert_incidence_to_severity(df_inci$obs_inci))

  m_output <- merge(m_out2, df_ratio, by = "t", all.x = TRUE)
  m_output <- merge(m_output, df_inci, by = "t", all.x = TRUE)

  filtered_m_output_ratio <- m_output[m_output$t %in% df_ratio$t, ]
  filtered_m_output_inci  <- m_output[m_output$t %in% df_inci$t, ]

  return(list(
    l_input      = l_input,
    thermal_risk = thermal_risk,
    m_out        = m_out,
    m_out2       = m_out2,
    m_output     = m_output,
    ratio        = filtered_m_output_ratio,
    inci         = filtered_m_output_inci
  ))
}
