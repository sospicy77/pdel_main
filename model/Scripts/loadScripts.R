# header ####################################################
# 'loadScripts.R'

# Title: -
# Author: Kwang-Hyung Kim, Seoul National University

# Description: Loads the scripts for the analysis.

# R version: 4.2.1
# Script version: 4.0

# FIX 4.0: this replaces the three copies that were in circulation
#   (loadScripts.R, loadScripts_v2.R, loadScripts_v3.R), which sourced
#   different sets of files. The v3 list was the only one that matched the
#   current pipeline, since runModelForSite() needs severityToIncidence.R,
#   and none of the three loaded runModelForSite.R itself. One file now.

# Script start #################################################

### LOAD SCRIPTS FOR ANALYSIS
source(file.path(rootDir, "getUserInput_dev.R"))
source(file.path(rootDir, "runModelForSite.R"))
source(file.path(rootDir, "development_script_parameterization.R"))

source(file.path(rootDir, "Scripts", "dateToDegreeDay.R"))
source(file.path(rootDir, "Scripts", "thermalAnthrRisk.R"))
source(file.path(rootDir, "Scripts", "getFungicideDynamics.R"))
source(file.path(rootDir, "Scripts", "severityToIncidence.R"))

source(file.path(rootDir, "Scripts", "prepareWeather.R"))
source(file.path(rootDir, "Scripts", "loadObservations.R"))
source(file.path(rootDir, "Scripts", "incidenceModule.R"))
source(file.path(rootDir, "Scripts", "odeModel_fit.R"))
source(file.path(rootDir, "Scripts", "runSiteYear.R"))
source(file.path(rootDir, "Scripts", "calibrate.R"))
source(file.path(rootDir, "Scripts", "plotCalibration.R"))

source(file.path(rootDir, "Scripts", "odeModelHelpers.R"))
source(file.path(rootDir, "Scripts", "odeModel_dev_one.R"))
source(file.path(rootDir, "Scripts", "odeModel_dev2.R"))
source(file.path(rootDir, "Scripts", "odeModel_dev_no_resistant_strain.R"))

### Output and plotting scripts.
### These were not among the files handed over; source them when present so
### that the pipeline still loads without them.
for (f in c("createOutput.R", "plotStateVariables1.R", "plotStateVariables2.R",
            "plotFreqResistance.R", "plotFungicideConc.R")) {
  p <- file.path(rootDir, "Scripts", f)
  if (file.exists(p)) source(p) else message("loadScripts.R: ", f, " not found; skipped.")
}
