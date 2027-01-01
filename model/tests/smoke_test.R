# 'smoke_test.R'
# Exercises the pipeline on the synthetic sandbox built by
# make_synthetic_input.R. It shows that the code runs and that the repairs
# behave as described in README.md. It says nothing about whether the
# science is right.
#
#   cd model/tests && Rscript make_synthetic_input.R && Rscript smoke_test.R

suppressPackageStartupMessages({library(deSolve); library(dplyr)})

sandbox <- file.path(normalizePath("."), "_sandbox")
if (!dir.exists(sandbox)) stop("run make_synthetic_input.R first")
setwd(sandbox)
rootDir <- getwd()
source(file.path(rootDir, "Scripts", "loadScripts.R"))

pass <- 0; fail <- 0
ok <- function(label, cond, detail = "") {
  if (isTRUE(cond)) { pass <<- pass + 1; cat("  PASS  ", label, detail, "\n") }
  else              { fail <<- fail + 1; cat("  FAIL  ", label, detail, "\n") }
}

cat("\nA. two sites run in succession\n")
s <- runModelForSite(rootDir, "suwon",  2023)
j <- runModelForSite(rootDir, "jeonju", 2023)
ok("sites get different degree-day scales", s$l_input$t_end != j$l_input$t_end,
   sprintf("(suwon %d, jeonju %d)", s$l_input$t_end, j$l_input$t_end))

cat("\nB. order independence\n")
s2 <- runModelForSite(rootDir, "suwon", 2023)
ok("re-running suwon after jeonju reproduces it",
   isTRUE(all.equal(s$m_out, s2$m_out)))

cat("\nC. severity definition\n")
old <- runModelForSite(rootDir, "suwon", 2023, severity_def = "resistant_only")
ok("all_lesions is at least resistant_only everywhere",
   all(s$m_out$sev >= old$m_out$sev - 1e-12))
ok("the two definitions differ", max(abs(s$m_out$sev - old$m_out$sev)) > 0)

cat("\nD. use_observed_theta\n")
th <- runModelForSite(rootDir, "suwon", 2023, use_observed_theta = TRUE)
ok("default keeps theta at 0.01", s$l_input$theta == 0.01)
ok("switch picks the observed theta up", th$l_input$theta == 0.05)
ok("and it changes the run",
   !isTRUE(all.equal(tail(s$m_out$freq, 1), tail(th$m_out$freq, 1))))

cat("\nE. rho_shape\n")
pw <- runModelForSite(rootDir, "suwon", 2023, rho_shape = "piecewise")
ok("the two shapes differ",
   !isTRUE(all.equal(s$thermal_risk$relrho, pw$thermal_risk$relrho)))
ok("neither exceeds baserho",
   max(s$thermal_risk$relrho, pw$thermal_risk$relrho, na.rm = TRUE) <= 0.28 + 1e-12)

cat("\nF. guard clauses\n")
ok("odeModel_dev2 refuses an l_output without v_conc_low",
   inherits(tryCatch(odeModel_dev2(1, rep(1, 7), NA, s$l_input,
                                   list(v_conc = rep(0, 10))),
                     error = function(e) e), "error"))
ok("dateToDegreeDay refuses to fall back on a global",
   inherits(tryCatch(dateToDegreeDay("2023-07-04", "median"),
                     error = function(e) e), "error"))

cat("\nG. a spray after t_end warns\n")
warned <- FALSE
withCallingHandlers({
  li <- s$l_input; li$v_tSpray <- "2023-08-30"; li$v_dose <- 50
  invisible(getFungicideDynamics(li, vector("list", 10), s$thermal_risk))
}, warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
ok("warning raised", warned)

cat("\nH. the sensitive-only variant, five states\n")
l_out <- getFungicideDynamics(s$l_input, vector("list", 10), s$thermal_risk)
m <- lsoda(s$l_input$v_initialValues[c(1, 2, 3, 4, 7)], 0:s$l_input$t_end,
           odeModel_dev_no_resistant_strain, parms = NA,
           l_input = s$l_input, l_output = l_out)
ok("runs and returns every step", nrow(m) == s$l_input$t_end + 1)

cat("\nI. fitBeta\n")
fb <- fitBeta(rootDir, "Input/hourly_suwon_2023.csv",
              obs.freq = c(0.24, 0.50, 0.79, 0.86),
              obsDates = c("2023-07-24", "2023-08-01", "2023-08-08", "2023-08-16"),
              param = seq(0.05, 0.15, by = 0.05))
ok("returns one row per beta, sorted by rmse",
   nrow(fb) == 3 && !is.unsorted(fb$rmse))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
