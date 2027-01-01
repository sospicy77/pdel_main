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

cat("\nJ. the repaired weather reader\n")
w <- data.frame(
  datetime = c("2024-06-01 13:00:00", "2024-06-01 14:00:00",
               "2024-06-02 00:00:00",            # the 15:00 row, mis-stamped
               "2024-06-01 16:00:00", "2024-06-01 17:00:00",
               "2024-06-02 00:00:00"),           # the real midnight
  temp = c(20, 21, 22, 21, 20, 15), lwet = c(0, 0, 0, 0, 0, 1),
  stringsAsFactors = FALSE)
rw <- repairWeather(w, verbose = FALSE)
ok("the mis-stamped row lands at 15:00",
   format(rw$datetime[3], "%Y-%m-%d %H:%M") == "2024-06-01 15:00")
ok("no row is lost and none is duplicated",
   nrow(rw) == 6 && !any(duplicated(rw$datetime)))
ok("the real midnight is still there",
   any(format(rw$datetime, "%Y-%m-%d %H:%M") == "2024-06-02 00:00"))

cat("\nK. the incidence module\n")
Cs <- seq(0, 2000, length.out = 400)
i1 <- incidenceFromCumArea(Cs, kappa = 300)
i2 <- incidenceFromCumArea(Cs, kappa = 300, shape = 2.5)
ok("Poisson link is monotone and inside [0,1]",
   !is.unsorted(i1) && all(i1 >= 0 & i1 <= 1))
ok("Weibull link is monotone and inside [0,1]",
   !is.unsorted(i2) && all(i2 >= 0 & i2 <= 1))
ok("shape > 1 lowers incidence at low lesion area",
   i2[2] < i1[2])
# Only over the range where the link has not saturated: once exp(-x)
# underflows to 0 the incidence is exactly 1 and no inverse can recover Cs.
# The check is relative, not absolute: as incidence approaches 1 the
# information left in 1 - I runs out of double precision, so the recovered
# area carries an absolute error that grows with the area itself while the
# relative error stays at the 1e-7 floor.
relerr <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-9))
u1 <- i1 < 1 - 1e-12; u2 <- i2 < 1 - 1e-12
ok("the link inverts, Poisson",
   relerr(cumAreaFromIncidence(i1[u1][-1], 300), Cs[u1][-1]) < 1e-6)
ok("the link inverts, Weibull",
   relerr(cumAreaFromIncidence(i2[u2][-1], 300, shape = 2.5), Cs[u2][-1]) < 1e-6)
ok("zero area gives zero incidence", i1[1] == 0 && i2[1] == 0)

cat("\nL. the eighth state changes nothing upstream of it\n")
li <- s$l_input
l_out8 <- getFungicideDynamics(li, vector("list", 10), s$thermal_risk)
# At lsoda's default tolerance the two runs differ by about 1e-3 in absolute
# area. That is the solver, not the model: carrying an eighth state changes
# the step sizes error control picks. Tightening the tolerance drives the
# difference down in step with it (1e-3 at 1e-6, 8e-7 at 1e-10, 8e-9 at
# 1e-12), which is what a purely numerical difference does and what a real
# one would not. The comparison is therefore made at a tight tolerance.
m7 <- lsoda(li$v_initialValues, 0:li$t_end, odeModel_dev_one, parms = NA,
            l_input = li, l_output = l_out8, rtol = 1e-10, atol = 1e-10)
m8 <- lsoda(c(li$v_initialValues, 0), 0:li$t_end, odeModel_fit, parms = NA,
            l_input = li, l_output = l_out8, rtol = 1e-10, atol = 1e-10)
ok("odeModel_fit reproduces odeModel_dev_one on the first seven states",
   max(abs(m7[, 2:8] - m8[, 2:8])) < 1e-5,
   sprintf("(max diff %.2e)", max(abs(m7[, 2:8] - m8[, 2:8]))))
ok("cumulative symptomatic area never decreases", !is.unsorted(m8[, 9]))
li$fitnessCost <- 0.3
m8c <- lsoda(c(li$v_initialValues, 0), 0:li$t_end, odeModel_fit, parms = NA,
             l_input = li, l_output = l_out8)
ok("a fitness cost slows the resistant strain",
   tail(m8c[, 6] + m8c[, 7], 1) < tail(m8[, 6] + m8[, 7], 1))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
