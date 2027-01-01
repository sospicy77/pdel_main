# Fungicide resistance model

Two things live here. **README.md**, this file, records the review and repair
of the scripts as they were handed over. **CALIBRATION.md** covers the fit to
the 2024 field data: the three modules the model needed before incidence
could be fitted at all, and how the joint calibration is run.

Thirteen scripts were handed over, several of them competing copies of the
same file. This directory holds one canonical set. Every change is recorded
in the header of the file it was made in, marked `FIX`.

## Which file is which

| File | Status |
|---|---|
| `runModelForSite.R` | **Canonical entry point.** One site-year per call. |
| `getUserInput_dev.R` | Defaults for every input. |
| `Scripts/loadScripts.R` | **Canonical loader**, replacing three divergent copies. |
| `Scripts/odeModel_dev_one.R` | **The model the site runs use**: one fungicide, resistant strain unaffected. |
| `Scripts/odeModel_dev2.R` | Variant: two fungicides. Needs `getFungicideDynamics2()`. Not the single-fungicide model. |
| `Scripts/odeModel_dev_no_resistant_strain.R` | Variant: sensitive population only. Five state variables, not seven. |
| `Scripts/odeModelHelpers.R` | New. Time indexing and growth curve, shared by the three models. |
| `Scripts/thermalAnthrRisk.R` | Three near-identical copies folded into one core with three wrappers. |
| `Scripts/getFungicideDynamics.R` | Single- and two-fungicide versions over one core. |
| `Scripts/dateToDegreeDay.R` | Signature changed; see below. |
| `Scripts/severityToIncidence.R` | Severity ↔ incidence conversion. |
| `development_script_parameterization.R` | Beta sweep, now runnable, as `fitBeta()`. |
| `calibrate_2024.R` | **Joint fit** to Suwon and Jeonju 2024. See CALIBRATION.md. |
| `validate.R` | The 2024 fit applied to site-years it was not fitted to. |
| `Scripts/prepareWeather.R` | Repairs the 15:00 export fault in every weather file. |
| `Scripts/loadObservations.R` | Reads the long observation file; no reliance on row order. |
| `Scripts/incidenceModule.R` | Incidence from cumulative symptomatic area. |
| `Scripts/odeModel_fit.R` | The fitted model: eight states, Cs added. |
| `Scripts/runSiteYear.R` | One site-year of the fitted model. |
| `Scripts/calibrate.R` | The joint objective and the optimiser. |
| `Scripts/plotCalibration.R` | Figures for the fit. |

Not handed over, so not here: `createOutput.R`, `plotStatevariables1.R`,
`plotStatevariables2.R`, `plotFreqResistance.R`, `plotFungicideConc.R`, the
top-level `development script_v_latest.R`, and everything under `Input/`.
`loadScripts.R` sources the plotting scripts when it finds them and says so
when it does not.

## The three faults that move the numbers

**1. `dateToDegreeDay()` read `thermal_risk` from the global environment.**
R resolves a free variable where the function was defined, never in the
caller's frame, so the `thermal_risk` that `runModelForSite()` holds locally
was invisible to it. The lookup either failed outright or silently found a
leftover global from an earlier site and converted that site's dates against
the wrong weather. `getFungicideDynamics()` calls the same function, so spray
timing was exposed too. `thermal_risk` is now an argument, and omitting it is
an error rather than a silent fallback. Everything else in this list is
downstream of getting this right.

**2. Severity left out the sensitive strain.** `runModelForSite()` computed
`(Lr + Ir + D) / A`, without `Ls` and `Is` — the numerator of `v_freq` on the
line above, apparently copied. Early in the season, when the sensitive strain
holds most of the lesion area, that understates severity, and severity is
what every predicted incidence is derived from. Now `(Ls + Is + Lr + Ir + D) / A`.
The old behaviour is still reachable as `severity_def = "resistant_only"`.
**This changes results. Confirm which definition is intended.**

**3. `theta` was assigned after the solve.** The observed initial frequency
was read, divided by 100 and stored one line *below* the `lsoda()` call that
would have used it, so every run silently used the default 0.01. The read now
happens before the solve, behind `use_observed_theta`, which defaults to
FALSE so that nothing moves until you ask it to.

## Faults that stopped a script running, or would have

- **`development_script_parameterization.R` could not run.** It paired
  `odeModel_dev2()` (two fungicides) with `getFungicideDynamics()` (one),
  whose `v_conc_low` block is commented out. `v_conc_low` came back NULL,
  `alpha_low` zero-length, `dLrdt` zero-length, and `lsoda` failed on a state
  vector of the wrong size. It now uses the single-fungicide model, and
  `odeModel_dev2()` refuses a mismatched `l_output` with a clear message.
- **`odeModel_dev_no_resistant_strain()` read `D <- y[7]` but returned five
  derivatives.** Called with the seven-element initial vector the other
  models use, `lsoda` fails. It now reads `y[5]`, and the header says to call
  it with `v_initialValues[c(1, 2, 3, 4, 7)]`.
- **Operator precedence** in the degree-day fill loop:
  `floor(prev) + 1 : floor(cur)` parses as `floor(prev) + (1:floor(cur))`,
  because `:` binds tighter than `+`, so the range ran well past the current
  day. Later iterations overwrote the overshoot, which is why it looked
  right — correct by accident. Now parenthesised, in all three copies.
- **Time indexing disagreed between the models.** `daily_rho` was read at
  `[t]` in two of them and `[t+1]` in the third, one degree-day apart, so
  runs could not be compared. Within a single model, `rho` truncated `t`
  while `alpha` rounded it, reading the same instant two ways — `lsoda`
  evaluates at non-integer `t`. Both now round, and both indices are clamped;
  an index past the end used to return NA and feed NaN to the solver.
- **`l_input[[20]]` was hard-coded** for `daily_rho`, overwriting
  `v_tSpray_low`, which sits at that position. Appended to the first free
  slot now.
- **A loop counter was reused.** The inner sampling loop used `i`, the
  counter of the enclosing beta loop.
- **A spray after `t_end` was dropped in silence.** It warns.
- **`l_input$Amax` was never read.** The growth constants were written out
  inside each ODE, so the input said 1725 while the models ran on 1723.074.
  They come from `l_input` now, with the values the models actually used, so
  results do not move.

## Still open — your call, not ours

- **`rho_shape`.** A patch replaced the piecewise normalisation between the
  two thresholds with a logistic curve, leaving the piecewise `effir` as dead
  code. Both are implemented and selected by `rho_shape`; the default,
  `"logistic"`, reproduces the patched behaviour. They differ: at
  AIR = uprthshd the logistic gives half of `baserho`, and it reaches
  `baserho` only asymptotically. `k_rho = 1.2` came in with the patch.
- **Leaf wetness.** A disabled branch once read Suwon with `lwet >= 4` and
  every other site with `lwet == 1`; all sites are now read as `lwet == 1`.
  The rule is the `wet_rule` argument. **Settled for the files now in
  `Input/raw_hourly/`:** leaf wetness is 0/1 in every one of them, 2023 and
  2025 included, so `lwet == 1` is right and the old `>= 4` branch would have
  read no wet hours at all. A file on another scale would still need the
  argument.
- **`alpha = 0.559`, `beta = 0.109`** in `severityToIncidence.R` are
  empirical constants of unrecorded origin. They no longer stand between the
  model and a predicted incidence: the fitted model derives incidence from
  cumulative symptomatic area instead (CALIBRATION.md). `severityToIncidence.R`
  is kept for the original pipeline.
- **`halfLife`.** The site runs used 75 degree-days; the defaults file
  carried 105 (a 7-day half-life at 15 degree-days per day).
- **`min_incidence`.** Predicted incidence had a hard floor of 0.01, so a
  no-spray run could not reach zero. Still the default; pass 0 to remove it.
- **No upper temperature cut-off** on degree-day accumulation. Unchanged,
  now settable through `tmax_dd`.

## Checking it still works

R, `dplyr` and `deSolve` are needed. `tests/` builds synthetic weather and
input files and exercises the pipeline; it proves the code runs and that the
fixes behave, not that the science is right.

```bash
cd model/tests && Rscript make_synthetic_input.R && Rscript smoke_test.R
```

The fourteen checks cover two sites run in succession, order independence, both
severity definitions, the `theta` and `rho_shape` switches, the two guard
clauses, the spray warning, the five-state variant and `fitBeta()`. All fourteen pass.
