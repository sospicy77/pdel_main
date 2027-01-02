# Fitting the model to the 2024 field data

The model is calibrated on **Suwon 2024 and Jeonju 2024**, against two series
at once: the frequency of the resistant strain among isolated lesions, and
disease incidence on the susceptible cultivar.

```bash
cd model
Rscript calibrate_2024.R        # builds the inputs, fits, writes Output/
```

## Why the model had to change before it could be fitted

Three things stood in the way, and each is now a module of its own.

### 1. Incidence could not be fitted at all

Incidence used to come out of `severityToIncidence.R`:

    sqrt(severity) = 0.559 + 0.109 * log(-log(1 - incidence))

Both constants are of unrecorded origin and no data in this project fixes
them, so incidence was not a prediction that could be tested — it was
whatever the severity happened to be, pushed through a curve nobody could
check. The function also put a hard floor of 0.01 under every prediction.

Worse, severity was built from the **standing** lesion area, which falls as
lesions stop being infectious, so predicted incidence could fall. Observed
incidence never falls: a fruit scored as diseased stays diseased.

`Scripts/incidenceModule.R` replaces it. The fitted ODE carries a new state
variable, **Cs, cumulative symptomatic area**, whose derivative is the rate
at which latent area becomes visible:

    dCs/dt = (Ls + Lr)/tL + area_ai * F

Those are exactly the terms that enter `Is` and `Ir`, so Cs is the integral
of the symptom-appearance flux, nothing is double-counted, and the latent
period supplies the lag between infection and a fruit being scored. Cs only
rises, so incidence only rises.

Lesions falling at random over the fruits of a plant give the Poisson form

    I(t) = 1 - exp(-Cs(t) / kappa)

with one parameter, `kappa`: the cumulative symptomatic area at which
1 - 1/e = 63 % of the fruits carry a lesion. It is the mean lesion area times
the number of fruits on the plant, so it can be checked against a ruler.

That form is concave, so it rises fastest at the very start, while the
observed Suwon series sits near 5 % for three weeks and then climbs steeply.
The module therefore also offers the stretched form

    I(t) = 1 - exp(-(Cs(t) / kappa)^p)

`p = 1` is the Poisson case. `p > 1` says that while lesions are few they
tend to fall on fruits that already carry one, so early lesion area buys
less incidence than random placement would. Both are fitted and compared.

### 2. The observation files depended on row order

`runModelForSite()` read three wide files and relied on their row order:
row 1 of a site's block was the inoculation date, row 2 the sprays, and in
`obs_freq_inci.csv` row 1 was the frequency and row 2 the incidence. A
site-year missing one of those rows — as every 2023 site is missing
`readDate` — shifted everything below it without a word.

`Scripts/loadObservations.R` reads `Input/obs_total_info.csv`, which keys
every value by name, so nothing depends on order. Note the unit change
between the two files: frequencies are percentages in the old one and
fractions in the new.

### 3. Every weather file had the same export fault

On most days the **15:00 record is stamped 00:00 of the next day**. The row
sits in the file between 14:00 and 16:00 of its own day, and the day then
holds two midnight records and no 15:00 record.

| file | days affected |
|---|---|
| suwon 2023 | 155 |
| jeonju 2023 | 112 |
| busan 2023 | 111 |
| suwon 2024 | 87 |
| jeonju 2024 | 119 |
| busan 2024 | 94 |
| cheongyang 2024 | 94 |
| chuncheon 2024 | 93 |
| suwon 2025 | 119 |

Left alone it costs an hour of afternoon weather a day and doubles a
midnight hour, which moves both the degree-day total and the count of wet
hours — the two quantities the risk module is built on. Dropping the
duplicate is not enough, since that throws the 15:00 reading away.
`Scripts/prepareWeather.R` puts the row back where it belongs and reports
how many it moved. `Input/raw_hourly/` keeps the sheets as exported;
`Input/hourly_<site>_<year>.csv` is what the model reads.

Leaf wetness is 0/1 in every 2024 file, so the `lwet == 1` rule is right for
these sites. That was an open question in README.md and is settled for 2024.

## What is fitted

| parameter | shared or per site | what it controls |
|---|---|---|
| `baserho` | shared | transmission rate: how fast the epidemic runs |
| `beta` | shared | dose-response shape, and so the strength of selection |
| `kappa` | shared | incidence scale, cm² per plant |
| `shape` | shared | clustering of early lesions (Weibull variant only) |
| `theta` | **per site** | initial frequency of the resistant strain |

`theta` has to be per site: Suwon 2024 opens at 21 % and Jeonju 2024 at 0 %,
and no shared value gives both. Jeonju's zero is a zero out of about 24
isolates, not an absence, so it is fitted on a log scale with a floor rather
than pinned at 0 — a `theta` of exactly 0 would freeze the resistant strain
out for good, there being no mutation term in the model.

`halfLife` is **held at 75 degree-days**, the value the site runs used. Left
free alongside `beta` it ran to 600 degree-days, about six weeks, which no
measured half-life for pyraclostrobin supports; the two are barely
distinguishable from five sprays. `tL`, `tI` and `alphaMax` are held at 110,
294 and 1.

`beta` is **held at 0.11**, and this is worth stating plainly because a free
fit looks better and means less. Profiling it, re-optimising everything else
at each value:

| beta | objective | alpha at 50 ppm | baserho | kappa | p |
|---|---|---|---|---|---|
| 0.02 | 0.034394 | 0.368 | 0.177 | 114.3 | 1.38 |
| 0.05 | 0.015603 | 0.082 | 0.191 | 110.5 | 1.81 |
| 0.11 | 0.011488 | 0.0041 | 0.142 | 44.0 | 2.43 |
| 0.30 | 0.010979 | 3.1e-07 | 0.136 | 38.9 | 2.55 |
| 1.00 | 0.010971 | 0 | 0.136 | 38.7 | 2.55 |
| 5.00 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |
| 36.9 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |

The objective is flat from about 0.3 upward. By then a 50 ppm spray has
driven the sensitive strain's infection efficiency to 3e-7, and every larger
value does the same thing, so the data identify `beta` only as a lower bound:
**the spray essentially stops sensitive infection while the concentration
lasts.** A free fit returned 36.9, which says nothing beyond "large". 0.11 is
the value the site runs used; it costs 4.7 % in the objective and keeps a
dose-response that still has a shape. Anyone quoting a fitted `beta` from
this data set is quoting an artefact.

`fitnessCost` is available in `odeModel_fit()` and defaults to 0, which is
the behaviour of the original model. It exists because without a cost the
resistant strain can only ever gain ground.

## The objective

Both series are proportions on 0–1, so squared errors are already
comparable. Each series contributes its **mean** squared error, so a
site-year with six incidence readings and five frequency samplings does not
weigh the incidence side more heavily:

    SSE = sum over site-years of  w * MSE(frequency) + (1 - w) * MSE(incidence)

`w_ratio` defaults to 0.5. Parameters are optimised on the log scale, from
four starting points, by Nelder-Mead.

## Results

Two forms of the incidence link were fitted and compared.

| link | objective | k | AICc |
|---|---|---|---|
| Poisson, `p` = 1 | 0.025242 | 4 | −66.8 |
| **Weibull, `p` fitted** | **0.011479** | 5 | **−79.8** |

The Weibull link wins on both counts, and the reason is visible in the
series: the observed epidemics sit flat for three weeks and then turn up
sharply, which a concave link cannot reproduce no matter what the rest of
the model does.

Fitted values (`Output/fit_2024_parameters.csv`):

| parameter | value |
|---|---|
| `baserho` | 0.1435 per degree-day |
| `kappa` | 44.81 cm² per plant |
| `shape` (`p`) | 2.443 |
| `theta`, Suwon 2024 | 0.156 |
| `theta`, Jeonju 2024 | 0.0489 |
| `halfLife` | 75 (held) |
| `beta` | 0.11 (held) |

`kappa` = 44.8 cm² is the cumulative symptomatic area per plant at which
63 % of the fruits carry a lesion, and that reading holds for any `p`, since
`Cs = kappa` gives `1 - 1/e` whatever the exponent.

### Fit

| | n | R² | CCC | RMSE |
|---|---|---|---|---|
| resistant frequency, Suwon | 5 | 0.941 | 0.962 | 0.083 |
| incidence, Suwon | 6 | 0.992 | 0.992 | 0.051 |
| resistant frequency, Jeonju | 5 | 0.846 | 0.899 | 0.101 |
| incidence, Jeonju | 5 | 0.993 | 0.984 | 0.056 |
| **frequency, pooled** | 10 | **0.934** | **0.959** | 0.093 |
| **incidence, pooled** | 11 | **0.981** | **0.990** | 0.053 |

`Output/fit_2024_series.png` and `Output/fit_2024_oneToOne.png`.

What the residuals say. The frequency at Jeonju is the weakest of the four:
the observed series runs 0, 0.037, 0, 0.436, 0.570 — it goes **back to zero**
at the third sampling. Selection in this model cannot do that, and nothing
that can is in it. With roughly 24 isolates a sampling, a run of 0, 1, 0
resistant isolates is sampling noise, and the model tracks the trend through
it rather than the points.

## Validation

`validate.R` runs the fitted parameters, unchanged, on site-years that had
no part in the fit. Each takes its `theta` from its own first observed
frequency, which is a measurement, not a fitted quantity.

| site-year | frequency R² / CCC | incidence R² / CCC |
|---|---|---|
| Busan 2024 | 0.278 / 0.490 | 0.922 / 0.879 |
| Cheongyang 2024 (untreated) | 0.293 / 0.000 | 0.990 / 0.016 |
| Chuncheon 2024 | not run | not run |
| Suwon 2025 | 0.749 / 0.674 | 0.733 / 0.353 |

This is the honest picture, and it is worth reading carefully, because the
failures are informative.

**Busan 2024** transfers on incidence and not on frequency — the observed
frequency rises to 0.84 and then falls to 0.47, and a model with selection
and no mutation, migration or fitness cost has no way down.

**Cheongyang 2024** shows R² = 0.990 with CCC = 0.016, which is the signature
of a prediction with the right shape and the wrong scale: the model reaches
an incidence of 0.036 where the field reached 0.979. The cause is in the
weather files, not the model. Wet hours over the season:

| file | hours | wet | % |
|---|---|---|---|
| suwon 2024 | 2103 | 621 | 30 |
| jeonju 2024 | 2869 | 806 | 28 |
| busan 2024 | 2269 | 666 | 29 |
| suwon 2025 | 2880 | 1047 | 36 |
| cheongyang 2024 | 2263 | 182 | **8** |
| chuncheon 2024 | 2245 | 118 | **5** |

Infection risk accrues only in wet hours, so a station reporting a fifth of
the wet hours of its neighbours produces almost no epidemic. Either those
two sensors are on a different scale or they were failing. **Until that is
settled, Cheongyang and Chuncheon cannot be used to judge the model**, and
they should not be pooled into a validation statistic — pooled over all
validation site-years the incidence R² is 0.269, and that number is almost
entirely Cheongyang. This is the open question README.md raises about
`wet_rule`, now with a measurement attached.

**Chuncheon 2024** does not run at all: its last reading date, 2024-08-08,
falls after its own end date, 2024-08-07, and past the end of its weather
file. The repaired `dateToDegreeDay()` refuses it with that message instead
of quietly converting it against the wrong weather. The date record needs
fixing.

**Suwon 2025** is underpredicted throughout, on both series. The 2025 season
was much the slowest of the five, and the model, carrying a transmission
rate fitted to 2024, runs ahead of the observations early and behind them at
the end.

## What is still open

- `baserho` = 0.1435 is fitted to two site-years. It is the single most
  influential parameter and it has no independent support.
- The model has **no mutation, no migration and no fitness cost**, so the
  resistant frequency can only rise. Three of the observed series fall at
  some point. `fitnessCost` is implemented and set to 0; it would let the
  frequency plateau but still not fall.
- `theta` is fitted per site and is not predicted by anything. For the model
  to forecast rather than reconstruct, the initial frequency has to come
  from somewhere.
- The wet-hour discrepancy at Cheongyang and Chuncheon.
- Chuncheon's reading date falling outside its own season.

---

## Data corrections of January 2027

Two faults in the field records were found after the calibration above was
run, and the files in `Input/` now hold the corrected values.

**Busan 2024, resistant-strain frequency.** The five values had been entered
out of order: 0.173, 0.335, 0.840, 0.567, 0.467, where the raw assay sheets
give 0.173, 0.335, 0.467, 0.567, 0.840. The same five numbers, monotone. The
standard deviations were reordered with their own values. This removes the
mid-season peak that the earlier run could not reproduce, and with it the
claim that the resistant fraction fell at two sites.

**Suwon 2025.** The incidence readings had each been carried one assessment
date too early, so the first reading held what belonged to the second and the
last value of the series belonged past the end of it. Two of the three blocks
were also withdrawn after an error in their assessment came to light, leaving
one block: frequency 0, -, 0, 0, 0, 0.290 (the second sampling yielded no
isolates and carries no frequency) and incidence 0, 0.012, 0.060, 0.060,
0.177, 0.177. With one block there is no between-block standard deviation,
and those of 2025 are now `NA`.

The hourly weather of all nine site-years is byte-identical to the earlier
workbook, and the Suwon and Jeonju 2024 series used for calibration are
unchanged, so the fitted parameters stand as they are. Only the evaluation
changes, and it changes a great deal.

| | frequency, before | after | incidence, before | after |
|---|---|---|---|---|
| Busan 2024 | *R*² 0.278, CCC 0.490 | **0.948 / 0.906** | 0.922 / 0.879 | 0.922 / 0.879 |
| Suwon 2025 | 0.749 / 0.674 | **0.902 / 0.926** | 0.733 / 0.353 | **0.877 / 0.833** |
| pooled | — | 0.970 / 0.960 | — | 0.970 / 0.967 |

## Busan 2024 in detail

`Rscript validate_siteyear.R busan 2024` writes
`Output/validation_busan_2024.png` and `Output/validation_busan_2024.csv`.
The script takes any site-year. θ comes from the first observed frequency,
0.173.

| date | dd | freq. obs | freq. pred | inci. obs | inci. pred |
|---|---|---|---|---|---|
| 2024-07-11 | 762 | 0.173 | 0.173 | 0.250 | 0.288 |
| 2024-07-16 | 826 | 0.335 | 0.363 | 0.477 | 0.720 |
| 2024-07-23 | 946 | 0.467 | 0.557 | 0.825 | 0.997 |
| 2024-07-30 | 1077 | 0.567 | 0.782 | 0.917 | 1.000 |
| 2024-08-06 | 1213 | 0.840 | 0.922 | 0.947 | 1.000 |

Frequency: *R*² 0.948, CCC 0.906, RMSE 0.111. Incidence: *R*² 0.922,
CCC 0.879, RMSE 0.142. The simulation runs slightly ahead of the field in
both series; the largest frequency residual is +0.214 at the fourth sampling.

Incidence saturates at 1.000 from 946 dd onwards where the field held between
0.825 and 0.947 to the end. This is a ceiling the model does not have: once
incidence reaches 1 there is no healthy area left. A few per cent of fruit
escaped infection in every season, and a model that cannot leave any
uninfected will always overshoot a late-season epidemic.

## Suwon 2025 in detail

`Rscript validate_siteyear.R suwon 2025`. θ is taken from the first observed
frequency, 0, and floored at 0.001.

The season is not comparable with 2024 on the degree-day axis. Artificial
inoculation fell at 732 dd, against 302 dd at Suwon in 2024, and the season
ran to 1557 dd against 1118 dd. The four applications fell at 1105, 1206,
1328 and 1466 dd, that is over the last third of the season, whereas in 2024
they fell in its middle.

| date | dd | freq. obs | freq. pred | inci. obs | inci. pred |
|---|---|---|---|---|---|
| 2025-07-25 | 967 | 0.000 | 0.001 | 0.000 | 0.001 |
| 2025-08-01 | 1105 | – | 0.001 | 0.012 | 0.021 |
| 2025-08-07 | 1206 | 0.000 | 0.005 | 0.060 | 0.055 |
| 2025-08-15 | 1328 | 0.000 | 0.021 | 0.060 | 0.086 |
| 2025-08-23 | 1466 | 0.000 | 0.096 | 0.177 | 0.110 |
| 2025-08-29 | 1566 | 0.290 | 0.292 | 0.177 | 0.130 |

Frequency: *R*² 0.902, CCC 0.926, RMSE 0.044. Incidence: *R*² 0.877,
CCC 0.833, RMSE 0.035.

### This season identifies β

The 2024 datasets could not: above roughly 0.3 the objective was flat,
because by then an application removes essentially all infection by the
sensitive strain for as long as the residue persists. At Suwon 2025 the
applications fall late, so that much of the epidemic runs before the first of
them, and β is identified.

| β | objective | freq. *R*² / CCC | freq. final | inci. *R*² / CCC | inci. final |
|---|---|---|---|---|---|
| 0.02 | 0.14283 | 0.761 / 0.048 | 0.012 | 0.901 / 0.177 | 1.000 |
| 0.05 | 0.01694 | 0.886 / 0.452 | 0.087 | 0.910 / 0.496 | 0.503 |
| 0.11 | **0.00159** | 0.902 / 0.926 | 0.292 | 0.877 / 0.833 | 0.130 |
| 0.30 | 0.00405 | 0.892 / 0.855 | 0.385 | 0.809 / 0.614 | 0.094 |

The minimum is at the value adopted, and both series deteriorate in the same
direction on either side of it rather than trading off. Fixing β at 0.11 on
the 2024 data was a conservative choice at the time; a season that took no
part in the calibration now supports it. It also shows how β could be
estimated directly: a plot sprayed late, or left unsprayed until the epidemic
is under way, constrains the dose–response curve in a way that a plot sprayed
from the outset cannot.

An earlier run of this season, before the data were corrected, appeared to
show the two series demanding incompatible values of β. That was an artefact
of the mis-dated incidence readings and the two withdrawn blocks.

### Two reading dates fall outside their own season

At Suwon 2025 the last sampling, 29 August, converts to 1566 dd while the
recorded end of season converts to 1557 dd; at Busan 2024 the last reading
converts to 1213 dd against an end of 1204 dd. In both the final prediction
is read at the end of the integration rather than a few degree-days later.
The difference is immaterial but the two dates should agree.

### Other 2025 data

The Jeonju 2025 block of `obs_total_info.csv` carries four
`standardDeviation_Inci` values and nothing else: no incidence, no
frequency, no dates. It cannot be used as it stands.

---

## Elasticity of the calibrated model

`Rscript elasticity.R` varies each parameter from 75 % to 125 % of its
calibrated value (α~max~ from 75 % to 100 %) and writes
`Output/elasticity_<site>_<year>.csv`.

Three parameters are rates whose reciprocal the model stores: δ = 1/tL,
μ = 1/tI and ν = ln2/halfLife. The multiplier is applied to the rate, so
each sign refers to the rate named in Table 2, not to its reciprocal.

**Incidence at the end of the season cannot be used.** It is 0.9997 at
Suwon 2024 and 0.9854 at Jeonju 2024, so an elasticity read there measures
the ceiling. Disease is summarised instead by the mean predicted incidence
from artificial inoculation to the end of the season. The script also
reports the degree-days to half incidence, which ranks the parameters the
same way with the opposite sign.

| parameter | freq, suwon | freq, jeonju | mean inci, suwon | mean inci, jeonju |
|---|---|---|---|---|
| rho_base | 0.183 | 0.729 | **1.889** | **1.708** |
| lambda | 0.017 | 0.069 | −1.074 | −1.118 |
| delta | 0.122 | 0.458 | 1.002 | 0.991 |
| alphaMax | **0.915** | **1.907** | −0.384 | −0.288 |
| kappa | 0.000 | 0.000 | −0.641 | −0.690 |
| A_I | −0.009 | −0.038 | 0.640 | 0.736 |
| F0 | −0.009 | −0.038 | 0.640 | 0.736 |
| mu | 0.025 | 0.101 | −0.551 | −0.603 |
| theta | 0.101 | 0.417 | 0.176 | 0.039 |
| p | 0.000 | 0.000 | −0.090 | 0.065 |
| beta | 0.067 | 0.149 | −0.039 | −0.029 |
| nu | −0.066 | −0.139 | 0.027 | 0.014 |

What it says:

- **The two predictions answer to different parameters.** Resistance is
  governed by α~max~, disease by ρ~base~, and α~max~ acts on disease in the
  opposite direction and only fourth in size. A single product at a higher
  dose or a greater frequency therefore cannot serve both ends.
- **Ranking transfers, magnitudes do not.** Suwon ends at a frequency of
  0.914, close enough to one that every elasticity in that column is
  compressed; Jeonju ends at 0.606 and reads two to four times higher.
- **κ and p are exactly zero for the frequency**, as they must be: they
  transform cumulative symptomatic area into incidence and feed nothing
  back into the epidemic. A useful check that the incidence module is
  wired as intended.
- **A_I and F0 are identical throughout.** The model contains them only as
  the product A_I·F and as ρF, so they are not separately identifiable from
  these data. Only the product is.
- **λ is second for disease and has no source.** It is the one parameter in
  Table 2 set by assumption, and it matters. Worth measuring.
- **β and ν barely register**, which agrees with Section 3.2.2: over this
  range a label-rate application removes almost all infection by the
  sensitive strain whatever their exact values.

The earlier elasticity table (α~max~ 3.35 for the ratio and −2.58 for
incidence) came from the pre-calibration parameter set and a different
incidence definition, and does not carry over. The qualitative conclusion
that α~max~ dominates the resistant fraction does.

Section 3.5 of the manuscript, the dose and frequency scenarios, has **not**
been recomputed and still rests on the old parameter set.

---

## Every site-year with a resistant-strain assessment

```
Rscript resistance_allsites.R && python3 -I make_resistance_workbook.py
```

writes `Output/resistance_allsites.xlsx` (README, observations, paired,
paired_uniform_theta, statistics, scatter), the three CSVs behind it and
`Output/resistance_allsites_scatter.png`.

Eleven site-years carry a frequency. Nine are simulated. jeonjuR and
suwonR 2024 are the resistant-cultivar plots, and the growth curve, the
inoculated area and ρ were all estimated on the susceptible cultivar, so
the model does not apply to them; they are in the observation sheet,
unsimulated. Chuncheon 2023 has six assessments in the source workbook but
no hourly weather and does not appear at all.

**Where the pair is taken.** Suwon, Jeonju and Busan 2024 and Suwon 2025 are
paired at the last assessment. Every other site-year is run only as far as
the date of its highest observed frequency and paired there, so that the
late falls do not enter the comparison. The rule moves the pair at two
site-years: Suwon 2023, from the fifth assessment to the fourth
(0.522 rather than 0.500), and Chuncheon 2024, from the fifth to the third
(0.240 rather than 0.080). At the other five the maximum already falls last.

| site-year | rule | pair | dd | θ | observed | simulated |
|---|---|---|---|---|---|---|
| busan_2023 | maximum | #5 | 1348 | 0.130 | 0.857 | 0.968 |
| jeonju_2023 | maximum | #5 | 1456 | 0.167 | 1.000 | 0.998 |
| suwon_2023 | maximum | #4 | 1186 | 0.001 | 0.522 | 0.157 |
| busan_2024 | last | #5 | 1213 | 0.173 | 0.840 | 0.938 |
| cheongyang_2024 | maximum | #4 | 1186 | 0.350 | 0.375 | 0.350 |
| chuncheon_2024 | maximum | #3 | 902 | 0.001 | 0.240 | 0.004 |
| jeonju_2024 | last | #5 | 1182 | 0.049 | 0.570 | 0.649 |
| suwon_2024 | last | #5 | 1128 | 0.156 | 0.973 | 0.924 |
| suwon_2025 | last | #6 | 1566 | 0.001 | 0.290 | 0.296 |

*n* = 9, *R*² 0.863, CCC 0.886, RMSE 0.156, MAE 0.108, bias −0.043. The
least-squares line has slope 1.23 (SE 0.19) and intercept −0.19 (SE 0.13),
neither distinguishable from the 1:1 line (*P* = 0.26 and 0.19).

**θ is the weak point, not the process.** The two site-years that miss
badly, Suwon 2023 (0.157 against 0.522) and Chuncheon 2024 (0.004 against
0.240), are the two whose first observation was zero, so θ fell to the floor
of 0.001. The model has no mutation term and cannot recover from a start it
was not given: an initial frequency of zero means no resistant strain for
the season. Both sites plainly carried resistant isolates below the
detection of roughly 24 isolates per assessment. Chuncheon compounds this
with a weather record reporting 5 % wet hours.

Replacing the fitted θ at the two calibration sites with their first
observation as well, which is the uniform rule, lowers the fit to *R*² 0.777
and CCC 0.784. The difference is almost all Jeonju 2024, whose first
observation of zero floors θ at 0.001 against the fitted 0.0489. Both
variants are in the workbook; neither is hidden.

**What the comparison does and does not show.** It shows that, given a
usable starting frequency, the model carries selection over a season to
within about 0.1 of the observed endpoint across three seasons and five
sites, with no parameter refitted outside the two calibration site-years.
It does not show that the model would predict a season in advance, because
θ still has to be supplied from an assay at the start of it.

**The observation list is now a file.** `Input/resistant_ratio_observations.csv`
holds the record as the project keeps it: each site-year runs to the
assessment it is paired at, and suwonR 2024 is left out. It is what the
workbook's observations sheet shows. `resistance_allsites.R` no longer
derives that list; it reads the file and checks every pair against it, and
warns if the two disagree. The model is still driven from the full raw
record in `Input/obs_total_info.csv`, which keeps the assessments the list
stops short of, so nothing observed has been discarded. Adopting the file
changed no pair, no statistic and no point on the scatter.


---

## Every site-year with an incidence assessment

```
Rscript incidence_allsites.R && python3 -I make_incidence_workbook.py
```

writes `Output/incidence_allsites.xlsx` and
`Output/incidence_allsites_scatter.png`, the companion of the
resistant-strain pair. Nine site-years carry an incidence, six are
simulated; cheongyangR, jeonjuR and suwonR 2024 are the resistant-cultivar
plots and the model does not apply to them. No incidence was assessed in
2023.

**The pair is taken on the resistant-strain pairing date**, read from
`Output/resistance_allsites_paired.csv`, so the two scatters describe the
same moment of the same season; `resistance_allsites.R` has to be run
first. That date is the one of the highest observed *frequency*, which is
not in general the date of the highest observed *incidence*. It matters at
Chuncheon 2024, where the frequency peaked three weeks before the end of
the season and incidence was still 0.29 rather than the 0.98 it reached
later. At Cheongyang the two dates coincide. The four full-season
site-years are paired at their last assessment as before.

| site-year | pair | dd | observed | simulated |
|---|---|---|---|---|
| busan_2024 | #5 | 1213 | 0.947 | 1.000 |
| cheongyang_2024 | #5 | 1186 | 0.979 | 0.036 |
| chuncheon_2024 | #3 | 902 | 0.287 | 0.000 |
| jeonju_2024 | #5 | 1182 | 0.960 | 0.989 |
| suwon_2024 | #6 | 1128 | 0.978 | 1.000 |
| suwon_2025 | #6 | 1566 | 0.177 | 0.133 |

*n* = 6, *R*² 0.444, CCC 0.573, RMSE 0.404. Without Cheongyang and
Chuncheon: *n* = 4, *R*² 0.999, CCC 0.994, RMSE 0.039.

**Two points carry the whole-set statistics.** Cheongyang and Chuncheon
2024 report leaf wetness for 8 % and 5 % of hours against 28-36 %
everywhere else. Infection risk accrues only in wet hours, so their
epidemics barely start and the model puts incidence at 0.04 and 0.000
against an observed 0.98 and 0.29. Nothing about the incidence submodel is being
tested at those two sites; their weather record is. Both figures are
reported, and the figure carries both.

**The four usable site-years are close, but three of them are saturated.**
Busan and Suwon 2024 predict 1.000 and Jeonju 0.989 against observed
0.947, 0.978 and 0.960, so the agreement there says mainly that the model
reaches full infection when the field nearly did. Only Suwon 2025, at
0.133 against 0.177, tests the link away from its ceiling. An *R*² of
0.999 over four points, three of them at the top and one near the bottom,
should not be read as four independent confirmations.

---

## Dose and application-number scenarios

```
Rscript scenarios.R            # or: Rscript scenarios.R <site> <year>
```

writes `Output/scenarios_suwon_2024.png` (Fig. 8),
`Output/scenarios_suwon_2024_theta0.01.png` and three CSVs. Every
parameter is at its calibrated value; the spray schedule, the inoculation
date and the weather are Suwon 2024's own. The eight-application schedule
spreads eight sprays evenly in degree-days between the first and the last
of the four recorded dates.

| scenario | θ = 0.156: freq | inci | dd to half | θ = 0.01: freq | inci |
|---|---|---|---|---|---|
| no fungicide | 0.156 | 1.000 | 771 | 0.010 | 1.000 |
| 0.5× (25 µg/mL) | 0.834 | 1.000 | 825 | 0.222 | 0.800 |
| 1× (50 µg/mL) | 0.915 | 1.000 | 844 | 0.382 | 0.532 |
| 2× (100 µg/mL) | 0.931 | 1.000 | 851 | 0.439 | 0.464 |
| 4× (200 µg/mL) | 0.932 | 1.000 | 851 | 0.444 | 0.459 |
| 2 sprays, early+middle | 0.746 | 1.000 | 829 | 0.142 | 0.911 |
| 2 sprays, middle+late | 0.736 | 1.000 | 772 | 0.137 | 0.997 |
| 4 sprays, as applied | 0.915 | 1.000 | 844 | 0.382 | 0.532 |
| 8 sprays | 0.931 | 1.000 | 850 | 0.440 | 0.464 |

**The starting frequency decides whether the programme is worth running.**
At the calibrated θ = 0.156, incidence reaches 1.000 in every scenario
including the untreated one; the heaviest programme buys 80 degree-days,
about six days, to half incidence while taking the resistant fraction from
0.156 to 0.932. From θ = 0.01 the same programme halves incidence. The
fungicide is not weaker in the first case; the population it is applied to
is.

Dose saturates sharply. Going from 0.5× to 1× adds 0.08 to the final
resistant fraction; quadrupling beyond that adds 0.017 and nothing to
control. That is Eqn (11) once α is already near zero for the sensitive
strain, and it matches the flat β profile of Section 3.2.2.

The two two-application schedules end at nearly the same resistant
fraction, 0.746 and 0.736, but not at the same disease: the early pair
delays half incidence by 58 degree-days, the late pair by one. Timing
moves disease without moving selection much, which is the one lever in
these scenarios that does not trade one against the other.

---

## Why Cheongyang and Chuncheon 2024 are set aside

```
Rscript weather_check.R        # writes Output/weather_check.csv
```

| site-year | hours | wet % | rain h | wet given rain | wet given RH≥95 | wet at night | RH≥90 or rain |
|---|---|---|---|---|---|---|---|
| busan_2023 | 2688 | 37.6 | 370 | 98.9 | 97.9 | 57.1 | 36.5 |
| busan_2024 | 2269 | 29.4 | 192 | 98.4 | 94.1 | 47.5 | 21.6 |
| **cheongyang_2024** | 2263 | **8.0** | 312 | **58.3** | **21.6** | **6.1** | 32.3 |
| **chuncheon_2024** | 2245 | **5.3** | 215 | **54.9** | **15.5** | **5.8** | 38.4 |
| jeonju_2023 | 2706 | 31.9 | 305 | 91.1 | 92.1 | 48.7 | 32.1 |
| jeonju_2024 | 2869 | 28.1 | 206 | 84.0 | 100.0 | 48.1 | 28.2 |
| suwon_2023 | 3744 | 41.6 | 396 | 92.9 | 95.7 | 65.0 | 31.1 |
| suwon_2024 | 2103 | 29.5 | 184 | 91.8 | 91.5 | 51.3 | 26.7 |
| suwon_2025 | 2880 | 36.4 | 247 | 92.3 | 89.7 | 61.4 | 37.3 |

`lwet` is 0/1 in every file, so this is not a scale that needs converting.
The two sites were not dry: Cheongyang recorded 771 mm over 312 raining
hours and Chuncheon 717 mm over 215, against 766 mm over 206 hours at
Jeonju 2024 and 1187 mm over 184 at Suwon 2024.

Three readings show the sensors under-reporting rather than the sites
being unusual.

1. **They miss the rain.** Wet in 58 % and 55 % of raining hours, against
   84-99 % at the other seven site-years. A leaf should be wet in
   essentially every hour it is raining.
2. **They miss saturation.** Chuncheon spent 464 hours at RH ≥ 95 % and
   read wet in 15.5 % of them; Cheongyang 21.6 %. Elsewhere, 89-100 %.
3. **They record almost no dew.** Wet in 6.1 % and 5.8 % of night hours
   against 47-65 % everywhere else. This is the clearest sign: overnight
   dew is the most reliable wetness there is, and these two sensors
   hardly ever saw it.

A surrogate of "RH ≥ 90 % or raining" tracks the sensor closely at the
seven sound site-years (36.5 against 37.6, 28.2 against 28.1, 26.7 against
29.5, 37.3 against 36.4, 32.1 against 31.9; Busan 2024 and Suwon 2023 are
the loosest, 21.6 against 29.4 and 31.1 against 41.6). At the two
suspect site-years it gives 32.3 % and 38.4 % where the sensors gave 8.0 %
and 5.3 %. Whatever is wrong is in the sensors, not the weather.

A miscalibrated threshold, a sheltered or badly angled mounting, or a
partly failed sensor would all produce this. The record cannot be repaired
from here, and substituting the surrogate would make those two site-years
a test of the surrogate rather than of the model, so they stay out of the
analysis and are reported as excluded.

**Separately: `suwon_2023.csv` carries 998753 in `prec`** for a run of
hours from 2023-10-10, which is a missing-value sentinel read as a number
and is why that file sums to 9.6 million mm of rain. The model reads only
`temp` and `lwet`, so nothing computed here is affected, but the column
should be cleaned before it is used for anything else.

---

## Cheongyang and Chuncheon 2024 on estimated leaf wetness

```
python3 -I make_weather_from_workbook.py <workbook.xlsx>
Rscript estimated_wetness_sites.R
```

Both wetness sensors were found faulty and the lwet column was withdrawn
from both sheets at source. Both records were then **replaced outright by
the nearby station's**, temperature and rain as well as humidity, and
they now run to 2024-08-15 rather than stopping at the end of the
season. Each site-year therefore sits on one station's record
throughout. Several intermediate versions were tried along the way, on
the site's own humidity and on its own temperature with the station's
humidity; the differences they made are noted below. There is one record per site-year and nothing is compared
against anything: `make_proxy_weather.py` and `proxy_compare.R` are gone,
the separate proxy files with them, and what they showed is summarised
below.

Wetness is estimated in `make_weather_from_workbook.py` as RH >= 90 % or
raining, the rule chosen on the **seven sound site-years** as the one
whose hour-by-hour agreement with their sensors is highest, and only then
applied here.

| rule | agreement | worst site | bias in wet fraction |
|---|---|---|---|
| **RH >= 90 % or raining** | **0.877** | 0.832 | -0.030 |
| RH >= 89 % or raining | 0.877 | 0.839 | -0.006 |
| RH >= 91 % or raining | 0.873 | 0.822 | -0.057 |
| RH >= 89 % | 0.865 | 0.832 | -0.027 |

Two other corrections came with the same workbook. **Cheongyang's first
resistant-strain assessment became 0** where it had been 0.350, which
drops θ to its 0.001 floor. And **Chuncheon's first assessment and first
application both moved from 2024-07-13 to 2024-07-09**, on the grounds
that the schedule ran at about seven-day intervals and 07-13 left a
three-day gap. The first pair therefore now sits at 676 degree-days
rather than 738.

| site-year | hours | wet hours | % |
|---|---|---|---|
| Suwon 2024 | 2103 | 621 | 29.5 (sensor) |
| Jeonju 2024 | 2869 | 806 | 28.1 (sensor) |
| Busan 2024 | 2269 | 666 | 29.4 (sensor) |
| Cheongyang 2024 | 2464 | 1079 | **43.8 (estimated)** |
| Chuncheon 2024 | 2437 | 758 | **31.1 (estimated)** |

The station runs about a degree cooler than either site, so the same
calendar dates convert to fewer degree-days: inoculation at 307 rather
than 358 at Cheongyang and 322 rather than 350 at Chuncheon, and the
season ending at 1086 and 1083 rather than 1179 and 1137.

Cheongyang, θ = 0.001, inoculation 307 dd, sprays at 728, 852 and 970,
season ends 1086:

| dd | observed freq | simulated | observed inci | simulated |
|---|---|---|---|---|
| 728 | 0.000 | 0.001 | 0.109 | 0.852 |
| 852 | 0.240 | 0.008 | 0.317 | 1.000 |
| 970 | 0.304 | 0.058 | 0.846 | 1.000 |
| 1096 | 0.375 | 0.242 | 0.950 | 1.000 |

Chuncheon, θ = 0.001, inoculation 322 dd, sprays at 636, 739, 854 and
970, season ends 1083:

| dd | observed freq | simulated | observed inci | simulated |
|---|---|---|---|---|
| 636 | 0.000 | 0.001 | 0.064 | 0.004 |
| 739 | 0.083 | 0.002 | 0.033 | 0.018 |
| 854 | 0.240 | 0.036 | 0.288 | 0.030 |
| 970 | 0.182 | 0.206 | 0.958 | 0.043 |
| 1092 | 0.080 | 0.531 | 0.983 | 0.063 |

| site | series | *R*² | CCC | RMSE |
|---|---|---|---|---|
| Cheongyang | frequency | 0.510 | 0.374 | 0.182 |
| Cheongyang | incidence | 0.535 | 0.112 | 0.511 |
| Chuncheon | frequency | 0.0006 | -0.017 | 0.225 |
| Chuncheon | incidence | 0.835 | 0.043 | 0.592 |

Cheongyang's epidemic still saturates at the first assessment, 0.852
where the field stood at 0.109, and reads 1.000 at the other three while
the field climbed from 0.317 to 0.950. Its frequency is the best it has
been, 0.242 against an observed 0.375, but that is a consequence of the
same error: the station's record puts the inoculation 51 degree-days
earlier and gives 43.8 % of hours wet, so there is more epidemic for the
fungicide to select on.

**Which record Cheongyang runs on barely matters.** Its own humidity,
capped at 95.5 %, gives 32.3 % of hours wet and saturates a little
later; the station's humidity on the site's own temperature gave 45.9 %
and saturated at about 730 degree-days; the station's record throughout
gives 43.8 %. All three saturate before or at the first assessment, and
none reproduces a field that was at 0.109 when the first spray went on.
The site-year is insensitive to the choice, which says the fault is not
in the humidity.

**Chuncheon is the opposite case and it keeps getting worse.** Its
incidence reaches 0.063 against an observed 0.983, against 0.148 on the
previous record, and never leaves the floor. One earlier version, in
which the site's own humidity read higher than the station's and gave
42.1 % of hours wet, reached the right level but some 200 degree-days
too early; nothing since has come close to the level at all. So
Cheongyang is far too fast and Chuncheon far too slow on records built
the same way from the same source, which no single correction to the
weather explains.

Neither frequency series is reproduced. Cheongyang cannot rise far,
because its corrected first assessment found no resistant isolates, θ
sits at the floor and the model has no mutation term: 0.242 against an
observed 0.375. Chuncheon overshoots, 0.531 against 0.080, and its
observed series
still runs 0, 0.083, 0.240, 0.182, 0.080, peaking and then falling by two
thirds, which this model cannot produce at all. The earlier spray makes
the overshoot worse, as it lengthens the period under selection.

Both site-years stay out of the analysis. What a usable record would
have to do is now sharply specified: at Cheongyang an epidemic near 0.11
at the first spray rising to near 0.95 at the last assessment, and at
Chuncheon near 0.29 at the third assessment rising to near 0.98 at the
fifth. No version of the weather tried so far produces either.

For the record, before the lwet column was deleted, the faulty sensors
read wet in 58 % and 55 % of raining hours where the seven sound sites
read 84 to 99 %, in 21.6 % and 15.5 % of hours above 95 % humidity where
the others read 89 to 100 %, and in 6.1 % and 5.8 % of night hours where
the others read 47 to 65 %. The missing dew was what gave them away.
Running on those records, Chuncheon produced no epidemic whatever and
Cheongyang crawled to 0.036 against an observed 0.950. Cheongyang's own
humidity, since replaced, never passed 95.5 % in a season of 771 mm of
rain, against 597 hours at or above 95 % at the station.

## Why the frequency curve leapt to theta at inoculation

It was not selection, and it was not a dynamic of the model. It was a
0/0 convention in the plotting, and it is fixed.

`runSiteYear.R` reports the frequency as

```
lesion  <- Ls + Is + Lr + Ir
m$freq  <- (Lr + Ir) / lesion
```

Before the artificial inoculation every one of those four compartments is
exactly zero: `rhoAt()` returns 0 for `t < t_ai`, so no natural infection
occurs, and the inoculum term `area_ai * F` is likewise zero. The ratio is
therefore undefined, and the old line `m$freq[!is.finite(m$freq)] <- 0`
filled it with a zero. A plot drew that fill as a real prediction of no
resistance, and the curve appeared to jump vertically from 0 to θ the
instant the inoculation happened.

What actually happens at `t_ai` is that the first lesions come into
existence, and they are the inoculum, which `odeModel_fit()` splits by
construction:

```
dIs/dt  <- ... + area_ai * (1 - theta) * F
dIr/dt  <- ... + area_ai *      theta  * F
```

so the very first instant at which the ratio is defined, it equals θ
exactly. At Cheongyang, θ = 0.350 taken from the first assessment:

| dd | Is | Ir | freq |
|---|---|---|---|
| 356 | 0 | 0 | undefined (was drawn as 0) |
| 357 | 0 | 0 | undefined (was drawn as 0) |
| **358 = t_ai** | 7.32e-07 | 3.94e-07 | **0.350** |
| 359 | 0.390 | 0.210 | 0.350 |
| 500 | 0.481 | 0.259 | 0.350 |
| 700 | 0.762 | 0.410 | 0.350 |
| 803 | 3.55 | 1.91 | 0.350 |
| 808 = first spray | 3.60 | 1.94 | 0.350 |
| 828 | 3.78 | 2.03 | 0.350 |

`m$freq` is now left NA before `t_ai`, so the curve simply starts at the
inoculation. Nothing else changes: no observation falls before `t_ai`, so
no fitted or reported number moves, and the smoke test still passes at 26
of 26.

**The flat stretch afterwards is the more interesting half.** From
inoculation until the first application the frequency does not move at
all, to four decimal places, even while the lesion area rises and falls
by a factor of two. With `fitnessCost` at 0 the sensitive and resistant
equations are identical except for `alpha`, and `alpha` is exactly 1
while the concentration is 0, so both strains are multiplied by the same
factor at every step and their ratio is conserved. **In this model the
fungicide is the only thing that can move the frequency.** Weather enters
only through how much secondary infection happens while a spray is still
active.

That is also why neither substitute weather record improved the frequency
series at Cheongyang or Chuncheon, while both changed the incidence: the
frequency is set by θ and the spray schedule, and the weather can only
modulate it.

The two records step at different degree-days, 307 against 358, because
the proxy runs about a degree cooler, so the same calendar date converts
to fewer degree-days. The spray dates move with it, 728, 852 and 970
against 808, 935 and 1058. The rise begins at the first application on
either scale: on the proxy the frequency is 0.3500 at 728 dd and 0.5045
at 748.

---

## What numFruit is, and what fixing Cheongyang's plant count did

`numFruit` in `obs_total_info.csv` is **a count of plants, not of
fruits**. The model is written per plant: `A(t)` is the summed fruit
surface of one plant, `Amax` 1723 cm², `kappa` 44.8 cm² per plant, and
severity is lesion area over `A`. The inoculation term must therefore be
cm² per plant, and `runSiteYear.R` forms it as

```
area_ai <- 161.594 / obs$nFruit[1]
```

The total, **161.594 cm², is the same at every plot by design**: the
same lesion area was inoculated each time, whatever the plot's size. So
the per-plant inoculum genuinely is larger where there are fewer plants,
and the spread in `area_ai` across site-years is real rather than an
artefact. Section 2.3 of the manuscript describes the same division, "by
the total number of pepper seedlings". Only the key's name was
misleading, and that is now flagged in the code.

**Cheongyang's count was wrong and has been corrected, from 96 plants to
300.** `Input/numPlants.csv` holds the corrected table; `area_ai` falls
from 1.683 to 0.539 cm² per plant, which puts it with the 2023 and 2025
site-years rather than three times above them.

| site-year | plants | area_ai (cm² per plant) |
|---|---|---|
| Suwon 2023 | 375 | 0.431 |
| Jeonju 2023 | 275 | 0.588 |
| Busan 2023 | 250 | 0.646 |
| Suwon 2024 | 75 | 2.155 |
| Jeonju 2024 | 72 | 2.244 |
| Busan 2024 | 72 | 2.244 |
| **Cheongyang 2024** | **300** | **0.539** |
| Chuncheon 2024 | 112 | 1.443 |
| Suwon 2025 | 350 | 0.462 |

**It turns Cheongyang's incidence from a failure into a good fit.**

| dd | observed | at 96 plants | at 300 plants |
|---|---|---|---|
| 728 | 0.109 | 0.852 | **0.121** |
| 852 | 0.317 | 1.000 | 0.602 |
| 970 | 0.846 | 1.000 | **0.851** |
| 1096 | 0.950 | 1.000 | **0.944** |

*R*² rises from 0.535 to 0.881 and CCC from 0.112 to 0.912, with RMSE
0.143. Three of the four assessments are matched to within 0.015; the
one that is not is the second, where the simulated epidemic is about
two weeks ahead of the field. The frequency also improves, to 0.293
against an observed 0.375, CCC 0.450, which is as close as the model can
come with θ pinned at its floor by a first assessment that found no
resistant isolates.

So Cheongyang's saturation was the plant count, not the weather, and the
earlier reading of it here was wrong: three versions of its humidity
were tried and all saturated, which was taken to mean the humidity was
not at fault; in fact the inoculum was three times too strong in every
one of them.

**Chuncheon's first assessment was not zero either: it found 3.12 %
resistant isolates, not none.** With θ at 0.0312 rather than the floor
of 0.001, the incidence comes right and the frequency runs away.

| dd | freq observed | simulated | inci observed | simulated |
|---|---|---|---|---|
| 636 | 0.031 | 0.032 | 0.064 | 0.004 |
| 739 | 0.083 | 0.067 | 0.033 | 0.018 |
| 854 | 0.240 | 0.544 | 0.288 | 0.048 |
| 970 | 0.182 | 0.891 | 0.958 | 0.365 |
| 1092 | 0.080 | 0.971 | 0.983 | 0.987 |

Incidence: *R*² 0.721, CCC **0.765**, RMSE 0.288, against 0.835, 0.043
and 0.592 at the floor. The end of the season is matched almost exactly,
0.987 against 0.983, where before it reached 0.063. θ did that, not the
weather or the inoculum: a resistant fraction of three per cent escapes
the fungicide, and that is enough epidemic to carry the season.

The same three per cent destroys the frequency. *R*² 0.203, CCC 0.089,
RMSE 0.527. The first two assessments are reproduced, 0.032 and 0.067
against 0.031 and 0.083, and then the simulated population goes to 0.544,
0.891 and 0.971 while the field went to 0.240, 0.182 and 0.080.

This is the sharpest statement the model has made about this site-year:
**if three per cent of the population was resistant when the first spray
went on, then after four sprays of pyraclostrobin nearly all of it must
be.** The field says eight per cent. One of the two is wrong, and the
arithmetic of selection under an almost continuous fungicide cover is
not easily argued with, so the isolations are the place to look: about
25 isolates an assessment, from a plot that ended at 98 % incidence.

Note also that the two series now want opposite things from θ at this
site. Incidence needs it at 0.0312 or thereabouts to grow at all;
frequency needs it near the floor to stay as low as observed. No single
value satisfies both, which is what "fails in opposite directions" has
meant at Chuncheon all along, now visible within one site-year rather
than between two.

Chuncheon stays out.

## Why the frequency curve leapt to theta at inoculation

It was not selection, and it was not a dynamic of the model. It was a
0/0 convention in the plotting, and it is fixed.

`runSiteYear.R` reports the frequency as

```
lesion  <- Ls + Is + Lr + Ir
m$freq  <- (Lr + Ir) / lesion
```

Before the artificial inoculation every one of those four compartments is
exactly zero: `rhoAt()` returns 0 for `t < t_ai`, so no natural infection
occurs, and the inoculum term `area_ai * F` is likewise zero. The ratio is
therefore undefined, and the old line `m$freq[!is.finite(m$freq)] <- 0`
filled it with a zero. A plot drew that fill as a real prediction of no
resistance, and the curve appeared to jump vertically from 0 to θ the
instant the inoculation happened.

What actually happens at `t_ai` is that the first lesions come into
existence, and they are the inoculum, which `odeModel_fit()` splits by
construction:

```
dIs/dt  <- ... + area_ai * (1 - theta) * F
dIr/dt  <- ... + area_ai *      theta  * F
```

so the very first instant at which the ratio is defined, it equals θ
exactly. At Cheongyang, θ = 0.350 taken from the first assessment:

| dd | Is | Ir | freq |
|---|---|---|---|
| 356 | 0 | 0 | undefined (was drawn as 0) |
| 357 | 0 | 0 | undefined (was drawn as 0) |
| **358 = t_ai** | 7.32e-07 | 3.94e-07 | **0.350** |
| 359 | 0.390 | 0.210 | 0.350 |
| 500 | 0.481 | 0.259 | 0.350 |
| 700 | 0.762 | 0.410 | 0.350 |
| 803 | 3.55 | 1.91 | 0.350 |
| 808 = first spray | 3.60 | 1.94 | 0.350 |
| 828 | 3.78 | 2.03 | 0.350 |

`m$freq` is now left NA before `t_ai`, so the curve simply starts at the
inoculation. Nothing else changes: no observation falls before `t_ai`, so
no fitted or reported number moves, and the smoke test still passes at 26
of 26.

**The flat stretch afterwards is the more interesting half.** From
inoculation until the first application the frequency does not move at
all, to four decimal places, even while the lesion area rises and falls
by a factor of two. With `fitnessCost` at 0 the sensitive and resistant
equations are identical except for `alpha`, and `alpha` is exactly 1
while the concentration is 0, so both strains are multiplied by the same
factor at every step and their ratio is conserved. **In this model the
fungicide is the only thing that can move the frequency.** Weather enters
only through how much secondary infection happens while a spray is still
active.

That is also why neither substitute weather record improved the frequency
series at Cheongyang or Chuncheon, while both changed the incidence: the
frequency is set by θ and the spray schedule, and the weather can only
modulate it.

The two records step at different degree-days, 307 against 358, because
the proxy runs about a degree cooler, so the same calendar date converts
to fewer degree-days. The spray dates move with it, 728, 852 and 970
against 808, 935 and 1058. The rise begins at the first application on
either scale: on the proxy the frequency is 0.3500 at 728 dd and 0.5045
at 748.

---

## What numFruit is, and what fixing Cheongyang's plant count did

`numFruit` in `obs_total_info.csv` is **a count of plants, not of
fruits**. The model is written per plant: `A(t)` is the summed fruit
surface of one plant, `Amax` 1723 cm², `kappa` 44.8 cm² per plant, and
severity is lesion area over `A`. The inoculation term must therefore be
cm² per plant, and `runSiteYear.R` forms it as

```
area_ai <- 161.594 / obs$nFruit[1]
```

The total, **161.594 cm², is the same at every plot by design**: the
same lesion area was inoculated each time, whatever the plot's size. So
the per-plant inoculum genuinely is larger where there are fewer plants,
and the spread in `area_ai` across site-years is real rather than an
artefact. Section 2.3 of the manuscript describes the same division, "by
the total number of pepper seedlings". Only the key's name was
misleading, and that is now flagged in the code.

**Cheongyang's count was wrong and has been corrected, from 96 plants to
300.** `Input/numPlants.csv` holds the corrected table; `area_ai` falls
from 1.683 to 0.539 cm² per plant, which puts it with the 2023 and 2025
site-years rather than three times above them.

| site-year | plants | area_ai (cm² per plant) |
|---|---|---|
| Suwon 2023 | 375 | 0.431 |
| Jeonju 2023 | 275 | 0.588 |
| Busan 2023 | 250 | 0.646 |
| Suwon 2024 | 75 | 2.155 |
| Jeonju 2024 | 72 | 2.244 |
| Busan 2024 | 72 | 2.244 |
| **Cheongyang 2024** | **300** | **0.539** |
| Chuncheon 2024 | 112 | 1.443 |
| Suwon 2025 | 350 | 0.462 |

**It turns Cheongyang's incidence from a failure into a good fit.**

| dd | observed | at 96 plants | at 300 plants |
|---|---|---|---|
| 728 | 0.109 | 0.852 | **0.121** |
| 852 | 0.317 | 1.000 | 0.602 |
| 970 | 0.846 | 1.000 | **0.851** |
| 1096 | 0.950 | 1.000 | **0.944** |

*R*² rises from 0.535 to 0.881 and CCC from 0.112 to 0.912, with RMSE
0.143. Three of the four assessments are matched to within 0.015; the
one that is not is the second, where the simulated epidemic is about
two weeks ahead of the field. The frequency also improves, to 0.293
against an observed 0.375, CCC 0.450, which is as close as the model can
come with θ pinned at its floor by a first assessment that found no
resistant isolates.

So Cheongyang's saturation was the plant count, not the weather, and the
earlier reading of it here was wrong: three versions of its humidity
were tried and all saturated, which was taken to mean the humidity was
not at fault; in fact the inoculum was three times too strong in every
one of them.

**Chuncheon is unchanged and still fails, in the other direction.** Its
incidence reaches 0.063 against an observed 0.983, and making its
inoculum *larger* is what helps: incidence CCC 0.064 as recorded, 0.372
at twice, 0.689 at four times. Restricting the comparison to its third
assessment alone, where the observed frequency peaks, `area_ai` of 3.94
cm² per plant hits the observed incidence of 0.288 exactly, 2.7 times
the recorded value. But its frequency does not respond to the inoculum
at all: across a 256-fold scan it moves only between 0.025 and 0.036,
against an observed 0.240, because `area_ai` scales both strains in the
same (1 - θ) : θ proportion and only the fungicide can change the ratio.
Chuncheon's frequency needs θ, the spray schedule or β, not the
inoculum, and the site-year stays out.

## Why the frequency curve leapt to theta at inoculation

It was not selection, and it was not a dynamic of the model. It was a
0/0 convention in the plotting, and it is fixed.

`runSiteYear.R` reports the frequency as

```
lesion  <- Ls + Is + Lr + Ir
m$freq  <- (Lr + Ir) / lesion
```

Before the artificial inoculation every one of those four compartments is
exactly zero: `rhoAt()` returns 0 for `t < t_ai`, so no natural infection
occurs, and the inoculum term `area_ai * F` is likewise zero. The ratio is
therefore undefined, and the old line `m$freq[!is.finite(m$freq)] <- 0`
filled it with a zero. A plot drew that fill as a real prediction of no
resistance, and the curve appeared to jump vertically from 0 to θ the
instant the inoculation happened.

What actually happens at `t_ai` is that the first lesions come into
existence, and they are the inoculum, which `odeModel_fit()` splits by
construction:

```
dIs/dt  <- ... + area_ai * (1 - theta) * F
dIr/dt  <- ... + area_ai *      theta  * F
```

so the very first instant at which the ratio is defined, it equals θ
exactly. At Cheongyang, θ = 0.350 taken from the first assessment:

| dd | Is | Ir | freq |
|---|---|---|---|
| 356 | 0 | 0 | undefined (was drawn as 0) |
| 357 | 0 | 0 | undefined (was drawn as 0) |
| **358 = t_ai** | 7.32e-07 | 3.94e-07 | **0.350** |
| 359 | 0.390 | 0.210 | 0.350 |
| 500 | 0.481 | 0.259 | 0.350 |
| 700 | 0.762 | 0.410 | 0.350 |
| 803 | 3.55 | 1.91 | 0.350 |
| 808 = first spray | 3.60 | 1.94 | 0.350 |
| 828 | 3.78 | 2.03 | 0.350 |

`m$freq` is now left NA before `t_ai`, so the curve simply starts at the
inoculation. Nothing else changes: no observation falls before `t_ai`, so
no fitted or reported number moves, and the smoke test still passes at 26
of 26.

**The flat stretch afterwards is the more interesting half.** From
inoculation until the first application the frequency does not move at
all, to four decimal places, even while the lesion area rises and falls
by a factor of two. With `fitnessCost` at 0 the sensitive and resistant
equations are identical except for `alpha`, and `alpha` is exactly 1
while the concentration is 0, so both strains are multiplied by the same
factor at every step and their ratio is conserved. **In this model the
fungicide is the only thing that can move the frequency.** Weather enters
only through how much secondary infection happens while a spray is still
active.

That is also why neither substitute weather record improved the frequency
series at Cheongyang or Chuncheon, while both changed the incidence: the
frequency is set by θ and the spray schedule, and the weather can only
modulate it.

The two records step at different degree-days, 307 against 358, because
the proxy runs about a degree cooler, so the same calendar date converts
to fewer degree-days. The spray dates move with it, 728, 852 and 970
against 808, 935 and 1058. The rise begins at the first application on
either scale: on the proxy the frequency is 0.3500 at 728 dd and 0.5045
at 748.

---

## What numFruit is, and what the Cheongyang plant count implies

`numFruit` in `obs_total_info.csv` is **a count of plants, not of
fruits**. The model is written per plant: `A(t)` is the summed fruit
surface of one plant, `Amax` 1723 cm², `kappa` 44.8 cm² per plant, and
severity is lesion area over `A`. The inoculation term must therefore be
cm² per plant, and `runSiteYear.R` forms it as

```
area_ai <- 161.594 / obs$nFruit[1]
```

where 161.594 cm² is the total inoculated area, a constant carried over
from the original `getUserInput_dev.R`. Section 2.3 of the manuscript
describes the same division, "by the total number of pepper seedlings".
The key name is a misnomer and has been flagged in the code; the units
are right.

Two things about it are still open. The total, 161.594 cm², does not
vary by site-year, so it assumes every plot received the same amount of
inoculum whatever its size. And the counts themselves are not on one
scale: 250 to 375 in 2023 and 350 in 2025, against 72 to 112 in 2024,
which makes `area_ai` three to five times larger at every 2024 site.

| site-year | plants | area_ai (cm² per plant) |
|---|---|---|
| Suwon 2023 | 375 | 0.431 |
| Jeonju 2023 | 275 | 0.588 |
| Busan 2023 | 250 | 0.646 |
| Suwon 2024 | 75 | 2.155 |
| Jeonju 2024 | 72 | 2.244 |
| Busan 2024 | 72 | 2.244 |
| Cheongyang 2024 | 96 | 1.683 |
| Chuncheon 2024 | 112 | 1.443 |
| Suwon 2025 | 350 | 0.462 |

**At Cheongyang this is enough to account for the whole failure.**
Scanning the divisor, with everything else at its calibrated value and
θ at its floor:

| plants | area_ai | incidence *R*² / CCC / RMSE | final incidence | final frequency |
|---|---|---|---|---|
| 96 (as recorded) | 1.683 | 0.535 / 0.112 / 0.511 | 1.000 | 0.242 |
| 192 | 0.842 | 0.631 / 0.594 / 0.332 | 1.000 | 0.278 |
| 288 | 0.561 | 0.864 / 0.890 / 0.162 | 0.958 | 0.291 |
| **384** | **0.421** | **0.941 / 0.918 / 0.130** | 0.801 | 0.298 |
| 480 | 0.337 | 0.953 / 0.690 / 0.258 | 0.614 | 0.303 |
| observed | | | 0.950 | 0.375 |

At four times the recorded count the incidence series is reproduced
about as well as at the two calibration sites, and the frequency is the
closest it has come. The value that does it, `area_ai` near 0.42, is
where the 2023 and 2025 site-years already sit. So either Cheongyang's
plant count is about four times too small, or its plot received about a
quarter of the assumed inoculum.

**It does not work at Chuncheon, which needs the opposite.** Its
incidence improves as `area_ai` is made *larger*: CCC 0.064 as recorded,
0.372 at twice, 0.689 at four times, where the final incidence reaches
0.922 against an observed 0.983. Its frequency is unmoved throughout,
CCC staying at about -0.017, because the overshoot there comes from the
spray schedule and not from the inoculum.

So the inoculation term is a strong candidate at Cheongyang and a
partial one at Chuncheon, in opposite directions, which is the same
pattern the weather showed. Both site-years stay out until the plant
counts and the inoculated area are checked against the field records.

---

## Chuncheon 2024 carries no incidence standard deviation

The five `standardDeviation_Inci` values for Chuncheon 2024 were a copy
of its incidence values, digit for digit:

```
diseaseIncidence,2024,chuncheon,0.063703887,0.033333333,0.2875,0.958333333,0.983333333
standardDeviation_Inci,2024,chuncheon,0.063703887,0.033333333,0.2875,0.958333333,0.983333333
```

That is how they arrived in the first upload of `obs_freq_inci.csv`,
and Chuncheon is the only site-year in that file where the two rows
agree: at Cheongyang the deviations are 0.113, 0.260, 0.129, 0.077,
0.049 against incidences of 0.109, 0.317, 0.846, 0.950, 0.979, and
every other site-year is likewise distinct.

Plotted, it drew whiskers from zero to twice the value, so the last two
assessments spanned the whole panel. The rows have been **removed** from
`obs_total_info.csv` rather than left in place: `fit_len()` fills the
column with NA, and the plotting guard `any(is.finite(sd))` then skips
the whiskers. Nothing else changes, because the deviations are used only
for drawing; calibration, validation and every goodness-of-fit figure
read the means alone and weight them equally.

The workbook has no block-level incidence for Chuncheon or Cheongyang
in `incidence_구역별`, only for Suwon and Jeonju 2024, so the real
deviations cannot be recovered here. If the per-replicate records turn
up, put them back.


---

## The pairing rule is now the same for every site-year

Both scatters pair each site-year at **the assessment where the
observed resistant-strain frequency is highest**, and the model is run
only to that date; the incidence scatter pairs on the same date, so the
two figures describe the same moment of the same season.

The four site-years that were calibrated or validated over the whole
season, Suwon 2024, Jeonju 2024, Busan 2024 and Suwon 2025, used to be
paired at their last assessment instead. Their frequencies rise to the
end, so the maximum *is* the last assessment at all four and not one
pair moves; only the label in the `rule` column changes. The special
case has been taken out of both scripts rather than left as a branch
that never fires.

Paired at the maximum, the frequency scatter is *n* = 9, *R*² 0.707,
CCC 0.835, RMSE 0.170, slope 0.938 and intercept 0.053, neither
distinguishable from 1 and 0. The incidence scatter is *n* = 6, *R*²
0.974, CCC 0.964, RMSE 0.103, and 0.999, 0.994 and 0.039 once
Cheongyang and Chuncheon are set aside.


Year symbols are fixed in both scripts, 2023 a circle, 2024 a square and
2025 a triangle, so a mark means the same year in either scatter. They
used to be assigned by position among the years a figure held, which
gave 2024 a circle in the incidence scatter, where there is no 2023, and
a square in the frequency one.

---

## A shareable copy of everything the two scatters rest on

```
Rscript make_model_input_export.R        # writes the CSVs
python3 -I make_model_input_workbooks.py # writes the two workbooks
```

`Output/model_input_export/` then holds

* `scatter_model_inputs_2023_2025.xlsx` — README, the eight state
  equations and the driving functions, the state variables and their
  initial values, one row per site-year, the two observation series, the
  spray dates and every parameter with its source;
* `scatter_weather_2023_2025.xlsx` — one sheet per site-year, hourly,
  with a degree-day column;
* `run_anthracnose_resistance_model.R` — the model in one file, copied
  there from `standalone/`, which is where it is maintained.

The script needs nothing but the two workbooks and `deSolve`, plus
`readxl` or `openxlsx` to open them. Put the three files in one folder
and run it:

```
Rscript run_anthracnose_resistance_model.R
```

It reproduces both scatters from the workbooks alone, to within 6e-5 of
the figures this repository draws, the difference being integrator
tolerance and the rounding of the exported degree-days. It writes
`model_run_results.csv`, `model_run_timeseries.csv` and
`model_run_scatter.png`, and its foot carries worked examples of doubling
the dose, removing the fungicide and changing a parameter.

It is a second implementation, not a wrapper: it rebuilds the infection
rate from temperature and leaf wetness, the fungicide concentration from
the application dates, and integrates the eight equations itself, in
about 300 lines of commented base R and `deSolve`. That it lands on the
same numbers as `Scripts/` is a check on both.

Both stop where the figures stop. Each site-year is carried only to the
assessment at which its observed resistant-strain frequency is highest,
and nothing after that date is included: not the later assessments, not
the later sprays, not the later weather. Suwon 2023 and Chuncheon 2024
are the two where this removes anything.

The README of each names the three things a reader has to be told:
`plants` counts seedlings rather than fruit, Cheongyang and Chuncheon
2024 carry estimated leaf wetness and assumed spray dates, and Chuncheon
2024 has no incidence deviations.


### samplingDate and readDate are two different surveys

`samplingDate` carries the isolate collections behind `resistantRatio`;
`readDate` carries the disease readings behind `diseaseIncidence`. They
are not the same survey and at three site-years they do not even have the
same length:

| site-year | collections | readings | where they differ |
|---|---|---|---|
| Suwon 2024 | 5 | 6 | a reading on 07-13 with no collection |
| Cheongyang 2024 | 4 | 5 | a reading on 07-13 with no collection |
| Chuncheon 2024 | 5 | 5 | the last reading is 08-08, the collection 08-07 |
| the other six | equal | equal | `readDate` absent at four; the sampling dates are then used for both |

Only `samplingDate` is needed to run the model: it fixes the degree-day
the run stops at. `readDate` is needed only to put the observed incidence
on the right degree-day when scoring.

The first export of these workbooks put both series in one sheet, indexed
by row, which lined up Cheongyang's collection of 07-16 with a reading
from 07-13 and left out the reading the incidence scatter actually pairs
on. They are now two sheets, `resistant_ratio` and `disease_incidence`,
each with its own dates, degree-days and length. The scatter figures were
never affected: `incidence_allsites.R` has always looked the reading up
by date rather than by position.

---

## The incidence deviations, checked against the block records

```
Rscript blockwise_sd.R
```

`Input/incidence_blocks_2024.csv` holds the per-block readings from the
workbook's `incidence_구역별` sheet. They exist for **Suwon and Jeonju
2024 only**, three blocks per assessment, and for no other site-year in
anything supplied. `blockwise_sd.R` recomputes each assessment's mean
and sample standard deviation across those blocks and checks them
against `obs_total_info.csv`; all ten agree to six decimal places.

Checking them turned up two labelling faults in `obs_total_info.csv`,
both present in the file as first supplied.

**Jeonju 2024 lost four of its five deviations to a wrong year.** They
were stored as `standardDeviation_Inci,2025,jeonju,num2..5`, and there
is no Jeonju 2025 experiment. The site-year therefore ran with one
deviation where it has five. The four rows now say 2024, and their
values are exactly the block standard deviations recomputed above:
0.105987, 0.092376, 0.070770, 0.069282.

**Cheongyang's deviations were rotated by one.** The first was numbered
`num6` and the rest `num1` to `num4`, so `loadObservations()`, which
sorts on the number, put them in the order 0.2597, 0.1287, 0.0769,
0.0498, 0.1128 where the source file has 0.1128, 0.2597, 0.1287, 0.0769,
0.0498. The resistant-cultivar plot `cheongyangR` carried the same
rotation. Both are renumbered 1 to 5.

**Chuncheon 2024 still has none.** No block-level incidence exists for
it in any workbook supplied, so nothing can be recomputed; its
deviations stay absent rather than invented.

None of this moves a fitted or reported number. Deviations are only ever
drawn as whiskers: calibration, validation and every goodness-of-fit
figure read the means and weight them equally. The affected figures have
been redrawn.

### Suwon 2025: the deviations can be recomputed, but only for one assessment

`Input/incidence_replicates_2025.csv` holds the per-replicate readings from
the workbook's `2025_병조사_원자료` sheet: three inoculum groups of ten
replicates, twenty fruit each. Blanks in 발병과실수 mean no diseased fruit
rather than a missing reading, which the arithmetic confirms — 2 + 1 + 4
diseased fruit out of 30 x 20 gives 7/600 = 1.1667 %, the reported mean to
the digit.

Recomputing that assessment reproduces the v4 workbook exactly:

| unit of replication | value |
|---|---|
| population sd over the 30 replicates | **4.0173236** (v4 stored 4.0173236) |
| sample sd over the 30 replicates | 4.0860008 |
| sample sd over the three group means | 0.7637626 |

So the 2025 deviations were computed over the individual replicates, while
the 2024 ones are the sample standard deviation over the three blocks. The
two years are not on the same footing: a replicate is twenty fruit, so its
spread is much the wider of the two.

**The raw sheets for assessments 2 to 6 were never supplied.** The
`원본시트` column names only `수원_1차_250725`; the workbook the other five
came from is not among the files given. They cannot be recomputed here. The
v4 workbook does hold their deviations — 15.3514386, 7.4255565, 16.7696816,
16.3774913, 21.0844861 — and the check above shows those are exactly what
recomputing from the replicates yields, so they are the raw-derived values
rather than a separate estimate.

**Decided: Suwon 2025 carries no incidence deviation.** The v4 values were
not adopted. The season was read without replication, so there is no spread
to report, and the v4 figures belong to a three-group design that was
withdrawn. All twelve of the site-year's deviation rows, frequency and
incidence alike, stay `NA`, and its panels are drawn without whiskers.

The recomputation above is kept as the record of where the v4 numbers came
from and of what the blanks in the source mean, not as a value to restore.
