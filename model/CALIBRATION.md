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

## Suwon 2025 in detail

`Rscript validate_suwon2025.R` applies the 2024 parameters, unchanged, to the
2025 Suwon season and writes `Output/validation_suwon2025.png` and
`Output/validation_suwon2025.csv`. θ is taken from the first observed
frequency, which is 0 and is therefore floored at 0.001.

The season is not comparable with 2024 on the degree-day axis. Artificial
inoculation fell at 732 dd, against 302 dd at Suwon in 2024, and the season
ran to 1557 dd against 1118 dd. The four applications fell at 1105, 1206,
1328 and 1466 dd, that is to say over the last third of the season, whereas
in 2024 they fell in its middle.

| date | dd | freq. obs | freq. pred | inci. obs | inci. pred |
|---|---|---|---|---|---|
| 2025-07-25 | 967 | 0.000 | 0.001 | 0.012 | 0.001 |
| 2025-08-01 | 1105 | 0.000 | 0.001 | 0.060 | 0.021 |
| 2025-08-07 | 1206 | 0.000 | 0.005 | 0.060 | 0.055 |
| 2025-08-15 | 1328 | 0.000 | 0.021 | 0.177 | 0.086 |
| 2025-08-23 | 1466 | 0.385 | 0.096 | 0.177 | 0.110 |
| 2025-08-29 | 1566 | 0.417 | 0.292 | 0.477 | 0.130 |

Frequency: *R*² 0.749, CCC 0.674, RMSE 0.129. Incidence: *R*² 0.733,
CCC 0.353, RMSE 0.150. The two statistics disagree for incidence because the
model reproduces the order of the readings while underestimating every one of
them; the last is 0.130 against 0.477.

The last sampling, 29 August, converts to 1566 dd while the recorded end of
season converts to 1557 dd, so the final prediction is read at the end of the
integration rather than 9 dd later. The difference is immaterial here but the
two dates should agree.

### What the shortfall is, and is not

**Not the inoculated area.** `area_ai` is `161.594 / numFruit`, and
`numFruit` is 350 in 2025 against 75 in 2024, so the inoculum term is 4.7
times smaller. Substituting the 2024 value does not repair the fit, it
destroys it: incidence at the last reading goes from 0.130 to 0.996 and its
*R*² from 0.733 to 0.359. The model is extremely sensitive to this one term,
which deserves attention in its own right: `A_I` is defined as an area per
fruit but computed from however many fruits were scored, a quantity set by
survey effort rather than by the field.

**The applications, and therefore β.** Removing the four applications sends
predicted incidence to 1.000. The whole of the shortfall lies between that
and the 0.130 obtained with them, so it is the representation of fungicide
efficacy that holds the epidemic back. Re-running 2025 across β, with
everything else fixed:

| β | incidence *R*² | incidence CCC | incidence, last | frequency *R*² | frequency, last |
|---|---|---|---|---|---|
| 0.02 | 0.679 | 0.371 | 1.000 | 0.839 | 0.012 |
| 0.05 | 0.870 | 0.906 | 0.503 | 0.764 | 0.087 |
| 0.11 | 0.733 | 0.353 | 0.130 | 0.749 | 0.292 |
| 0.30 | 0.644 | 0.226 | 0.094 | 0.763 | 0.385 |

The two series pull in opposite directions. Incidence is reproduced almost
exactly at β = 0.05 (0.503 against 0.477 observed), where selection is then
far too weak to raise the resistant frequency past 0.087 against 0.417
observed; at β = 0.30 the frequency is close but incidence has collapsed to
0.094. The joint objective for 2025 is flat from β = 0.07 upwards
(0.0190–0.0195), so it does not choose between them either.

This qualifies rather than contradicts the 2024 finding. In 2024 the data
could not identify β at all. In 2025 they can, and the two series disagree
about its value, which is a structural tension: with a single fungicide
acting only on the sensitive strain, the model cannot both let the epidemic
continue through the spray period and select hard enough to produce the
observed jump in resistant frequency. Immigration of sensitive inoculum, a
fitness penalty on the resistant strain, or a leakier representation of
efficacy would each relieve it, and a refit on 2024 and 2025 together would
show which.

### Other 2025 data

The Jeonju 2025 block of `obs_total_info.csv` carries four
`standardDeviation_Inci` values and nothing else: no incidence, no
frequency, no dates. It cannot be used as it stands.

---

## Busan 2024 in detail

`Rscript validate_siteyear.R busan 2024` writes
`Output/validation_busan_2024.png` and `Output/validation_busan_2024.csv`.
The script is the general form of `validate_suwon2025.R` and takes any
site-year. θ comes from the first observed frequency, 0.173.

| date | dd | freq. obs | freq. pred | inci. obs | inci. pred |
|---|---|---|---|---|---|
| 2024-07-11 | 762 | 0.173 | 0.173 | 0.250 | 0.288 |
| 2024-07-16 | 826 | 0.335 | 0.363 | 0.477 | 0.720 |
| 2024-07-23 | 946 | 0.840 | 0.557 | 0.825 | 0.997 |
| 2024-07-30 | 1077 | 0.567 | 0.782 | 0.917 | 1.000 |
| 2024-08-06 | 1213 | 0.467 | 0.922 | 0.947 | 1.000 |

Frequency: *R*² 0.278, CCC 0.490, RMSE 0.259. Incidence: *R*² 0.922,
CCC 0.879, RMSE 0.142.

The two series fail in opposite directions, and the figure shows why better
than the statistics do. Incidence is reproduced in shape and timing but
saturates at 1.000 from 946 dd onwards, where the field stayed at 0.825 to
0.947: the model admits no ceiling below complete infection, while the field
retained a few per cent of clean fruit to the end. Frequency tracks the first
two readings almost exactly and then diverges, the observed series peaking at
0.840 and falling to 0.467 while the simulated one continues to 0.922. The
residuals change sign at the peak, from −0.283 to +0.455.

Busan is the clearest case of the structural limit noted for Jeonju: with
neither mutation, migration nor a fitness penalty, the resistant fraction is
monotone by construction. Nothing in the parameter set can bend it back down,
so a season whose frequency peaks mid-way cannot be fitted however the
parameters are chosen. Saturating incidence compounds this: once incidence
is at 1 there is no healthy area left, selection runs on the lesion
population alone, and the simulated frequency rises faster than any field
observation could.

As at Suwon 2025, the last reading converts to a degree-day beyond the
recorded end of season (1213 against 1204), so the final prediction is read
at the end of the integration. The two dates should agree.
