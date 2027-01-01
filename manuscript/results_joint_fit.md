# Results — joint calibration on the 2024 datasets

**Status.** This is a drop-in replacement for section **3.2. Model parameterisation
and validation** of `ms_v6.md`, written from the re-analysis in `model/`. It
supersedes Figs. 5–7 and the fit statistics quoted in the current draft, which
came from the earlier structure (calibration on 2023 Jeonju and Busan,
evaluation on 2024). Numbering below assumes it takes the place of 3.2; the
sections that follow in the draft move down by one.

**Materials and methods will need matching edits.** Three are unavoidable:
(i) the incidence submodel is new and must be described, with its state
variable *C*~s~ and Eq. for *I*(*t*); (ii) Table 2 must carry the fitted
values below in place of the earlier ones; (iii) the weather-record repair
and the exclusion of Cheongyang and Chuncheon must be stated under data
preparation. These are flagged again at the end.

---

## 3.2. Joint calibration on resistant-strain frequency and disease incidence

The model was calibrated against two observation series at once — the
frequency of the resistant strain among isolates recovered from lesions, and
the incidence of anthracnose on the susceptible cultivar — using the Suwon
and Jeonju datasets of 2024. Both series are proportions, so each
contributed its mean squared error to a single objective, weighted equally
(*w* = 0.5); taking the mean rather than the sum prevented the site-year with
six incidence readings from outweighing the one with five. Parameters were
estimated on the logarithmic scale by the Nelder–Mead simplex from several
starting points.

### 3.2.1. Form of the incidence submodel

Disease incidence was derived from the cumulative symptomatic fruit area
*C*~s~, which accrues at the rate at which latent area becomes visible. Two
forms of the relationship between *C*~s~ and incidence were compared. Taking
lesions to fall at random over the fruits of a plant gives the Poisson form,
*I*(*t*) = 1 − exp(−*C*~s~/κ), in which κ is the cumulative symptomatic area
at which 1 − 1/e = 63 % of fruits carry at least one lesion. Allowing the
exponent to vary gives *I*(*t*) = 1 − exp(−(*C*~s~/κ)^*p*^), with *p* = 1
recovering the Poisson form and *p* > 1 describing lesions that fall
preferentially on fruits already bearing one.

The two forms were fitted on the same data (Table R1). The stretched form
halved the objective and was favoured by more than 13 units of AICc, and was
used throughout thereafter.

**Table R1.** Comparison of the two forms of the incidence submodel, fitted
jointly to the resistant-strain frequency and the disease incidence of Suwon
2024 and Jeonju 2024 (*n* = 21 observations).

| Form of *I*(*C*~s~) | Objective | *k* | AICc |
|---|---|---|---|
| Poisson (*p* fixed at 1) | 0.025242 | 4 | −66.76 |
| Stretched (*p* estimated) | **0.011479** | 5 | **−79.81** |

The reason for the difference is apparent in the observed series (Fig. R1).
Incidence remained below 0.2 for about three weeks after artificial
inoculation and then rose steeply to near 1 within a fortnight. The Poisson
form is concave in *C*~s~ and therefore rises fastest at the outset, so it
cannot reproduce that delay whatever values the remaining parameters take.

### 3.2.2. Parameter estimates

Estimated values are given in Table R2. The transmission scale ρ~base~ and
the incidence parameters κ and *p* were treated as common to both sites; the
initial frequency of the resistant strain θ was estimated separately for
each, because the first observation was 0.206 at Suwon and 0 at Jeonju and no
single value can produce both. Jeonju's zero is an absence among roughly 24
isolates rather than a demonstrated absence from the field, and θ was
accordingly estimated on a logarithmic scale with a lower bound rather than
fixed at zero; the model contains no mutation term, so θ = 0 would exclude
the resistant strain permanently.

**Table R2.** Parameter values obtained by joint calibration on Suwon 2024
and Jeonju 2024.

| Parameter | Symbol | Estimate | Unit | Status |
|---|---|---|---|---|
| Transmission scale | ρ~base~ | 0.1435 | degree-day^−1^ | estimated, common |
| Incidence scale | κ | 44.81 | cm² plant^−1^ | estimated, common |
| Incidence exponent | *p* | 2.443 | – | estimated, common |
| Initial resistant frequency, Suwon | θ | 0.156 | – | estimated, site |
| Initial resistant frequency, Jeonju | θ | 0.0489 | – | estimated, site |
| Fungicide half-life | *t*~½~ | 75 | degree-days | fixed |
| Dose–response shape | β | 0.11 | mL µg^−1^ | fixed (see below) |
| Maximum efficacy | α~max~ | 1 | – | fixed |
| Latent period | 1/δ | 110 | degree-days | fixed |
| Infectious period | 1/μ | 294 | degree-days | fixed |

The estimate of κ = 44.8 cm² per plant is the cumulative symptomatic area at
which 63 % of the fruits bear a lesion, an interpretation that holds for any
value of *p*, since *C*~s~ = κ returns 1 − 1/e whatever the exponent.

β was **not** estimated, and the reason is worth stating because a free
estimate fits marginally better while meaning less. Profiling β, with every
other parameter re-estimated at each value, showed the objective to be flat
above approximately 0.3 (Table R3). At that value a single application of
50 µg mL^−1^ already reduces the infection efficiency of the sensitive
strain to 3 × 10^−7^, and every larger value does the same. Left free, the
estimate ran to 36.9. The data therefore identify β only as a lower bound,
which is equivalent to the statement that an application suppresses
infection by the sensitive strain almost completely for as long as the
residue persists. β was fixed at 0.11, the value used in the earlier
parameterisation, at a cost of 4.7 % in the objective.

**Table R3.** Profile of the dose–response shape parameter β. At each value,
ρ~base~, κ, *p* and both θ were re-estimated.

| β (mL µg^−1^) | Objective | α at 50 µg mL^−1^ | ρ~base~ | κ (cm²) | *p* |
|---|---|---|---|---|---|
| 0.02 | 0.034394 | 0.368 | 0.177 | 114.3 | 1.38 |
| 0.05 | 0.015603 | 0.082 | 0.191 | 110.5 | 1.81 |
| 0.11 | 0.011488 | 0.0041 | 0.142 | 44.0 | 2.43 |
| 0.30 | 0.010979 | 3.1 × 10^−7^ | 0.136 | 38.9 | 2.55 |
| 1.00 | 0.010971 | 0 | 0.136 | 38.7 | 2.55 |
| 5.00 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |
| 36.9 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |

*A half-life of 75 degree-days was likewise held fixed. Estimated alongside
β it reached 600 degree-days, about six weeks, which no reported half-life
for pyraclostrobin supports; with four applications the two parameters are
only weakly distinguishable.*

### 3.2.3. Goodness of fit

Simulated and observed series are shown in Fig. R1 and the corresponding
statistics in Table R4. Over both sites the model accounted for 93.4 % of
the variance in resistant-strain frequency (CCC = 0.959, RMSE = 0.093) and
98.1 % of the variance in disease incidence (CCC = 0.990, RMSE = 0.053). The
two series were therefore reproduced simultaneously, which the earlier
structure had not achieved: incidence had previously been obtained from
standing lesion area through two empirical constants, and was overestimated
in its rate of increase.

**Table R4.** Goodness of fit of the jointly calibrated model.

| Site-year | Series | *n* | *R*² | CCC | RMSE |
|---|---|---|---|---|---|
| Suwon 2024 | resistant frequency | 5 | 0.941 | 0.962 | 0.083 |
| Suwon 2024 | disease incidence | 6 | 0.992 | 0.992 | 0.051 |
| Jeonju 2024 | resistant frequency | 5 | 0.846 | 0.899 | 0.102 |
| Jeonju 2024 | disease incidence | 5 | 0.993 | 0.985 | 0.056 |
| Pooled | resistant frequency | 10 | **0.934** | **0.959** | 0.093 |
| Pooled | disease incidence | 11 | **0.981** | **0.990** | 0.053 |

![](media/fig_joint_fit_series.png){width="6.27in" height="5.85in"}

**Fig. R1.** Observed and simulated resistant-strain frequency (left) and
disease incidence (right) against degree-days for Suwon 2024 (top) and
Jeonju 2024 (bottom). Solid lines are the simulation, open circles the
observed means with vertical bars showing one standard deviation, and
crosses the simulated value at each observation date. Both series were
fitted simultaneously.

![](media/fig_joint_fit_1to1.png){width="6.27in" height="3.29in"}

**Fig. R2.** Predicted against observed resistant-strain frequency (left)
and disease incidence (right), pooled over Suwon 2024 and Jeonju 2024. The
solid line is the 1:1 line through the origin.

The weakest of the four series was the resistant frequency at Jeonju
(*R*² = 0.846). The observed values were 0, 0.037, 0, 0.436 and 0.570: the
series returned to zero at the third sampling. Selection in a model without
mutation, migration or a fitness penalty cannot produce a decline, and with
roughly 24 isolates per sampling a sequence of no, one and no resistant
isolates is within sampling variation. The model followed the trend through
those points rather than the points themselves.

## 3.3. Evaluation against datasets not used for calibration

The calibrated parameters were applied unchanged to site-years that took no
part in the fit, each taking θ from its own first observed frequency, a
measured rather than an estimated quantity (Table R5).

**Table R5.** Performance of the calibrated model on datasets not used for
calibration.

| Site-year | Frequency *R*² / CCC | Incidence *R*² / CCC |
|---|---|---|
| Busan 2024 | 0.278 / 0.490 | 0.922 / 0.879 |
| Suwon 2025 | 0.749 / 0.674 | 0.733 / 0.353 |
| Cheongyang 2024 | 0.293 / 0.000 | 0.990 / 0.016 |
| Chuncheon 2024 | not evaluated | not evaluated |

At Busan 2024 incidence transferred well (*R*² = 0.922, CCC = 0.879) but
frequency did not (*R*² = 0.278). The observed frequency rose to 0.840 at the
third sampling and then fell to 0.467 at the fifth; as at Jeonju, the model
has no mechanism by which the resistant fraction can decrease. At Suwon 2025
both series were underestimated throughout: the 2025 epidemic was the
slowest of those recorded, and parameters fitted to 2024 ran ahead of the
observations early in the season and behind them at its end.

Cheongyang 2024 returned the combination of a high *R*² with a CCC of
essentially zero that marks a prediction of the right shape on the wrong
scale: simulated incidence reached 0.036 where the field reached 0.979. The
cause lies in the weather records rather than in the model. Leaf wetness was
recorded for 8 % of hours at Cheongyang and 5 % at Chuncheon, against 28–36 %
at every other site (Table R6). Infection risk accrues only during wet
hours, so these two stations generate almost no epidemic. Until the
discrepancy is resolved the two datasets cannot be used to evaluate the
model, and they are excluded from Table R5's interpretation. Chuncheon 2024
could not be run at all: its final reading date, 8 August 2024, falls after
its own recorded end of season, 7 August 2024, and beyond the end of its
weather record.

**Table R6.** Hours of recorded leaf wetness in each weather record.

| Site-year | Hours | Wet hours | % |
|---|---|---|---|
| Suwon 2024 | 2103 | 621 | 30 |
| Jeonju 2024 | 2869 | 806 | 28 |
| Busan 2024 | 2269 | 666 | 29 |
| Suwon 2025 | 2880 | 1047 | 36 |
| Cheongyang 2024 | 2263 | 182 | **8** |
| Chuncheon 2024 | 2245 | 118 | **5** |

---

## Notes for the rest of the manuscript

**Methods — the incidence submodel must be described.** It is new and
carries the main result. The text needs the state variable and the link:

> An eighth state variable was added to track the cumulative symptomatic
> fruit area *C*~s~, which accrues at the rate at which latent area becomes
> visible,
>
> d*C*~s~/d*t* = δ(*L*~s~ + *L*~r~) + *A*~I~*F*,
>
> the two terms being those that enter *I*~s~ and *I*~r~. *C*~s~ is therefore
> the integral of the flux of symptom appearance and does not decrease, so
> that predicted incidence, like observed incidence, cannot fall. Disease
> incidence was obtained as
>
> *I*(*t*) = 1 − exp(−(*C*~s~(*t*)/κ)^*p*^).

**Methods — data preparation.** State that on most days the 15:00 record in
the hourly weather files was stamped 00:00 of the following day (87 to 156
days per file across the nine records), that such records were restored to
their own day, and that Cheongyang and Chuncheon 2024 were excluded for the
leaf-wetness discrepancy of Table R6.

**Table 2 of the draft** must carry the values of Table R2 above. The
entries for ρ, θ and the incidence constants all change; the λ entry still
has no source and remains "arbitrary constant".

**Figs. 5–7 of the draft are superseded** by Figs. R1 and R2. The question
left open in the draft — the fit statistics for the incidence panel of the
old Fig. 7 — does not arise, since that figure is replaced.

**Section 3.3 (elasticity) and 3.4 (scenarios) of the draft** were computed
with the earlier parameter set and must be recomputed before they can be
reported alongside these results.

**Discussion.** Two findings deserve a paragraph each. First, β is
identifiable only as a lower bound: the data say that an application
suppresses the sensitive strain almost completely while the residue lasts,
not by how much per unit concentration. Second, the resistant frequency fell
at Jeonju and at Busan, which the model cannot reproduce; a fitness penalty
would let the trajectory level off but still not decline, so migration,
sampling variation, or both, is the more likely explanation.
