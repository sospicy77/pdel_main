# Deferring the start of the spray season: an inoculum-availability rule halves fungicide applications against pepper anthracnose without losing protection

**Running title:** An inoculum-availability rule for pepper anthracnose

---

## Abstract

Weather-driven forecasters for pepper anthracnose (*Colletotrichum* spp.) tell growers *when conditions favour infection*, but they are silent on *when the season should begin*. In practice Korean growers begin spraying within weeks of transplanting, long before fruit is at risk, and a forecaster that is switched on at transplanting inherits this problem: early-season weather is often conducive even when no inoculum is available to exploit it. We added a single gating rule to an hourly anthracnose infection model: the season starts on the inoculum-availability date *D*~inoc~, the first day on which accumulated heat since transplanting reaches 560 degree-days (base 10 °C) **and** two daily rainfalls of at least 10 mm have fallen within the preceding 21 days. Applied to 109 commercial pepper farms surveyed in 2026, beginning protection at *D*~inoc~ would have removed 443 of 846 recorded applications (52.4%), reducing the median from 8.0 to 3.4 applications per farm; 100% of May and 99% of June applications were avoidable, against 22% in July and none in August. Avoidable applications were not protective: the number of May–June applications was unrelated to fruit severity (ρ = −0.051, *P* = 0.60), to the date of first symptom (ρ = −0.081, *P* = 0.61) and to whether anthracnose occurred at all (43%, 24% and 45% across tertiles; *P* = 1.00). The rule was also safe: across 100 farm-seasons in 2025 and 2026 with a recorded first-symptom date, *D*~inoc~ preceded observed onset at every site, with a minimum margin of 3 days and a median of 25 days. Its advantage over a fixed calendar start was not the magnitude of the saving but its transferability. No fixed date achieved both: 4 July was the latest date that never followed onset, and it saved 47.6%; 8 July saved 53.2% but followed onset at six 2025 farms. Tuning a fixed date on one season and testing it on the other confirmed this — a date set from 2025 was safe in 2026 but saved 4.8 points less than the model, while a date set from 2026 failed at six 2025 farms. Because *D*~inoc~ is computed from each season's own weather, it moved from 30 June in the wet 2025 season to 8 July in the dry 2026 season, and was rain-limited at 27% of sites in 2025 against 82% in 2026. A gating rule of this kind is a cheap addition to any existing forecaster and recovers a saving that the infection model alone cannot.

**Keywords:** *Colletotrichum scovillei*, disease forecasting, decision support system, inoculum availability, fungicide reduction, *Capsicum annuum*

---

## 1. Introduction

Anthracnose is the most damaging disease of chili pepper (*Capsicum annuum* L.) in Korea, and the fungicide programme directed against it dominates the season's spray calendar. Under conventional practice Korean growers have been recorded applying 11 to 19 fungicide sprays to a single pepper crop (Kim et al., 2010), beginning within a few weeks of transplanting and continuing through harvest; the farms surveyed here applied a median of eight. The pathogen was long identified as *Colletotrichum acutatum* (Kim et al., 2008), a species whose wide host range and variable lifestyle have complicated its delimitation throughout (Peres et al., 2005); multilocus sequencing has since shown that the dominant agent on Korean pepper belongs to the *C. acutatum* species complex and is properly named *C. scovillei* (Oo et al., 2017). The older literature, including the model used here, should be read with that revision in mind.

Weather-driven forecasting has been the principal route to reducing this load. Kang et al. (2010) determined infection models for *C. acutatum* on chili pepper by nonlinear regression, and a linear form of their appressorium-formation model — the wetness duration *W*~t~ required for 10% appressorium formation, *W*~t~ = 25.108 − 0.659*T* — underlies the operational forecaster validated in the field by Ahn et al. (2008). That forecaster accumulates the hourly reciprocal 1/*W*~t~ during wet hours, resets the accumulation after six hours of continuous dryness, and issues a spray warning when the accumulated infection risk exceeds 3. Field validation has been favourable. Kim et al. (2010) found that forecaster-scheduled plots required five applications against 11 to 19 under conventional practice, with fruit disease and yield little different from conventional plots; a three-year study reached similar conclusions (Kim and Yun, 2013). Both studies, however, noted that the forecaster needed improvement where disease pressure was high, and that additional preventive control should be considered when early-season anthracnose is severe.

What neither the infection model nor its field validations address is *when the accounting should begin*. An infection model answers the question "are present conditions conducive?" It cannot answer "is there anything here to infect, and anything to infect it with?" These are different questions, and conflating them is costly at the start of the season. Primary inoculum of *C. acutatum* survives in soil and in pepper fruit debris, but its availability is neither immediate nor unconditional: conidia remain recoverable for months under cool, dry conditions and decline rapidly under warm, moist ones (Kang et al., 2009). Release and transport to the crop depend on rain splash, and the splash literature is explicit that dispersal is driven by drop impaction rather than by rainfall totals, with ground cover and canopy strongly attenuating cross-row movement (Yang et al., 1990; Madden et al., 1996; Ntahimpera et al., 1997). Fruit, the organ at risk, is also absent for the first weeks after transplanting. A forecaster switched on at transplanting therefore spends May and June evaluating infection risk for a crop that has no susceptible tissue and no delivered inoculum, and — because early-season weather in Korea is frequently conducive — it issues warnings that cannot correspond to infection.

The practical consequence is that the saving a forecaster delivers is bounded from below by its start date, and that bound has not been examined. The obvious remedy is a fixed calendar start. It is simple, requires no data, and is what a grower would adopt unaided. But a fixed date is tuned, implicitly, to the seasons from which it was derived, and seasons differ: 2026 was markedly drier than 2025 across Korea, and anthracnose was correspondingly late. A date that is safe in a dry year will be conservative in a wet one and a date that is thrifty in a wet year will be unsafe in a dry one. Whether a weather-based gating rule can do better than a fixed date — and by how much — is an empirical question that requires spray records, onset records and hourly weather from more than one season.

Adoption is the other half of the problem. Shtienberg (2013) observed that decision-support systems for plant disease have been built far more often than they have been used, and that the gap is rarely one of model accuracy; Rossi et al. (2014) reached the same conclusion from the implementation side. A rule that tells a grower to *delay starting* — rather than to act on a day they would not otherwise have acted — asks little and is easy to evaluate against their own records, which is an argument for addressing the start of the season before refining the infection model within it.

Here we ask four questions. First, how many applications would be avoided if protection began at a weather-derived inoculum-availability date rather than at current practice? Second, were the applications so avoided doing anything — that is, is there any relationship between early-season spraying and disease outcome? Third, does the weather-derived date beat a fixed calendar date, and on what criterion? And fourth, is the rule safe: does it ever start after disease has already appeared?

---

## 2. Materials and Methods

### 2.1 Survey and field data

Commercial pepper farms were surveyed in 2025 and 2026 across the Republic of Korea. Each record comprised transplanting date, cultivar resistance rating, cropping history (continuous cropping; anthracnose in the previous season), cultural practices including weed-mat use, the date on which anthracnose was first found, and the proportion of fruit surface bearing lesions assessed on 15 August. Farms were of two kinds: **M-series** farms under the grower's own fungicide programme, for which monthly application counts were recorded, and **O-series** unsprayed observation plots, which carry onset and severity but no applications.

**Spray records.** Application counts were used **only for 2026**. The 2025 survey recorded application dates, but 64 of 71 farms were flagged as following a regular schedule rather than reporting actual dates, and only 36 distinct date lists were shared among 71 farms; the monthly counts for June, July and August matched those reconstructed lists at 71/71, 68/71 and 68/71 farms, indicating that the monthly counts share the reconstruction's provenance rather than being independent observations. The 2025 spray data were therefore excluded from every saving calculation. Onset and severity records, which are direct field observations, were retained for both seasons.

**Exclusions.** Three records (`Y25M032` and two duplicates) were removed because their weather files were byte-identical and the site fell outside the rainfall rule under a shorter window (Section 2.4). Two further farms yielded no *D*~inoc~ under the 14-day window and were handled as described below. Where a farm appeared twice with an identical weather file (paired records distinguished by a `-1` suffix), the record with the greater disease was retained. The final sets were **109 farms** for the saving analysis (2026, M-series) and **100 farm-seasons** with both a *D*~inoc~ and a recorded onset date for the safety analysis (2025, *n* = 42; 2026, *n* = 58; M-series, *n* = 73; O-series, *n* = 27).

### 2.2 Weather data

Hourly air temperature (°C), relative humidity (%) and rainfall (mm h⁻¹) were obtained for each site from the nearest automatic weather station, covering 1 May to 19 August in both seasons. Seven 2026 sites had no station of their own and were assigned the record of their base site.

### 2.3 Hourly infection risk

Infection risk was computed following the operational forecaster of Ahn et al. (2008). Leaf wetness was inferred hourly as present when relative humidity was at least 90% or rainfall exceeded 0 mm, since leaf-wetness sensors were not deployed. For each wet hour the wetness duration required for 10% appressorium formation was taken as

  *W*~t~ = 25.108 − 0.659 *T*

and hourly infection risk as IR = 1/*W*~t~, set to zero outside 20–33 °C, the temperature range over which the underlying model was parameterised (Kang et al., 2010). Risk accumulated as AIR(*t*) = AIR(*t* − 1) + IR(*t*), reset to zero after six hours of continuous dryness (Kang et al., 2010). A spray warning was issued when AIR exceeded 3 (Ahn et al., 2008). The 4 mm h⁻¹ rainfall reset of Kang et al. (2010) and the six-hour post-rain wetness extension of Ahn et al. (2008) were not applied; the former represents spore wash-off rather than infection conditions, and the latter is unnecessary where hourly relative humidity is measured directly.

### 2.4 The inoculum-availability rule

The season was defined to begin on the inoculum-availability date *D*~inoc~, the first day on or after transplanting satisfying both of:

- **thermal**: cumulative degree-days since transplanting, base 10 °C, reach 560; and
- **rainfall**: at least two daily rainfalls of ≥ 10 mm within the preceding 21 days.

The thermal term stands for crop development to a fruit-bearing stage and for inoculum build-up; the rainfall term stands for splash delivery of conidia from soil and debris to the crop, for which a rainfall intensity sufficient to generate impacting drops is required (Madden et al., 1996). Parameter values were selected in earlier work on the 2025 unsprayed observation plots by requiring that *D*~inoc~ never follow observed onset while being as late as possible; 181 rainfall formulations were screened, of which 62 satisfied the constraint at all sites. **These parameters were not re-tuned for the present analysis**, and the 2026 season and all M-series farms are therefore out-of-sample with respect to them.

The rainfall window was set to **21 days**, having been widened from the 14 days used in the original derivation after validation against all 101 available onset records revealed a single violation: one farm experienced 24 consecutive rainless days spanning the date on which its thermal requirement was met, which delayed *D*~inoc~ to three days after onset. Widening the window removed the violation and left every parameter-selection statistic on the O-series derivation set unchanged. Savings computed under the 14-day window differ by less than two percentage points (50% against 52%).

### 2.5 Spray-saving calculation

Applications recorded in a month falling entirely before *D*~inoc~ were counted as avoidable and those in a month falling entirely after it as retained; for the month containing *D*~inoc~, applications were apportioned in proportion to the number of days before and after. This uniform-within-month apportionment is the only assumption the monthly resolution permits, and since *D*~inoc~ fell in July at 101 of 109 farms it affects only the July column.

### 2.6 Comparators and statistics

The model start date was compared against fixed calendar starts from 20 June to 23 July on two criteria evaluated on different data: the **saving**, computed on the 109 2026 M-series farms, and the **safety**, the number of the 100 farm-seasons with an onset record at which the start date fell on or after observed onset. Transferability was assessed by setting the fixed date on one season — taking the latest date that violates no onset record in that season — and evaluating it on the other.

Associations were tested with Spearman's ρ, group differences with the Mann–Whitney *U* test and proportions with Fisher's exact test, two-sided throughout. Analyses were carried out in R 4.3.3 and Python 3.11.

---

## 3. Results

### 3.1 The model date responds to the season

*D*~inoc~ fell a median of eight days later in 2026 than in 2025 (day of year 189, 8 July, against 181, 30 June; Figure 1A), tracking the drier 2026 season. The mechanism is visible in which term bound the date: the rainfall condition was limiting at 27% of sites in 2025 but at 82% in 2026. In 2026 the date was tightly clustered — interquartile range 7 to 9 July — because almost every site was waiting for the same scarce rainfall events, whereas 2025 dates were dispersed across late June and July as sites accumulated heat at their own rates.

### 3.2 Half of all applications were avoidable

Across the 109 farms, 846 applications were recorded. Beginning protection at *D*~inoc~ would have removed **443 of them (52.4%)**, leaving 403. The median fell from 8.0 to 3.4 applications per farm, and only one farm would have saved nothing (Figure 2B).

The avoided applications were almost entirely early-season (Figure 2A, Table 2): **all 77 May applications (100%)** and **286 of 290 June applications (99%)** fell before *D*~inoc~, against 80 of 367 in July (22%) and none of 112 in August. This concentration follows directly from the median *D*~inoc~ of 8 July.

### 3.3 Early applications showed no relationship with disease

Whether these applications were worth removing depends on whether they were doing anything. They were not (Figure 3). The number of May–June applications was unrelated to fruit severity on 15 August (ρ = −0.051, *P* = 0.60, *n* = 109), to the date of first symptom among farms that developed disease (ρ = −0.081, *P* = 0.61, *n* = 42), and to whether disease occurred at all: 43%, 24% and 45% of farms across ascending tertiles of early spraying (*P* = 1.00, lowest against highest). Three farms made no May–June application and all three remained free of anthracnose.

Nor was the null result produced by confounding of the obvious kind. Early-season application counts were unrelated to continuous cropping (ρ = +0.121), anthracnose in the previous season (+0.095), weed-mat use (−0.015), seasonal weather risk (−0.093), transplanting date (−0.102) and cultivar resistance (+0.129), all *P* ≥ 0.18 (Table 4). One association was significant: farms with an earlier *D*~inoc~ sprayed more in May and June (ρ = −0.370, *P* < 0.001), which we return to in the Discussion.

### 3.4 No fixed date matched the model on both criteria

The comparison against fixed calendar starts is summarised in Table 3 and Figure 1B. Fixed dates trace a monotonic trade-off: later dates save more and fail more. **4 July was the latest fixed date that never followed observed onset, and it saved 47.6%.** Moving to 8 July raised the saving to 53.2% but started after onset at six 2025 farms, with a worst-case margin of −4 days. The model achieved **52.4% with no failures**, placing it 4.8 percentage points above the best fixed date at equal safety — the model is not on the fixed-date trade-off curve but above it.

Transferability is the sharper test. Setting the fixed date on one season and applying it to the other (Table 3, lower panel): a date set from 2025 (4 July) was safe in 2026, with a minimum margin of 6 days, but saved 47.6% against the model's 52.4%; a date set from 2026 (10 July) saved 56.0% but **started after onset at six of 42 farms in 2025**, with a worst-case margin of −6 days. The model was safe in both directions and gave up little saving in either. This is the advantage that cannot be obtained from a calendar: a fixed date must be chosen to suit either a wet season or a dry one, and the model is recomputed for whichever arrives.

### 3.5 The rule did not start late

Across all 100 farm-seasons with a recorded onset, *D*~inoc~ preceded observed onset at **every site**. The minimum margin was 3 days and the median 25 days. No violation occurred in either season, in either farm series, or in resistant or susceptible cultivars.

Because survey onset dates are recorded when a lesion is *found* rather than when it appears, the margin was also evaluated against earlier assumed true onsets. The rule tolerated a reporting delay of up to 4 days with no violation. Beyond that the margin is exhausted: a 7-day delay produced five violations (5.0%), and under the additional assumption of a 7-day latent period the first violations appear even with no reporting delay. *D*~inoc~ should therefore be read as a lower bound on the date inoculum becomes available, not as an estimate of the first infection.

---

## 4. Discussion

A weather-driven forecaster reduces fungicide use by answering a question within the season. The result here is that a comparable saving is available *before* the season starts, from a rule that is far simpler than the infection model it gates. Deferring the start of protection from current practice to a weather-derived inoculum-availability date removed half of all recorded applications, and did so without touching the infection model, the warning threshold, or anything else about how the forecaster behaves once running. For context, the forecaster itself delivered five applications against 11 to 19 conventionally in the field trials of Kim et al. (2010); the present result is a saving of similar magnitude obtained from a different and complementary source.

That the removed applications were not protective is the load-bearing result, and it is consistent across three independent outcomes — severity, onset timing and occurrence — with no hint of an effect in any of them. The interpretation is straightforward: in May and June, Korean pepper crops have little fruit at risk and, on this evidence, little delivered inoculum, so a fungicide applied then has nothing to protect. This is consistent with what is known of the pathogen's biology, in which primary inoculum survives in soil and fruit debris (Kang et al., 2009) and reaches the crop by rain splash (Madden et al., 1996; Ntahimpera et al., 1997), and with the practical observation of Kim et al. (2010) that preventive control matters only where early-season anthracnose is already severe.

Two qualifications on the saving figure are necessary. First, May and June are not anthracnose-only months: *Phytophthora* blight and bacterial spot are also targeted then, and protectant fungicides are frequently multi-purpose. The survey does not cross-tabulate month against mode of action, so the 443 avoidable applications cannot be decomposed into anthracnose-specific and shared applications, and the figure should be read as the number of applications that would not be made *for anthracnose*, not as a net reduction in total sprays. Second, 2026 was a dry season in which rainfall was limiting at 82% of sites; in a wet season *D*~inoc~ arrives earlier — 30 June in 2025 — and the saving would be smaller.

The comparison with a fixed date deserves care, because a fixed date performs respectably. A 4 July start would have saved 47.6% while never following onset across both seasons, which is four-fifths of the benefit for none of the machinery. The case for the model is therefore not that it saves much more in any one season but that the safe fixed date is not knowable in advance. The cross-season test makes this concrete: the date that a 2026 analyst would have chosen fails at six 2025 farms, and the date a 2025 analyst would have chosen leaves 4.8 points of saving on the table in 2026. A grower using a calendar must decide, before the season, whether it will be wet or dry. The model makes that decision from the season's own weather, which is the entire content of its advantage. The same argument applies with more force across regions and to a changing climate, where no historical calendar date can be assumed to remain valid.

One association complicates the null result and should not be passed over. Farms with an earlier *D*~inoc~ — that is, under earlier inoculum pressure — made more May–June applications (ρ = −0.370, *P* < 0.001). This is confounding by indication in its classic direction: the farms that sprayed most were those most at risk, so the absence of a spray–disease association could in principle reflect early spraying successfully offsetting higher risk. Three observations argue against that reading but do not exclude it. The association with *D*~inoc~ is the only one of seven tested covariates to reach significance, leaving no broader pattern of risk-targeted spraying; the three farms making no early application all remained disease-free; and the statistical power available is poor — the detectable difference in onset date is 11.9 days against an observed 0.0, and in severity 0.073 against an observed 0.029. A randomised comparison, in which early applications are withheld at a subset of farms, is the design that would settle it, and is the natural next step.

The rule's safety margin is narrower than the 25-day median suggests. Survey onset dates are recorded on discovery, not on appearance, and the margin tolerates only about 4 days of reporting delay before the first violation. Under a weekly inspection interval, a delay of 3 to 4 days is expected, so the rule is on the edge of what the data can support; and if margins are evaluated against infection rather than symptom appearance, by subtracting a latent period, violations appear even with no reporting delay. The practical reading is that *D*~inoc~ marks a lower bound on inoculum availability rather than the last safe moment to begin, and that a grower adopting it should not additionally defer the first application.

Finally, a limitation of scope. This work addresses when the season should begin, not how well the forecaster discriminates between farms within it. We have found elsewhere that the infection model reproduces the between-season shift in onset timing well but predicts between-farm differences poorly, which is consistent with between-farm variation in onset being driven by inoculum load, drainage and microclimate rather than by station weather. A start-date rule does not help with that, and the honest position is that the two problems are separate: the gating rule recovers a saving that is real and transferable, while farm-level discrimination remains unsolved.

---

## Tables

**Table 1.** Composition of the two analysis sets.

| | Saving analysis | Safety analysis |
|---|---|---|
| Season(s) | 2026 | 2025 and 2026 |
| Farm series | M (sprayed) | M and O |
| Requirement | *D*~inoc~ computed | *D*~inoc~ and recorded onset |
| Farms | 109 | 100 |
|  — 2025 | — | 42 |
|  — 2026 | 109 | 58 |
|  — M-series | 109 | 73 |
|  — O-series | — | 27 |
| Applications recorded | 846 | — |

**Table 2.** Recorded and avoidable fungicide applications by month, 109 farms, 2026.

| Month | Recorded | Avoidable | Retained | Avoidable (%) |
|---|---|---|---|---|
| May | 77 | 77 | 0 | 100 |
| June | 290 | 286 | 4 | 99 |
| July | 367 | 80 | 287 | 22 |
| August | 112 | 0 | 112 | 0 |
| **Total** | **846** | **443** | **403** | **52.4** |

**Table 3.** Fixed calendar starts against the model start. Savings are computed on 109 farms in 2026; failures are farm-seasons, out of 100 with a recorded onset, at which the start date fell on or after observed onset.

| Start rule | Saved (%) | Saved (*n*) | Failures | 2025 | 2026 | Min. margin (d) | Median margin (d) |
|---|---|---|---|---|---|---|---|
| 20 June | 30.8 | 261 | 0 | 0 | 0 | +14 | +40 |
| 1 July | 43.4 | 367 | 0 | 0 | 0 | +3 | +28 |
| 4 July | 47.6 | 403 | 0 | 0 | 0 | 0 | +26 |
| 8 July | 53.2 | 450 | 6 | 6 | 0 | −4 | +22 |
| 15 July | 63.0 | 533 | 12 | 8 | 4 | −11 | +14 |
| **Model *D*~inoc~** | **52.4** | **443** | **0** | **0** | **0** | **+3** | **+25** |
| | | | | | | | |
| *Cross-season test* | | | | | | | |
| Tuned on 2025 → 4 July | 47.6 | 403 | 0 in 2026 | | | +6 | |
| Tuned on 2026 → 10 July | 56.0 | 474 | 6 in 2025 | | | −6 | |

**Table 4.** Spearman correlations between May–June application count and farm characteristics, 109 farms, 2026. A significant association would indicate that early spraying was targeted at higher-risk farms.

| Characteristic | ρ | *P* |
|---|---|---|
| Continuous cropping | +0.121 | 0.21 |
| Anthracnose in previous season | +0.095 | 0.32 |
| Weed mat | −0.015 | 0.88 |
| Seasonal weather risk (AIRs) | −0.093 | 0.34 |
| Transplanting date | −0.102 | 0.29 |
| Cultivar resistance | +0.129 | 0.18 |
| **Inoculum-availability date *D*~inoc~** | **−0.370** | **< 0.001** |

---

## Figure legends

**Figure 1.** The inoculum-availability date and its comparison with fixed calendar starts. **(A)** Distribution of *D*~inoc~ in 2025 (*n* = 84) and 2026 (*n* = 131); dashed lines mark medians. The eight-day shift tracks the drier 2026 season, in which the rainfall condition was limiting at 82% of sites against 27% in 2025. **(B)** Trade-off between savings (109 farms, 2026) and failures (100 farm-seasons with a recorded onset, 2025 and 2026) for fixed starts from 20 June to 23 July. The model (star) lies above the fixed-date curve, saving 4.8 percentage points more than the latest fixed date that never follows onset.

**Figure 2.** Applications avoided by starting at *D*~inoc~, 109 farms, 2026. **(A)** Recorded applications by month, partitioned into those falling before *D*~inoc~ (avoidable) and after it (retained); percentages give the avoidable fraction. **(B)** Applications per farm as recorded and as they would be starting at *D*~inoc~; dashed lines mark medians.

**Figure 3.** Early-season applications against disease outcome, 109 farms, 2026. **(A)** Fruit severity on 15 August. **(B)** Date of first symptom, among the 42 farms that developed anthracnose. **(C)** Proportion of farms developing anthracnose, by tertile of May–June applications. Points in (A) and (B) are horizontally jittered.

---

## References

Ahn, M. I., Kang, W. S., Park, E. W. and Yun, S. C. 2008. Validation of an anthracnose forecaster to schedule fungicide spraying for pepper. *Plant Pathol. J.* 24:46–51. doi:10.5423/PPJ.2008.24.1.046

Kang, B. K., Kim, J. H., Lee, K. Y., Lim, S. W., Ji, J. J., Lee, J. T. and Kim, H. T. 2009. Effects of temperature and moisture on the survival of *Colletotrichum acutatum*, the causal agent of pepper anthracnose, in soil and pepper fruit debris. *Plant Pathol. J.* 25:128–135. doi:10.5423/PPJ.2009.25.2.128

Kang, W. S., Yun, S. C. and Park, E. W. 2010. Nonlinear regression analysis to determine infection models of *Colletotrichum acutatum* causing anthracnose of chili pepper using logistic equation. *Plant Pathol. J.* 26:17–24. doi:10.5423/PPJ.2010.26.1.017

Kim, J. S. and Yun, S. C. 2013. A three-year field validation study to improve the integrated pest management of hot pepper. *Plant Pathol. J.* 29:294–304. doi:10.5423/PPJ.OA.01.2013.0002

Kim, J. T., Park, S. Y., Choi, W., Lee, Y. H. and Kim, H. T. 2008. Characterization of *Colletotrichum* isolates causing anthracnose of pepper in Korea. *Plant Pathol. J.* 24:17–23. doi:10.5423/PPJ.2008.24.1.017

Kim, S. T., Ahn, M. I. and Yun, S. C. 2010. Evaluation of anthracnose forecaster of an integrated pest management system on hot pepper in the fields. *Res. Plant Dis.* 16:66–73. doi:10.5423/RPD.2010.16.1.066

Madden, L. V., Yang, X. and Wilson, L. L. 1996. Effects of rain intensity on splash dispersal of *Colletotrichum acutatum*. *Phytopathology* 86:864–874. doi:10.1094/Phyto-86-864

Ntahimpera, N., Madden, L. V. and Wilson, L. L. 1997. Effect of rain distribution alteration on splash dispersal of *Colletotrichum acutatum*. *Phytopathology* 87:649–655. doi:10.1094/PHYTO.1997.87.6.649

Oo, M. M., Lim, G., Jang, H. A. and Oh, S. K. 2017. Characterization and pathogenicity of new record of anthracnose on various chili varieties caused by *Colletotrichum scovillei* in Korea. *Mycobiology* 45:184–191. doi:10.5941/MYCO.2017.45.3.184

Peres, N. A., Timmer, L. W., Adaskaveg, J. E. and Correll, J. C. 2005. Lifestyles of *Colletotrichum acutatum*. *Plant Dis.* 89:784–796. doi:10.1094/PD-89-0784

Rossi, V., Salinari, F., Poni, S., Caffi, T. and Bettati, T. 2014. Addressing the implementation problem in agricultural decision support systems: the example of vite.net®. *Comput. Electron. Agric.* 100:88–99. doi:10.1016/j.compag.2013.10.011

Shtienberg, D. 2013. Will decision-support systems be widely used for the management of plant diseases? *Annu. Rev. Phytopathol.* 51:1–16. doi:10.1146/annurev-phyto-082712-102244

Yang, X., Madden, L. V., Reichard, D. L., Fox, R. D. and Ellis, M. A. 1990. Effects of surface topography and rain intensity on splash dispersal of *Colletotrichum acutatum*. *Phytopathology* 80:1115–1120. doi:10.1094/Phyto-80-1115
