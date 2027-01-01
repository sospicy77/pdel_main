# Deferring the start of the spray season: an inoculum-availability rule halves fungicide applications against pepper anthracnose without losing protection

**Running title:** An inoculum-availability rule for pepper anthracnose

---

## Abstract

Weather-driven forecasters for pepper anthracnose (*Colletotrichum* spp.) tell growers *when conditions favour infection*, but they are silent on *when the season should begin*. Korean growers begin spraying within weeks of transplanting, long before fruit is at risk, and a forecaster switched on at transplanting inherits this problem: early-season weather is often conducive even when no inoculum is available to exploit it. We added a single gating rule to an hourly anthracnose infection model. The season starts on the inoculum-availability date *D*~inoc~, the first day on which accumulated heat since transplanting reaches 560 degree-days (base 10 °C) **and** two daily rainfalls of at least 10 mm have fallen within the preceding 14 days. The rule was derived on 18 **unsprayed** observation plots, chosen because fungicide displaces observed onset later and suppresses the inoculum a rule is meant to track; 931 candidate rules were screened, of which 258 never started after observed onset, and the adopted rule was taken from the resulting plateau. No sprayed farm and no application count entered the derivation. Applied to 179 commercial pepper farms surveyed in 2025 and 2026, beginning protection at *D*~inoc~ would have removed 737 of 1,420 recorded applications (51.9%), reducing the median from 8.0 to 3.8 applications per farm; the saving was almost identical in the two seasons (51.2% and 52.4%) despite very different weather. All 151 May applications and 471 of 483 June applications (98%) were avoidable, against 19% in July and none in August. The avoided applications were not protective: in each season independently, and pooled, the number of May–June applications was unrelated to fruit severity (pooled ρ = −0.022, *P* = 0.77), to the date of first symptom (ρ = −0.027, *P* = 0.82) and to whether anthracnose occurred at all (46%, 27% and 48% across tertiles; *P* = 0.86). The rule was also safe: across 95 farm-seasons with a recorded first-symptom date, *D*~inoc~ preceded observed onset at every site, with a minimum margin of 3 days and a median of 25 days. The rainfall term proved to be the whole of the model's value, although the derivation set could not have shown this: a thermal-only rule matched the adopted rule on the 18 plots, yet saved only 44.3% out-of-sample and moved 2 days *earlier* in the later season instead of 8 days later, because 2026 was warmer as well as drier. Deriving the rule on sprayed farms instead would have selected exactly that failing thermal-only form. Its advantage over a fixed calendar start lies in the margin it buys. The latest fixed date that never followed onset was 4 July, which saved 48.7% but with a minimum margin of zero; a calendar start giving the model's own 3-day margin saves only 44.6%, so the rule is worth **7.3 percentage points at equal safety**, rising to 11.8 points at a 7-day margin. It also transfers between seasons, which no fixed date did: a date chosen from 2026 alone started after onset at six of 42 farms in 2025. Because *D*~inoc~ is computed from each season's own weather it moved from 30 June in the wet 2025 season to 8 July in the dry 2026 season, the rainfall term being limiting at 27% of sites in 2025 against 82% in 2026. A gating rule of this kind is a cheap addition to any existing forecaster and recovers a saving that the infection model alone cannot.

**Keywords:** *Colletotrichum scovillei*, disease forecasting, decision support system, inoculum availability, fungicide reduction, *Capsicum annuum*

---

## 1. Introduction

Anthracnose is the most damaging disease of chili pepper (*Capsicum annuum* L.) in Korea, and the fungicide programme directed against it dominates the season's spray calendar. Under conventional practice Korean growers have been recorded applying 11 to 19 fungicide sprays to a single pepper crop (Kim et al., 2010), beginning within a few weeks of transplanting and continuing through harvest; the farms surveyed here applied a median of eight. The pathogen was long identified as *Colletotrichum acutatum* (Kim et al., 2008), a species whose wide host range and variable lifestyle have complicated its delimitation throughout (Peres et al., 2005); multilocus sequencing has since shown that the dominant agent on Korean pepper belongs to the *C. acutatum* species complex and is properly named *C. scovillei* (Oo et al., 2017). The older literature, including the model used here, should be read with that revision in mind.

Weather-driven forecasting has been the principal route to reducing this load. Kang et al. (2010) determined infection models for *C. acutatum* on chili pepper by nonlinear regression, and a linear form of their appressorium-formation model — the wetness duration *W*~t~ required for 10% appressorium formation, *W*~t~ = 25.108 − 0.659*T* — underlies the operational forecaster validated in the field by Ahn et al. (2008). That forecaster accumulates the hourly reciprocal 1/*W*~t~ during wet hours, resets the accumulation after six hours of continuous dryness, and issues a spray warning when the accumulated infection risk exceeds 3. Field validation has been favourable: Kim et al. (2010) found that forecaster-scheduled plots required five applications against 11 to 19 under conventional practice, with fruit disease and yield little different from conventional plots, and a three-year study reached similar conclusions (Kim and Yun, 2013). Both studies, however, noted that the forecaster needed improvement where disease pressure was high, and that additional preventive control should be considered when early-season anthracnose is severe.

What neither the infection model nor its field validations address is *when the accounting should begin*. An infection model answers the question "are present conditions conducive?" It cannot answer "is there anything here to infect, and anything to infect it with?" These are different questions, and conflating them is costly at the start of the season. Primary inoculum of *C. acutatum* survives in soil and in pepper fruit debris, but its availability is neither immediate nor unconditional: conidia remain recoverable for months under cool, dry conditions and decline rapidly under warm, moist ones (Kang et al., 2009). Release and transport to the crop depend on rain splash, and the splash literature is explicit that dispersal is driven by drop impaction rather than by rainfall totals, with ground cover and canopy strongly attenuating cross-row movement (Yang et al., 1990; Madden et al., 1996; Ntahimpera et al., 1997). Fruit, the organ at risk, is also absent for the first weeks after transplanting. A forecaster switched on at transplanting therefore spends May and June evaluating infection risk for a crop that has no susceptible tissue and no delivered inoculum, and — because early-season weather in Korea is frequently conducive — it issues warnings that cannot correspond to infection.

The practical consequence is that the saving a forecaster delivers is bounded from below by its start date, and that bound has not been examined. The obvious remedy is a fixed calendar start. It is simple, requires no data, and is what a grower would adopt unaided. But a fixed date is tuned, implicitly, to the seasons from which it was derived, and seasons differ: 2026 was markedly drier than 2025 across Korea, and anthracnose was correspondingly late. A date that is safe in a dry year will be conservative in a wet one, and a date that is thrifty in a wet year will be unsafe in a dry one. Whether a weather-based gating rule can do better than a fixed date — and by how much — is an empirical question that requires spray records, onset records and hourly weather from more than one season.

Adoption is the other half of the problem. Shtienberg (2013) observed that decision-support systems for plant disease have been built far more often than they have been used, and that the gap is rarely one of model accuracy; Rossi et al. (2014) reached the same conclusion from the implementation side. A rule that tells a grower to *delay starting* — rather than to act on a day they would not otherwise have acted — asks little and is easy to evaluate against their own records, which is an argument for addressing the start of the season before refining the infection model within it.

Here we ask five questions. First, what form should such a rule take, and on what data should it be derived? Second, how many applications would be avoided if protection began at a weather-derived inoculum-availability date rather than at current practice? Third, were the applications so avoided doing anything — that is, is there any relationship between early-season spraying and disease outcome? Fourth, does the weather-derived date beat a fixed calendar date, and on what criterion? And fifth, is the rule safe: does it ever start after disease has already appeared?

---

## 2. Materials and Methods

### 2.1 Survey and field data

Commercial pepper farms were surveyed in 2025 and 2026 across the Republic of Korea. Each record comprised transplanting date, cultivar resistance rating, cropping history (continuous cropping; anthracnose in the previous season), cultural practices including weed-mat use, monthly fungicide application counts from May to August, the date on which anthracnose was first found, and the proportion of fruit surface bearing lesions assessed on 15 August. Farms were of two kinds: **M-series** farms under the grower's own fungicide programme, and **O-series** unsprayed observation plots, which carry onset and severity but no applications.

**Why the rule was derived on unsprayed plots.** The quantity the rule must predict is the date at which inoculum first becomes available to a crop — a property of the pathogen, the weather and the field, not of the grower. On a sprayed farm the observed date of first symptom is displaced by two distinct effects of fungicide: infections that would have established are prevented, so the first lesion is seen later than it would otherwise have been; and the resulting suppression of sporulation reduces the inoculum available for subsequent cycles. Either effect biases an observed onset date later, and a rule calibrated to such dates would inherit that bias and start later than is safe on an unsprayed or poorly protected crop. Unsprayed plots carry neither bias, so the O-series was used for derivation and the M-series reserved for validation. The survey data are consistent with the concern, though with the small numbers available none of the comparisons is individually significant: among susceptible cultivars, onset was a median of 6 days later on sprayed than on unsprayed farms (day of year 212 against 205, *P* = 0.17), median severity was an order of magnitude lower (0.005 against 0.051, *P* = 0.16), and fewer sprayed farms developed disease at all (52% against 75%, *P* = 0.14). Three outcomes in two seasons all point the same way, which is the basis for the design choice rather than any one test.

**Resolution of the spray records.** Application counts were recorded by month in both seasons; neither survey recorded the dates of individual applications as a primary observation. The 2025 file additionally carries a derived day-of-year list, which was reconstructed from the monthly counts rather than collected, and which we did not use. Three checks establish the direction of derivation. Of 52 distinct monthly-count combinations, 51 map to exactly one date list, so counts determine dates; conversely 11 of 13 groups sharing a date list contain differing monthly counts, so dates do not determine counts. The reconstruction also begins on day of year 156 and contains no May entries at all, against 151 May applications in the monthly columns, confirming that it is a lossy derivative. Both seasons were therefore analysed at monthly resolution, identically.

**Exclusions.** One farm, recorded three times with byte-identical weather files, was removed in full at the investigators' instruction. Where a farm otherwise appeared more than once with an identical weather file, the record with the greater disease was retained. Two further records produced no *D*~inoc~ under the rule (Section 2.4) and are reported as such rather than imputed. The final sets are given in Table 1. They were **179 farms** for the saving analysis (2025, *n* = 71; 2026, *n* = 108; 1,420 applications) and **95 farm-seasons** with both a *D*~inoc~ and a recorded onset date for the safety analysis (2025, *n* = 42; 2026, *n* = 53; M-series, *n* = 73; O-series, *n* = 22).

### 2.2 Weather data

Hourly air temperature (°C), relative humidity (%) and rainfall (mm h⁻¹) were obtained for each site from the nearest automatic weather station, covering 1 May to 19 August in both seasons. Seven 2026 sites had no station of their own and were assigned the record of their base site.

### 2.3 Hourly infection risk

Infection risk was computed following the operational forecaster of Ahn et al. (2008). Leaf wetness was inferred hourly as present when relative humidity was at least 90% or rainfall exceeded 0 mm, since leaf-wetness sensors were not deployed. For each wet hour the wetness duration required for 10% appressorium formation was taken as

  *W*~t~ = 25.108 − 0.659 *T*

and hourly infection risk as IR = 1/*W*~t~, set to zero outside 20–33 °C, the temperature range over which the underlying model was parameterised (Kang et al., 2010). Risk accumulated as AIR(*t*) = AIR(*t* − 1) + IR(*t*), reset to zero after six hours of continuous dryness (Kang et al., 2010). A spray warning was issued when AIR exceeded 3 (Ahn et al., 2008). The 4 mm h⁻¹ rainfall reset of Kang et al. (2010) and the six-hour post-rain wetness extension of Ahn et al. (2008) were not applied; the former represents spore wash-off rather than infection conditions, and the latter is unnecessary where hourly relative humidity is measured directly.

### 2.4 The inoculum-availability rule

The season was defined to begin on the inoculum-availability date *D*~inoc~, the first day on or after transplanting satisfying both of:

- **thermal**: cumulative degree-days since transplanting, base 10 °C, reach 560; and
- **rainfall**: at least two daily rainfalls of ≥ 10 mm within the preceding 14 days.

The thermal term stands for crop development to a fruit-bearing stage and for inoculum build-up; the rainfall term stands for splash delivery of conidia from soil and debris to the crop, for which a rainfall intensity sufficient to generate impacting drops is required (Madden et al., 1996).

Parameter values were chosen on the **O-series derivation set** — the 18 unsprayed, susceptible-cultivar plots with a recorded onset date (2025, *n* = 10; 2026, *n* = 8) — by the screen reported in Section 3.1. **No sprayed farm and no application count entered the derivation**, so the 179 farms and 1,420 applications of the saving analysis are entirely out-of-sample, as are the 77 farm-seasons of the safety analysis that are not derivation plots. The 2026 O-series plots are *not* out-of-sample and are identified as such throughout. A 21-day rainfall window was examined as a sensitivity analysis only (Section 3.6).

### 2.5 Spray-saving calculation

Applications recorded in a month falling entirely before *D*~inoc~ were counted as avoidable and those in a month falling entirely after it as retained; for the month containing *D*~inoc~, applications were apportioned in proportion to the number of days before and after. This uniform-within-month apportionment is the only assumption the monthly resolution permits, and since *D*~inoc~ fell in late June or July at almost every farm it affects mainly the June and July columns.

### 2.6 Parameter screen

Candidate rules were formed from the product of 19 thermal thresholds (400 to 760 degree-days in steps of 20) and 49 rainfall formulations — every combination of a daily rainfall threshold (5, 10, 15 or 20 mm), a required number of such days (1, 2 or 3) and a window (7, 10, 14 or 21 days), plus the null formulation of no rainfall condition at all — giving 931 candidates. Each was evaluated on the derivation set on three criteria: whether it produced a date at every plot, whether *D*~inoc~ ever followed observed onset, and how late the resulting dates were. Because a rule that starts later always saves more, lateness alone would select rules that touch observed onset exactly; a minimum margin of 5 days was therefore required before lateness was considered, on the grounds that survey onset dates lag true onset (Section 3.6).

### 2.7 Comparators and statistics

The model start was compared against fixed calendar starts from 9 June to 3 August on two criteria: the **saving**, computed on the 179 farms, and the **safety margin**, the number of days by which the start date preceded observed onset across the 95 farm-seasons with an onset record. Because a rule that starts later always saves more, the two were compared *at matched safety*: for each required minimum margin, the latest fixed date meeting it was identified and its saving compared with the model's. Transferability was assessed by setting the fixed date on one season — taking the latest date that violates no onset record in that season — and evaluating it on the other.

Associations were tested with Spearman's ρ and proportions with Fisher's exact test, two-sided throughout. Analyses were carried out in R 4.3.3 and Python 3.11.

---

## 3. Results

### 3.1 Deriving the rule on unsprayed plots

No anthracnose was observed anywhere in the derivation set before day of year 185 (4 July), despite weather that the infection model scored as conducive from mid-June onward at most plots. This gap between conducive weather and observed disease is what the gating rule is meant to represent.

Of the 931 candidate rules screened (Table 2), 528 produced a date at every plot and **258 never started after observed onset**; requiring in addition a minimum margin of 5 days left 196. Within that set the attainable lateness was a broad plateau rather than a peak: the latest median start was day of year 182, and 40 distinct rules lay within three days of it. The rule adopted — **560 degree-days and two daily rainfalls of ≥ 10 mm within 14 days** — gives a median start of day of year 180.5 with a minimum margin of 6 days and a median margin of 23.5 days, ranking fourth of the 196 by lateness and lying 1.5 days behind the best. It was chosen from the plateau for interpretability, 10 mm being a rainfall intensity at which splash dispersal of *Colletotrichum* conidia is well documented (Madden et al., 1996), rather than as a unique optimum; selecting the single latest rule from 931 candidates evaluated on 18 plots would not be defensible.

**The derivation set could not, by itself, justify the rainfall term.** A thermal-only rule (580 degree-days, no rainfall condition) achieves a median start of day of year 180 with a minimum margin of 5 days — indistinguishable from the adopted rule on these 18 plots. The case for the rainfall term rests entirely on out-of-sample behaviour, which is taken up in Section 3.5.

### 3.2 The model date responds to the season

*D*~inoc~ fell a median of eight days later in 2026 than in 2025 (day of year 189, 8 July, against 181, 30 June; Figure 1A), tracking the drier 2026 season. The mechanism is visible in which term bound the date: the rainfall condition was limiting at 27% of sites in 2025 but at 82% in 2026. In 2026 the date was tightly clustered — interquartile range 6 to 9 July — because almost every site was waiting for the same scarce rainfall events, whereas 2025 dates were dispersed across late June and July as sites accumulated heat at their own rates.

### 3.3 Half of all applications were avoidable, in both seasons

Across the 179 farms, 1,420 applications were recorded. Beginning protection at *D*~inoc~ would have removed **737 of them (51.9%)**, leaving 683. The median fell from 8.0 to 3.8 applications per farm (Figure 2B).

The saving was **almost identical in the two seasons — 51.2% in 2025 and 52.4% in 2026** — even though *D*~inoc~ differed by eight days and the seasons differed sharply in rainfall. This stability is itself informative: the rule moves its start date with the season, and what it removes is the block of applications that precedes inoculum availability in either kind of year.

The avoided applications were almost entirely early-season (Figure 2A, Table 3): **all 151 May applications (100%)** and **471 of 483 June applications (98%)** fell before *D*~inoc~, against 115 of 592 in July (19%) and none of 194 in August.

### 3.4 Early applications showed no relationship with disease

Whether these applications were worth removing depends on whether they were doing anything. They were not, and the result replicates independently in each season (Figure 3).

The number of May–June applications was unrelated to fruit severity on 15 August (2025 ρ = +0.026, *P* = 0.83; 2026 ρ = −0.065, *P* = 0.51; pooled ρ = −0.022, *P* = 0.77, *n* = 179), to the date of first symptom among farms that developed disease (2025 ρ = −0.038; 2026 ρ = −0.081; pooled ρ = −0.027, *P* = 0.82, *n* = 73), and to whether disease occurred at all (pooled ρ = +0.003, *P* = 0.97; 46%, 27% and 48% of farms across ascending tertiles, *P* = 0.86 lowest against highest). Five farms made no May–June application and only one of the five developed anthracnose.

Nor was the null result produced by confounding of the obvious kind. Early-season application counts were unrelated to continuous cropping (ρ = +0.087), anthracnose in the previous season (+0.101), weed-mat use (+0.011), seasonal weather risk (−0.118), transplanting date (−0.047) and cultivar resistance (+0.079), all *P* ≥ 0.11 (Table 5). One association was significant: farms with an earlier *D*~inoc~ sprayed more in May and June (ρ = −0.207, *P* = 0.005), which we return to in the Discussion.

### 3.5 At matched safety the model always saved more than a calendar

Fixed dates trace a monotonic trade-off: later dates save more and fail more (Table 4). **4 July was the latest fixed date that never started after observed onset, and it saved 48.7%** — but its minimum margin was *zero*, meaning that at one farm it would have begun protection on the very day a lesion was found. Moving three days later, to 7 July, raised the saving to 52.7% but started after onset at six farms, all in 2025.

The model saved **51.9% with no failures and a minimum margin of 3 days** (median 25 days). The comparison that controls for this is shown in Figure 1B: for each required minimum margin, the latest fixed date meeting it, and its saving.

| Required margin | Latest fixed date | Saving | Model advantage |
|---|---|---|---|
| ≥ 0 d | 4 July | 48.7% | +3.2 points |
| ≥ 1 d | 3 July | 47.3% | +4.6 points |
| **≥ 3 d** (the model's own) | **1 July** | **44.6%** | **+7.3 points** |
| ≥ 5 d | 29 June | 42.4% | +9.5 points |
| ≥ 7 d | 27 June | 40.1% | +11.8 points |

The model lies above the fixed-date curve everywhere, and the gap widens as more margin is demanded.

**The rainfall term accounts for all of it.** The thermal-only rule that matched the adopted rule on the derivation set (Section 3.1) saves **44.3%** here at a minimum margin of 4 days, against 43.5% for the best calendar date at the same margin — an advantage of 0.8 points, which is to say none. It sits on the fixed-date curve (Figure 1B). The reason is visible in how the two rules move between seasons: the full rule starts 8 days *later* in the drier 2026 season, matching the later onset observed, whereas the thermal-only rule starts 2 days *earlier*, because 2026 was warmer and heat accumulated faster. A rule built on temperature alone therefore moves in the wrong direction, and a weather-driven start date is worth nothing over a calendar unless it carries the rainfall term.

This also shows what would have been lost by deriving the rule on sprayed farms. Repeating the screen of Section 2.6 on the 12 susceptible M-series farms with an onset date selects a **thermal-only rule** (600 degree-days, no rainfall condition) — precisely the form that fails out-of-sample. The later, fungicide-displaced onset dates of sprayed farms leave room for a purely thermal rule to start late enough to look safe, and the rainfall term, which has to earn its place against a constraint that is no longer binding, is discarded.

Transferability is the sharper test. Setting the fixed date on one season and applying it to the other: a date set from 2025 (4 July) was safe in 2026, with a minimum margin of 6 days, but saved 47.6% against the model's 52.4%; a date set from 2026 (10 July) saved 57.9% in 2025 but **started after onset at six of 42 farms**, with a worst case of 6 days late. The model was safe in both directions — no failures in either season — and gave up little saving in either. This is the advantage that cannot be obtained from a calendar: a fixed date must be chosen to suit either a wet season or a dry one, while the model is recomputed for whichever arrives.

### 3.6 Safety, reporting delay and the rainfall window

Across all 95 farm-seasons with a recorded onset, *D*~inoc~ preceded observed onset at **every site**. The minimum margin was 3 days and the median 25 days, with no violation in either season, in either farm series, or in resistant or susceptible cultivars.

Separating the 18 derivation plots from the rest leaves the conclusion intact. On the **77 farm-seasons that took no part in deriving the rule** there were no violations, a minimum margin of 3 days and a median of 28 days — marginally better than on the derivation set itself (minimum 6 days, median 24 days), which is the expected pattern when a rule is selected from a plateau rather than fitted to its calibration data. The 73 M-series farms among them, which differ from the derivation plots in being sprayed as well as in identity, gave a minimum margin of 3 days and a median of 29 days.

Because survey onset dates are recorded when a lesion is *found* rather than when it appears, margins were also evaluated against earlier assumed true onsets. The rule tolerated a reporting delay of up to 3 days with no violation; a 4-day delay produced one violation (1.1%) and a 7-day delay six (6.3%). Under a weekly inspection interval an expected delay of 3 to 4 days would place the rule at the edge of its margin, so *D*~inoc~ should be read as a lower bound on the date inoculum becomes available, not as the last safe moment to begin.

Two records, from one farm surveyed twice, produced no *D*~inoc~ at all: its qualifying rainfalls fell on days of year 123, 140, 171, 188 and 228, never two within 14 days. This is a real failure mode in dry seasons, and an operational implementation needs a default start date for it; widening the rainfall window to 21 days supplies a date for this farm, but at a cost (below).

Widening the window to 21 days was examined as a sensitivity analysis. It left safety essentially unchanged (0 violations, minimum margin 4 days) but **reduced the saving from 51.9% to 48.7%**, because it allows *D*~inoc~ to be reached earlier at many sites. It also weakened the seasonal response, the rainfall term becoming limiting at only 7% of 2025 sites instead of 27%. The 14-day window derived from the observation plots was therefore retained.

---

## 4. Discussion

A weather-driven forecaster reduces fungicide use by answering a question within the season. The result here is that a comparable saving is available *before* the season starts, from a rule far simpler than the infection model it gates. Deferring the start of protection from current practice to a weather-derived inoculum-availability date removed half of all recorded applications, and did so without touching the infection model, the warning threshold, or anything about how the forecaster behaves once running. For context, the forecaster itself delivered five applications against 11 to 19 conventionally in the field trials of Kim et al. (2010); the present result is a saving of similar magnitude from a different and complementary source.

That the removed applications were not protective is the load-bearing result, and it is the one that replicates most convincingly: three outcomes, two seasons, no hint of an effect in any combination. The interpretation is straightforward. In May and June, Korean pepper crops have little fruit at risk and, on this evidence, little delivered inoculum, so a fungicide applied then has nothing to protect. This is consistent with what is known of the pathogen's biology, in which primary inoculum survives in soil and fruit debris (Kang et al., 2009) and reaches the crop by rain splash (Madden et al., 1996; Ntahimpera et al., 1997), and with the practical observation of Kim et al. (2010) that preventive control matters mainly where early-season anthracnose is already severe.

Three features of the derivation deserve comment, because they determined whether the rule worked at all. The first is that it was derived on unsprayed plots. Fungicide displaces the quantity a start-date rule is calibrated against: it delays the first visible lesion and suppresses the sporulation that supplies later inoculum, both of which push observed onset later. A rule fitted to such dates would start later than is safe on an unprotected crop, and the data here show how concretely that matters — repeating the screen on sprayed farms selects a thermal-only rule, discarding the rainfall term because the later onset dates leave room for a purely thermal rule to look safe. The twelve susceptible sprayed farms had onset a median of six days later and severity an order of magnitude lower than the unsprayed plots, and although neither difference is individually significant at these sample sizes, the direction is consistent across three outcomes and two seasons. Unsprayed observation plots are expensive to maintain and are often the first thing cut from a survey; this result is an argument for keeping them.

The second is that the derivation set could not, on its own, have justified the rule it produced. A thermal-only rule matched the adopted rule on all 18 plots, and only the out-of-sample comparison — 44.3% against 51.9% saved, and a seasonal shift of −2 days against +8 — distinguishes them. Had we validated only on the derivation set, as a parameter-fitting exercise naturally does, we would have concluded that the rainfall term was unnecessary and adopted a rule that is worth 0.8 percentage points over a calendar. The mechanism is instructive: 2026 was both warmer and drier than 2025, so a thermal rule arrives *earlier* in the season where disease was *later*, and the two effects cancel in a way that only shows up when the rule is asked to move between seasons.

The third is that the adopted parameters are not a unique optimum. Of 931 candidates, 196 satisfied the safety constraint with a five-day margin, and 40 lay within three days of the latest attainable start. The adopted rule ranks fourth by lateness and was taken from that plateau for interpretability rather than selected as the best; choosing the single latest rule, which touches observed onset exactly at one plot, would have been an exercise in fitting 18 points with 931 candidates. The practical implication is that the rule's particular numbers should not be over-read — what is doing the work is the conjunction of a heat requirement with a splash-rainfall requirement, not 560 rather than 580 degree-days.

Two qualifications on the saving figure are necessary. First, May and June are not anthracnose-only months: *Phytophthora* blight and bacterial spot are also targeted then, and protectant fungicides are frequently multi-purpose. The survey does not cross-tabulate month against mode of action, so the 737 avoidable applications cannot be decomposed into anthracnose-specific and shared applications, and the figure should be read as the number of applications that would not be made *for anthracnose*, not as a net reduction in total sprays. Second, the analysis is at monthly resolution, since neither survey recorded application dates; the within-month apportionment is an assumption, though one that affects only the month containing *D*~inoc~.

The comparison with a fixed date deserves care, because a fixed date performs respectably — 4 July would have saved 48.7% while never following onset. The case for the model is not that it saves much more at face value but that it does so with a margin. The 4 July rule achieves its record by arriving, at one farm, exactly as disease was found; buy a three-day margin from the calendar and the saving falls to 44.6%. Since survey onset is recorded on discovery and therefore lags true onset by some days, a zero-margin rule is not in fact safe, and the margin is the quantity that matters. The cross-season test makes the same point from another direction: the date a 2026 analyst would have chosen fails at six 2025 farms. A grower using a calendar must decide, before the season, whether it will be wet or dry; the model makes that decision from the season's own weather. The argument applies with more force across regions and under a changing climate, where no historical calendar date can be assumed to remain valid.

One association complicates the null result and should not be passed over. Farms with an earlier *D*~inoc~ — that is, under earlier inoculum pressure — made more May–June applications (ρ = −0.207, *P* = 0.005). This is confounding by indication in its classic direction: the farms that sprayed most were those most at risk, so the absence of a spray–disease association could in principle reflect early spraying successfully offsetting higher risk. Three observations argue against that reading without excluding it. The association with *D*~inoc~ is the only one of seven covariates to reach significance, leaving no broader pattern of risk-targeted spraying; four of the five farms making no early application remained disease-free; and the available power is poor, the detectable differences being an order of magnitude larger than those observed. A randomised comparison, in which early applications are withheld at a subset of farms, is the design that would settle it and is the natural next step.

A limitation of the derivation that remains is its size. Eighteen plots is a small basis for a rule applied to 179 farms, and the seasonal contrast rests on two years. The rule's transferability is supported by the fact that it was not re-tuned and that the validation farms are disjoint from the derivation plots, but a third season — particularly one wetter than 2025 or drier than 2026 — would test the rainfall term where it matters most.

Two operational limitations follow from the results. The rainfall condition can fail to be met at all in a dry season, as it did at one farm here, so an implementation needs a default start date; widening the window is the obvious fix but costs three percentage points of saving and blunts the seasonal response that is the rule's main advantage. And the margin is thin relative to plausible reporting delay, so growers should treat *D*~inoc~ as the earliest defensible start rather than deferring further.

Finally, a limitation of scope. This work addresses when the season should begin, not how well the forecaster discriminates between farms within it. We have found elsewhere that the infection model reproduces the between-season shift in onset timing well but predicts between-farm differences poorly, which is consistent with between-farm variation in onset being driven by inoculum load, drainage and microclimate rather than by station weather. A start-date rule does not help with that, and the honest position is that the two problems are separate: the gating rule recovers a saving that is real, replicated and transferable, while farm-level discrimination remains unsolved.

---

## Tables

**Table 1.** Composition of the three analysis sets. The saving analysis shares no farm with the derivation set.

| | Derivation | Saving analysis | Safety analysis |
|---|---|---|---|
| Purpose | choose the rule's parameters | count avoidable applications | check the rule never starts late |
| Requirement | unsprayed, susceptible, onset recorded | *D*~inoc~ and application counts | *D*~inoc~ and recorded onset |
| Farm series | O (unsprayed) | M (sprayed) | M and O |
| Farms | 18 | 179 | 95 |
|  — 2025 | 10 | 71 | 42 |
|  — 2026 | 8 | 108 | 53 |
|  — M-series | — | 179 | 73 |
|  — O-series | 18 | — | 22 |
| Applications recorded | — | 1,420 | — |
| Overlap with derivation | — | **none** | 18 of 95 |

**Table 2.** Parameter screen on the 18-plot derivation set. Candidates are the product of 19 thermal thresholds and 49 rainfall formulations. "Margin" is the number of days by which *D*~inoc~ precedes observed onset.

| Stage | Candidates remaining |
|---|---|
| All combinations screened | 931 |
| Produced a date at every plot | 528 |
| Never started after observed onset | 258 |
| Minimum margin ≥ 5 days | 196 |
| Within 3 days of the latest median start | 40 |

| Rule | Median start (DOY) | Min. margin (d) | Median margin (d) | Saving out-of-sample (%) | Season shift (d) |
|---|---|---|---|---|---|
| Latest with margin ≥ 5 d (580 DD, 10 mm ×2 / 21 d) | 182 | 5 | — | 49.4 | +5 |
| **Adopted (560 DD, 10 mm ×2 / 14 d)** | **180.5** | **6** | **23.5** | **51.9** | **+8** |
| Best thermal-only (580 DD, no rainfall term) | 180 | 5 | — | 44.3 | **−2** |

**Table 3.** Recorded and avoidable fungicide applications by month, 179 farms, 2025 and 2026 pooled.

| Month | Recorded | Avoidable | Retained | Avoidable (%) |
|---|---|---|---|---|
| May | 151 | 151 | 0 | 100 |
| June | 483 | 471 | 12 | 98 |
| July | 592 | 115 | 477 | 19 |
| August | 194 | 0 | 194 | 0 |
| **Total** | **1,420** | **737** | **683** | **51.9** |

**Table 4.** Fixed calendar starts against the model start. Savings are computed on 179 farms; failures are farm-seasons, out of 95 with a recorded onset, at which the start date fell on or after observed onset.

| Start rule | Saved (%) | Failures | 2025 | 2026 | Min. margin (d) | Median margin (d) |
|---|---|---|---|---|---|---|
| 20 June | 32.2 | 0 | 0 | 0 | +14 | — |
| 27 June | 40.1 | 0 | 0 | 0 | +7 | — |
| 1 July | 44.6 | 0 | 0 | 0 | +3 | — |
| 4 July | 48.7 | 0 | 0 | 0 | 0 | — |
| 7 July | 52.7 | 6 | 6 | 0 | −3 | — |
| 15 July | 63.5 | 12 | 8 | 4 | −11 | — |
| **Model *D*~inoc~** | **51.9** | **0** | **0** | **0** | **+3** | **+25** |
| | | | | | | |
| *Cross-season test* | | | | | | |
| Tuned on 2025 → 4 July, tested on 2026 | 47.6 | 0 of 53 | | | +6 | |
| Model, 2026 | 52.4 | 0 of 53 | | | +3 | |
| Tuned on 2026 → 10 July, tested on 2025 | 57.9 | **6 of 42** | | | **−6** | |
| Model, 2025 | 51.2 | 0 of 42 | | | +6 | |

**Table 5.** Spearman correlations between May–June application count and farm characteristics, 179 farms. A significant association would indicate that early spraying was targeted at higher-risk farms.

| Characteristic | ρ | *P* |
|---|---|---|
| Continuous cropping | +0.087 | 0.25 |
| Anthracnose in previous season | +0.101 | 0.18 |
| Weed mat | +0.011 | 0.88 |
| Seasonal weather risk (AIRs) | −0.118 | 0.12 |
| Transplanting date | −0.047 | 0.53 |
| Cultivar resistance | +0.079 | 0.29 |
| **Inoculum-availability date *D*~inoc~** | **−0.207** | **0.005** |

---

## Figure legends

**Figure 1.** The inoculum-availability date and its comparison with fixed calendar starts. **(A)** Distribution of *D*~inoc~ in 2025 (*n* = 84) and 2026 (*n* = 124); dashed lines mark medians. The eight-day shift tracks the drier 2026 season, in which the rainfall condition was limiting at 82% of sites against 27% in 2025. **(B)** Applications saved against the minimum safety margin required, for the latest fixed calendar date meeting each requirement (grey line), for the full rule (star) and for the best thermal-only rule, which matches the full rule on the derivation set (diamond). The full rule lies above the fixed-date curve at every margin, the gap being 7.3 percentage points at its own margin of three days; the thermal-only rule lies on the curve.

**Figure 2.** Applications avoided by starting at *D*~inoc~, 179 farms, 2025 and 2026 pooled. **(A)** Recorded applications by month, partitioned into those falling before *D*~inoc~ (avoidable) and on or after it (retained); percentages give the avoidable fraction. **(B)** Applications per farm as recorded and as they would be starting at *D*~inoc~; dashed lines mark medians.

**Figure 3.** Early-season applications against disease outcome, 179 farms, with seasons distinguished. **(A)** Fruit severity on 15 August. **(B)** Date of first symptom, among the 73 farms that developed anthracnose. **(C)** Proportion of farms developing anthracnose, by tertile of May–June applications. Points in (A) and (B) are horizontally jittered.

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
