**Development and application of a fungicide resistance model for the pepper anthracnose pathogen, *Colletotrichum scovillei***

Jeong-Hyeon Byeon^1^, Kwang-Hyung Kim^1,2^\*

^1^ Department of Agricultural Biotechnology, Seoul National University, Seoul, Republic of Korea

^2^ Research Institute of Agriculture and Life Sciences, Seoul National University, Seoul, Republic of Korea

\* Corresponding author: Kwang-Hyung Kim

Phone: +82-2-880-4672; E-mail: [CORRESPONDING AUTHOR E-MAIL — fill in locally before submission]

**Abbreviations:** AIR, accumulated infection risk; CCC, concordance correlation coefficient; DMI, demethylation inhibitor; IR, infection risk; MBC, methyl benzimidazole carbamate; MOA, mode of action; ODE, ordinary differential equation; QoI, quinone outside inhibitor.

**Highlights**

- A fungicide resistance model was built for a fruit-infecting pathogen for the first time.
- Resistant-strain frequency and disease incidence were fitted to field data simultaneously.
- Incidence follows the cumulative symptomatic fruit area, not the standing lesion area.
- Pooled *R*² was 0.93 for resistant-strain frequency and 0.98 for disease incidence.
- Resistance answered to fungicide efficacy, disease to transmission, in the elasticities.
- Where resistance was already common, no dose or spray number lowered final incidence.

**Abstract**

Fungicide resistance lowers crop productivity and imposes economic losses on growers, so strategies are needed to sustain both the useful life of fungicides and crop production. Mathematical models of selection for resistance offer an indirect means of assessing whether a given strategy is sound. Here we developed a model, fitted to field data, to predict the frequency of fungicide-resistant strains of *Colletotrichum scovillei*, the causal agent of pepper anthracnose. The model comprises fruit growth, infection, fungicide dynamics and disease incidence modules, which account for the weather-driven development of pepper fruit, the infection mechanism of the pathogen and the effect of fungicide applications. Incidence was derived from the cumulative symptomatic fruit area rather than from the standing lesion area, so that predicted incidence, like observed incidence, cannot fall. With the quinone outside inhibitor fungicide pyraclostrobin as a case study, and calibrated simultaneously against the frequency of resistant isolates and the incidence of anthracnose in two fields in 2024, the model accounted for 93 % of the variance in frequency (concordance correlation coefficient, CCC = 0.959) and 98 % of that in incidence (CCC = 0.990). Applied unchanged to two seasons held back from calibration, it accounted for 97 % of the variance in both series (CCC = 0.960 and 0.967). The shape parameter of the dose–response curve was not identifiable from seasons sprayed through the middle of the epidemic, in which a label-rate application suppresses the sensitive strain almost completely, but was identified by a season sprayed over its final third, which supports the value adopted.

**Keywords:** Fungicide resistance modelling; *Colletotrichum scovillei*; QoI fungicide; pepper anthracnose; process-based model; integrated pest management

# 1. Introduction

Anthracnose of pepper, caused by *Colletotrichum* spp., is a fungal disease that causes substantial yield losses in pepper (*Capsicum annuum*), a major economic crop. The disease is spread primarily by rain and wind and, without proper management, can cause severe damage. Although efforts have been made to reduce disease pressure through cultural practices such as crop rotation, soil tillage and drip irrigation (Wharton and Diéguez-Uribeondo, 2004; Agrios, 2005), chemical control with fungicides remains the principal management method. Several fungicides are commonly used against pepper anthracnose, including strobilurins such as pyraclostrobin, azoxystrobin and trifloxystrobin; benzimidazoles such as carbendazim and benomyl; dithiocarbamates such as mancozeb and propineb; and other active ingredients including fluazinam, fludioxonil and iprodione (Harp et al., 2014; Gao et al., 2020). In Korea, isolates from diseased chili fruit have been identified as *C. scovillei*, a member of the *C. acutatum* species complex, in the first record of this species on pepper in the country, and all 40 chili cultivars tested proved susceptible to it (Oo et al., 2017). Because *C. scovillei* belongs to this complex, earlier Korean reports of fungicide resistance in '*C. acutatum*' may in part concern the same species.

The development of fungicide resistance makes disease control increasingly difficult. Resistant strains of *Colletotrichum* spp. have been reported against fungicides belonging to the methyl benzimidazole carbamates (MBCs), quinone outside inhibitors (QoIs) and demethylation inhibitors (DMIs) (Cortaga et al., 2023). In Korea, resistance to pyraclostrobin was reported as early as 2015 (Kim et al., 2019). Although fungicide resistance continues to emerge, the discovery of new active ingredients is becoming progressively more difficult (Russell, 2005).

The goal of fungicide resistance management is to prolong the effective life of fungicides by delaying the emergence of resistant strains within, or their invasion into, populations of sensitive pathogens (Hobbelen et al., 2011). The rate at which resistant strains invade a sensitive population is governed by their fitness relative to that of the sensitive strains. Fungicide application reduces the fitness of sensitive strains but not that of resistant ones, and the resulting fitness differential drives the resistant strains towards dominance. Minimising this differential, rather than the absolute fitness of either population, is therefore the key objective of resistance management (Milgroom et al., 1989).

Fungicide resistance management strategies include the rotation and mixture of fungicides, limiting the number of applications, using appropriate doses, accounting for environmental factors, monitoring resistance, and adhering to resistance management guidelines (Brent and Hollomon, 2007; van den Bosch et al., 2011, 2014; Taylor and Cunniffe, 2023a; Ceresini et al., 2024). Testing these strategies in combination with field-level factors one by one requires considerable resources and time, and each case becomes an individual study. Mathematical models can help to overcome these limitations and allow general trends to be identified. Although many fungicide resistance models have been developed (van den Bosch and Gilligan, 2008; Taylor and Cunniffe, 2023b), to our knowledge only the model of Hobbelen et al. (2011) has been tested against field data.

Hobbelen et al. (2011) developed and validated a mathematical model predicting selection for fungicide resistance in pathogens infecting the leaves of cereal crops. The experiment was designed using spring barley as the host, powdery mildew as the target pathogen, and azoxystrobin as the applied fungicide, and the model performed well. In that model, selection for resistance was simulated by estimating the proportions of resistant and sensitive strains from the lesion areas generated by each strain.

In the present study, we adopted the model of Hobbelen et al. (2011) — to our knowledge the only fungicide resistance model that has been tested in the field — to conduct resistance modelling for pepper anthracnose. Because powdery mildew and pepper anthracnose differ in the plant part affected, the infection and transmission mechanisms of the pathogen, disease progression, the environmental conditions conducive to outbreaks, and the timing of fungicide applications, the original model had to be modified accordingly. Unlike powdery mildew, which is transmitted by wind and whose spore germination is inhibited under high moisture, pepper anthracnose is spread by rain and shows higher germination under moist conditions. The transmission rate — the probability that conidia reach plant tissue and cause infection — was therefore estimated using an existing model that predicts the infection risk of pepper anthracnose. While both models consider host growth and pathogen disease progression over time, tissue senescence was not considered here because the fruit is the harvested organ.

All field-validated work to date, however, concerns foliar pathogens, for which the host tissue available for infection is the photosynthetic canopy and yield loss must be inferred indirectly from the loss of that canopy. No fungicide resistance model has been parameterised and validated for a pathogen infecting the harvested fruit itself, where disease incidence can be observed directly.

The objective of this study was to develop a mathematical model predicting the proportion of fungicide-resistant strains within pathogen populations on pepper fruit, and to evaluate at the same time whether the model reproduces disease incidence, which is required if it is to inform integrated pest management. The model incorporates the seasonal patterns of host growth and of the pathogen life cycle, and was built and tested using independent datasets obtained from fungicide treatment programmes in the field.

# 2. Materials and methods

## 2.1. Datasets for model testing

To test the model, the development of resistance in *C. scovillei*, the causal agent of pepper anthracnose, was investigated in *C. annuum* fruit treated with the QoI fungicide pyraclostrobin. To facilitate infection, the anthracnose-susceptible cultivar 'Colorking' was used. Field experiments were conducted in Jeonju and Busan in 2023, and in Suwon and Jeonju in 2024. At each site, the fungicide Cabrio (Korea Samgong Co., Ltd.) was applied at the manufacturer's recommended concentration of 57 ppm, four times at seven-day intervals.

The G143A mutation in the cytochrome *b* gene, a substitution of glycine by alanine at codon 143, is associated with QoI resistance in *C. scovillei* (Fraaije et al., 2002; Bäumler et al., 2003). The frequency of G143A-resistant isolates was assessed five times using allele-specific PCR. Fungicide applications were carried out immediately after the first to fourth samplings, allowing a selection period of approximately seven days between assessments.

Disease incidence was recorded in the field as the proportion of diseased fruits, at six readings at Suwon and five at Jeonju in 2024. The Suwon and Jeonju datasets of 2024 are the only ones carrying both observation series with a complete record of application dates, and the model was calibrated on them. Datasets from Busan in 2024 and Suwon in 2025 were held back and used to evaluate the calibrated model.

Two corrections were made to the field records before any of them were used. At Busan in 2024 the five resistant-strain frequencies had been entered out of order, and were restored to the sequence of the raw assay sheets. At Suwon in 2025 the incidence readings had each been carried one assessment date too early, and two of the three blocks were withdrawn after an error in their assessment came to light, so that the 2025 series rest on a single block; the between-block standard deviations of that season lapse with them.

Two further 2024 datasets, from Cheongyang and Chuncheon, were excluded because their leaf wetness sensors were found to be faulty. Each read wet in 8 % and 5 % of hours against 28–36 % at every other site, in 58 % and 55 % of raining hours against 84–99 % elsewhere, and in 6 % of night hours against 47–65 % elsewhere; the absence of dew in records from seasons of 771 and 717 mm of rain identified the fault, and the wetness column was withdrawn from both. The records of both were then replaced by those of a nearby station, temperature and rain as well as humidity, and leaf wetness was estimated from them as relative humidity of at least 90 % or measurable rain, the rule whose hour-by-hour agreement with the seven sound sensors is highest (0.877, 0.832 at its worst site). Estimated wetness did not make either site-year usable (Section 3.3), and the Chuncheon record also ends before its own final reading date. The hourly weather records required one correction before use: on 87 to 156 days per file, across all nine files, the 15:00 observation carried a timestamp of 00:00 on the following day, which removed an afternoon hour and duplicated a midnight hour. Such records were restored to their own day before degree-days and wet hours were accumulated.

## 2.2. Model structure

All state variables are expressed as fruit surface area (cm²) on a degree-day scale. A degree-day scale was used to integrate the effect of temperature on the development of both the pepper plant and *C. scovillei*. The number of degree-days required to complete a developmental stage, *t*~stage~, was calculated as:

$$t_{stage} = l\left( T_{av} - T_{threshold} \right)\#(1)$$

where *l* is the duration of the developmental stage, *T*~av~ is the mean temperature, and *T*~threshold~ is the minimum temperature required for pepper growth (taken as approximately 11 °C for all developmental stages). The variable *t* denotes the degree-days accumulated since the start of the simulation.

### 2.2.1. Fruit growth module

The model accounts for the seasonal growth of host fruit tissue available for the development of pepper anthracnose. It describes the surface area of the pepper fruit to which fungicide is applied and from which sampling was carried out. The total fruit area (*A*) was assumed to follow a logistic growth curve fitted to field observations:

$$\frac{dA}{dt} = A_{\max}bc\frac{e^{- ct}}{\left( 1 + {be}^{- ct} \right)^{2}}\#(2)$$

where *b* is a scaling factor determining the relationship between the initial and the maximum surface area, and *c* is the growth rate of the pepper fruit surface area. The total fruit surface area is assumed to be unaffected by disease and comprises the sum of healthy, latent, infectious and dead tissue areas.

### 2.2.2. Infection module

The development of the healthy fruit area (*H*) is not affected by senescence while the fruit is growing, and is equal to the total fruit area in the absence of disease:

$$\frac{dA}{dt} = \frac{dH}{dt}\#(3)$$

The *C. scovillei* population consists of two strain types: strains sensitive to pyraclostrobin, and strains resistant to the fungicide because of the G143A point mutation in the cytochrome *b* gene. The infection efficiency of sensitive strains is reduced by pyraclostrobin treatment, whereas resistant strains are unaffected owing to the qualitative nature of the mutation. The pathogen life cycle is divided into a latent stage (*L*) and a subsequent infectious stage (*I*). Lesions in the latent period appear as green, sunken spots that do not produce spores. The duration of the latent stage is 1/δ and that of the infectious stage is 1/μ. The subscripts s and r distinguish sensitive and resistant strains, respectively. In this study, artificial inoculation was performed with an initial resistant strain frequency of 1 % among all lesions.

### 2.2.3. Fungicide dynamics module

The decay of pyraclostrobin concentration over time is described by a decay rate (υ):

$$\frac{dC}{dt} = - \upsilon C\#(4)$$

Pyraclostrobin reduces the infection efficiency of sensitive *C. scovillei* strains. The effect of the fungicide on infection efficiency was incorporated as a reduction factor of the form (1 − α(*C*)), where α(*C*) is the proportional decrease in infection efficiency at pyraclostrobin concentration *C*. This relationship is described by the asymptotic function:

$$\alpha = 1 - \alpha_{\max}\left( 1 - e^{- \beta C} \right)\#(5)$$

in which α~max~ is the maximum proportional reduction in infection efficiency and β determines the curvature of the dose–response curve.

### 2.2.4. Ordinary differential equation model

An ordinary differential equation (ODE) model for foliar fungal diseases of cereal crops was developed and tested by Hobbelen et al. (2011). That model was adapted here to describe selection for fungicide resistance in *C. scovillei* populations on pepper fruit in response to fungicide treatment. As noted by Hobbelen et al. (2011), the development of resistance in plant–pathogen systems is not highly specific to individual crops or pathogens. The definitions and dimensions of the state variables and parameters used in the model are summarised in Tables 1 and 2.

The transmission rate, defined as the rate at which infectious lesion area generates new infections, is determined by the product of three components: (i) the sporulation rate per unit area of infectious lesion, (ii) the probability that a spore lands on a healthy fruit surface, and (iii) the infection efficiency of the spore. Components (i) and (iii) are combined into the compound parameter ρ. Component (ii) is accounted for by multiplying ρ by the ratio of healthy area to total fruit area, which allows the model to reflect the influence of healthy tissue availability on the growth of both sensitive and resistant strains. This formulation describes the development of healthy area in the presence of disease, and the development of the latent and infectious areas of the sensitive and resistant strains, through the following equations:

$$\frac{dH}{dt} = A_{\max}bc\frac{e^{- ct}}{\left( 1 + {be}^{- ct} \right)^{2}} - \alpha\rho I_{s}\left( \frac{H}{A} \right) - \rho I_{r}\left( \frac{H}{A} \right)\#(6)$$

$$\frac{dL_{s}}{dt} = \alpha\rho I_{s}\left( \frac{H}{A} \right) + \alpha\rho(1 - \theta)F\left( \frac{H}{A} \right) - \left( \frac{1}{t_{L}} \right)L_{s}\#(7)$$

$$\frac{dI_{s}}{dt} = \left( \frac{1}{t_{L}} \right)L_{s} + A_{I}(1 - \theta)F - \left( \frac{1}{t_{I}} \right)I_{s}\#(8)$$

$$\frac{dL_{r}}{dt} = \rho I_{r}\left( \frac{H}{A} \right) + \rho\theta F\left( \frac{H}{A} \right) - \left( \frac{1}{t_{L}} \right)L_{r}\#(9)$$

$$\frac{dI_{r}}{dt} = \left( \frac{1}{t_{L}} \right)L_{r} + A_{I}\theta F - \left( \frac{1}{t_{I}} \right)I_{r}\#(10)$$

$$\frac{dD}{dt} = \left( \frac{1}{t_{I}} \right)I_{s} + \left( \frac{1}{t_{I}} \right)I_{r}\#(11)$$

These describe, in order, the healthy area, the latent area of the sensitive strain, the infectious area of the sensitive strain, the latent area of the resistant strain, the infectious area of the resistant strain, and the dead area. Here *A*~I~ denotes the area of artificially inoculated lesions and θ the initial proportion of resistant strains at inoculation.

### 2.2.5. Disease incidence module

Equations (6)–(11) describe standing areas: area leaves *I*~s~ and *I*~r~ for *D* once the infectious period has elapsed. Any quantity built from the standing lesion area can therefore fall, whereas observed incidence cannot, a fruit once scored as diseased remaining so for the rest of the season. An additional state variable, the cumulative symptomatic fruit area *C*~s~, was therefore introduced. It accrues at the rate at which latent area becomes visible:

$$\frac{dC_{s}}{dt} = \left( \frac{1}{t_{L}} \right)\left( L_{s} + L_{r} \right) + A_{I}F\#(12)$$

The two terms are those that enter *I*~s~ and *I*~r~ in Eqns (8) and (10), so *C*~s~ is the integral of the flux of symptom appearance, nothing is counted twice, and the latent period supplies the lag between infection and the appearance of a scorable lesion.

Disease incidence, the proportion of fruits bearing at least one lesion, was obtained from *C*~s~ by assuming that lesions fall over the fruits of a plant independently of one another. The proportion of fruits with at least one lesion is then the complement of the zero term of a Poisson distribution, which generalises to

$$I(t) = 1 - e^{- \left( C_{s}(t)/\kappa \right)^{p}}\#(13)$$

where κ (cm² plant^−1^) is the cumulative symptomatic area at which 1 − 1/e = 63 % of the fruits carry a lesion, an interpretation that holds for any *p* because *C*~s~ = κ returns 1 − 1/e whatever the exponent. Setting *p* = 1 recovers the Poisson form; *p* > 1 describes lesions that, while still few, fall preferentially on fruits already bearing one, so that early lesion area buys less incidence than independent placement would. Both forms were fitted and compared (Section 3.2.1). Because *C*~s~ only increases, predicted incidence only increases, and it saturates at 1 without further constraint.

**Table 1.** Definitions and dimensions of the state variables in the model of pyraclostrobin resistance in *Colletotrichum scovillei* derived in this paper.

| State variable | Definition | Dimension |
|---|---|---|
| *A* | Total fruit area^a^ | cm² |
| *H* | Healthy fruit area | cm² |
| *L*~s~ | Fruit area occupied by latent lesions of the sensitive pathogen strain | cm² |
| *I*~s~ | Fruit area occupied by infectious lesions of the sensitive pathogen strain | cm² |
| *L*~r~ | Fruit area occupied by latent lesions of the resistant pathogen strain | cm² |
| *I*~r~ | Fruit area occupied by infectious lesions of the resistant pathogen strain | cm² |
| *D* | Dead fruit area | cm² |
| *C*~s~ | Cumulative symptomatic fruit area, from which disease incidence is derived | cm² |
| *F* | Area of initial fruit occupied by infectious lesions of both the sensitive and the resistant pathogen strain | cm² |
| *C* | Pyraclostrobin concentration | µg mL^−1^ |

^a^ Throughout the table, 'fruit area' represents the surface area of chili pepper (*Capsicum annuum*) fruit.

**Table 2.** Definitions, values and dimensions of the parameters in the fungicide resistance model derived in this paper.

| Parameter | Definition | Value | Dimension | Reference^d^ |
|---|---|---|---|---|
| **Host — chili pepper** | | | | |
| *A*~max~ | Maximum fruit area | 1723 | cm² | 1 |
| *b* | Scaling factor determining the relationship between the initial and the maximum surface area | 1074 | cm^−2^ | 1 |
| *c* | Growth rate of pepper fruit area | 0.0129 | *t*^−1 a^ | 1 |
| **Disease — pepper anthracnose** | | | | |
| *F*~0~ | Initial area of infectious lesions on artificially inoculated pepper fruit | 1 | cm² | 1 |
| *A*~I~ | Artificially inoculated lesion area per plant | Variable, see text | cm² plant^−1^ | 1 |
| λ | Rate of decrease of the area of infectious lesions on artificially inoculated pepper fruit | 0.7 | *t*^−1^ | 2 |
| θ | Initial ratio of the resistant anthracnose strain | 0.156 (Suwon 2024); 0.0489 (Jeonju 2024) | ^b^ | 6 |
| ρ | Transmission rate^c^ | Variable, see text | *t*^−1^ | 4 |
| ρ~base~ | Scale of the transmission rate | 0.1435 | *t*^−1^ | 6 |
| *Th*~up~ | Upper threshold of the accumulated infection risk | 2.4 | ^b^ | 1 |
| *Th*~dwn~ | Down threshold of the accumulated infection risk | 0.8 | ^b^ | 1 |
| *k* | Steepness of the logistic normalisation of the accumulated infection risk | 1.2 | ^b^ | 1 |
| 1/δ | Length of the latent stage | 110 | *t* | 1 |
| 1/μ | Length of the infectious stage | 294 | *t* | 1 |
| **Disease incidence** | | | | |
| κ | Cumulative symptomatic area at which 63 % of fruits bear a lesion | 44.81 | cm² plant^−1^ | 6 |
| *p* | Exponent of the incidence relationship | 2.443 | ^b^ | 6 |
| **Fungicide — pyraclostrobin** | | | | |
| τ~0.5~ | Half-life of pyraclostrobin | 75 | *t* | 5 |
| ν | Decay rate of pyraclostrobin | Variable, see text | *t*^−1^ | 5 |
| α | Proportional reduction of infection efficiency by pyraclostrobin | Eqn (5) in text | – | 3 |
| α~max~ | Maximum proportional reduction of infection efficiency by pyraclostrobin | 1 | – | 3 |
| β | Shape parameter of the dose–response curve | 0.11^e^ | mL µg^−1^ | 1 |

^a^ '*t*' represents degree-days.
^b^ Dimensionless.
^c^ A compound parameter that is the product of the sporulation rate per unit area of infectious lesion, the probability that a spore lands on fruit, and the infection efficiency of the spore.
^d^ Reference 1 = this study, unpublished data; 2 = arbitrary constant; 3 = Hobbelen et al. (2011); 4 = Ahn et al. (2008); 5 = Gao et al. (2019); 6 = estimated by joint calibration in this study (Section 2.3.5).
^e^ Held fixed rather than estimated; the data identify β only as a lower bound (Section 3.2.2, Table 4).

## 2.3. Parameter estimation

The upper threshold (*Th*~up~), down threshold (*Th*~dwn~) and baserho (ρ~base~) parameters that determine the transmission rate were estimated from a dataset independent of that used for model testing. All other parameters were either measured under laboratory conditions or obtained from the literature.

### 2.3.1. Growth of the chili pepper fruit surface

To simulate the increase in pepper fruit surface area, the length (*l*) and width (*w*) of pepper fruits longer than 3 cm were measured once a week at four field sites (Suwon, Jeonju, Busan and Chuncheon) during the 2023 growing season. The measurements were converted to fruit surface area (*s*) using Eqn (14), and the surface areas of all fruits on a single plant were summed. The resulting total fruit surface area per plant was fitted to a logistic growth curve to estimate the growth parameters.

$$s = \frac{\pi}{2}w\sqrt{\frac{1}{4}w^{2} + l^{2}}\#(14)$$

In the field, pepper fruit infected with anthracnose eventually dries out and drops to the ground, so that the growth of total fruit surface area declines as the number of infected fruits increases. This effect was not incorporated into the growth curve, which was allowed to approach *A*~max~; instead, infectious area that had passed through the infectious period was converted to dead area. In all simulations, an initial value of 1 cm² was used for both the total fruit area (*A*) and the healthy fruit area (*H*). The growth of pepper fruit surface area in the absence of anthracnose is shown in Fig. 2a.

### 2.3.2. Infection risk of the pepper anthracnose pathogen

The inoculated lesion area per plant (*A*~I~) was obtained by dividing the total surface area of artificially inoculated lesions, 161.594 cm², by the number of pepper seedlings at the site, which ranged from 72 to 375; the inoculated total was the same at every plot, so the area per plant is larger where there are fewer plants; *F*~0~ was set to 1 cm², so that the two enter the equations only as their product. The compound parameter (ρ) was estimated by modifying the anthracnose infection risk (IR) model of Ahn et al. (2008):

$$IR = \frac{1}{- 0.659T + 25.108}\#(15)$$

$$
{AIR}_{t} = \left\{ \begin{aligned}
{AIR}_{t - 1} + {IR}_{t},\ \  & accdrh < 6 \\
0,\ \  & otherwise
\end{aligned} \right.\ \#(16)
$$

The infection risk becomes zero under dry conditions, when the accumulated dry hours (*accdrh*) exceed 6 h; otherwise, under wet conditions, it accumulates as the accumulated infection risk (AIR). Infection risk accrues only in hours recorded as wet. To incorporate AIR into the model, it was normalised and multiplied by the baserho parameter (ρ~base~) to give the compound parameter ρ. Normalisation is logistic about the upper threshold (*Th*~up~), with steepness *k*, and is set to zero below the down threshold (*Th*~dwn~):

$$\rho = \frac{\rho_{base}}{1 + e^{- k\left( AIR - {Th}_{up} \right)}},\ \ AIR > {Th}_{dwn};\ \ \ \rho = 0\ \ otherwise\#(17)$$

An earlier version of the model normalised AIR piecewise-linearly between the two thresholds,

$$
\rho = \frac{\rho_{base}}{{Th}_{up} - {Th}_{dwn}}\left\{ \begin{aligned}
0,\ \  & AIR \leq {Th}_{dwn} \\
AIR - {Th}_{dwn},\ \  & {Th}_{dwn} \leq AIR \leq {Th}_{up} \\
{Th}_{up} - {Th}_{dwn},\ \  & AIR \geq {Th}_{up}
\end{aligned} \right.\ \#(18)
$$

which reaches ρ~base~ at *Th*~up~ and holds there, whereas the logistic form reaches half of ρ~base~ at *Th*~up~ and approaches it asymptotically. Both are implemented; the logistic form was used throughout. *Th*~up~ and *Th*~dwn~ were set to 2.4 and 0.8 and *k* to 1.2; ρ~base~ was estimated by joint calibration (Section 2.3.5).

The latent period (1/δ) was determined under laboratory conditions by inoculating intact pepper fruit at 25 °C and 100 % relative humidity and recording the time to spore formation. The infectious period (1/μ) was assessed by wound-inoculating pepper fruit under laboratory conditions, allowing sporulation from lesions over a 7-day period, and then measuring the germination rate of a 5 × 10⁴ conidia mL^−1^ suspension at 7-day intervals for up to 4 weeks.

### 2.3.3. Dose–response curve

The maximum proportional reduction in infection efficiency (α~max~) of the sensitive *C. scovillei* strain was assumed to be 1. The shape parameter of the dose–response curve was determined under laboratory conditions by wound-inoculating pepper fruit, incubating at 25 °C and 100 % relative humidity, and measuring lesion diameter.

### 2.3.4. Decay rate

According to the University of Hertfordshire (n.d.), the degradation rate of pyraclostrobin is influenced by several weather-related factors. Because the effects of these factors on pyraclostrobin degradation could not be quantified accurately in this study, we referred to Gao et al. (2019). The decay rate (υ) was converted from the half-life (τ~0.5~) as:

$$\upsilon = \frac{- \ln(0.5)}{\tau_{0.5}}\#(19)$$

### 2.3.5. Joint calibration

The parameters ρ~base~, κ, *p* and θ were estimated by fitting the model simultaneously to both observation series of the Suwon and Jeonju 2024 datasets. Both series are proportions, so squared errors on the two are directly comparable and no rescaling was applied. Each series contributed its mean, rather than its sum, of squared errors, so that the site-year with six incidence readings did not outweigh the one with five:

$$SSE = \sum_{site}\left\lbrack w\,\overline{\left( f_{obs} - f_{sim} \right)^{2}} + (1 - w)\,\overline{\left( I_{obs} - I_{sim} \right)^{2}} \right\rbrack\#(20)$$

where *f* is the frequency of the resistant strain, *I* the disease incidence and *w* = 0.5. Parameters were estimated on the logarithmic scale by the Nelder–Mead simplex from several starting points, with the best solution then re-optimised.

ρ~base~, κ and *p* were treated as common to both sites. θ was estimated separately for each, because the first observed frequency was 0.206 at Suwon and 0 at Jeonju and no single value can produce both. The zero at Jeonju is an absence among roughly 24 isolates rather than a demonstrated absence from the field, so θ was estimated on a logarithmic scale with a lower bound rather than fixed at zero: the model contains no mutation term, and θ = 0 would exclude the resistant strain for the whole season.

The latent period, the infectious period and α~max~ were held at their measured or assumed values. β was also held fixed, at 0.11, for the reason set out in Section 3.2.2.

## 2.4. Simulations

### 2.4.1. Model testing

The calibrated model was first compared with the two datasets it was fitted to, and then applied, with its parameters unchanged, to the datasets held back from calibration. In the latter case θ was taken from each dataset's own first observed frequency, a measured rather than an estimated quantity, and floored at 0.001 where that observation was zero. Fit was summarised by the coefficient of determination (*R*²), Lin's concordance correlation coefficient (CCC) and the root mean squared error (RMSE), for each series and pooled over sites. The two forms of the incidence relationship, Eqn (13) with *p* fixed at 1 and with *p* estimated, were compared on the calibration datasets by the small-sample Akaike information criterion (AICc).

### 2.4.2. Elasticity analysis

To identify the parameters to which the predicted proportion of resistant strains is most sensitive, an elasticity analysis was performed on the parameters related to the life cycle of the pepper anthracnose pathogen, the dose–response curve parameters of pyraclostrobin, the decay rate, and the proportional reduction in infection efficiency. Parameter sensitivity expresses the extent to which the model prediction changes in response to a change in the parameter; the elasticity of each model parameter was therefore calculated as the change in the predicted proportion of resistant strains (d*Y*) resulting from a change d*P* in parameter *P*:

$$elasticity = \frac{dY}{Y_{0}}/\frac{dP}{P_{0}}\#(21)$$

where *P*~0~ is the value of the parameter after calibration and *Y*~0~ the prediction obtained with the calibrated set. Each parameter was varied from 75 % to 125 % of *P*~0~, so that d*P* = 1.25*P*~0~ − 0.75*P*~0~ = 0.5*P*~0~. Because α~max~ cannot exceed 1, it was varied from 75 % to 100 % of its default value.

Three of the parameters are rates whose reciprocal is what the model stores, δ = 1/*t*~L~, μ = 1/*t*~I~ and ν = ln2/τ~0.5~; a multiplier was applied to the rate, that is, the stored quantity was divided by it, so that the sign of each elasticity refers to the rate named in Table 2.

Two predictions were summarised. For the resistant strain the natural quantity is its frequency at the end of the season. For disease the corresponding quantity saturates: predicted incidence at the end of the season is 0.9997 at Suwon and 0.9854 at Jeonju, so an elasticity read there measures the ceiling rather than the model. Disease was therefore summarised by the mean predicted incidence between artificial inoculation and the end of the season, an area under the disease progress curve normalised by its duration, which remains responsive throughout.

### 2.4.3. Simulations with variation in timing and dosage

During the field experiments, pyraclostrobin at 50 µg mL^−1^ was applied four times at intervals of approximately seven days. Scenarios were run on the Suwon 2024 site-year with every parameter at the calibrated value of Table 2, including the initial resistant frequency θ = 0.156 estimated for that field. To predict the change in the proportion of resistant strains with fungicide concentration, simulations were conducted under the recorded spray schedule at 0×, 0.5×, 1×, 2× and 4× the applied dose. To predict the change with the number of applications, simulations were performed within the experimental period with 0, 2, 4 and 8 applications: the two-application scenarios used either the first and third or the second and fourth of the four recorded spray dates, and the eight-application scenario spread eight sprays evenly, on the degree-day scale, between the first and the last of them. Because the initial resistant frequency turned out to govern what the fungicide can achieve, every scenario was repeated from θ = 0.01, a field entering the season with resistance barely detectable.

# 3. Results

## 3.1. Model structure

The fungicide resistance model uses daily weather data on temperature and leaf wetness to calculate the surface area of growing pepper fruit and of the diseased area, based on three modules: pepper fruit growth, infection and fungicide dynamics (Fig. 1).

![](media/image1.png){width="6.26in" height="3.69in"}

**Fig. 1.** Structure of the fungicide resistance model. Beige boxes indicate the surface areas of pepper fruit that are represented as state variables. Rounded grey boxes indicate the modules used in the model. In the circles between state variables, RG denotes the rate of fruit area growth, RI the rate of infection, RL the rate of the latent stage, and RR the rate of the infectious stage.

### 3.1.1. Fruit growth module

The fruit growth module describes how the total surface area of all fruits borne by a single pepper plant develops with accumulated temperature. In healthy plants, the fruit surface area increases along a logistic curve as degree-days accumulate. In diseased plants, however, the healthy fruit surface area does not reach *A*~max~, in contrast to healthy plants, and instead declines (Fig. 2a).

### 3.1.2. Infection module

The diseased fruit surface area is expressed as the sum of the latent, infectious and dead areas. When the pathogen penetrates the plant, latent area is formed; after the latent period it is converted into infectious area capable of producing spores and transmitting the disease (Fig. 2b). Although dead area is not shown directly in the figure, the infectious area is converted into non-infectious dead area once the infectious period has elapsed.

![](media/image2.png){width="6.26in" height="3.98in"}

**Fig. 2.** Predicted development of the fruit area of chili pepper (*Capsicum annuum*) with respect to degree-days: (a) growth of healthy and diseased area in the absence and presence of pepper anthracnose (*Colletotrichum scovillei*), respectively; and (b) development of latent and infectious fruit areas. In (a), the solid line is the healthy fruit area and the dashed line the diseased fruit area. In (b), the solid line indicates the latent area and the dashed line the infectious area. Simulations use the 2024 Suwon dataset.

To account for the transmission rate of pepper anthracnose, the infection risk was first estimated as a function of accumulated temperature and then transformed into the compound parameter ρ. After parameter tuning, the upper and down thresholds in Fig. 3a were determined to be 2.4 and 0.8, respectively. The compound parameter ρ was calibrated to range between 0 and 0.28 and influences pepper anthracnose infection accordingly (Fig. 3b).

![](media/image3.png){width="6.27in" height="3.99in"}

**Fig. 3.** Pepper anthracnose infection risk and effective ρ value, using the 2024 Suwon dataset. (a) Pepper anthracnose infection risk. The infection risk (IR) is shown by the light grey line and the accumulated infection risk (AIR) by the dark black line; of the two solid red lines, the upper one is the upper threshold and the lower one the down threshold. (b) The compound parameter adjusted by applying the upper and down thresholds to the infection risk of pepper anthracnose.

### 3.1.3. Fungicide dynamics module

The fungicide dynamics module was used to calculate the fungicide concentration. Each application delivered a concentration of 50 µg mL^−1^, which decreased as degree-days accumulated. Because the fungicide was not completely degraded before the subsequent application, the concentration exceeded 50 µg mL^−1^ at the second application (Fig. 4).

![](media/image4.png){width="6.26in" height="3.99in"}

**Fig. 4.** Change in fungicide concentration with respect to degree-days, simulated using weather data from the 2024 Suwon field.

## 3.2. Joint calibration on resistant-strain frequency and disease incidence

### 3.2.1. Form of the incidence relationship

The two forms of Eqn (13) were fitted to the Suwon and Jeonju 2024 datasets under otherwise identical conditions (Table 9). Allowing the exponent to be estimated halved the objective and was favoured by 13 units of AICc.

**Table 3.** Comparison of the two forms of the incidence relationship, Eqn (13), fitted jointly to the resistant-strain frequency and the disease incidence of Suwon 2024 and Jeonju 2024 (*n* = 21 observations). *k* is the number of estimated parameters.

| Form of *I*(*C*~s~) | Objective | *k* | AICc |
|---|---|---|---|
| Poisson (*p* fixed at 1) | 0.025242 | 4 | −66.76 |
| Stretched (*p* estimated) | 0.011479 | 5 | −79.81 |

The reason is visible in the observed series (Fig. 5). Incidence remained below 0.2 for about three weeks after artificial inoculation and then rose to near 1 within a fortnight. The Poisson form is concave in *C*~s~ and so rises fastest at the outset; it cannot reproduce that delay whatever values the remaining parameters take. The stretched form was used throughout.

### 3.2.2. Parameter estimates

Estimated values are listed in Table 2: ρ~base~ = 0.1435 degree-day^−1^, κ = 44.81 cm² plant^−1^ and *p* = 2.443, common to both sites, with θ = 0.156 at Suwon and 0.0489 at Jeonju.

β was held fixed rather than estimated, and the reason is worth stating because a free estimate fits marginally better while meaning less. Profiling β, with every other parameter re-estimated at each value, showed the objective to be flat above approximately 0.3 mL µg^−1^ (Table 4). At that value a single application of 50 µg mL^−1^ already reduces the infection efficiency of the sensitive strain to 3 × 10^−7^, and every larger value does the same; left free, the estimate ran to 36.9. The data therefore identify β only as a lower bound, which amounts to the statement that an application suppresses infection by the sensitive strain almost completely for as long as the residue persists. β was fixed at 0.11, at a cost of 4.7 % in the objective. The half-life was held at 75 degree-days for the same reason: estimated alongside β it reached 600 degree-days, about six weeks, which no reported half-life for pyraclostrobin supports, the two parameters being only weakly distinguishable from four applications.

**Table 4.** Profile of the dose–response shape parameter β. At each value, ρ~base~, κ, *p* and both θ were re-estimated. α is the proportional reduction in infection efficiency immediately after an application of 50 µg mL^−1^.

| β (mL µg^−1^) | Objective | α at 50 µg mL^−1^ | ρ~base~ (*t*^−1^) | κ (cm²) | *p* |
|---|---|---|---|---|---|
| 0.02 | 0.034394 | 0.368 | 0.177 | 114.3 | 1.38 |
| 0.05 | 0.015603 | 0.082 | 0.191 | 110.5 | 1.81 |
| 0.11 | 0.011488 | 0.0041 | 0.142 | 44.0 | 2.43 |
| 0.30 | 0.010979 | 3.1 × 10^−7^ | 0.136 | 38.9 | 2.55 |
| 1.00 | 0.010971 | 0 | 0.136 | 38.7 | 2.55 |
| 5.00 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |
| 36.9 | 0.010971 | 0 | 0.136 | 38.6 | 2.55 |

### 3.2.3. Goodness of fit

Simulated and observed series are shown in Fig. 5 and the corresponding statistics in Table 5. Pooled over both sites, the model accounted for 93.4 % of the variance in the resistant-strain frequency (CCC = 0.959, RMSE = 0.093) and 98.1 % of the variance in disease incidence (CCC = 0.990, RMSE = 0.053). The two series were therefore reproduced simultaneously.

**Table 5.** Goodness of fit of the jointly calibrated model on the datasets used for calibration.

| Site-year | Series | *n* | *R*² | CCC | RMSE |
|---|---|---|---|---|---|
| Suwon 2024 | resistant-strain frequency | 5 | 0.941 | 0.962 | 0.083 |
| Suwon 2024 | disease incidence | 6 | 0.992 | 0.992 | 0.051 |
| Jeonju 2024 | resistant-strain frequency | 5 | 0.846 | 0.899 | 0.102 |
| Jeonju 2024 | disease incidence | 5 | 0.993 | 0.985 | 0.056 |
| Pooled | resistant-strain frequency | 10 | 0.934 | 0.959 | 0.093 |
| Pooled | disease incidence | 11 | 0.981 | 0.990 | 0.053 |

![](media/fig_joint_fit_series.png){width="6.27in" height="5.85in"}

**Fig. 5.** Observed and simulated resistant-strain frequency (left) and disease incidence (right) against degree-days for Suwon 2024 (top) and Jeonju 2024 (bottom). Solid lines are the simulation, open circles the observed means with vertical bars showing one standard deviation, and crosses the simulated value at each observation date. Both series were fitted simultaneously.

![](media/fig_joint_fit_1to1.png){width="6.27in" height="3.29in"}

**Fig. 6.** Predicted against observed resistant-strain frequency (left) and disease incidence (right), pooled over the two datasets used for calibration. The solid line is the 1:1 line through the origin, representing a perfect fit.

The weakest of the four series was the resistant-strain frequency at Jeonju (*R*² = 0.846). The observed values were 0, 0.037, 0, 0.436 and 0.570: the series returned to zero at the third sampling. Selection in a model without mutation, migration or a fitness penalty cannot produce a decline, and with roughly 24 isolates per sampling a sequence of no, one and no resistant isolates lies within sampling variation. The model followed the trend through those points rather than the points themselves.

## 3.3. Evaluation against datasets not used for calibration

The calibrated parameters were applied unchanged to the datasets held back from calibration, each taking θ from its own first observed frequency (Table 6).

**Table 6.** Performance of the calibrated model on datasets not used for calibration.

| Site-year | *n* | Frequency *R*² / CCC / RMSE | *n* | Incidence *R*² / CCC / RMSE |
|---|---|---|---|---|
| Busan 2024 | 5 | 0.948 / 0.906 / 0.111 | 5 | 0.922 / 0.879 / 0.142 |
| Suwon 2025 | 5 | 0.902 / 0.926 / 0.044 | 6 | 0.877 / 0.833 / 0.035 |
| Pooled | 10 | 0.970 / 0.960 / 0.085 | 11 | 0.970 / 0.967 / 0.099 |

At Busan 2024 both series transferred (frequency *R*² = 0.948, CCC = 0.906; incidence *R*² = 0.922, CCC = 0.879). The frequency was reproduced within 0.09 at four of the five samplings and within 0.21 at the fourth, the simulation running slightly ahead of the field throughout. Incidence was followed in shape and timing but saturated at 1.000 from 946 degree-days onwards, where the field held between 0.825 and 0.947 to the end of the season: the model admits no ceiling below complete infection, while a few per cent of fruit escaped infection in the field.

The Cheongyang and Chuncheon datasets of 2024 were excluded for the reason given in Section 2.1. Both were run on the substituted humidity described there (Table 7), and neither became usable; the two fail in opposite directions. At Cheongyang the incidence is reproduced (*R*² = 0.881, CCC = 0.912, RMSE = 0.143), three of the four assessments falling within 0.015 of the observations and the second running about two weeks ahead of the field; the frequency reaches 0.293 against an observed 0.375, as close as the model can come with θ held at its floor. At Chuncheon the two series cannot be satisfied together: with θ taken from its first assessment, which found 3.12 % resistant isolates, the incidence is reproduced at the end of the season (0.987 against 0.983, CCC = 0.765) but the simulated resistant frequency runs to 0.971 where the field recorded 0.080, while a θ near zero reverses both. Neither frequency series is fully reproduced: Cheongyang's corrected first assessment found no resistant isolates, so θ falls to its floor and the model, which has no mutation term, can reach only 0.293 against an observed 0.375, while Chuncheon overshoots to 0.971 against 0.080 and its observed series peaks at 0.240 and falls to 0.080, a shape the model cannot produce. Chuncheon's first assessment and first application were both dated 2024-07-09 rather than 2024-07-13, the schedule having run at about seven-day intervals. The two records were built the same way from the same source, so a single correction to the weather does not account for both, and they were not used further.

**Table 7.** Hours of leaf wetness in the hourly weather records of the 2024 and 2025 site-years. Wetness was recorded by sensor except at Cheongyang and Chuncheon, where the sensors were withdrawn and wetness was estimated as relative humidity of at least 90 % or measurable rain.

| Site-year | Hours | Wet hours | % | Source |
|---|---|---|---|---|
| Suwon 2024 | 2103 | 621 | 30 | sensor |
| Jeonju 2024 | 2869 | 806 | 28 | sensor |
| Busan 2024 | 2269 | 666 | 29 | sensor |
| Suwon 2025 | 2880 | 1047 | 36 | sensor |
| Cheongyang 2024 | 2464 | 1079 | 44 | estimated |
| Chuncheon 2024 | 2437 | 758 | 31 | estimated |

Suwon 2025 is examined in more detail because it is the only season that falls outside the thermal pattern of the others and the only one assessed on a single block (Fig. 7). Artificial inoculation fell at 732 degree-days, against 302 at the same site in 2024, and the four applications fell over the last third of the season rather than in its middle. The frequency stayed at zero through the first five samplings and rose to 0.29 at the last, which the model reproduced to within 0.002 (*R*² = 0.902, CCC = 0.926, RMSE = 0.044); the largest discrepancy, 0.096 against an observed zero, fell at the fifth sampling. Incidence was followed within 0.07 throughout (*R*² = 0.877, CCC = 0.833, RMSE = 0.035), the simulation ending at 0.130 against 0.177 observed.

This season also bears on β, which the calibration datasets could not identify (Section 3.2.2). Re-running it across β, with every other parameter held at its calibrated value, gives a clear minimum at the value used (Table 8): the objective rises by a factor of ten at β = 0.05 and by a factor of two and a half at β = 0.30, and both series deteriorate in the same direction rather than trading off against each other. A season in which the applications fall late, so that a substantial part of the epidemic occurs before the first of them, therefore carries information about the dose–response curve that a season sprayed through its middle does not.

**Table 8.** Effect of the dose–response shape parameter β on the Suwon 2025 predictions, with every other parameter held at the value estimated from the 2024 datasets. The objective is that of Eqn (20) evaluated on this season alone. Observed values at the final reading were 0.290 for the resistant-strain frequency and 0.177 for disease incidence.

| β (mL µg^−1^) | Objective | Frequency *R*² / CCC | Frequency, final | Incidence *R*² / CCC | Incidence, final |
|---|---|---|---|---|---|
| 0.02 | 0.14283 | 0.761 / 0.048 | 0.012 | 0.901 / 0.177 | 1.000 |
| 0.05 | 0.01694 | 0.886 / 0.452 | 0.087 | 0.910 / 0.496 | 0.503 |
| 0.11 | 0.00159 | 0.902 / 0.926 | 0.292 | 0.877 / 0.833 | 0.130 |
| 0.30 | 0.00405 | 0.892 / 0.855 | 0.385 | 0.809 / 0.614 | 0.094 |

![](media/fig_validation_suwon2025.png){width="6.27in" height="5.85in"}

**Fig. 7.** The model calibrated on the 2024 datasets, applied unchanged to Suwon 2025. Top, resistant-strain frequency (left) and disease incidence (right) against degree-days: solid lines are the simulation, open circles the observations, crosses the simulated value at each reading, and dotted vertical lines the four fungicide applications. Bottom, the same predictions against their observations, with the 1:1 line. The 2025 series rest on a single block, so no standard deviations are shown; the second sampling yielded no isolates and carries no frequency.

## 3.4. Elasticity analysis

The parameter with the greatest influence on both the ratio of resistant strains and disease incidence was α~max~ (Table 9). The model predicted that a smaller reduction in the infection efficiency of sensitive strains by pyraclostrobin leads to a lower proportion of resistant strains but a higher disease incidence. Next in influence on the resistant strain ratio were λ and μ, which affect disease development. For disease incidence, the parameter with the second largest influence after α~max~ was δ, which governs the latent period, followed by λ and μ; factors affecting disease development therefore dominate the sensitivity of disease incidence.

**Table 9.** Elasticity of the calibrated model. Each parameter was varied from 75 % to 125 % of the value it takes after calibration (Table 2), except α~max~, which was varied from 75 % to 100 % because it is a fraction that cannot exceed one. Two predictions are summarised: the frequency of the resistant strain at the end of the season, and the mean predicted incidence from artificial inoculation to the end of the season. Parameters are ordered by the larger of their two absolute elasticities at Suwon.

| Parameter | Resistant frequency, Suwon | Resistant frequency, Jeonju | Mean incidence, Suwon | Mean incidence, Jeonju |
|---|---|---|---|---|
| ρ~base~ | 0.18 | 0.73 | **1.89** | **1.71** |
| λ | 0.02 | 0.07 | −1.07 | −1.12 |
| δ | 0.12 | 0.46 | 1.00 | 0.99 |
| α~max~ | **0.92** | **1.91** | −0.38 | −0.29 |
| κ | 0.00 | 0.00 | −0.64 | −0.69 |
| *A*~I~ | −0.01 | −0.04 | 0.64 | 0.74 |
| *F*~0~ | −0.01 | −0.04 | 0.64 | 0.74 |
| μ | 0.03 | 0.10 | −0.55 | −0.60 |
| θ | 0.10 | 0.42 | 0.18 | 0.04 |
| *p* | 0.00 | 0.00 | −0.09 | 0.07 |
| β | 0.07 | 0.15 | −0.04 | −0.03 |
| ν | −0.07 | −0.14 | 0.03 | 0.01 |

The two predictions answer to different parameters, which is the central result of this analysis. The frequency of the resistant strain is governed above all by α~max~, the proportional reduction in the infection efficiency of the sensitive strain, whose elasticity exceeds that of every other parameter at both sites. Disease is governed by the transmission scale ρ~base~, with α~max~ only fourth and acting, as expected, in the opposite direction.

The magnitudes differ between the two sites while the ordering does not. The predicted frequency at Suwon ends at 0.914, close enough to one that further selection has little room to show, which compresses every elasticity in that column; at Jeonju it ends at 0.606 and the same parameters read two to four times higher. The ranking should therefore be read, and the absolute values treated as site-specific.

Three entries in the table are structural rather than empirical. κ and *p* have exactly zero elasticity for the resistant frequency, as they must: they transform the cumulative symptomatic area into incidence and feed nothing back into the epidemic. *A*~I~ and *F*~0~ have identical elasticities throughout, because the model contains them only as the product *A*~I~*F* and as ρ*F*, so the two cannot be estimated separately from these data and only their product is identified. And the inoculum terms influence disease (0.64 to 0.74) far more than they influence the resistant fraction (−0.01 to −0.04), since the artificially inoculated lesions are apportioned between the two strains in the ratio θ and so shift the epidemic without shifting its composition.

λ, the rate at which the artificially inoculated lesions lose infectivity, is the second most influential parameter for disease at both sites. It was the one parameter in Table 2 for which no source could be found. Its value therefore deserves measurement rather than assumption.

The two parameters governing the fungicide itself, β and ν, have small elasticities for both predictions, which is consistent with Section 3.2.2: over the range explored here, a label-rate application removes almost all infection by the sensitive strain whatever their exact values.

## 3.5. Simulations with variation in timing and dosage

The calibrated model was used to ask what the dose and the number of pyraclostrobin applications would have done at Suwon in 2024 (Fig. 8, Table 10). Selection answered strongly to both, and disease did not answer at all.

**Table 10.** Simulated endpoints at the end of the Suwon 2024 season under each scenario, at the calibrated initial resistant frequency of 0.156 and, in the right-hand columns, from an initial frequency of 0.01. Degree-days to half incidence is the thermal time at which half the fruit carried a lesion.

| scenario | θ = 0.156: frequency | incidence | dd to half | θ = 0.01: frequency | incidence |
|---|---|---|---|---|---|
| no fungicide | 0.156 | 1.000 | 771 | 0.010 | 1.000 |
| 0.5× (25 µg mL^−1^) | 0.834 | 1.000 | 825 | 0.222 | 0.800 |
| 1× (50 µg mL^−1^) | 0.915 | 1.000 | 844 | 0.382 | 0.532 |
| 2× (100 µg mL^−1^) | 0.931 | 1.000 | 851 | 0.439 | 0.464 |
| 4× (200 µg mL^−1^) | 0.932 | 1.000 | 851 | 0.444 | 0.459 |
| 2 applications, early and middle | 0.746 | 1.000 | 829 | 0.142 | 0.911 |
| 2 applications, middle and late | 0.736 | 1.000 | 772 | 0.137 | 0.997 |
| 4 applications, as applied | 0.915 | 1.000 | 844 | 0.382 | 0.532 |
| 8 applications | 0.931 | 1.000 | 850 | 0.440 | 0.464 |

At the calibrated initial frequency, the proportion of resistant strains rose from 0.156 where no fungicide was applied to 0.834 at half the recorded dose, 0.915 at the recorded dose, 0.931 at twice it and 0.932 at four times it. Dose saturates: the step from 0.5× to 1× adds 0.08, and quadrupling the dose beyond that adds 0.017. The number of applications behaves the same way, 0.746 and 0.736 for the two two-application schedules against 0.915 for four and 0.931 for eight. The two two-application schedules separate by when they fall rather than by how many they are: the early pair leaves the season at 0.746 and the late pair at 0.736, but the early pair delays half-incidence by 58 degree-days and the late pair by one.

Disease incidence reached 1.000 in every scenario, including the untreated one. All that the fungicide bought was time: half the fruit was diseased at 771 degree-days untreated and at 851 under the heaviest programme, a delay of 80 degree-days, about six days, for eight times the chemical. A field that enters the season with 16 % of the pathogen population already resistant cannot be protected by this fungicide alone, whatever the dose or the interval, and every application raises the resistant fraction it passes on.

That conclusion belongs to the starting frequency rather than to the fungicide. Repeating the scenarios from θ = 0.01 (Table 10, right-hand columns) gives a fungicide that works: final incidence falls from 1.000 untreated to 0.532 at the recorded programme and 0.459 at four times the dose, while the resistant fraction climbs to 0.382 and 0.444. The trade-off is then real and has a shape — most of the control is bought by the first full dose, and most of the selection by the applications after it — whereas at θ = 0.156 only the selection remains.

![](media/image8.png){width="6.50in" height="6.07in"}

**Fig. 8.** Simulated frequency of the resistant strain (top) and disease incidence (bottom) against degree-days at Suwon in 2024, under varying fungicide dose (left) and varying numbers of applications (right), with every parameter at its calibrated value and an initial resistant frequency of 0.156. Dotted vertical lines mark the four recorded spray dates.

# 4. Discussion

This study presents, to our knowledge, the first field-validated fungicide resistance model for a disease of plant fruit. By modifying and extending a model originally developed for foliar fungal pathogens, we were able to apply it to a disease affecting fruit. Whereas modelling foliar fungal diseases generally requires yield loss to be estimated indirectly from the reduction in photosynthetic area, a fruit-based fungicide resistance model allows incidence to be measured directly, so that disease incidence and the proportion of resistant strains can be considered together. Because the pathogen life cycle is divided into latent and infectious periods, the model can be adapted to other fruit diseases caused by fungal pathogens controlled by foliar fungicide sprays by adjusting the parameters alone. Here we focused on pepper, a major crop in Korea in which anthracnose causes severe damage and for which effective resistance management strategies are lacking, and developed a model simulating the increase in the proportion of resistant strains. Further research applying the model to other fruit diseases managed by foliar application — such as apple anthracnose, mango anthracnose and strawberry grey mould — would allow its generalisability to be assessed.

The elasticity analysis separates the two predictions cleanly, and that separation is what a resistance management strategy has to work with. Selection for resistance answers to α~max~, the reduction in the infection efficiency of the sensitive strain, more than to anything else; disease answers to the transmission scale ρ~base~, with α~max~ only fourth among the parameters and acting in the opposite direction. The efficacy of the fungicide is thus the lever that drives resistance and a secondary lever on disease, which is precisely why a single product at a higher dose or a greater frequency cannot serve both ends. What reduces disease without selecting is a reduction in transmission that does not discriminate between the strains: fungicides of another mode of action, to which neither strain is adapted, and cultural measures that lower ρ for both.

Two of the parameters that matter most for disease are also the two that the model treats most casually. λ, the rate at which artificially inoculated lesions lose infectivity, has the second largest elasticity for disease at both sites and is the one entry in Table 2 with no source; it was set by assumption. The inoculum terms *A*~I~ and *F*~0~ follow, and the model contains them only as a product, so they are not separately identifiable and what is needed is a measurement of that product rather than of either alone. Both deserve measurement before the model is used to compare strategies quantitatively.

The latent period is the one parameter with appreciable influence on both predictions in the same direction: shortening it accelerates the epidemic and accelerates selection with it. Extending it, whether through host resistance or cultural practice, would therefore act on disease and on resistance together, which makes it the more attractive target of the two.

The scenarios put a figure on that argument. At Suwon in 2024, with the initial resistant frequency the calibration estimated for that field, no dose and no number of applications brought final incidence below 1.000; the heaviest programme delayed half-incidence by 80 degree-days, about six days, while raising the resistant fraction from 0.156 to 0.932 (Table 10). Quadrupling the dose beyond the label rate added 0.017 to the resistant fraction and nothing at all to control, which is the saturation that Eqn (11) produces once α is already near zero for the sensitive strain. Repeating the scenarios from an initial frequency of 0.01 restores a fungicide that works — incidence 0.532 at the recorded programme against 1.000 untreated — and with it a genuine trade-off. The practical reading is that the initial frequency, not the spray programme, decides whether the programme is worth running, and that the same four applications are a reasonable control measure in one field and pure selection in another. It also makes an early-season assay of the resistant fraction the single most useful measurement a grower could make, since it is both the quantity the model cannot predict (see below) and the quantity that determines what the season's sprays will achieve.

One limitation of the model is that many simulations rest on assumptions made in the absence of validation data: (1) that initial inoculum is present in all fields; (2) that fungicide application does not increase the mutation rate; and (3) that the half-life of the fungicide is unaffected by environmental factors such as rain, wind and ultraviolet radiation. A fourth limitation is that the initial frequency of the resistant strain was estimated separately for each site and is predicted by nothing in the model; for the model to forecast rather than reconstruct, that frequency would have to be supplied, whether by an early-season assay or by carry-over from the preceding season. Given that most pepper growers in Korea apply fungicides against anthracnose, it is reasonable to assume that initial inoculum is present in the field by the time conditions become conducive to disease. Further research is nevertheless needed on the potential increase in mutation rate following fungicide application and on the effects of environmental conditions on the half-life and efficacy of the fungicide.

Disease incidence is reproduced well once it is derived from the cumulative symptomatic area rather than from the standing lesion area. The distinction matters for a reason that is easy to overlook: standing lesion area falls as lesions pass out of the infectious stage, so any incidence derived from it can fall, whereas a fruit once scored as diseased stays diseased. Tracking the integral of the symptom-appearance flux removes that inconsistency, and it also supplies the lag between infection and scoring without any further assumption, the latent period already being in the flux. The remaining step, from symptomatic area to the proportion of fruits affected, required an exponent greater than one (*p* = 2.44), which says that while lesions are few they fall preferentially on fruits that already bear one. That is what would be expected if inoculum disperses over short distances in rain splash, and it is consistent with the observed epidemics remaining near 5 % for three weeks before rising steeply. Direct measurement of the number and size of lesions per fruit would test this interpretation and would give κ and *p* an independent footing.

A second finding concerns what the field data can and cannot determine. The shape parameter of the dose–response curve, β, is identifiable only as a lower bound: above roughly 0.3 mL µg^−1^ the objective is flat, because by then an application removes essentially all infection by the sensitive strain for as long as the residue persists (Table 4). The data therefore support the statement that a label-rate application suppresses the sensitive strain almost completely, but they do not determine how steeply efficacy rises with concentration, and a value estimated from them would be an artefact of the flat region rather than a measurement. Separating β from the half-life would require either applications at several concentrations within one season or an independent measurement of the decay of pyraclostrobin under field conditions. What the 2025 season at Suwon shows, however, is that the flatness is a property of the experimental design rather than of the parameter. There the four applications fell over the last third of the season, so that much of the epidemic ran before the first of them, and β is identified: the objective has a clear minimum at 0.11 and both series deteriorate together on either side of it (Table 8). Fixing β at 0.11 on the 2024 data, which was a conservative choice at the time, is therefore supported by a season that took no part in the calibration. It also suggests how to estimate β directly: a plot sprayed late, or left unsprayed until the epidemic is under way, would constrain the dose–response curve in a way that a plot sprayed from the outset cannot.

The model reproduces a rising resistant fraction but cannot reproduce a falling one, since it contains neither mutation, nor migration, nor a fitness penalty on the G143A genotype. Only one of the five seasons now falls: at Jeonju the observed frequency was zero at the first sampling, 0.037 at the second and zero again at the third. With roughly 24 isolates per assessment that sequence is one resistant isolate, then none, and lies within sampling variation; the model passed through those points rather than following them. The one other apparent decline, at Busan, proved on re-examination of the assay sheets to be a transcription error, and that season is monotone. A falling resistant fraction is therefore not established in this dataset, and the model's inability to produce one is not at present contradicted by it. Whether the frequency can fall in the field remains an open question worth settling, because immigration of sensitive inoculum from neighbouring untreated plantings bears directly on how much of a refuge a resistance management strategy needs.

Because this study used a single fungicide, it cannot fully reproduce the fungicide programmes that growers actually apply. Developing and validating the model further so that alternation and mixture strategies using fungicides with different modes of action can be simulated would therefore be of considerable help in establishing resistance management strategies. In addition, the effective life of a fungicide — the number of growing seasons over which a single fungicide can be used under a given set of conditions — could be derived by calculating the healthy area duration. Since previous studies have shown a relationship between healthy area duration and crop yield (Waggoner and Berger, 1987; Bryson et al., 1997), deriving the effective life in order to inform resistance management would be a worthwhile extension.

Finally, this study treated strains affected by the fungicide as sensitive and those unaffected as resistant, and thus addressed qualitative resistance. By modelling a range of quantitative resistance levels through graded reductions in infection efficiency, the model could be applied more broadly to general host–pathogen systems rather than being restricted to a single one.

# 5. Conclusions

A process-based model was developed to predict the proportion of pyraclostrobin-resistant *C. scovillei* strains on chili pepper fruit, combining a fruit growth module, an infection module driven by a weather-based infection risk, and a fungicide dynamics module on a degree-day scale. Disease incidence was obtained from the cumulative symptomatic fruit area, which removes the inconsistency that arises when incidence is derived from standing lesion area and can therefore fall. Calibrated simultaneously on both observation series from two fields, the model accounted for 93 % of the variance in the frequency of resistant strains (CCC = 0.959) and 98 % of that in disease incidence (CCC = 0.990), and applied unchanged to two seasons held back from calibration it accounted for 97 % of the variance in each. The shape parameter of the dose–response curve proved to depend on the spray schedule for its identifiability: in seasons sprayed through the middle of the epidemic a label-rate application suppresses the sensitive strain almost completely and the parameter is unconstrained above a lower bound, whereas a season sprayed over its final third identified it and supported the value adopted. Predicted incidence saturates at complete infection, which the field did not reach, and the model cannot represent a fall in the resistant fraction, neither mutation, migration nor a fitness penalty being included. Scenarios run on the calibrated model showed that, in a field entering the season with 16 % of the population already resistant, no dose and no number of applications of this single fungicide brought incidence below complete infection, and the heaviest programme delayed half-incidence by about six days while raising the resistant fraction to 0.93; from an initial frequency of 1 % the same programme halved incidence. What the spray programme can achieve therefore depends on the resistant fraction the season starts with, which makes an early-season assay of that fraction the measurement on which the rest turns. By extending a field-validated foliar disease framework to a fruit-infecting pathogen, this model provides a basis for evaluating fungicide resistance management strategies in pepper anthracnose and, with appropriate re-parameterisation, in comparable fruit disease systems.

# Acknowledgements

The authors thank Prof. Heung-Tae Kim (Chungbuk National University) for providing the *Colletotrichum scovillei* isolates used in this study, and Prof. Sook-Young Park (Sunchon National University) for advice on the experimental procedures for *C. scovillei*. We also thank Dr. Yong-hui Sin, Hyunjoo Ryu and Hyeonyeon Joo [AFFILIATIONS TO BE CONFIRMED] for their assistance with the field experiments, and the cooperating growers who hosted the field trials.

# Funding

[TO BE COMPLETED — grant number and funding agency.]

# Declaration of competing interest

The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

# References

Agrios, G.N., 2005. Plant Pathology, fifth ed. Academic Press, San Diego, p. 922.

Ahn, M.-I., Kang, W.-S., Park, E.-W., Yun, S.-C., 2008. Validation of an anthracnose forecaster to schedule fungicide spraying for pepper. Plant Pathol. J. 24, 46–51. https://doi.org/10.5423/PPJ.2008.24.1.046

Bäumler, S., Sierotzki, H., Gisi, U., Mohler, V., Felsenstein, F.G., Schwarz, G., 2003. Evaluation of *Erysiphe graminis* f. sp. *tritici* field isolates for resistance to strobilurin fungicides with different SNP detection systems. Pest Manag. Sci. 59, 310–314. https://doi.org/10.1002/ps.633

Brent, K.J., Hollomon, D.W., 2007. Fungicide Resistance in Crop Pathogens: How Can It Be Managed? FRAC Monograph No. 1. Fungicide Resistance Action Committee, Brussels, Belgium.

Bryson, R.J., Paveley, N.D., Clark, W.S., Sylvester-Bradley, R., Scott, R.K., 1997. Use of in-field measurements of green leaf area and incident radiation to estimate the effects of yellow rust epidemics on the yield of winter wheat. Eur. J. Agron. 7, 53–62.

Ceresini, P.C., Silva, T.C., Vicentini, S.N.C., et al., 2024. Strategies for managing fungicide resistance in the Brazilian tropical agroecosystem: safeguarding food safety, health, and the environmental quality. Trop. Plant Pathol. 49, 36–70. https://doi.org/10.1007/s40858-023-00632-2

Cortaga, C.Q., Cordez, B.W.P., Dacones, L.S., Balendres, M.A.O., Cueva, F.M.D., 2023. Mutations associated with fungicide resistance in *Colletotrichum* species: a review. Phytoparasitica 51, 569–592.

Fraaije, B.A., Butters, J.A., Coelho, J.M., Jones, D.R., Hollomon, D.W., 2002. Following the dynamics of strobilurin resistance in *Blumeria graminis* f. sp. *tritici* using quantitative allele-specific real-time PCR measurements with the fluorescent dye SYBR Green I. Plant Pathol. 51, 45–54. https://doi.org/10.1046/j.0032-0862.2001.00650.x

Gao, Y., Yang, S., Li, X., He, L., Zhu, J., Mu, W., Liu, F., 2019. Residue determination of pyraclostrobin, picoxystrobin and its metabolite in pepper fruit via UPLC-MS/MS under open field conditions. Ecotoxicol. Environ. Saf. 182, 109445. https://doi.org/10.1016/j.ecoenv.2019.109445

Gao, Y.Y., Li, X.X., He, L.F., Li, B.X., Mu, W., Liu, F., 2020. Effect of application rate and timing on residual efficacy of pyraclostrobin in the control of pepper anthracnose. Plant Dis. 104, 958–966. https://doi.org/10.1094/PDIS-03-19-0435-RE

Harp, T., Kuhn, P., Roberts, P.D., Pernezny, K.L., 2014. Management and cross-infectivity potential of *Colletotrichum acutatum* causing anthracnose on bell pepper in Florida. Phytoparasitica 42, 31–39. https://doi.org/10.1007/s12600-013-0334-9

Hobbelen, P.H.F., Paveley, N.D., Fraaije, B.A., Lucas, J.A., van den Bosch, F., 2011. Derivation and testing of a model to predict selection for fungicide resistance. Plant Pathol. 60, 304–313. https://doi.org/10.1111/j.1365-3059.2010.02380.x

Kim, S., Min, J., Kim, H.-T., 2019. Mycological characteristics and field fitness of *Colletotrichum acutatum* resistant to pyraclostrobin. Korean J. Pestic. Sci. 23, 231–239. https://doi.org/10.7585/kjps.2019.23.3.231

Milgroom, M.G., Levin, S.A., Fry, W.E., 1989. Population genetics theory and fungicide resistance, in: Leonard, K.J., Fry, W.E. (Eds.), Plant Disease Epidemiology 2: Genetics, Resistance and Management. McGraw-Hill, New York, USA, pp. 340–367.

Oo, M.M., Lim, G., Jang, H.A., Oh, S.-K., 2017. Characterization and pathogenicity of new record of anthracnose on various chili varieties caused by *Colletotrichum scovillei* in Korea. Mycobiology 45, 184–191. https://doi.org/10.5941/MYCO.2017.45.3.184

Russell, P.E., 2005. A century of fungicide evolution. J. Agric. Sci. 143, 11–25.

Taylor, N.P., Cunniffe, N.J., 2023a. Optimal resistance management for mixtures of high-risk fungicides: robustness to the initial frequency of resistance and pathogen sexual reproduction. Phytopathology 113, 55–69. https://doi.org/10.1094/PHYTO-02-22-0050-R

Taylor, N.P., Cunniffe, N.J., 2023b. Modelling quantitative fungicide resistance and breakdown of resistant cultivars: designing integrated disease management strategies for Septoria of winter wheat. PLoS Comput. Biol. 19, e1010969. https://doi.org/10.1371/journal.pcbi.1010969

University of Hertfordshire, n.d. Pyraclostrobin. Pesticide Properties DataBase. https://sitem.herts.ac.uk/aeru/ppdb/en/Reports/564.htm (accessed 1 January 2027).

van den Bosch, F., Gilligan, C.A., 2008. Models of fungicide resistance dynamics. Annu. Rev. Phytopathol. 46, 123–147.

van den Bosch, F., Paveley, N., Shaw, M., Hobbelen, P., Oliver, R., 2011. The dose rate debate: does the risk of fungicide resistance increase or decrease with dose? Plant Pathol. 60, 597–606. https://doi.org/10.1111/j.1365-3059.2011.02439.x

van den Bosch, F., Oliver, R., van den Berg, F., Paveley, N., 2014. Governing principles can guide fungicide-resistance management tactics. Annu. Rev. Phytopathol. 52, 175–195. https://doi.org/10.1146/annurev-phyto-102313-050158

Waggoner, P.E., Berger, R.D., 1987. Defoliation, disease, and growth. Phytopathology 77, 393–398.

Wharton, P.S., Diéguez-Uribeondo, J., 2004. The biology of *Colletotrichum acutatum*. An. Jard. Bot. Madr. 61, 3–22.
