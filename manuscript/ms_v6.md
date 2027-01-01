**Development and application of a fungicide resistance model for the pepper anthracnose pathogen, *Colletotrichum scovillei***

Jeong-Hyeon Byeon^1^, Kwang-Hyung Kim^1,2^\*

^1^ Department of Agricultural Biotechnology, Seoul National University, Seoul, Republic of Korea

^2^ Research Institute of Agriculture and Life Sciences, Seoul National University, Seoul, Republic of Korea

\* Corresponding author: Kwang-Hyung Kim

Phone: +82-2-880-4672; E-mail: [CORRESPONDING AUTHOR E-MAIL — fill in locally before submission]

**Abbreviations:** AIR, accumulated infection risk; CCC, concordance correlation coefficient; DMI, demethylation inhibitor; IR, infection risk; MBC, methyl benzimidazole carbamate; MOA, mode of action; ODE, ordinary differential equation; QoI, quinone outside inhibitor.

---

**Highlights**

- A fungicide resistance model was built for a fruit-infecting pathogen for the first time.
- Fruit growth, infection and fungicide dynamics modules run on a degree-day scale.
- Field data from four site-years parameterised and validated the model.
- Resistance ratio was most elastic to the fungicide-induced loss of infection efficiency.
- Higher dose and more sprays raised resistance without reducing disease incidence.

---

**Abstract**

Fungicide resistance reduces fungicide efficacy, lowering crop productivity and imposing economic losses on growers through increased labour and input requirements. Resistance management strategies are therefore needed to sustain both the useful life of fungicides and crop production, and mathematical models of selection for resistance offer an indirect means of assessing whether a given strategy is sound. Here we developed a mathematical model, validated against field data, to predict the ratio of fungicide-resistant strains under fungicide treatment scenarios for *Colletotrichum scovillei*, the causal agent of pepper anthracnose. The model comprises fruit growth, infection and fungicide dynamics modules, which together account for the seasonal development of pepper fruit as influenced by weather, the infection mechanism of the pathogen, and the effect of fungicide applications. Its feasibility was evaluated using the quinone outside inhibitor fungicide pyraclostrobin as a case study, with field experiments conducted at four sites over two growing seasons (2023 and 2024) for parameterisation and validation. The model predicted the temporal change in the ratio of resistant strains reasonably well (*R*² = 0.758–0.980), whereas its prediction of disease incidence was less satisfactory. An elasticity analysis identified the maximum reduction in infection efficiency of the sensitive strain caused by pyraclostrobin as the parameter with by far the greatest effect on both the resistant strain ratio and disease incidence. Simulating fungicide dose and application frequency showed that both accelerated selection for resistance without reducing incidence, providing insight into model-based resistance management.

**Keywords:** Fungicide resistance modelling; *Colletotrichum scovillei*; QoI fungicide; pepper anthracnose; process-based model; integrated pest management

---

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

Two of the four site/year combinations (Jeonju and Busan in 2023) were used for parameter estimation, while the remaining two datasets (Suwon and Jeonju in 2024) were used to test the model.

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
| *A*~I~ | Area of pepper fruit used for artificial inoculation | Variable, see text | cm² | 1 |
| λ | Rate of decrease of the area of infectious lesions on artificially inoculated pepper fruit | 0.7 | *t*^−1^ | 2 |
| θ | Initial ratio of the resistant anthracnose strain | 0.01 | ^b^ | 3 |
| ρ | Transmission rate^c^ | Variable, see text | *t*^−1^ | 4 |
| 1/δ | Length of the latent stage | 110 | *t* | 1 |
| 1/μ | Length of the infectious stage | 294 | *t* | 1 |
| **Fungicide — pyraclostrobin** | | | | |
| ν | Decay rate of pyraclostrobin | Variable, see text | *t*^−1^ | 5 |
| α | Proportional reduction of infection efficiency by pyraclostrobin | Eqn (5) in text | – | 3 |
| α~max~ | Maximum proportional reduction of infection efficiency by pyraclostrobin | 1 | – | 3 |
| β | Shape parameter of the dose–response curve | 0.11 | – | 1 |

^a^ '*t*' represents degree-days.
^b^ Dimensionless.
^c^ A compound parameter that is the product of the sporulation rate per unit area of infectious lesion, the probability that a spore lands on fruit, and the infection efficiency of the spore.
^d^ Reference 1 = this study, unpublished data; 2 = arbitrary constant; 3 = Hobbelen et al. (2011); 4 = Ahn et al. (2008); 5 = Gao et al. (2019).

## 2.3. Parameter estimation

The upper threshold (*Th*~up~), down threshold (*Th*~dwn~) and baserho (ρ~base~) parameters that determine the transmission rate were estimated from a dataset independent of that used for model testing. All other parameters were either measured under laboratory conditions or obtained from the literature.

### 2.3.1. Growth of the chili pepper fruit surface

To simulate the increase in pepper fruit surface area, the length (*l*) and width (*w*) of pepper fruits longer than 3 cm were measured once a week at four field sites (Suwon, Jeonju, Busan and Chuncheon) during the 2023 growing season. The measurements were converted to fruit surface area (*s*) using Eqn (12), and the surface areas of all fruits on a single plant were summed. The resulting total fruit surface area per plant was fitted to a logistic growth curve to estimate the growth parameters.

$$s = \frac{\pi}{2}w\sqrt{\frac{1}{4}w^{2} + l^{2}}\#(12)$$

In the field, pepper fruit infected with anthracnose eventually dries out and drops to the ground, so that the growth of total fruit surface area declines as the number of infected fruits increases. This effect was not incorporated into the growth curve, which was allowed to approach *A*~max~; instead, infectious area that had passed through the infectious period was converted to dead area. In all simulations, an initial value of 1 cm² was used for both the total fruit area (*A*) and the healthy fruit area (*H*). The growth of pepper fruit surface area in the absence of anthracnose is shown in Fig. 2a.

### 2.3.2. Infection risk of the pepper anthracnose pathogen

The initial lesion area (*F*~0~) was estimated by dividing the surface area of artificially inoculated lesions by the total number of pepper seedlings. The compound parameter (ρ) was estimated by modifying the anthracnose infection risk (IR) model of Ahn et al. (2008):

$$IR = \frac{1}{- 0.659T + 25.108}\#(13)$$

$$
{AIR}_{t} = \left\{ \begin{aligned}
{AIR}_{t - 1} + {IR}_{t},\ \  & accdrh < 6 \\
0,\ \  & otherwise
\end{aligned} \right.\ \#(14)
$$

The infection risk becomes zero under dry conditions, when the accumulated dry hours (*accdrh*) exceed 6 h; otherwise, under wet conditions, it accumulates as the accumulated infection risk (AIR). To incorporate AIR into the model, it was normalised using an upper threshold (*Th*~up~) and a down threshold (*Th*~dwn~) and multiplied by the baserho parameter (ρ~base~) to give the compound parameter ρ:

$$
\rho = \frac{\rho_{base}}{{Th}_{up} - {Th}_{dwn}}\left\{ \begin{aligned}
0,\ \  & AIR \leq {Th}_{dwn} \\
AIR - {Th}_{dwn},\ \  & {Th}_{dwn} \leq AIR \leq {Th}_{up} \\
{Th}_{up} - {Th}_{dwn},\ \  & AIR \geq {Th}_{up}
\end{aligned} \right.\ \#(15)
$$

Data from Jeonju and Busan in 2023 were used to estimate *Th*~up~, *Th*~dwn~ and ρ~base~.

The latent period (1/δ) was determined under laboratory conditions by inoculating intact pepper fruit at 25 °C and 100 % relative humidity and recording the time to spore formation. The infectious period (1/μ) was assessed by wound-inoculating pepper fruit under laboratory conditions, allowing sporulation from lesions over a 7-day period, and then measuring the germination rate of a 5 × 10⁴ conidia mL^−1^ suspension at 7-day intervals for up to 4 weeks.

### 2.3.3. Dose–response curve

The maximum proportional reduction in infection efficiency (α~max~) of the sensitive *C. scovillei* strain was assumed to be 1. The shape parameter of the dose–response curve was determined under laboratory conditions by wound-inoculating pepper fruit, incubating at 25 °C and 100 % relative humidity, and measuring lesion diameter.

### 2.3.4. Decay rate

According to the University of Hertfordshire (n.d.), the degradation rate of pyraclostrobin is influenced by several weather-related factors. Because the effects of these factors on pyraclostrobin degradation could not be quantified accurately in this study, we referred to Gao et al. (2019). The decay rate (υ) was converted from the half-life (τ~0.5~) as:

$$\upsilon = \frac{- \ln(0.5)}{\tau_{0.5}}\#(16)$$

## 2.4. Simulations

### 2.4.1. Model testing

After parameterisation, the model was used to simulate the development of resistance in *C. scovillei* populations on pepper fruit in response to pyraclostrobin treatment. Simulations were performed using the 2024 Suwon and Jeonju datasets to estimate the proportion of resistant strains. Each predicted proportion corresponds to the mean observed proportion for the respective site/year combination. The initial frequency of resistant strains (θ) was set to 0.01 and the number of pyraclostrobin applications to four. Although the sampling times for anthracnose lesions and the number of fungicide applications differed slightly among site/year combinations, they were set at intervals of approximately seven days.

### 2.4.2. Elasticity analysis

To identify the parameters to which the predicted proportion of resistant strains is most sensitive, an elasticity analysis was performed on the parameters related to the life cycle of the pepper anthracnose pathogen, the dose–response curve parameters of pyraclostrobin, the decay rate, and the proportional reduction in infection efficiency. Parameter sensitivity expresses the extent to which the model prediction changes in response to a change in the parameter; the elasticity of each model parameter was therefore calculated as the change in the predicted proportion of resistant strains (d*Y*) resulting from a change d*P* in parameter *P*:

$$elasticity = \frac{dY}{Y_{0}}/\frac{dP}{P_{0}}\#(17)$$

where *P*~0~ is the default value of the parameter and *Y*~0~ the predicted selection ratio obtained with the default parameter set. Each parameter was varied from 75 % to 125 % of *P*~0~, so that d*P* = 1.25*P*~0~ − 0.75*P*~0~ = 0.5*P*~0~. Because α~max~ cannot exceed 1, it was varied from 75 % to 100 % of its default value.

### 2.4.3. Simulations with variation in timing and dosage

During the field experiments, pyraclostrobin at 50 µg mL^−1^ was applied four times at intervals of approximately seven days. To predict the change in the proportion of resistant strains with fungicide concentration, simulations were conducted under this treatment schedule at 0×, 0.5×, 1×, 2× and 4× the applied dose. In addition, to predict the change in the proportion of resistant strains with the number of applications, simulations were performed within the experimental period with 0, 2, 4 and 8 applications. For the two-application scenarios, sprays were applied either at the first and third or at the second and fourth of the four original spray dates.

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

## 3.2. Model parameterisation and validation

The model predicted that, as degree-days accumulated and pyraclostrobin applications imposed increasing selection pressure, the fruit surface area produced by resistant strains expanded progressively. During calibration, the model achieved *R*² values of 0.708 and 0.857 for the 2023 Jeonju and Busan datasets, respectively, corresponding to a mean explanatory power of 81.8 %. For the 2023 Jeonju dataset, however, the model tended to predict a steeper increase in the resistant strain population than was observed. Based on these calibration results, validation was carried out with the 2024 datasets: the model achieved an *R*² of 0.758 and a concordance correlation coefficient (CCC) of 0.857 for Suwon, and an *R*² of 0.980 and a CCC of 0.990 for Jeonju (Fig. 5).

![](media/image5.png){width="6.27in" height="5.52in"}

**Fig. 5.** Observed and simulated ratio of resistant strains with respect to degree-days for model parameterisation and model validation. Hollow squares indicate the mean of the observed resistant ratios and vertical bars the standard deviation around that mean; black solid lines indicate the model prediction. Calibration is represented by Jeonju 2023 and Busan 2023, and validation by Suwon 2024 and Jeonju 2024.

The model estimates the resistant proportion from the areas of sensitive and resistant lesions on pepper fruit. Because disease incidence is also an important consideration in integrated pest management, we examined whether the model also predicts incidence accurately (Fig. 6). For the 2024 Suwon dataset the model appeared to show high explanatory power (94 %), but a comparison of predicted and observed incidence showed that the model overestimated the rate of increase, indicating that the fit was not satisfactory. For the Jeonju field the explanatory power was considerably lower, at 38 %.

![](media/image6.png){width="6.25in" height="5.21in"}

**Fig. 6.** Observed and simulated incidence of pepper anthracnose with respect to degree-days, using data from Suwon and Jeonju in 2024. Hollow squares indicate the observed diseased fruit area ratio and black solid lines the simulated diseased fruit area ratio.

The predicted and observed resistant strain ratios and disease incidences were also compared jointly across all 2024 sites used for model testing (Fig. 7). Points lying close to the 1:1 line indicate a good fit. For the ratio of resistant strains the model showed good explanatory power, with an *R*² of 0.853 and a CCC of 0.907. For disease incidence the explanatory power was lower than for the resistant ratio (*R*² = [VALUE TO BE CONFIRMED]; CCC = [VALUE TO BE CONFIRMED]), consistent with the overestimation of the rate of increase in incidence described above.

![](media/image7.png){width="6.29in" height="2.77in"}

**Fig. 7.** Scatter plot of predicted versus observed mean ratio of resistant strains and disease incidence on chili pepper (*Capsicum annuum*) for all site datasets used for model testing. The solid line is the 1:1 line through the origin, representing a perfect model fit. Data obtained from the experimental plots in the two sites are represented by two different symbols.

## 3.3. Elasticity analysis

The parameter with the greatest influence on both the ratio of resistant strains and disease incidence was α~max~ (Table 3). The model predicted that a smaller reduction in the infection efficiency of sensitive strains by pyraclostrobin leads to a lower proportion of resistant strains but a higher disease incidence. Next in influence on the resistant strain ratio were λ and μ, which affect disease development. For disease incidence, the parameter with the second largest influence after α~max~ was δ, which governs the latent period, followed by λ and μ; factors affecting disease development therefore dominate the sensitivity of disease incidence.

**Table 3.** Elasticity of the model parameters with respect to the ratio of resistant strains and to disease incidence. Parameters were varied from 75 % to 125 % of their default values (default values are listed in Table 2). The parameter α~max~ was varied from 75 % to 100 % of its default value, since it is a fraction and cannot exceed its default value of one.

| Parameter | Resistant ratio | Parameter | Disease incidence |
|---|---|---|---|
| α~max~ | 3.35 | α~max~ | −2.58 |
| λ | 0.63 | δ | 1.34 |
| μ | 0.44 | λ | −0.76 |
| β | 0.39 | μ | −0.53 |
| *F*~0~ | −0.36 | *F*~0~ | 0.45 |
| ν | −0.35 | θ | 0.23 |
| θ | 0.24 | β | −0.16 |
| δ | −0.16 | ν | 0.13 |

## 3.4. Simulations with variation in timing and dosage

The fungicide resistance model makes it possible to predict the density of the resistant strain population under a range of within-season scenarios. Simulations in which the dose and the number of applications of pyraclostrobin were varied are presented in Fig. 8. In the dose variation simulation, the proportion of resistant strains rose sharply as the fungicide concentration increased. Five weeks after disease onset, the proportion of resistant strains remained at the initial 1 % in the absence of fungicide treatment, and reached 40 % at 25 µg mL^−1^, 77.4 % at 50 µg mL^−1^, 85.6 % at 100 µg mL^−1^ and 86.2 % at 200 µg mL^−1^. In the frequency variation simulation, an increasing number of applications also tended to raise the proportion of resistant strains: the proportion remained at 1 % without treatment, and reached 22.6 % with two applications at the early and middle stages, 10 % with two applications at the middle and late stages, 77.4 % with four applications and 85.9 % with eight applications. Disease incidence, by contrast, was not appreciably affected by either the dose or the number of applications of the single fungicide.

![](media/image8.png){width="6.27in" height="5.88in"}

**Fig. 8.** Simulated ratio of resistant strains and incidence of pepper anthracnose with respect to degree-days, using data from Suwon in 2024. The two graphs on the left show simulations with different fungicide doses and the two on the right simulations with different numbers of fungicide applications. The upper graphs show the ratio of resistant strains and the lower graphs the disease incidence.

# 4. Discussion

This study presents, to our knowledge, the first field-validated fungicide resistance model for a disease of plant fruit. By modifying and extending a model originally developed for foliar fungal pathogens, we were able to apply it to a disease affecting fruit. Whereas modelling foliar fungal diseases generally requires yield loss to be estimated indirectly from the reduction in photosynthetic area, a fruit-based fungicide resistance model allows incidence to be measured directly, so that disease incidence and the proportion of resistant strains can be considered together. Because the pathogen life cycle is divided into latent and infectious periods, the model can be adapted to other fruit diseases caused by fungal pathogens controlled by foliar fungicide sprays by adjusting the parameters alone. Here we focused on pepper, a major crop in Korea in which anthracnose causes severe damage and for which effective resistance management strategies are lacking, and developed a model simulating the increase in the proportion of resistant strains. Further research applying the model to other fruit diseases managed by foliar application — such as apple anthracnose, mango anthracnose and strawberry grey mould — would allow its generalisability to be assessed.

The high elasticity of α~max~ relative to the other parameters indicates that the reduction in the infection efficiency of sensitive strains caused by the fungicide has a strong influence on the change in diseased pepper fruit area in this model. A decrease in the transmission capacity of sensitive strains due to fungicide treatment reflects the efficacy of the fungicide; it can therefore reduce the proportion of resistant strains, but inevitably increases disease incidence. Spray strategies should consequently aim to limit the selective advantage conferred on resistant strains, while incorporating fungicides with different modes of action to keep disease incidence under control. The fact that δ showed high elasticity for disease incidence but low elasticity for the proportion of resistant strains suggests that, although the latent period strongly influences disease development, its effect on the resistant strain ratio is minor. Extending the latent period — for example through host resistance or cultural practice — could therefore reduce incidence irrespective of the level of fungicide resistance.

One limitation of the model is that many simulations rest on assumptions made in the absence of validation data: (1) that initial inoculum is present in all fields; (2) that fungicide application does not increase the mutation rate; and (3) that the half-life of the fungicide is unaffected by environmental factors such as rain, wind and ultraviolet radiation. Given that most pepper growers in Korea apply fungicides against anthracnose, it is reasonable to assume that initial inoculum is present in the field by the time conditions become conducive to disease. Further research is nevertheless needed on the potential increase in mutation rate following fungicide application and on the effects of environmental conditions on the half-life and efficacy of the fungicide.

The prediction of disease incidence was less accurate than that of the resistant strain ratio, with the model overestimating the rate of increase in incidence at Suwon and explaining only 38 % of the variation at Jeonju. One likely reason is that the model tracks diseased fruit area, whereas incidence was recorded in the field as the proportion of diseased fruit, so that the two quantities coincide only under particular lesion-size distributions. In addition, infected fruits dry out and drop from the plant, which removes diseased area from the canopy in a way that the fixed logistic growth curve does not represent. Clarifying the relationship between disease incidence and severity in future work is expected to improve both the precision and the reliability of the model.

Because this study used a single fungicide, it cannot fully reproduce the fungicide programmes that growers actually apply. Developing and validating the model further so that alternation and mixture strategies using fungicides with different modes of action can be simulated would therefore be of considerable help in establishing resistance management strategies. In addition, the effective life of a fungicide — the number of growing seasons over which a single fungicide can be used under a given set of conditions — could be derived by calculating the healthy area duration. Since previous studies have shown a relationship between healthy area duration and crop yield (Waggoner and Berger, 1987; Bryson et al., 1997), deriving the effective life in order to inform resistance management would be a worthwhile extension.

Finally, this study treated strains affected by the fungicide as sensitive and those unaffected as resistant, and thus addressed qualitative resistance. By modelling a range of quantitative resistance levels through graded reductions in infection efficiency, the model could be applied more broadly to general host–pathogen systems rather than being restricted to a single one.

# 5. Conclusions

A process-based model was developed to predict the proportion of pyraclostrobin-resistant *C. scovillei* strains on chili pepper fruit, combining a fruit growth module, an infection module driven by a weather-based infection risk, and a fungicide dynamics module on a degree-day scale. Parameterised with two site-years of field data and validated against two independent site-years, the model reproduced the temporal increase in the ratio of resistant strains reasonably well (*R*² = 0.758–0.980; CCC = 0.857–0.990), although its prediction of disease incidence was less satisfactory. The elasticity analysis identified the maximum proportional reduction in the infection efficiency of sensitive strains (α~max~) as the parameter with by far the greatest influence on both the resistant strain ratio and disease incidence, indicating that the selective advantage conferred on resistant strains is the dominant driver of resistance development in this system. Scenario simulations showed that increasing either the dose or the number of applications of a single QoI fungicide markedly accelerated selection for resistance without a corresponding reduction in disease incidence, underlining the need to combine fungicides with different modes of action. By extending a field-validated foliar disease framework to a fruit-infecting pathogen, this model provides a basis for evaluating fungicide resistance management strategies in pepper anthracnose and, with appropriate re-parameterisation, in comparable fruit disease systems.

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
