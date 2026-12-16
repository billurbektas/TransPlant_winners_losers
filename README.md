<!-- README.md is generated from README.Rmd by the last line of analysis/10_figures.R
     (knitr::knit). Edit README.Rmd, never README.md. Every number below is computed
     from data/derived/ when the file is knitted. -->



# TransPlant winners and losers

The analysis for the TransPlant "winners and losers" manuscript: which plant species gain and which lose when whole turfs are moved down an elevation gradient, and where the variation in their responses among experiments comes from. Every number and figure here is produced by the code in this repository; this page is the realized version of the analysis plan, step by step, with the decisions taken along the way, the modelling code and the figures in the order the analysis produces them.

## Contents

- [Motivation](#motivation)
- [The analysis at a glance](#the-analysis-at-a-glance)
- [The questions (Fig 1)](#the-questions)
- [Data and selection](#data-and-selection)
- [Q1. Time: is a species' response stable from year to year?](#q1-time)
- [Q2. Consistency: which species win or lose everywhere?](#q2-consistency)
- [The experiments in climate space](#the-experiments-in-climate-space)
- [Q3 and Q4. The ladder: what explains and what predicts the response?](#q3-and-q4-the-ladder)
- [Colonizers: the second way of winning](#colonizers)
- [Pathways: who wins, who loses, who arrives](#pathways)
- [The coefficients, residents beside colonizers](#the-coefficients)
- [Repository structure](#repository-structure)
- [Running the analysis](#running-the-analysis)
- [Data and citation](#data-and-citation)

## Motivation

Predicting which plant species will gain and which will lose under climate change is complicated by the variability of species responses: the same species increases in abundance at one site and decreases at another. This variation is commonly described as context dependency. As long as its sources remain unidentified, it limits our ability both to understand species responses to climate change and to predict them for sites that have not been studied. Ideally, the response of a species at a new site would be predictable from attributes that are commonly known, the environment of the site and the characteristics of the species, without the species having been observed under warming there. Whether this is possible depends on where the variation comes from. Three sources may contribute to this variation, and the order in which they are considered matters. The first is time, which can be confounded with context: because species respond to climate change along transient trajectories, the same species observed at different moments along its trajectory may appear to respond differently while following a single curve. The second source is the environment, the warming itself and the background temperature and precipitation under which it occurs: a species that responds consistently, for example losing more cover the drier the site, will nonetheless appear as a winner at a wet site and as a loser at a dry one, so that apparent inconsistency may reflect a consistent response observed in different contexts. The third source is the species itself. Species may differ in their response to a given environment, and these differences may or may not be captured by measurable species properties such as functional traits, growth form, evolutionary relatedness or climatic niche.

Here, we use a network of 42 whole-community downslope transplant experiments along 20 elevation gradients across the Northern Hemisphere, with vegetation surveys spanning 3 to 9 years after transplantation [P1], to quantify the response of every species to warming in every experiment and to ask where the variation in this response among experiments comes from. The quantity we examine is the response of a species to warming in a given experiment, and context dependency is the variation of this quantity among experiments beyond sampling error. For winning we define two pathways, resident species that increase their relative abundance in the warmed community and species of the destination vegetation that colonize it, and we analyse the two pathways separately for each of the questions below. Specifically, we ask: (1) Are warming winners and losers within experiments consistent over time since warming began? (2) Across experiments, are some species consistent winners or consistent losers, and how much does a species' response vary among experiments beyond sampling error? (3) How much of this variation is explained, within the experiments studied, by the environment, that is the warming applied and the background climate of the destination, how much by species responding each in their own way, and how much of that by species' properties, their functional traits, growth form, phylogenetic position or climatic niche? (4) How well do the same sources predict the responses of species in a gradient where no experiment has been done? Question 3 thus asks for explanatory power and question 4 for predictive power, which is what is available for a mountain not yet studied.

## The analysis at a glance

| Step | What it does | Result |
|---|---|---|
| [P1–P7](#data-and-selection) | Community, taxonomy, traits, phylogeny, climate and niche prepared once, every join on the TNRS-resolved name | 43 experiments kept from 44 |
| [01](#data-and-selection) | Relative cover; pool rule (who is a resident, who a potential colonizer); pool-size rule | 42 experiments, 1,004 resident and 402 colonizer species × experiment |
| [02](#q1-time) | One `glmmTMB` per experiment; warmed − origin-control contrast per species, per year and over years | 1,004 resident strengths |
| [03](#q1-time) | Year-specific classes at years 2, 3, 4, 6; sign agreement and concordance between adjacent years | concordance 0.54 (years 2 to 3), 0.78 (3 to 4) |
| [03b](#q1-time) | Strength re-averaged over years 3 and later, the strength used downstream | correlation with the all-years strength 0.88 |
| [04](#q2-consistency) | Per species pooled strength and among-experiment variance; prediction interval against zero | 2 consistent winners, 6 consistent losers, 66 context-dependent of 74 species |
| [05](#q3-and-q4-the-ladder) | Eleven meta-regressions without abundance, Null to Species-specific responses to one property at a time (Tables 1, 2) | τ² from 4.8 &times; 10<sup>-4</sup> (Null) to 4.2 &times; 10<sup>-4</sup> (Species-specific responses) |
| [06](#q3-and-q4-the-ladder) | Leave one gradient out; R² against the Null, Spearman and loser/winner skill per gradient | median held-out R²: Background climate 0.00, Species-specific responses 0.00 |
| [06b](#q3-and-q4-the-ladder) | Random forest on the same rows and folds | higher than the meta-regression at 7 of 17 levels, by at most 0.03 |
| [07a](#colonizers) | Colonizer strength: warmed cover, one `glmmTMB` per experiment; year-specific presence classes | 379 colonizer strengths in 28 experiments |
| [07b](#colonizers) | Step C for colonizers | 1 consistent colonizer among 29 species |
| [07c–07e](#colonizers) | The ladder, its predictions and the forest for colonizers | median held-out R²: Background climate -0.24, Species-specific responses -0.36 |
| [07f](#pathways) | Traits of losers, winners and colonizers, compared pairwise | Fig 5; 9 of 21 comparisons below 0.05 |
| [09](#the-questions) | The concept figure: the experiments in climate space, resident and novel winners and losers at DE Grainau, the four questions | Fig 1 |
| [10](#the-experiments-in-climate-space) | Synthesis figures, appendix and this page | Figs 7, S1, S3, S4, S10a, S10b; Tables S1–S6 |
| [12](reports/12_final_review.md) | Final review: reruns, code, documentation, open issues, statistical weak points | no result changed; decisions listed (3 Nov, on the ladder with abundance) |
| 16 | The ladder without abundance (7 Nov): steps 05 to 10 redone; 8 Nov: Fig 6 is R² and raw heterogeneity, Fig 7 the coefficients, S12 to S22 renumbered | median held-out R² of every resident model between -0.04 and 0.04 |
| 17 | The concept figure as main Fig 1 (16 Dec): the Sankey and the two classifications become Figs 2–4, the climate-space discs (main Fig 4 until then) appendix Fig S10a beside the count pies, Fig S10b | Figs 1–4, S10a, S10b |

![Figure S1](figures/appendix/figS1.png)

**Figure S1.** Data flow from the network database to each analysis. Each box gives the number of experiments, species and species × experiment combinations that remain after the rule written on the arrow above it. The shared steps (grey) split into the resident branch (orange, left), which leads to the classification (Figure 3) and the model comparison (Figures 6 and 7), and the colonizer branch (purple, right), which leads to the colonizer classification (Figure 4) and the colonizer model comparison (Figure S19). The classification boxes count species and their combinations. Table S1 lists what each rule removes.

**Table S1.** What each selection removes. Each row is one rule, in the order the analysis applies it, with the experiments, species and species × experiment combinations it removes and those left. Residents and colonizers split after the pool rule; their later rows count from the row above on their own branch. The table is [`tables/tableS1.csv`](tables/tableS1.csv), written by [`10_figures.R`](analysis/10_figures.R).

| Step | Code | Rule and why | Experiments | Species | Species × experiment |
| --- | --- | --- | --- | --- | --- |
| P1 | [community.R](prep/R/community.R) | Network data, species identified to species level | 44 | 886 | 3340 |
| P1 | [community.R](prep/R/community.R) | Experiments with too short a record are left out (IN_Kashmir, two survey years) | −1 → 43 | −17 → 869 | −31 → 3309 |
| 01 | [01_relative_cover.R](analysis/01_relative_cover.R) | Ferns, horsetails, clubmosses and juniper are left out: lineages far from the flowering plants the questions concern (their cover still counts in the relative-cover denominator) | −0 → 43 | −6 → 863 | −31 → 3278 |
| 01 | [01_relative_cover.R](analysis/01_relative_cover.R) | A species must be established in the controls: recorded in at least two plots in half of the years, or in half of the plots in at least two years | −0 → 43 | −426 → 437 | −1863 → 1415 |
| 01 | [01_relative_cover.R](analysis/01_relative_cover.R) | An experiment needs at least 5 residents for a species to be compared within it (US_Arizona has 4) | −1 → 42 | −8 → 429 | −9 → 1406 |
| 01 | [01_relative_cover.R](analysis/01_relative_cover.R) | Residents: established in the origin controls | 42 | 346 | 1004 |
| 01 | [01_relative_cover.R](analysis/01_relative_cover.R) | Destination pool: established in the destination controls, never recorded in the origin controls | 39 | 236 | 402 |
| 07a | [07a_colonizers.R](analysis/07a_colonizers.R) | Colonizers: an experiment needs at least 5 destination-pool species, as for residents | −11 → 28 | −7 → 229 | −23 → 379 |
| 04 | [04_classification.R](analysis/04_classification.R) | Residents in at least 3 gradients, so that their variation among experiments can be estimated | −3 → 39 | −272 → 74 | −481 → 523 |
| 07b | [07b_classification.R](analysis/07b_classification.R) | Colonizers in at least 3 gradients, as for residents | −4 → 24 | −200 → 29 | −262 → 117 |
| 05 | [05_ladder_fit.R](analysis/05_ladder_fit.R) | Residents with every property (traits, growth form, phylogeny, niche), so all eleven models use the same rows | −0 → 39 | −3 → 71 | −11 → 512 |
| 07c | [07c_ladder_fit.R](analysis/07c_ladder_fit.R) | Colonizers with every property, as for residents | −0 → 24 | −2 → 27 | −7 → 110 |

## The questions

**What and why.** One figure sets out what the analysis asks. Left: the 42 experiments in climate space, each at its destination's June–August temperature and precipitation, coloured by the warming applied. Right: one experiment, DE Grainau (1714 → 773 m), opened up into its two kinds of winners and losers. Residents, the species of the origin controls, win or lose relative cover in the warmed turfs; novel species, the species of the destination controls only, arrive in the warmed turfs or do not. Questions 1 and 2 are Q1 and Q2 below; question 3 is the Pathways and the property models of the ladder; question 4, the prediction of a new gradient, is the leave-one-gradient-out route of Q3 and Q4.

**Decisions.** DE Grainau because all four roles are filled there by species with a CC0 silhouette on PhyloPic (16 Dec): Achillea millefolium, resident winner (+1.6 points of relative cover from year 3 on); Lotus corniculatus, resident loser (-0.6); Plantago lanceolata, novel winner (0.9 points of warmed cover); Cynosurus cristatus, in the colonizer pool but never in a warmed turf. The point to be predicted is illustrative and sits inside the cloud of experiments, so that the prediction does not read as extrapolation. The silhouettes are fetched once by `prep/phylopic_silhouettes.R` (outside the project library) and stored in `data/derived/prep/`.

![Figure 1](figures/main/fig1.png)

**Figure 1.** Resident and novel winners and losers across the transplant experiments, and the questions asked. Left: each disc is one of the 42 experiments, placed at its destination's June–August mean temperature and June–August precipitation (log scale, monthly CHELSA data averaged over the experiment's years), coloured by the experimental warming (destination minus origin June–August temperature), and named by its gradient and origin → destination elevation; experiments sharing a destination climate fan out around a black dot. Right: in one experiment (DE Grainau, ringed), a resident winner has higher and a resident loser lower relative cover in warmed communities than in origin controls; a novel winner colonizes the warmed communities and a novel loser does not. Questions: (1) Are winners and losers consistent over time? (2) Are they consistent within and across experiments? (3) Do they differ in their properties? (4) Given the background climate, the warming and the properties of the species, can we predict the winners and losers of a new gradient (dashed disc, illustrative)? Silhouettes from PhyloPic: Achillea millefolium by Seraina Lisa Cappelli (CC0 1.0); Lotus corniculatus by Alexander Neubauer (CC0 1.0); Plantago lanceolata by Guillaume Dera (CC0 1.0); Cynosurus cristatus by Guillaume Dera (CC0 1.0).

Code: [`09_concept_figure.R`](analysis/09_concept_figure.R) · [`prep/phylopic_silhouettes.R`](prep/phylopic_silhouettes.R) · report [09](reports/09_concept_figure.md)

## Data and selection

The community data are the TransPlant network database (`data/transplant_network_clean.sqlite`). Its taxonomy columns are never used: every name is resolved once with `tidyTRY::resolve_species()` (TNRS, WCVP), and decisions on names that TNRS cannot settle sit in reviewed ledgers under `prep/config/`. The preparation is a `targets` pipeline in [`prep/`](prep/) with one target per preparation step (P1 community and taxonomy, P2 TRY traits, P3 growth form and phylogeny, P4 climate, P6 niche from our own GBIF download, P7 trait checks).

- **Experiments.** IN_Kashmir is excluded at P1 (two survey years). The pool-size rule below then removes US_Arizona (four residents), which leaves 42 experiments in 20 gradients.
- **Pools** (step 01, decided 2 Nov). A species is a *resident* of an experiment if it is recorded in the origin controls in at least two plots in half of the years, or in half of the plots in at least two years; a *colonizer* if it meets the same rule in the destination controls and was never recorded in the origin controls. An experiment needs at least 5 residents (5 colonizers for the colonizer analyses).
- **Species across experiments.** The classification (Q2) and the ladder (Q3, Q4) use species found in at least 3 gradients; the ladder further keeps only species that carry every property, so that all eleven models are fitted to the same rows (512 resident effects of 71 species in 39 experiments).
- **Relative cover** is computed over all vascular cover of a plot-year, unidentified and genus-level records included (decided 28 Oct).

Properties: LDMC, LMA and vegetative height from TRY, screened for outliers and unit slips (Fig S2); graminoid and woody growth form; the first three phylogenetic eigenvectors (PEV1–3, Fig S3, Table S4); the thermal and precipitation optima from GBIF occurrences and CHELSA (bio10, bio18). Their distributions and the check of the niche climatology against the experiments' own climate are in Fig S4.

![Figure S2](figures/appendix/figS2.png)

**Figure S2.** Screening of the TRY trait records. Every record of leaf dry matter content (LDMC, g g⁻¹), leaf mass per area (LMA, mg mm⁻²) and vegetative height (m), in its natural units on a log-spaced axis; the number of records is on a square-root scale. Grey records were kept. Coloured records were removed: outliers more than 3.5 robust standard deviations from their species' median on the log scale (yellow), unit slips of about 10, 100 or 1000 times their species' median (orange), records that are both (pink), all records of the seven tree species (green), and species × trait values set to missing after review (blue).

![Figure S3](figures/appendix/figS3.png)

**Figure S3.** Phylogenetic axes of the analysed species. Phylogenetic eigenvector 1 (PEV1) against (a) PEV2 and (b) PEV3, one point per species, graminoids in gold and other species in grey; the species at the extremes of each axis are named. (c) Share of the positive variation in phylogenetic distances captured by each of the first ten eigenvectors; the three axes used as the phylogeny property are dark. Table S4 lists the families at each end of each axis.

![Figure S4](figures/appendix/figS4.png)

**Figure S4.** Distributions of the predictors before standardization, and checks of the niche climatology. Across the 42 experiments: (a) destination June–August mean temperature, (b) experimental warming, the difference in June–August temperature between destination and origin, and (c) destination June–August precipitation. Across the 1,004 resident species × experiment: initial abundance, log(% cover + 1) at the first survey, in (d) origin and (e) destination controls; it is computed but enters no model (7 Nov). Across resident species: (f) LDMC, (g) LMA, (h) vegetative height, (i) thermal optimum and (j) precipitation optimum. Panels c, f–h and j have log axes; the number of values is given in each axis label. (k) CHELSA bio10 against the destination June–August temperature used in the models and (l) CHELSA bio18 against the destination June–August precipitation; dashed lines are 1:1.

![Figure S5](figures/appendix/figS5.png)

**Figure S5.** Assignment of species to the resident and colonizer pools. A species is kept in an experiment's pool if it is recorded in the control group in at least two plots in half of the years, or in half of the plots in at least two years: in the origin controls for residents, in the destination controls for colonizers, which must also be absent from the origin controls. (a) Each species × experiment recorded in the control group, by its number of plot-year records there (40 or more in the last bar): kept (green), failing the pool rule (grey), destination species recorded in the origin controls (orange), and in an experiment with fewer than five residents (red). (b) The same categories counted. (c) Species recorded in each experiment's origin controls, kept (green) and left behind; the dashed line marks the five residents an experiment needs. (d) Kept species by the number of gradients in which they occur, residents (green) and colonizers (purple); the dashed line marks the three gradients required by the classification and the model ladder, and pale bars are species left out of them.

![Figure S6](figures/appendix/figS6.png)

**Figure S6.** Number of resident species per experiment. The dashed line marks the pool-size rule of five residents; the one experiment below it, US_Arizona, is excluded.

Code: [`prep/`](prep/) · [`analysis/01_relative_cover.R`](analysis/01_relative_cover.R) · report [`reports/01_relative_cover.md`](reports/01_relative_cover.md)

## Q1. Time

**What and why.** A species' response to warming in one experiment is the difference in relative cover between warmed turfs and turfs replanted at their origin. One mixed model per experiment gives this difference per species and per year (for Q1) and averaged over years (the *losing-winning strength*, for everything after). If those differences still move from year to year, comparing experiments would compare moments of a trajectory, so time is settled first.

**Decisions.**
- One model per experiment, not one across experiments: every contrast is identified within an experiment anyway, and the error variance differs between them (23 Oct).
- One residual variance per species (`dispformula = ~ species`, 30 Oct): with one per experiment every species of an experiment got the same SE.
- Degrees of freedom are the plots (control + warmed − 2), because warming is applied to whole plots (30 Oct).
- Year-specific classes at years 2, 3, 4 and 6; year 1 left out as transplant shock (30 Oct).
- Agreement between adjacent years rises from year 3, so the strength used downstream averages years 3 and later (step 03b, 30 Oct); the all-years strength is kept as a sensitivity (Figs S7, S9).

**Model code** ([`R/fit_experiment.R`](R/fit_experiment.R)):

```r
m <- glmmTMB::glmmTMB(relative_cover ~ treatment * year * species + (1 | plot_id:species),
                      dispformula = ~ species, data = d, REML = TRUE)
# year-specific contrast (Step B) and the contrast averaged over years (strength)
em      <- emmeans::emmeans(m, ~ treatment | species * year, df = df_plots)
by_year <- emmeans::contrast(em, method = "revpairwise")          # warmed - origin_control
em_mean <- emmeans::emmeans(m, ~ treatment | species, df = df_plots)
strength <- emmeans::contrast(em_mean, method = "revpairwise")
# step 03b: the same fits, averaged over years 3 and later
em_y3 <- emmeans::emmeans(m, ~ treatment | species, at = list(year = years_3_on), df = df_plots)
strength_y3 <- emmeans::contrast(em_y3, method = "revpairwise")
# agreement between adjacent years (step 03)
DescTools::CCC(contrast_year_a, contrast_year_b)$rho.c$est
```

![Figure 2](figures/main/fig2.png)

**Figure 2.** Temporal consistency of winners, losers and colonizers. (a) Resident species: each species × experiment is classified at years 2, 3, 4 and 6 after transplantation from its year-specific difference in relative cover between warmed and origin-control turfs, as a significant loser (dark orange), non-significant loser (light orange), non-significant winner (light green) or significant winner (dark green). Stratum height is the number of species × experiment in each class, drawn to one scale across years, so that columns shrink as shorter experiments drop out. Ribbons follow the same species × experiment between years; ribbons that change sign are labelled with their count and the share of their starting class. Below each gap: the share of species × experiment whose difference kept its sign, and Lin's concordance correlation coefficient between the two years' differences, which is 1 only if every species × experiment had the same strength in both years. (b) Colonizing species, the species of the destination vegetation, classified from their year-specific relative cover in warmed turfs as absent, present but not significantly above zero, or present (purple); the numbers below each gap are the share whose presence agreed and the concordance correlation of warmed cover. Year 1 is omitted as transplant shock.

![Figure S7](figures/appendix/figS7.png)

**Figure S7.** Losing-winning strength averaged over all survey years. Top: distributions of strength, the difference in relative cover between warmed and origin-control turfs estimated by one mixed model per experiment, and of its standard error, across the 1,004 resident species × experiment. Bottom: strength against its standard error. Positive values indicate higher relative cover in warmed than in origin-control turfs.

![Figure S8](figures/appendix/figS8.png)

**Figure S8.** Temporal consistency of the residents occurring in at least three gradients, the species of the classification (Figure 3) and the model ladder (Figure 6). As Figure 2a: each species × experiment is classified at years 2, 3, 4 and 6 as a significant or non-significant loser or winner; ribbons follow the same species × experiment between years, and the boxes give the sign agreement and Lin's concordance correlation coefficient between adjacent years.

![Figure S9](figures/appendix/figS9.png)

**Figure S9.** Losing-winning strength averaged over years 3 and later, the strength used in all downstream analyses. (a) Strength from year 3 against strength over all years (Figure S7), one point per resident species × experiment; the line is 1:1. (b) Distributions of strength from year 3 and of its standard error, in relative cover (proportion).

Code: [`02_strength.R`](analysis/02_strength.R) · [`03_temporal.R`](analysis/03_temporal.R) · [`03b_strength_y3.R`](analysis/03b_strength_y3.R) · reports [02](reports/02_strength.md), [03](reports/03_temporal.md), [03b](reports/03b_strength_y3.md)

## Q2. Consistency

**What and why.** For each species in at least 3 gradients, its strengths across experiments are pooled into one mean with its own among-experiment variance τ²<sub>s</sub>, the species' context dependency beyond sampling error. A species whose prediction interval for a new experiment lies wholly below zero is a consistent loser, wholly above zero a consistent winner, otherwise context-dependent.

**Decisions.**
- Fixed species means with one τ² per species, which equals one model per species (30 Oct): the planned joint model with a species random intercept collapsed every mean to the grand mean.
- The prediction interval carries both τ²<sub>s</sub> and the uncertainty of the mean: μ<sub>s</sub> ± 1.96 √(τ²<sub>s</sub> + SE(μ<sub>s</sub>)²).
- Eligibility by gradients (≥ 3), residents and colonizers alike (2 Nov).

**Model code** ([`04_classification.R`](analysis/04_classification.R)):

```r
# one model per species: intercept = pooled strength mu_s, ~ 1 | effect_id = tau2_s
m <- metafor::rma.mv(yi = strength, V = strength_se^2, random = ~ 1 | effect_id,
                     data = d_species, method = "REML")
predict(m)   # pi.lb, pi.ub: the prediction interval against zero
```

![Figure 3](figures/main/fig3.png)

**Figure 3.** Consistent winners, consistent losers and context-dependent species among residents. (a) Each row is a resident species occurring in at least three gradients: the point is its pooled losing-winning strength across experiments, coloured by class, and the line its prediction interval for a new experiment, μ ± 1.96 √(τ² + SE²), which carries both the species' variance among experiments (τ²) and the uncertainty of its pooled strength. A species whose interval lies entirely below zero is a consistent loser, entirely above zero a consistent winner, and otherwise context-dependent. Lines are shaded by the number of gradients the species occurs in, and the numbers give gradients (experiments). Context-dependent species with a pooled strength between −0.005 and 0.005 are omitted, and their number is given. (b, c) The species with the highest and the lowest pooled strength among those found in the most gradients: one row per experiment, labelled by country and the elevation of origin and destination, with an arrow from the species' mean relative cover in origin-control turfs (hollow) to its cover in warmed turfs (filled), years 3 and later.

Code: [`04_classification.R`](analysis/04_classification.R) · report [04](reports/04_classification.md)

## The experiments in climate space

**What and why.** Appendix Figs S10a and S10b lay the outcomes over the experiments' climate (the climate space without outcomes is the left of Fig 1), for the species the models use: the ladder rows, species in at least 3 gradients with every property (512 resident and 110 colonizer effects). Each experiment sits at its destination's summer temperature and precipitation. Its disc is coloured by the residents' net change, the sum of their losing-winning strengths with the sign kept, and ringed in purple by the colonizers' gain, their total warmed cover; both are percentage points of the warmed turf from year 3 on. Summing with the sign kept lets sampling noise cancel; a colonizer was never recorded in the origin controls, so its warmed cover is also its change. The modelled residents lose cover in 29 of the 39 experiments where they occur (median -6.1 points); colonizers gain cover in 22 of the 24 experiments with modelled colonizers.

**Decisions.** The modelled effects only, as discs of net change and colonizer gain, not pies of cover shares (3 Nov): a pie of summed magnitudes would add noise to both sides and imply a closed budget. The counts of losers, winners and colonizers over all classified effects are Fig S10b (2 Nov). Discs and pies at their true climate; experiments sharing a destination fan out around a black dot.

![Figure S10a](figures/appendix/figS10a.png)

**Figure S10a.** The experiments in climate space, and how much cover the modelled residents lost or gained and the colonizers took. Each disc is one experiment, placed at its destination's June–August mean temperature and June–August precipitation (log scale), both from monthly CHELSA data averaged over the experiment's years. Only the species × experiment effects of the model ladders enter: species found in at least 3 gradients that carry every property. The fill is the residents' net change, the sum of their losing-winning strengths in that experiment, in percentage points of relative cover in warmed turfs from year 3 on: orange where they lost cover, green where they gained, white near zero; changes beyond ±30 points are drawn at full colour, and grey discs have no modelled residents. The purple ring is the colonizers' gain, the summed relative cover of the modelled colonizing species in warmed turfs from year 3 on, its width proportional to the gain; discs without a ring have no modelled colonizers or none with cover. Experiments that share a destination fan out around a black dot at the shared climate. Labels name the gradient, with a letter where a gradient holds several experiments, and are coloured by the experimental warming, the difference in June–August temperature between destination and origin; the key on the right gives the origin and destination elevations, from the strongest to the weakest warming. Pies counting losers, winners and colonizers over all classified effects are Figure S10b.

![Figure S10b](figures/appendix/figS10b.png)

**Figure S10b.** The experiments in climate space with species counts. Each pie is one experiment, placed as in Figure S10a, and counts all classified species × experiment effects: resident species with a negative (losers, orange) or positive (winners, green) losing-winning strength from year 3 on in that experiment, and colonizing species with warmed cover above zero (purple; 703, 301 and 264 effects in total). Experiments with fewer than five colonizing species have no colonizer slice.

Code: [`10_figures.R`](analysis/10_figures.R) · report [10](reports/10_figures.md)

## Q3 and Q4. The ladder

![Figure S11](figures/appendix/figS11.png)

**Figure S11.** Where each variance component of the ladder comes from, on a toy table of three species in two experiments. (1) The six strengths, one bar per species in one experiment. (2) Each strength taken apart as the grand mean plus a species piece (gold, the same for a species in every experiment), an experiment piece (light grey, the same for every species of an experiment) and a leftover (dark grey); the whisker is the sampling error of the strength (blue), known and accounted for before anything counts as leftover. (3) The variance of each kind of piece is one bar of Figure 6b: adding the species and then the experiment random intercept moves their pieces out of the leftover into bars of their own, and the total stays the same; what is left is the species × experiment component τ². (4) Which information can shrink which component: a property's main effect the intercept piece of H<sub>species</sub>, its interactions with climate the slope piece, species-specific climate slopes the species × experiment component, and warming and destination climate, one value per experiment, only the experiment component σ²<sub>experiment</sub>. Toy numbers, with the sampling error set to zero in (3) so that the pieces add up exactly.

**What and why.** The strengths of the ladder species are explained by a fixed sequence of meta-regressions, without initial abundance (7 Nov), each read against the one before (Tables 1 and 2). All are fitted by REML with `rma.mv()` in metafor, with the squared standard errors of the strengths as known sampling variances.

**Table 1.** The nested meta-regressions. Models are listed from the simplest to the richest, and each one contains all the terms of the one above it, so that the name of a model is the set of terms it adds.

| Model | Fixed effects | Random effects |
|---|---|---|
| Null | intercept | intercepts for species, experiment and species × experiment combination |
| Experimental warming | intercept + warming | as Null |
| Background climate | as Experimental warming, plus temperature + precipitation + warming × temperature + warming × precipitation + temperature × precipitation + warming × temperature × precipitation | as Null |
| Species-specific responses | as Background climate | as Null, plus a slope for each species on warming, temperature, precipitation and temperature × precipitation, fitted as independent |
| Property: LDMC, LMA, Height, Graminoid, Woody, Phylogeny, Niche | as Background climate, plus each property separately: property + property × warming + property × temperature + property × precipitation + property × temperature × precipitation | as Species-specific responses |

**Table 2.** The comparisons between consecutive models. Each comparison is named after the model it introduces, states the question it asks about context dependency and the variance component whose change answers it.

| Comparison | Models compared | Does a species' response vary among experiments… | Answered by |
|---|---|---|---|
| Experimental warming | Null vs. Experimental warming | … because they warm by different amounts? | drop in σ²<sub>experiment</sub>, the shift shared by all species of an experiment |
| Background climate | Experimental warming vs. Background climate | … because the same warming happens in different climates? | drop in σ²<sub>experiment</sub> beyond experimental warming, τ² unchanged |
| Species-specific responses | Background climate vs. Species-specific responses | … because each species responds in its own way to the same warming and climate? | variation moves from τ² into the slope piece of the among-species component, so that part of what looked like context dependency is species responding each in their own way. Ceiling for the property comparison |
| Property (LDMC, LMA, Height, Graminoid, Woody, Phylogeny, Niche) | Species-specific responses vs. each property model | … because the way a species responds follows a trait, growth form, lineage or niche it shares with other species? | drop in the among-species component, intercept piece for average response and slope piece for response to climate, τ² and σ²<sub>experiment</sub> unchanged |

The heterogeneity of each model is split into the experiment component σ²<sub>experiment</sub>, the species × experiment component τ² and the species variance H<sub>species</sub> (intercept and slope pieces); Figure 6b shows their raw values, Figure S13 how each changes at each comparison of Table 2. For Q4 every gradient with at least 5 effects is held out in turn, the model refitted on the others, and its held-out strengths predicted from the fixed effects plus, for Species-specific responses, each species' deviation learned in the other gradients. Each level is scored per gradient by R² against the Null model on that gradient, Spearman's ρ and loser/winner skill, and summarised by medians.

**Decisions.**
- W, T, P are the warming (destination − origin summer temperature), destination summer temperature and summer precipitation.
- No model carries initial abundance (7 Nov). A0, log(% cover + 1) in the first survey of the origin and destination controls, is still computed (step 01, Fig S4) but not modelled.
- Experimental warming and Background climate predict one value per experiment, so they have no Spearman or skill: within a gradient they would rank experiments, not species (2 and 7 Nov).
- The T, P, TP slope block is diagonal in every slope model (1 Nov): the general structure did not converge.
- Property models start their variance components at those of Species-specific responses on the same rows and are fitted with optim BFGS, in sample and in every fold (7 Nov): from metafor's default start the LDMC model converged neither with nlminb nor with bobyqa, and the other six property models reach the same optimum from either start.
- One set of rows for the whole ladder, the species with every property (2 Nov).
- R² against the Null on the same gradient, medians over the 16 scored gradients (2 Nov), instead of one shared yardstick.
- Species deviations are computed by hand from the fitted variance components (metafor gives no BLUPs for a diagonal slope block, 2 Nov).
- Model-based (REML Wald) intervals for the coefficients (2 Nov).
- Random forest as a check on shape: the same rows, predictors and folds, no case weights, one setting chosen by out-of-bag R², held-out values only (2 Nov).

**Model code** ([`R/fit_model.R`](R/fit_model.R), [`05_ladder_fit.R`](analysis/05_ladder_fit.R), [`R/species_deviation.R`](R/species_deviation.R), [`06b_forest.R`](analysis/06b_forest.R)):

```r
re_base   <- list(~ 1 | species, ~ 1 | experiment_id, ~ 1 | effect_id)
re_slopes <- c(re_base, list(~ 0 + W | species, ~ 0 + T + P + TP | species))
f_warm    <- ~ W                                     # Experimental warming
f_env     <- ~ W * T * P                             # Background climate; with re_slopes, Species-specific responses
f_height  <- update(f_env, ~ . + height_z + height_z:W + height_z:T + height_z:P + height_z:TP)

sp <- metafor::rma.mv(yi = strength, V = strength_se^2, mods = f_env, random = re_slopes,
                      struct = c("GEN", "GDIAG"), data = rows, method = "REML", sparse = TRUE)
# property models start from the Species-specific responses variance components (7 Nov;
# in the scripts, values at the boundary are first lifted to 1e-8 so that the optimiser can leave them)
m <- metafor::rma.mv(yi = strength, V = strength_se^2, mods = f_height, random = re_slopes,
                     struct = c("GEN", "GDIAG"), data = rows, method = "REML", sparse = TRUE,
                     control = list(optimizer = "optim", optmethod = "BFGS", sigma2.init = sp$sigma2,
                                    tau2.init = sp$tau2, gamma2.init = sp$gamma2))

# held out: fixed part + the species' deviation learned in the other gradients
b   <- D %*% t(Z) %*% solve(M, y - X %*% beta)            # BLUPs, by hand (blup())
r2  <- 1 - mean((predicted - observed)^2) / mean((null_predicted - observed)^2)

# random forest, the same rows and folds
rf <- ranger::ranger(x = train[vars], y = train$strength, num.trees = 3000,
                     mtry = mtry, min.node.size = node, replace = TRUE,
                     respect.unordered.factors = "order")  # no case weights
```

![Figure 6](figures/main/fig6.png)

**Figure 6.** How well each model explains the losing-winning strength, how well it predicts it for an unseen gradient, and how much variation it leaves unexplained. Models from left to right (Table 1): Null; Experimental warming; Background climate, warming with destination temperature and precipitation; Species-specific responses, the same with species-specific intercepts and climate slopes; and one model per species property added to Background climate with the species terms kept (species-specific + property, one property at a time): leaf dry matter content (LDMC), leaf mass per area (LMA), vegetative height, graminoid and woody growth form, phylogenetic position (eigenvectors 1–3) and climatic niche (thermal and precipitation optima). (a) R² against the Null model on the same gradient, on the 16 gradients with at least five effects: half violins of the gradient values in sample (grey, model fitted to all gradients) and for the gradient held out of the fit (blue), with medians as large points and numbers; dashed lines are the Species-specific responses medians. The Null is zero by construction and not drawn. (b) Heterogeneity, the variation left unexplained by each model (×10⁻⁴): context dependency (grey), stacked as the experiment component σ²<sub>experiment</sub> (light) under the species × experiment component τ² (dark), and the variance among species in their fitted response (H<sub>species</sub>, gold), stacked as the intercept piece (average differences among species) and the slope piece (differences in climate response). Every model is fitted on the same 512 effects; dashed lines carry the Species-specific responses values across the property models. Spearman's ρ and loser/winner skill are in Figure S12, the change in each component at each comparison of Table 2 in Figure S13.

![Figure S12](figures/appendix/figS12.png)

**Figure S12.** How well each resident model ranks species and separates losers from winners. Models as in Figure 6. (a) Spearman's rank correlation within the gradient and (b) loser/winner skill, loser recall plus winner recall minus one, on the 16 gradients with at least five effects: half violins of the gradient values in sample (grey) and for the gradient held out of the fit (blue), with medians as large points and numbers; dashed lines are the Species-specific responses medians. Experimental warming and Background climate predict one value per experiment and have neither. The property models' fixed-effect predictions often call every species of a gradient a loser, which gives a skill of exactly zero there.

![Figure S13](figures/appendix/figS13.png)

**Figure S13.** Change in each kind of unexplained variation at each comparison of Table 2, residents. Each column is a model compared with the one it adds to: Experimental warming with Null, Background climate with Experimental warming, Species-specific responses with Background climate, and each property model with Species-specific responses. Rows: (a) the total unexplained variation, the sum of the four components below; (b) the experiment component σ²<sub>experiment</sub>, the shift shared by all species of an experiment; (c) the species × experiment component τ²; (d) the among-species component, intercept piece (species differ in average response); (e) its slope piece (species differ in response to climate). Bars are the change (×10⁻⁴) against the compared model, with the percentage of that model's value; green labels mark a reduction, rust an increase; "new" marks a component the compared model does not have, and a flat tick a component that is zero in both. The purple arrows mark the one comparison where variation is moved by design: giving each species its own climate response moves variation from τ² and the intercept piece into the slope piece (1.28 × 10⁻⁴). Elsewhere, small changes in components a comparison cannot reach are re-estimation, not transfer. Each row has its own scale.

![Figure S14](figures/appendix/figS14.png)

**Figure S14.** Fixed effects of the resident models. (a) Standardized effects of the Background climate model on losing-winning strength: warming, destination temperature and precipitation and their interactions. (b) Property terms, each from its own model fitted on top of the model in (a) with species-specific intercepts and climate slopes: the property and its interactions with warming, temperature, precipitation and temperature × precipitation. Phylogenetic eigenvectors 1–3 and the thermal and precipitation optima are fitted together and shown in one panel each. Points are estimates and lines model-based (REML Wald) 95% intervals; filled points indicate intervals that exclude zero. Effects are per standard deviation of the predictor.

![Figure S15](figures/appendix/figS15.png)

**Figure S15.** Fit and prediction of every resident model, gradient by gradient. Rows are the 16 gradients with at least five effects, ordered by destination temperature (coldest at the top); columns are the models, followed by each property model with species-specific deviations (+ species). (a, b) R² against the Null model on the same gradient, (c, d) Spearman's rank correlation between observed and predicted strength within the gradient, and (e, f) loser/winner skill, loser recall plus winner recall minus one; (a, c, e) in sample and (b, d, f) for the gradient held out of the fit. Blue cells are better and red cells worse than zero; colours are capped at ±1, and grey cells are undefined because the model predicts one value per gradient or per experiment (Spearman for the Null, Experimental warming and Background climate, skill for the last two).

![Figure S16](figures/appendix/figS16.png)

**Figure S16.** Random forests beside the meta-regressions, residents. For each model of the ladder, (a) R² against the Null meta-regression on the same gradient, (b) Spearman's rank correlation and (c) loser/winner skill on each of the 16 gradients held out of the fit, for the meta-regression (blue, left) and a random forest on the same rows, predictors and folds (orange, right). Half violins show the distribution over gradients, small points the gradients, and large points and numbers the medians. The forests use no case weights and one setting of minimum node size and number of candidate predictors, chosen by out-of-bag R² over all models. The Null is not drawn; Experimental warming and Background climate have no Spearman or skill because they predict one value per experiment.

Experimental warming and Background climate take up the shift shared by all species of an experiment: σ²<sub>experiment</sub> changes by -81% with warming and by -100% with background climate, while τ² stays within 3% (Figure S13). Giving species their own climate response lowers τ² by 14%. Held out, the median R² is 0.01 for Experimental warming, 0.00 for Background climate and 0.00 for Species-specific responses (0.16 in sample); the properties reach -0.04 to 0.04. The forest is higher than the meta-regression at Background climate, Graminoid, Height, LDMC, Niche, Phylogeny, Woody (median of the per-gradient differences; at most 0.03).

Code: [`05_ladder_fit.R`](analysis/05_ladder_fit.R) · [`06_ladder_predict.R`](analysis/06_ladder_predict.R) · [`06b_forest.R`](analysis/06b_forest.R) · reports [05](reports/05_ladder_fit.md), [06](reports/06_ladder_predict.md), [06b](reports/06b_forest.md)

## Colonizers

**What and why.** The second way of winning is arriving. A colonizer's strength in an experiment is its relative cover in the warmed turfs, years 3 and later, estimated with the residents' model terms on the warmed plots alone. The colonizers then run through the same steps as the residents: year-specific presence classes (Fig 2b), Step C (Fig 4), the ladder fitted and predicted (Figs S18–S21) and the forest (Fig S22).

**Decisions.**
- Warmed plots only (2 Nov): a contrast against the destination controls measures the lag, not arrival.
- A species never recorded in an experiment's warmed plots is a measured absence: strength 0, SE 0 (2 Nov); 44 species were never present in any warmed plot.
- Where the per-species residual variance cannot be estimated, the experiment's error is used (2 Nov).
- At least 5 colonizers per experiment (28 of 42 experiments).
- The propagule pressure A0 is the species' mean destination-control relative cover over every plot and year (2 Nov), log(100 × cover + 1) as the residents' A0 (3 Nov), standardised across all 379 colonizer effects; it is computed but, as for residents, enters no model (7 Nov).
- Properties on the residents' scale, so both pools share one standardisation (2 Nov).
- No loser/winner skill (no loser class); an R² below −100 is taken out and listed (2 Nov).
- Folds and property models as for residents: property models and folds warm-started from Species-specific responses (7 Nov); a fit that converges with no optimizer is left out and named in the report (2 Nov).

**Model code** ([`07a_colonizers.R`](analysis/07a_colonizers.R)):

```r
m <- glmmTMB::glmmTMB(relative_cover ~ year * species + (1 | plot_id:species),
                      dispformula = ~ species, data = warmed_plots, REML = TRUE)
strength <- emmeans::emmeans(m, ~ species, at = list(year = years_3_on), df = df_plots)
# the ladder as for residents (Table 1), without abundance
```

![Figure 4](figures/main/fig4.png)

**Figure 4.** Consistent colonizers, context-dependent colonizers and consistent non-colonizers. (a) Each row is a colonizing species occurring in at least three gradients: the point is its pooled relative cover in warmed turfs from year 3 on, across experiments, and the line its prediction interval for a new experiment. A species whose interval lies entirely above zero arrived in every experiment (consistent colonizer); one whose interval reaches zero arrived in some experiments and not in others (context-dependent). Species never present in warmed turfs from year 3 on are consistent non-colonizers, given as a count. Lines are shaded by the number of gradients, and the numbers give gradients (experiments). (b, c) The colonizers with the highest and the lowest pooled warmed cover among those in the most gradients: one row per experiment, with the species' mean relative cover in destination-control turfs (hollow) joined by a line to its cover in warmed turfs (filled).

![Figure S17](figures/appendix/figS17.png)

**Figure S17.** Colonizer strength, the relative cover of a colonizing species in warmed turfs. (a) Warmed cover from year 3 against warmed cover over all years, one point per colonizer species × experiment; the line is 1:1. (b) Distributions of warmed cover from year 3 and of its standard error. Species never recorded in an experiment's warmed turfs are measured absences, with strength and standard error of zero.

![Figure S18](figures/appendix/figS18.png)

**Figure S18.** Fixed effects of the colonizer models. (a) Standardized effects of the Background climate model on relative cover in warmed turfs: warming, destination temperature and precipitation and their interactions. (b) Property terms, each from its own model fitted on top of the model in (a) with species-specific intercepts and climate slopes. Points are estimates and lines model-based (REML Wald) 95% intervals; filled points indicate intervals that exclude zero. Effects are per standard deviation of the predictor, on the residents' scale for the climate and property terms.

![Figure S19](figures/appendix/figS19.png)

**Figure S19.** How well each colonizer model explains colonizer strength, and how well it predicts it for an unseen gradient. As Figure 6, for the 110 colonizer effects of 27 species: (a) R² against the Null model on the same gradient, on the 8 gradients with at least five effects, in sample (grey) and held out (blue), and (b) the heterogeneity left unexplained by each model (×10⁻⁴). Spearman's rank correlation is in Figure S21; there is no loser/winner skill, since colonizers have no losers. An R² below −100 (Woody at CH_Lavey) is left out of panel a; any fold that did not converge would be missing and is listed in the 07d report.

![Figure S20](figures/appendix/figS20.png)

**Figure S20.** Change in each kind of unexplained variation at each comparison of Table 2, colonizers. As Figure S13, for the 110 colonizer effects.

![Figure S21](figures/appendix/figS21.png)

**Figure S21.** Fit and prediction of every colonizer model, gradient by gradient. As Figure S15, for the 8 colonizer gradients with at least five effects: (a, b) R² against the Null model and (c, d) Spearman's rank correlation, (a, c) in sample and (b, d) held out. Values below −10 are printed as "< −10".

![Figure S22](figures/appendix/figS22.png)

**Figure S22.** Random forests beside the meta-regressions, colonizers. As Figure S16, for the 8 colonizer gradients held out of the fit: (a) R² against the Null meta-regression and (b) Spearman's rank correlation, meta-regression (blue, left) and random forest (orange, right).

The ladder rows are 110 colonizer effects of 27 species. Held out, the median R² is 0.00 for Experimental warming, -0.24 for Background climate and -0.36 for Species-specific responses. The colonizer Null is itself a weak reference: the plain mean of the training effects, the forest's Null, reaches a median R² of 0.19 against it, because the many measured absences (strength and SE 0) pull the meta-regression's weighted intercept towards zero (Figure S22).

Code: [`07a_colonizers.R`](analysis/07a_colonizers.R) · [`07b_classification.R`](analysis/07b_classification.R) · [`07c_ladder_fit.R`](analysis/07c_ladder_fit.R) · [`07d_ladder_predict.R`](analysis/07d_ladder_predict.R) · [`07e_forest.R`](analysis/07e_forest.R) · reports [07a](reports/07a_colonizers.md), [07b](reports/07b_classification.md), [07c](reports/07c_ladder_fit.md), [07d](reports/07d_ladder_predict.md), [07e](reports/07e_forest.md)

## Pathways

**What and why.** Do resident winners and colonizers draw on different kinds of species? Step C found too few consistent species for the planned groups, so the figure takes the plan's fallback, with losers added: residents by the sign of their pooled strength (Fig 3), colonizers with pooled warmed cover above zero (Fig 4), one point per species. Each pair of groups is compared for each property (7 Nov): Wilcoxon rank-sum tests for the continuous properties and Fisher's exact tests for the growth-form shares, Holm-corrected over the three pairs of a property; 9 of the 21 comparisons fall below 0.05. The 15 species found among both residents and colonizers make the resident–colonizer comparisons not fully independent, and related species are counted as independent.

![Figure 5](figures/main/fig5.png)

**Figure 5.** Species properties of resident losers, resident winners and colonizers. Residents are grouped by the sign of their pooled losing-winning strength across experiments (Figure 3), and colonizers are those with a pooled warmed cover above zero (Figure 4); one point per species. (a) Leaf dry matter content (LDMC), leaf mass per area (LMA), vegetative height, thermal optimum and precipitation optimum, with the group median as a horizontal bar; log axes except for the thermal optimum. Climatic optima are shown only for species with at least 30 occurrence records. (b) Share of graminoids and of woody species in each group, with group sizes. Brackets in (a) and the lines under (b) compare each pair of groups: Wilcoxon rank-sum tests (a) and Fisher's exact tests (b), Holm-corrected over the three pairs of each property; * p < 0.05, ** p < 0.01, *** p < 0.001, ns not significant. A species that is a resident in some experiments and a colonizer in others appears in both groups.

Code: [`07f_pathways.R`](analysis/07f_pathways.R) · report [07f](reports/07f_pathways.md)

## The coefficients

The Background climate model for each pool, and the trait terms of the Height and LDMC models with residents beside colonizers, all on one axis.

![Figure 7](figures/main/fig7.png)

**Figure 7.** Effects of climate and traits on the response of residents and colonizers. Standardized effects, per standard deviation of the predictor, on losing-winning strength for residents (grey) and on relative cover in warmed turfs for colonizers (purple). (a) Residents and (b) colonizers: the Background climate model, warming, destination temperature and precipitation and their interactions. (c) Vegetative height and (d) leaf dry matter content (LDMC): the trait and its interactions with warming, temperature, precipitation and temperature × precipitation, each from a model that also includes the terms of (a) or (b) and species-specific intercepts and climate slopes. Points are estimates and lines model-based (REML Wald) 95% intervals; filled points indicate intervals that exclude zero. Climate and trait terms are on one scale across pools.

Code: [`10_figures.R`](analysis/10_figures.R) · tables [`tables/`](tables/) (S1 selection, S2 experiments, S3 species, S4 phylogenetic axes, S5 variance components, S6 coefficients); Tables 1 and 2 are in [Q3 and Q4](#q3-and-q4-the-ladder)

## Repository structure

```
PLAN.md, MILESTONES.md             the plan, and the steps with their review status
                                    (local files, not in git)
prep/                               data preparation, a targets pipeline
  _targets.R                          one target per preparation step (P1 to P7)
  R/                                  its functions: community, taxonomy, traits, functional groups,
                                      phylogeny, climate, niche, report
  config/                             reviewed ledgers: name decisions, renames, trait review, trees,
                                      woodiness, phylogeny placements, GBIF keys
  tnrs/                               TNRS cache, so names resolve the same way offline
  provenance/                         checksums and receipts of the external inputs and of the backups made
                                      before the rebuild
  gbif_niche.R, update_tnrs_cache.R,  run by hand outside the pipeline: the GBIF download (P6), the
  phylopic_silhouettes.R              TNRS cache and the Fig 1 silhouettes (PhyloPic, outside renv)
analysis/                           one script per step, run in order, each reading only data/derived/
  01_relative_cover.R ... 07f_pathways.R, 09_concept_figure.R, 10_figures.R
  additional_checks/                  side checks that feed no step (the paused GEN slope check)
R/                                  functions used by two or more scripts: fit_experiment, fit_model,
                                    h_species, species_deviation, metrics_gradient, ladder_figures,
                                    term_labels, cache, md_table
data/                               raw inputs, read only (SQLite network database, TRY export, CHELSA)
  derived/prep/                       the prepared tables
  derived/NN_<step>/                  each step's outputs: tables, fitted models (.rds), fold caches
figures/
  main/                               Figs 1 to 7, each written by the step that makes it
  appendix/                           Figs S1 to S22 (S10 as S10a and S10b), in the order of the analysis,
                                      each written by the step that makes it (S11, the variance box, drawn by hand)
tables/                             Tables S1 to S6 (Tables 1 and 2, the models and comparisons, are in this page)
reports/                            one review report per step; REPORT.qmd collects them
plan_figures/                       the mock figures agreed while planning (local, not in git)
renv.lock                           the locked package environment
```

Each step was planned, run and reviewed on its own branch (`step-NN-<name>`; step 16 on `without-abundance`), with a report under `reports/` that lists its counts, its key table, its figures, the warnings captured and its deviations from the plan. Fitted models are cached under `data/derived/`, so a rerun skips what exists.

## Running the analysis

```sh
Rscript -e 'renv::restore()'
Rscript -e 'targets::tar_make(script = "prep/_targets.R", store = "prep/_targets")'
LANG=en_US.UTF-8 Rscript analysis/01_relative_cover.R   # then 02, 03, 03b, 04, 05, 06, 06b, 07a-07f, 09, 10
# (12 is the record of the 3 Nov review, on the ladder with abundance, and is not rerun)
```

Run from the repository root. A UTF-8 locale keeps the figure labels (τ², ×10⁻⁴) intact. `analysis/10_figures.R` writes this README from `README.Rmd` as its last step.

## Data and citation

- Community data: the TransPlant network database (`data/transplant_network_clean.sqlite`, from TransPlantNetwork/transplant_network_data_cleaning).
- Species occurrences for the climatic niche: GBIF.org (28 October 2026) GBIF Occurrence Download https://doi.org/10.15468/dl.7p28y9 (download key 0011587-261023074918325). This DOI must be cited in the methods and the data availability statement; GBIF deletes downloads that are not cited after 28 April 2027.
- Climate: CHELSA V2.1. Traits: the TRY database export.
