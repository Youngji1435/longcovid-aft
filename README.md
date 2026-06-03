# Long COVID symptom duration: an accelerated failure time analysis

Reproducible analysis code for the manuscript on the duration of post-COVID
symptoms in a Korean prospective cohort. We compare time to symptom resolution
between SARS-CoV-2–infected participants and uninfected controls using
**accelerated failure time (AFT)** models, with **inverse-probability
weighting (IPW)** and **propensity-score matching** as sensitivity analyses.

The estimand is the **Time Ratio (TR)** = `exp(coef)` from a log-normal AFT
model. **TR > 1** means a *longer* time to resolution (a more persistent
symptom) for the group/level versus its reference.

---

## Main findings reproduced by this code

Main cohort: **757 infected / 558 uninfected controls** (interval re-infections
excluded). Covariate-adjusted infected-vs-control Time Ratios (Figure 3, Panel A):

| Symptom | Time Ratio (95% CI) |
|---|---|
| Fatigue | **1.44 (1.09–1.91)** |
| Sleep disturbance | **1.47 (1.01–2.16)** |
| Arthritis | 1.39 (0.95–2.05) |
| Others (cough, sputum, rhinorrhea/throat, weakness, low concentration) | not significant |

Conclusions are unchanged across IPW, PS-matching, common administrative
censoring (6/12 months), prior-infection adjustment, within-infected variant
era, and interval-infection exclusion.

---

## Repository structure

```
longcovid-aft/
├── README.md
├── longcovid-aft.Rproj          # open this in RStudio
├── install_dependencies.R       # one-time package install
├── run_all.R                    # reproduce everything end to end
├── R/
│   ├── 00_setup.R               # paths, constants, shared helper functions
│   ├── 01_build_cohort.R        # build the 757/558 main cohort  -> data/derived/
│   ├── 02_table1.R              # Table 1 (+ IPW-weighted columns)
│   ├── 03_figure2_km.R          # Figure 2  (unadjusted KM curves)
│   ├── 04_figure3_aft_forest.R  # Figure 3  (covariate-adjusted AFT, 2 panels)
│   ├── 05_figureS1S2_ipw_balance.R  # Figures S1 (Love plot) & S2 (method comparison)
│   ├── 06_figureS3_ipw_km.R     # Figure S3 (IPW-weighted KM curves)
│   └── sensitivity/
│       ├── 07_common_censoring.R    # shared 6/12-month administrative censoring
│       ├── 08_variant_era.R         # within-infected variant-era effect
│       ├── 09_prior_infection.R     # adjustment for number of prior infections
│       └── 10_interval_infection.R  # interval re-infection: full vs excluded
├── data/                        # inputs (PHI — NOT in git); see data/README.md
│   └── derived/                 # main cohort, created by 01_build_cohort.R
└── outputs/
    ├── figures/                 # regenerated PNGs
    └── tables/                  # regenerated CSVs
```

All shared logic — cohort construction, IPW weighting, the survival-dataset
builder, and Time-Ratio extraction — lives in **`R/00_setup.R`**. Every other
script begins with `source("R/00_setup.R")`, so there is a single definition of
each step (no copy-pasted data prep).

---

## Output → manuscript mapping

| Script | Manuscript item | Output file |
|---|---|---|
| `01_build_cohort.R` | Figure 1 cohort (757/558) | `data/derived/combined_longcovid_main758.rds` |
| `02_table1.R` | Table 1 | `outputs/tables/Table1_main758_IPW.csv` |
| `03_figure2_km.R` | Figure 2 | `outputs/figures/Figure_2_KM.png` |
| `04_figure3_aft_forest.R` | Figure 3 | `outputs/figures/Figure_3_AFT_2panel.png`, `aft_panelA.csv`, `aft_panelB.csv` |
| `05_figureS1S2_ipw_balance.R` | Figures S1, S2 | `Figure_S1_balance_loveplot.png`, `Figure_S2_method_comparison.png`, `method_comparison.csv` |
| `06_figureS3_ipw_km.R` | Figure S3 | `outputs/figures/Figure_S3_IPW_KM.png` |
| `07_common_censoring.R` | Sensitivity (i) | `common_censoring_sensitivity.csv`, `common_censoring_forest.png` |
| `08_variant_era.R` | Sensitivity (variant) | `variant_era_within_infected.csv` + forest |
| `09_prior_infection.R` | Sensitivity (prior infections) | `sensitivity_priorinf.csv` + forest |
| `10_interval_infection.R` | Sensitivity (interval reinfection) | `interval_infection_sensitivity.csv`, `interval_infection_testtype.csv` |

---

## How to run

1. **Install R** (the analysis was run on **R 4.3.1**) and the dependencies:

   ```r
   Rscript install_dependencies.R
   ```

2. **Place the input data** in `data/` (see [`data/README.md`](data/README.md)).
   The data are protected health information and are not distributed here.

3. **Reproduce everything** from the project root:

   ```r
   Rscript run_all.R
   ```

   or, in RStudio, open `longcovid-aft.Rproj` and `source("run_all.R")`.

   Individual steps can also be run on their own, e.g.
   `Rscript R/04_figure3_aft_forest.R` (each script first builds what it needs
   from the saved main cohort). Always run from the project root so the
   relative paths in `R/00_setup.R` resolve.

---

## Methods summary

- **Survival outcome.** Time origin = the first visit at which a symptom is
  present; event (resolution) = the first subsequent visit at which it is
  absent; right-censored at the last visit otherwise.
- **Primary model.** Log-normal AFT (`survival::survreg`) adjusted for age
  group, sex, BMI group, alcohol, smoking, Charlson Comorbidity Index, and
  cumulative vaccine doses (>3 vs ≤3), plus the infected indicator (Panel A).
  The infection-only model (Panel B) replaces the infected indicator with the
  number of prior infections and a pre-/post-COVID symptom-onset flag.
- **IPW.** Stabilized ATE weights from a logistic propensity model on the same
  covariates, trimmed at the 1st/99th percentiles.
- **Positivity.** Variant era and prior-infection count are defined only among
  the infected (controls = 0 by definition), so these are examined *within the
  infected group* rather than as cross-group covariates.

---

## Software

R 4.3.1 with: `dplyr`, `tidyr`, `purrr`, `lubridate`, `readr`, `survival`,
`survminer`, `ggplot2`, `ggpubr`, `MatchIt`, `cobalt`.

## Data availability

Individual patient data cannot be shared publicly (PHI). Access enquiries
should be directed to the corresponding author. See
[`data/README.md`](data/README.md) for the expected inputs and variable
dictionary.

## Citation

If you use this code, please cite the associated manuscript (details to be
added upon publication).
