# Data

**The data are not included in this repository.**

This study uses individual patient-level records from a Korean prospective
COVID-19 cohort. These are protected health information (PHI) and cannot be
publicly shared. All `*.rds`, `*.xlsx`, and `*.csv` files in this folder are
excluded from version control by `.gitignore`.

## Files expected here (to reproduce the analysis locally)

Place the following inputs in `data/` before running the scripts:

| File | Description |
|------|-------------|
| `control_filtered.rds`         | Uninfected control cohort (one row per visit) |
| `prospective_filtered.rds`     | Prospectively enrolled infected cohort |
| `backprospective_filtered.rds` | Retrospectively/back-prospectively enrolled infected cohort |
| `control_slim.rds`             | Per-visit `COVID_RECENT` flag for controls |
| `prospective_slim.rds`         | Per-visit `COVID_RECENT` flag (prospective) |
| `backprospective_slim.rds`     | Per-visit `COVID_RECENT` flag (back-prospective) |
| `combined.rds`                 | All visits with `COVID_RECENT` + `COVID_RECENT_TEST` (interval-infection script) |

`data/derived/` is created automatically by `R/01_build_cohort.R`:

| File | Description |
|------|-------------|
| `combined_longcovid_main758.rds` | The MAIN analysis cohort (757 infected / 558 control) |
| `interval_ids.rds`               | `SUBJ_ID`s excluded as interval re-infections |

## Key variables

- `SUBJ_ID`, `VISIT_DTC` — subject id and visit date
- `infected` — 1 = SARS-CoV-2 infected, 0 = uninfected control
- `latest_covid_date` — date of the index (most recent) infection
- 8 modelled symptoms (1 = present, 0 = absent at a visit): `fatigue`, `SLE_DIS`
  (sleep disturbance), `sputum`, `weakness`, `cough`, `rhinorrhea_throat`,
  `LOW_CONCENTRATE` (low concentration), `arthritis`
- `beforecovid_<symptom>` — 1 = pre-existing, 2 = new (post-COVID) onset
- `covid_prev_n` — number of prior SARS-CoV-2 infections (controls = 0)
- `COVID_RECENT` — 1 = infection since last visit (codebook); used to flag
  interval re-infections at follow-up visits
- `COVID_RECENT_TEST` — 1 = PCR, 2 = rapid antigen, 3 = self-test
- Covariates: `AGE`, `SEX`, `BMI`, `alcohol`, `smoking`, `CCI_TOTAL`
  (Charlson Comorbidity Index), `Accumulate_vac` (cumulative vaccine doses)

Data access enquiries should be directed to the corresponding author.
