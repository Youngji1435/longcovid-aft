## =====================================================================
## 00_setup.R
## Shared configuration, constants, and helper functions for the
## Long COVID symptom-duration AFT analysis.
##
## Every numbered script begins with:  source("R/00_setup.R")
## Run all scripts from the PROJECT ROOT (open longcovid-aft.Rproj in
## RStudio, or `cd` into the repo before calling Rscript).
## =====================================================================

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(lubridate)
  library(survival)
  library(readr)
})

## ---- paths (relative to project root) -------------------------------
ROOT        <- getwd()
DATA_DIR    <- file.path(ROOT, "data")
DERIVED_DIR <- file.path(ROOT, "data", "derived")
FIG_DIR     <- file.path(ROOT, "outputs", "figures")
TAB_DIR     <- file.path(ROOT, "outputs", "tables")
for (d in c(DERIVED_DIR, FIG_DIR, TAB_DIR)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

MAIN_COHORT_RDS <- file.path(DERIVED_DIR, "combined_longcovid_main758.rds")

## ---- analysis constants ---------------------------------------------
## All 30 symptoms captured in the cohort.
ALL_SYMPTOMS <- c("fever","chill","fatigue","weakness","myalgia","arthritis","rash","cough",
  "sputum","sore_throat","rhinorrhea_throat","chest_pain","dyspnea","palpitation",
  "LOW_CONCENTRATE","cognition_disorder","SLE_DIS","HEARING_DIS","LOW_APPE","anosmia",
  "ageusia","headache","DIZZ","OTH_NEURO_SX","DIARRHEA","NAUSEA","PAIN","CONSTIPATION",
  "OTH_GI","ALOPECIA")

## The 8 symptoms modelled in the main analysis (internal codes).
TARGET_SYMPTOMS <- c("fatigue","SLE_DIS","sputum","weakness","cough",
                     "rhinorrhea_throat","LOW_CONCENTRATE","arthritis")

## Baseline comorbidities (for Table 1).
BASELINE_DISEASE <- c("DM","HTN","CVD","CVA","NMD","RESPIRATORYDS","COPD","ASTHMA","TB",
  "CKD","CLD","TUMOR","HEMATOLOGIC_CANCER","AUTOIMMUNE","SOT","IMMUNOSUPRESSANT","HIV_AIDS")
TARGET_DISEASES <- c("ASTHMA","AUTOIMMUNE","CLD","CVA","CVD","DM","HTN","TUMOR")

## Display order, labels, and fixed per-symptom colours (shared by all figures).
SYMPTOM_ORDER <- c("Fatigue","Cough","Sputum","Rhinorrhea/throat",
                   "Sleep disturbance","Weakness","Arthritis","Low concentration")
SYMPTOM_LABEL <- c(fatigue="Fatigue", SLE_DIS="Sleep disturbance", sputum="Sputum",
                   weakness="Weakness", cough="Cough", rhinorrhea_throat="Rhinorrhea/throat",
                   LOW_CONCENTRATE="Low concentration", arthritis="Arthritis")
COL_NAMED <- c("Fatigue"="#1f77b4","Sleep disturbance"="#ff7f0e","Sputum"="#2ca02c",
               "Weakness"="#d62728","Cough"="#9467bd","Rhinorrhea/throat"="#8c564b",
               "Low concentration"="#e377c2","Arthritis"="#7f7f7f")
## Same colours keyed by internal symptom code (for KM panels).
COL_CODE <- setNames(unname(COL_NAMED[SYMPTOM_LABEL]), names(SYMPTOM_LABEL))

## Covariates used for the propensity score / covariate adjustment.
IPW_COVARS <- c("AGE_group","SEX","BMI_group","alcohol","smoking","CCI_TOTAL","vac_gt3")

## ---- helper: BMI grouping (shared definition) -----------------------
process_bmi <- function(df) {
  df %>% mutate(
    BMI_group = cut(BMI, breaks = c(-Inf, 18.5, 22.9, Inf),
                    labels = c("Underweight(<18.5)","Normal weight (18.5-22.9)","Overweight(22.9<)"),
                    right = TRUE),
    BMI_group = factor(BMI_group,
                       levels = c("Normal weight (18.5-22.9)","Underweight(<18.5)","Overweight(22.9<)")))
}

## ---- helper: build the long-format analysis cohort ------------------
## Combines the three filtered cohorts, applies the Figure-1 eligibility
## rules, and (optionally) excludes interval re-infections. The vector of
## interval-reinfected SUBJ_IDs is attached as attr(x, "interval_ids").
build_combined_longcovid <- function(exclude_interval = TRUE) {
  control         <- process_bmi(readRDS(file.path(DATA_DIR, "control_filtered.rds")))
  prospective     <- process_bmi(readRDS(file.path(DATA_DIR, "prospective_filtered.rds")))
  backprospective <- process_bmi(readRDS(file.path(DATA_DIR, "backprospective_filtered.rds")))

  combined <- bind_rows(
    control         %>% mutate(infected = 0),
    prospective     %>% mutate(infected = 1),
    backprospective %>% mutate(infected = 1)) %>%
    mutate(infected = factor(infected, levels = c(0, 1)),
           pre = latest_covid_date,
           months_since_previsit1 = round(as.numeric(ymd(VISIT_DTC) - pre) / 30, 2)) %>%
    filter(months_since_previsit1 >= 0) %>%
    group_by(SUBJ_ID) %>% arrange(VISIT_DTC, .by_group = TRUE) %>%
    mutate(VISIT_NM = paste0("Visit ", row_number())) %>% ungroup() %>%
    arrange(SUBJ_ID, months_since_previsit1) %>%
    filter(AGE >= 20, !is.na(CCI_TOTAL))

  to_remove <- combined %>%
    filter(infected == 1, VISIT_NM == "Visit 1", months_since_previsit1 > 1) %>% pull(SUBJ_ID)
  cl <- combined %>% filter(!(SUBJ_ID %in% to_remove)) %>%
    mutate(across(all_of(ALL_SYMPTOMS), ~ as.numeric(as.character(.))))

  ## interval re-infection = COVID_RECENT == 1 at a follow-up visit (order >= 2)
  rec <- bind_rows(
    readRDS(file.path(DATA_DIR, "prospective_slim.rds")),
    readRDS(file.path(DATA_DIR, "backprospective_slim.rds")),
    readRDS(file.path(DATA_DIR, "control_slim.rds"))) %>%
    mutate(VISIT_DTC = as.Date(VISIT_DTC)) %>% select(SUBJ_ID, VISIT_DTC, COVID_RECENT)
  tmp <- cl %>% mutate(VISIT_DTC = as.Date(VISIT_DTC)) %>%
    left_join(rec, by = c("SUBJ_ID", "VISIT_DTC")) %>%
    group_by(SUBJ_ID) %>% arrange(VISIT_DTC, .by_group = TRUE) %>%
    mutate(vord = row_number()) %>% ungroup()
  interval_ids <- tmp %>% filter(vord >= 2, COVID_RECENT == 1) %>% distinct(SUBJ_ID) %>% pull(SUBJ_ID)

  if (exclude_interval) cl <- cl %>% filter(!(SUBJ_ID %in% interval_ids))
  attr(cl, "interval_ids") <- interval_ids
  cl
}

## ---- helper: load the saved main cohort (757 / 558) -----------------
load_main_cohort <- function() {
  if (!file.exists(MAIN_COHORT_RDS))
    stop("Main cohort not found. Run R/01_build_cohort.R first.", call. = FALSE)
  readRDS(MAIN_COHORT_RDS)
}

## ---- helper: stabilized IPW weights (ATE), trimmed at 1st/99th pct --
## Returns one row per subject: SUBJ_ID, ps, sipw.
compute_ipw <- function(dat) {
  ps <- dat %>%
    group_by(SUBJ_ID) %>% arrange(VISIT_DTC) %>% slice(1) %>% ungroup() %>%
    transmute(
      SUBJ_ID,
      inf_num   = as.numeric(as.character(infected)),
      AGE_group = cut(AGE, breaks = c(20,40,60,Inf), right = FALSE,
                      labels = c("[20,39]","[40,59]","[60+]")),
      SEX = factor(SEX), BMI_group = factor(BMI_group),
      alcohol = factor(alcohol), smoking = factor(smoking),
      CCI_TOTAL = CCI_TOTAL,
      vac_gt3 = factor(ifelse(Accumulate_vac > 3, ">3", "<=3"), levels = c("<=3",">3"))) %>%
    filter(if_all(all_of(c("inf_num", IPW_COVARS)), ~ !is.na(.)))

  ps_model <- glm(reformulate(IPW_COVARS, "inf_num"), family = binomial(), data = ps)
  p_treat  <- mean(ps$inf_num)
  ps <- ps %>% mutate(
    ps   = predict(ps_model, type = "response"),
    sipw = ifelse(inf_num == 1, p_treat / ps, (1 - p_treat) / (1 - ps)))
  q <- quantile(ps$sipw, c(0.01, 0.99), na.rm = TRUE)
  ps %>% mutate(sipw = pmin(pmax(sipw, q[1]), q[2])) %>% select(SUBJ_ID, ps, sipw)
}

## ---- helper: build the survival data set for one symptom ------------
## Time origin  = first visit at which the symptom is present (symptom == 1).
## Event (resolution) = first subsequent visit at which symptom == 0.
## Right-censored at the last visit if never resolved.
## infonly = TRUE  -> restrict to the infected group and additionally carry
##                    covid_prev_n and the pre/post-COVID onset flag
##                    (beforecovid_<symptom>) for the infection-only model.
build_surv <- function(dat, symptom, infonly = FALSE) {
  if (infonly) dat <- dat %>% filter(infected == 1)

  ids <- dat %>% group_by(SUBJ_ID) %>%
    summarise(ev = any(.data[[symptom]] == 1, na.rm = TRUE), .groups = "drop") %>%
    filter(ev) %>% pull(SUBJ_ID)
  sd <- dat %>% filter(SUBJ_ID %in% ids)

  ss <- sd %>% mutate(VISIT_DTC = as.Date(VISIT_DTC)) %>%
    filter(!is.na(.data[[symptom]])) %>% arrange(SUBJ_ID, VISIT_DTC) %>%
    group_by(SUBJ_ID) %>%
    mutate(onset = min(VISIT_DTC[.data[[symptom]] == 1], na.rm = TRUE)) %>%
    filter(VISIT_DTC >= onset) %>%
    summarise(
      start    = onset[1],
      end      = suppressWarnings(min(VISIT_DTC[.data[[symptom]] == 0], na.rm = TRUE)),
      censored = ifelse(is.infinite(end), 1, 0),
      final    = if_else(censored == 1, max(VISIT_DTC, na.rm = TRUE), end),
      time     = as.numeric(final - start), .groups = "drop") %>%
    filter(is.finite(time), time > 0)

  bccol <- paste0("beforecovid_", symptom)
  base_cols <- c("SUBJ_ID","AGE","SEX","BMI_group","alcohol","smoking",
                 "CCI_TOTAL","Accumulate_vac","infected","covid_prev_n")
  if (infonly && bccol %in% names(sd)) base_cols <- c(base_cols, bccol)

  base <- sd %>% group_by(SUBJ_ID) %>% arrange(VISIT_DTC) %>% slice(1) %>% ungroup() %>%
    select(all_of(base_cols))
  if (infonly && bccol %in% names(base)) base <- base %>% rename(ever_sym_beforecovid = all_of(bccol))

  out <- ss %>% left_join(base, by = "SUBJ_ID") %>%
    mutate(
      AGE_group      = cut(AGE, breaks = c(20,40,60,Inf), right = FALSE,
                           labels = c("[20,39]","[40,59]","[60+]")),
      Accumulate_vac = factor(ifelse(Accumulate_vac > 3, ">3", "<=3"), levels = c("<=3",">3")))
  if ("ever_sym_beforecovid" %in% names(out))
    out <- out %>% mutate(ever_sym_beforecovid = factor(ever_sym_beforecovid, levels = c("1","2")))
  out
}

## ---- helper: extract Time Ratio (exp(coef)) + 95% CI for a term -----
get_tr <- function(fit, term) {
  if (inherits(fit, "try-error")) return(c(TR = NA, lcl = NA, ucl = NA))
  cf <- coef(fit); v <- try(sqrt(diag(vcov(fit))), silent = TRUE)
  if (!term %in% names(cf) || inherits(v, "try-error")) return(c(TR = NA, lcl = NA, ucl = NA))
  e <- unname(cf[term]); s <- unname(v[term])   # strip names so c(TR=...) keeps clean names
  c(TR = exp(e), lcl = exp(e - 1.96 * s), ucl = exp(e + 1.96 * s))
}

## ---- helper: all non-intercept terms as a tidy TR table -------------
tidy_tr <- function(fit) {
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  k  <- names(cf) != "(Intercept)"
  tibble(term = names(cf)[k], TR = exp(cf[k]),
         TR_LCL = exp(cf[k] - 1.96 * se[k]), TR_UCL = exp(cf[k] + 1.96 * se[k]))
}

## Model formulas used throughout -------------------------------------
## Panel A / main: infected effect adjusted for baseline covariates.
FORMULA_MAIN <- as.formula(
  "Surv(time, 1 - censored) ~ AGE_group + SEX + BMI_group + alcohol + smoking + CCI_TOTAL + Accumulate_vac + infected")
## Panel B / infection-only: prior-infection count + pre/post-COVID onset.
FORMULA_INFONLY <- as.formula(
  "Surv(time, 1 - censored) ~ AGE_group + SEX + BMI_group + alcohol + smoking + CCI_TOTAL + Accumulate_vac + covid_prev_n + ever_sym_beforecovid")
