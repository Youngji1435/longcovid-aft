## =====================================================================
## 01_build_cohort.R
## Build the MAIN analysis cohort and save it for all downstream scripts.
##
## Pipeline (mirrors Figure 1 of the manuscript):
##   raw filtered cohorts (control / prospective / backprospective)
##     -> combine, keep visits on/after the index infection
##     -> age >= 20, non-missing Charlson index
##     -> drop infected subjects whose first visit is > 1 month post-index
##     -> EXCLUDE interval re-infections (COVID_RECENT == 1 at a follow-up visit)
##   == MAIN cohort: 757 infected / 558 uninfected controls
##
## Inputs  : data/{control,prospective,backprospective}_filtered.rds
##           data/{control,prospective,backprospective}_slim.rds  (COVID_RECENT)
## Outputs : data/derived/combined_longcovid_main758.rds
##           data/derived/interval_ids.rds
##
## (The cohort-building logic lives in build_combined_longcovid() in
##  R/00_setup.R so that the interval-infection sensitivity analysis can
##  reuse it on the pre-exclusion cohort.)
## =====================================================================
source("R/00_setup.R")

combined_longcovid <- build_combined_longcovid(exclude_interval = TRUE)
interval_ids       <- attr(combined_longcovid, "interval_ids")

saveRDS(interval_ids,       file.path(DERIVED_DIR, "interval_ids.rds"))
saveRDS(combined_longcovid, MAIN_COHORT_RDS)

n <- combined_longcovid %>% group_by(SUBJ_ID) %>% summarise(inf = first(infected), .groups = "drop")
cat(sprintf("MAIN cohort built: %d infected / %d control  (%d interval re-infections excluded)\n",
            sum(n$inf == 1), sum(n$inf == 0), length(interval_ids)))
cat("Saved:", MAIN_COHORT_RDS, "\n")
