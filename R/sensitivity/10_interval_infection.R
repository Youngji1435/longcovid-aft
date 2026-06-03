## =====================================================================
## 10_interval_infection.R  (Supplement sensitivity - interval reinfection)
## Quantify interval re-infections and confirm that excluding them (which
## defines the MAIN cohort) does not change the infected effect.
## COVID_RECENT == 1 at a follow-up visit (order >= 2) = interval reinfection;
## COVID_RECENT_TEST gives the confirmatory test type.
##
## This script rebuilds the PRE-exclusion cohort (so it can compare
## "full" vs "interval-excluded"), unlike the other scripts which read the
## already-excluded main cohort.
##
## Outputs: outputs/tables/interval_infection_sensitivity.csv
##          outputs/tables/interval_infection_testtype.csv
## =====================================================================
source("R/00_setup.R")

## pre-exclusion cohort (keeps interval-reinfected subjects)
cl_full      <- build_combined_longcovid(exclude_interval = FALSE)
interval_ids <- attr(cl_full, "interval_ids")

## ---- describe interval reinfections + confirmatory test type --------
cmb <- readRDS(file.path(DATA_DIR, "combined.rds")) %>% mutate(VISIT_DTC = as.Date(VISIT_DTC)) %>%
  select(SUBJ_ID, VISIT_DTC, COVID_RECENT, COVID_RECENT_TEST)
tagged <- cl_full %>% mutate(VISIT_DTC = as.Date(VISIT_DTC)) %>% left_join(cmb, by = c("SUBJ_ID","VISIT_DTC")) %>%
  group_by(SUBJ_ID) %>% arrange(VISIT_DTC, .by_group = TRUE) %>% mutate(vord = row_number()) %>% ungroup() %>%
  mutate(interval = COVID_RECENT == 1 & vord >= 2)
subj <- tagged %>% group_by(SUBJ_ID) %>% summarise(infected = first(infected), any_interval = any(interval, na.rm = TRUE), .groups = "drop")
cat("=== interval reinfection (COVID_RECENT==1 at visit >=2), by group ===\n")
print(table(group = ifelse(subj$infected == 1, "Infected", "Control"), interval = subj$any_interval))

testlab <- c("1" = "PCR", "2" = "Rapid antigen", "3" = "Self-test (+)")
ir <- tagged %>% filter(interval)
tt <- as.data.frame(table(group = ifelse(ir$infected == 1, "Infected", "Control"),
                          test = factor(testlab[as.character(ir$COVID_RECENT_TEST)], levels = testlab), useNA = "ifany"))
write_csv(tt, file.path(TAB_DIR, "interval_infection_testtype.csv"))

## ---- infected TR: full cohort vs interval-excluded (= main) ---------
run_cohort <- function(cohort) {
  iw <- compute_ipw(cohort) %>% select(SUBJ_ID, sipw)
  map_dfr(TARGET_SYMPTOMS, function(s) {
    d  <- build_surv(cohort, s) %>% left_join(iw, by = "SUBJ_ID")
    tr <- get_tr(try(survreg(FORMULA_MAIN, data = d, weights = sipw, dist = "lognormal"), silent = TRUE), "infected1")
    tibble(symptom = SYMPTOM_LABEL[s], TR = tr["TR"], lcl = tr["lcl"], ucl = tr["ucl"])
  })
}
full <- run_cohort(cl_full) %>% rename(TR_full = TR, lcl_full = lcl, ucl_full = ucl)
excl <- run_cohort(cl_full %>% filter(!(SUBJ_ID %in% interval_ids))) %>% rename(TR_excl = TR, lcl_excl = lcl, ucl_excl = ucl)
comp <- full %>% left_join(excl, by = "symptom")
write_csv(comp, file.path(TAB_DIR, "interval_infection_sensitivity.csv"))

cat(sprintf("\n=== Infected TR (IPW): full vs excluding interval-reinfected (%d) ===\n", length(interval_ids)))
print(as.data.frame(comp %>% transmute(symptom,
        full = sprintf("%.2f (%.2f-%.2f)", TR_full, lcl_full, ucl_full),
        excluded = sprintf("%.2f (%.2f-%.2f)", TR_excl, lcl_excl, ucl_excl))), row.names = FALSE)
cat("\nSaved interval_infection_sensitivity.csv + interval_infection_testtype.csv\n")
