## =====================================================================
## 08_variant_era.R  (Supplement sensitivity - variant era)
## Variant era is infected-only (controls are never infected, so a
## cross-group comparison violates positivity). We therefore test, WITHIN
## the infected group, whether infection era (a proxy for the dominant
## circulating variant, from the infection date) is associated with the
## time to symptom resolution.
##   era 2023 (XBB)        : infection date <  2024-01-01
##   era 2024+ (JN.1/later) : infection date >= 2024-01-01
##
## Outputs: outputs/tables/variant_era_within_infected.csv
##          outputs/figures/variant_era_within_infected_forest.png
## =====================================================================
source("R/00_setup.R")
suppressMessages(library(ggplot2))
cl <- load_main_cohort()

## infection-only survival builder that additionally carries the variant era
build_surv_era <- function(symptom) {
  d <- build_surv(cl, symptom, infonly = TRUE)
  era <- cl %>% filter(infected == 1) %>% group_by(SUBJ_ID) %>% slice(1) %>% ungroup() %>%
    transmute(SUBJ_ID, inf_era = factor(ifelse(as.Date(latest_covid_date) < as.Date("2024-01-01"), "e2023", "e2024p"),
                                        levels = c("e2023","e2024p")))
  d %>% left_join(era, by = "SUBJ_ID") %>% filter(!is.na(inf_era))
}
f_era <- as.formula("Surv(time, 1 - censored) ~ AGE_group + SEX + BMI_group + alcohol + smoking + CCI_TOTAL + Accumulate_vac + inf_era")

out <- map_dfr(TARGET_SYMPTOMS, function(s) {
  d  <- build_surv_era(s)
  tr <- get_tr(try(survreg(f_era, data = d, dist = "lognormal"), silent = TRUE), "inf_erae2024p")
  tibble(symptom = SYMPTOM_LABEL[s], n_infected = nrow(d), events = sum(d$censored == 0),
         n_2023 = sum(d$inf_era == "e2023"), n_2024p = sum(d$inf_era == "e2024p"),
         TR = tr["TR"], lcl = tr["lcl"], ucl = tr["ucl"])
})
write_csv(out, file.path(TAB_DIR, "variant_era_within_infected.csv"))
cat("=== WITHIN-INFECTED: TR for 2024+ (JN.1/later) vs 2023 (XBB) ===\n")
print(as.data.frame(out %>% mutate(TR = sprintf("%.2f (%.2f-%.2f)", TR, lcl, ucl)) %>%
        select(symptom, n_infected, events, n_2023, n_2024p, TR)), row.names = FALSE)

pd <- out %>% mutate(symptom = factor(symptom, levels = rev(SYMPTOM_ORDER)))
p  <- ggplot(pd, aes(TR, symptom)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(size = 2.6, color = "#ff7f0e") +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), height = .25, color = "#ff7f0e") +
  labs(x = "Time Ratio: 2024+ (JN.1/later) vs 2023 (XBB) (95% CI)", y = NULL,
       title = "Within infected: symptom duration by variant era",
       subtitle = "AFT among infected only (infection-date proxy for dominant variant), adjusted for baseline covariates") +
  theme_minimal(base_size = 12) +
  theme(plot.subtitle = element_text(size = 9, color = "gray30"), panel.border = element_rect(color = "gray80", fill = NA))
ggsave(file.path(FIG_DIR, "variant_era_within_infected_forest.png"), p, width = 8.5, height = 5, dpi = 300, bg = "white")
cat("\nSaved variant_era_within_infected.{csv, _forest.png}\n")
