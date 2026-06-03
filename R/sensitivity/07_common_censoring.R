## =====================================================================
## 07_common_censoring.R  (Supplement sensitivity i)
## Differential follow-up check: censor BOTH groups at a shared maximum
## time from symptom onset (6 and 12 months), then re-estimate the
## covariate-adjusted infected Time Ratio. If the effect holds, results
## are not driven by the longer follow-up of the infected group.
##
## Outputs: outputs/tables/common_censoring_sensitivity.csv
##          outputs/figures/common_censoring_forest.png
## =====================================================================
source("R/00_setup.R")
suppressMessages(library(ggplot2))
cl <- load_main_cohort()

cens_at <- function(d, Td) d %>% mutate(censored = ifelse(time > Td, 1, censored), time = pmin(time, Td)) %>% filter(time > 0)

out <- map_dfr(TARGET_SYMPTOMS, function(s) {
  d    <- build_surv(cl, s)
  scen <- list(`Main (no cap)` = d, `Censored at 6 mo` = cens_at(d, 6 * 30.44), `Censored at 12 mo` = cens_at(d, 12 * 30.44))
  map_dfr(names(scen), function(nm) {
    tr <- get_tr(try(survreg(FORMULA_MAIN, data = scen[[nm]], dist = "lognormal"), silent = TRUE), "infected1")
    tibble(symptom = SYMPTOM_LABEL[s], scenario = nm, TR = tr["TR"], lcl = tr["lcl"], ucl = tr["ucl"])
  })
})
write_csv(out, file.path(TAB_DIR, "common_censoring_sensitivity.csv"))

cat("=== Infected TR (covariate-adjusted) by common-censoring window ===\n")
print(as.data.frame(out %>% mutate(cell = sprintf("%.2f (%.2f-%.2f)", TR, lcl, ucl)) %>%
        select(symptom, scenario, cell) %>% pivot_wider(names_from = scenario, values_from = cell)), row.names = FALSE)

out$scenario <- factor(out$scenario, levels = c("Main (no cap)","Censored at 12 mo","Censored at 6 mo"))
out$symptom  <- factor(out$symptom, levels = rev(SYMPTOM_ORDER))
p <- ggplot(out, aes(TR, symptom, color = scenario)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.6), size = 2.4) +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), position = position_dodge(width = 0.6), height = 0.3) +
  scale_color_manual(values = c("Main (no cap)" = "#1f77b4", "Censored at 12 mo" = "#2ca02c", "Censored at 6 mo" = "#d62728")) +
  labs(x = "Infected vs Control Time Ratio (95% CI)", y = NULL, color = NULL,
       title = "Common administrative censoring: infected effect vs follow-up window",
       subtitle = "Both groups censored at a shared time from symptom onset (main cohort 757/558, covariate-adjusted)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", plot.subtitle = element_text(size = 9, color = "gray30"),
        panel.border = element_rect(color = "gray80", fill = NA))
ggsave(file.path(FIG_DIR, "common_censoring_forest.png"), p, width = 9, height = 5.5, dpi = 300, bg = "white")
cat("\nSaved common_censoring_sensitivity.csv + common_censoring_forest.png\n")
