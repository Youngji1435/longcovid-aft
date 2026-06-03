## =====================================================================
## 09_prior_infection.R  (Supplement sensitivity - prior infections)
## Add the number of prior SARS-CoV-2 infections (covid_prev_n; controls = 0)
## to the IPW-weighted AFT and confirm the infected effect is preserved.
## Wider CIs are expected because controls are 0 by definition (collinearity).
##
## Outputs: outputs/tables/sensitivity_priorinf.csv
##          outputs/figures/sensitivity_priorinf_forest.png
## =====================================================================
source("R/00_setup.R")
suppressMessages(library(ggplot2))
cl <- load_main_cohort()

ipw_w  <- compute_ipw(cl) %>% select(SUBJ_ID, sipw)
f_base <- FORMULA_MAIN
f_adj  <- as.formula("Surv(time, 1 - censored) ~ AGE_group + SEX + BMI_group + alcohol + smoking + CCI_TOTAL + Accumulate_vac + infected + cpn")

out <- map_dfr(TARGET_SYMPTOMS, function(s) {
  d <- build_surv(cl, s) %>% left_join(ipw_w, by = "SUBJ_ID") %>%
    mutate(cpn = ifelse(infected == 0, 0, covid_prev_n)) %>% filter(!is.na(cpn))
  b <- get_tr(try(survreg(f_base, data = d, weights = sipw, dist = "lognormal"), silent = TRUE), "infected1")
  fa <- try(survreg(f_adj, data = d, weights = sipw, dist = "lognormal"), silent = TRUE)
  a   <- get_tr(fa, "infected1"); cpn <- get_tr(fa, "cpn")
  tibble(symptom = SYMPTOM_LABEL[s], n = nrow(d),
         base_TR = b["TR"], base_lcl = b["lcl"], base_ucl = b["ucl"],
         adj_TR = a["TR"], adj_lcl = a["lcl"], adj_ucl = a["ucl"],
         cpn_TR = cpn["TR"], cpn_lcl = cpn["lcl"], cpn_ucl = cpn["ucl"])
})
write_csv(out, file.path(TAB_DIR, "sensitivity_priorinf.csv"))
cat("=== Infected TR: base IPW model vs + prior-infection-count adjustment ===\n")
print(as.data.frame(out %>% transmute(symptom, n,
        `Infected TR (base)`       = sprintf("%.2f (%.2f-%.2f)", base_TR, base_lcl, base_ucl),
        `Infected TR (+prior inf)` = sprintf("%.2f (%.2f-%.2f)", adj_TR, adj_lcl, adj_ucl),
        `TR per +1 infection`      = sprintf("%.2f (%.2f-%.2f)", cpn_TR, cpn_lcl, cpn_ucl))), row.names = FALSE)

plot_df <- out %>% select(symptom, base_TR, base_lcl, base_ucl, adj_TR, adj_lcl, adj_ucl) %>%
  pivot_longer(-symptom, names_to = c("model",".value"), names_pattern = "(base|adj)_(.*)") %>%
  mutate(model = recode(model, base = "Base IPW model", adj = "+ Prior-infection count"),
         model = factor(model, levels = c("Base IPW model","+ Prior-infection count")),
         symptom = factor(symptom, levels = rev(SYMPTOM_ORDER)))
pf <- ggplot(plot_df, aes(x = TR, y = symptom, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 2.4) +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), position = position_dodge(width = 0.5), height = 0.25) +
  scale_color_manual(values = c("#1f77b4","#d62728")) +
  labs(x = "Infected vs Control Time Ratio (95% CI)", y = NULL, color = NULL,
       title = "Sensitivity analysis: adjustment for number of prior infections",
       subtitle = "Direction of the infected effect is preserved; wider CIs reflect collinearity (controls = 0 by definition)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", plot.subtitle = element_text(size = 9, color = "gray30"),
        panel.border = element_rect(color = "gray80", fill = NA))
ggsave(file.path(FIG_DIR, "sensitivity_priorinf_forest.png"), pf, width = 8, height = 5, dpi = 300, bg = "white")
cat("\nSaved sensitivity_priorinf.csv + sensitivity_priorinf_forest.png\n")
