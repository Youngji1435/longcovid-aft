## =====================================================================
## 05_figureS1S2_ipw_balance.R  ->  Figures S1 & S2 (Supplement)
##   S1: covariate balance (|SMD|) before vs after IPW  (Love plot)
##   S2: infected Time Ratio under four confounding-control methods
##       (crude / covariate-adjusted / IPW / propensity-score matched)
##
## Message: covariates are imbalanced between groups (S1, large pre-IPW SMDs)
## but barely predict the outcome, so the infected effect is stable across
## adjustment methods (S2).
##
## Outputs: outputs/figures/Figure_S1_balance_loveplot.png
##          outputs/figures/Figure_S2_method_comparison.png
##          outputs/tables/method_comparison.csv
## =====================================================================
source("R/00_setup.R")
suppressMessages({library(ggplot2); library(MatchIt); library(cobalt)})
cl <- load_main_cohort()

## ---- propensity score / IPW / matching ------------------------------
ps <- cl %>% group_by(SUBJ_ID) %>% arrange(VISIT_DTC) %>% slice(1) %>% ungroup() %>%
  transmute(SUBJ_ID, inf_num = as.numeric(as.character(infected)),
    AGE_group = cut(AGE, c(20,40,60,Inf), right = FALSE, labels = c("[20,39]","[40,59]","[60+]")),
    SEX = factor(SEX), BMI_group = factor(BMI_group), alcohol = factor(alcohol), smoking = factor(smoking),
    CCI_TOTAL = CCI_TOTAL, vac_gt3 = factor(ifelse(Accumulate_vac > 3, ">3", "<=3"), levels = c("<=3",">3"))) %>%
  filter(if_all(everything(), ~ !is.na(.)))
m   <- glm(reformulate(IPW_COVARS, "inf_num"), family = binomial(), data = ps)
pt  <- mean(ps$inf_num)
ps$sipw <- ifelse(ps$inf_num == 1, pt / predict(m, type = "response"), (1 - pt) / (1 - predict(m, type = "response")))
q <- quantile(ps$sipw, c(.01, .99)); ps$sipw <- pmin(pmax(ps$sipw, q[1]), q[2])
ipw_w <- ps %>% select(SUBJ_ID, sipw)

## ---- Figure S1: Love plot (ordered to match Table 1) ----------------
covs <- ps %>% select(all_of(IPW_COVARS))
bt   <- bal.tab(covs, treat = ps$inf_num, weights = ps$sipw, method = "weighting",
                un = TRUE, binary = "std", continuous = "std", s.d.denom = "pooled")
B <- bt$Balance; B$rn <- rownames(B)
lab_map <- c("SEX" = "Sex",
  "AGE_group_[20,39]" = "Age [20,39]", "AGE_group_[40,59]" = "Age [40,59]", "AGE_group_[60+]" = "Age [60+]",
  "BMI_group_Underweight(<18.5)" = "BMI Underweight (<18.5)", "BMI_group_Normal weight (18.5-22.9)" = "BMI Normal (18.5-22.9)",
  "BMI_group_Overweight(22.9<)" = "BMI Overweight (>22.9)", "alcohol" = "Alcohol", "smoking" = "Smoking",
  "vac_gt3_>3" = "Vaccination >3", "CCI_TOTAL" = "Charlson index")
order_top <- c("Sex","Age [20,39]","Age [40,59]","Age [60+]","BMI Underweight (<18.5)","BMI Normal (18.5-22.9)",
  "BMI Overweight (>22.9)","Alcohol","Smoking","Vaccination >3","Charlson index")
df <- bind_rows(
  tibble(rn = B$rn, SMD = abs(B$Diff.Un),  Sample = "Unadjusted"),
  tibble(rn = B$rn, SMD = abs(B$Diff.Adj), Sample = "IPW-weighted")) %>%
  mutate(var = lab_map[rn]) %>% filter(!is.na(var)) %>%
  mutate(var = factor(var, levels = rev(order_top)),
         Sample = factor(Sample, levels = c("Unadjusted","IPW-weighted")))
pS1 <- ggplot(df, aes(SMD, var, color = Sample)) +
  geom_vline(xintercept = 0, color = "black") +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  geom_point(size = 3) +
  scale_color_manual(values = c("Unadjusted" = "#d62728", "IPW-weighted" = "#1f77b4")) +
  labs(x = "Absolute Standardized Mean Difference", y = NULL, color = "Sample",
       title = "Covariate balance: Infected vs Control") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5))
ggsave(file.path(FIG_DIR, "Figure_S1_balance_loveplot.png"), pS1, width = 7, height = 4.5, dpi = 300, bg = "white")

## ---- propensity-score matching (1:1 nearest, caliper 0.2) -----------
mo <- matchit(reformulate(IPW_COVARS, "inf_num"), data = ps, method = "nearest", distance = "glm",
              caliper = 0.2, ratio = 1)
matched_ids <- match.data(mo)$SUBJ_ID

## ---- Figure S2: infected TR by confounding-control method -----------
f_crude <- as.formula("Surv(time, 1 - censored) ~ infected")
comp <- map_dfr(TARGET_SYMPTOMS, function(s) {
  ss  <- build_surv(cl, s) %>% left_join(ipw_w, by = "SUBJ_ID")
  ssm <- ss %>% filter(SUBJ_ID %in% matched_ids)
  gi  <- function(fit, method) {
    tr <- get_tr(fit, "infected1")
    tibble(symptom = SYMPTOM_LABEL[s], method = method, TR = tr["TR"], lcl = tr["lcl"], ucl = tr["ucl"])
  }
  bind_rows(
    gi(try(survreg(f_crude,     data = ss,  dist = "lognormal"), silent = TRUE), "Crude (unadjusted)"),
    gi(try(survreg(FORMULA_MAIN, data = ss,  dist = "lognormal"), silent = TRUE), "Covariate-adjusted"),
    gi(try(survreg(FORMULA_MAIN, data = ss,  weights = sipw, dist = "lognormal"), silent = TRUE), "IPW-weighted"),
    gi(try(survreg(FORMULA_MAIN, data = ssm, dist = "lognormal"), silent = TRUE), "PS-matched"))
})
write_csv(comp, file.path(TAB_DIR, "method_comparison.csv"))

comp_plot <- comp %>% mutate(
  method = factor(method, levels = c("Crude (unadjusted)","Covariate-adjusted","IPW-weighted","PS-matched")))
pS2 <- ggplot(comp_plot, aes(x = TR, y = method, color = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_point(size = 2.2) + geom_errorbarh(aes(xmin = lcl, xmax = ucl), height = 0.25) +
  facet_wrap(~ symptom, ncol = 2, scales = "free_x") +
  scale_color_manual(values = c("#7f7f7f","#1f77b4","#2ca02c","#d62728")) +
  labs(x = "Time Ratio for Infected vs Control (95% CI)", y = NULL,
       title = "Infected effect is stable across confounding-control methods") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", panel.border = element_rect(color = "gray80", fill = NA),
        strip.text = element_text(face = "bold"))
ggsave(file.path(FIG_DIR, "Figure_S2_method_comparison.png"), pS2, width = 10, height = 8, dpi = 300, bg = "white")

cat("Saved Figure_S1_balance_loveplot.png and Figure_S2_method_comparison.png\n")
cat(sprintf("Max |SMD| before IPW = %.3f ; after IPW = %.3f\n",
            max(abs(bt$Balance$Diff.Un)), max(abs(bt$Balance$Diff.Adj))))
