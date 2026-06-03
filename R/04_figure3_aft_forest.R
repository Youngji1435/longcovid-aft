## =====================================================================
## 04_figure3_aft_forest.R  ->  Figure 3
## Covariate-adjusted accelerated failure time (AFT, log-normal) models.
##   Panel A: total cohort   -> infected-vs-control Time Ratio + covariates
##   Panel B: infection-only  -> covariates + prior-infection count +
##            pre/post-COVID symptom onset
## TR > 1 = longer time to resolution (more persistent symptom).
##
## Outputs: outputs/figures/Figure_3_AFT_2panel.png
##          outputs/tables/aft_panelA.csv, aft_panelB.csv
## =====================================================================
source("R/00_setup.R")
suppressMessages({library(ggplot2); library(ggpubr)})
cl <- load_main_cohort()

syms <- c("arthritis","cough","fatigue","LOW_CONCENTRATE","rhinorrhea_throat","sputum","weakness","SLE_DIS")

fit_panel <- function(formula, infonly) {
  map_dfr(syms, function(s) {
    f <- try(survreg(formula, data = build_surv(cl, s, infonly = infonly), dist = "lognormal"), silent = TRUE)
    if (inherits(f, "try-error")) return(NULL)
    tidy_tr(f) %>% mutate(symptom = s)
  })
}
aft_A <- fit_panel(FORMULA_MAIN,    infonly = FALSE)
aft_B <- fit_panel(FORMULA_INFONLY, infonly = TRUE)

## ---- pretty term labels ---------------------------------------------
rn <- function(x) recode(x, !!!setNames(unname(SYMPTOM_LABEL), names(SYMPTOM_LABEL)), .default = x)
ct <- function(df) df %>%
  mutate(term = gsub("AGE_group","Age ", term), term = gsub("BMI_group","BMI ", term),
         term = gsub("^SEX1$","Male\n(vs. Female)", term), term = gsub("^alcohol1$","Alcohol", term),
         term = gsub("^smoking1$","Smoking", term),
         term = gsub("^Accumulate_vac>3$","Vaccination >3 doses\n(vs. ≤3)", term),
         term = gsub("^infected1$","Infected\n(vs. Control)", term),
         term = gsub("^CCI_TOTAL$","Charlson\nComorbidity Index", term),
         term = gsub("^covid_prev_n$","Number of prior\nCOVID infections", term),
         term = gsub("^ever_sym_beforecovid2$","Post-COVID onset\n(vs. Pre-existing)", term)) %>%
  mutate(term = case_when(
    grepl("Age \\[40,59\\]", term) ~ "Age [40,59]\n(vs. [20,39])",
    grepl("Age \\[60\\+\\]",  term) ~ "Age [60+]\n(vs. [20,39])",
    grepl("BMI Underweight",  term) ~ "Underweight\n(vs. Normal)",
    grepl("BMI Overweight",   term) ~ "Overweight\n(vs. Normal)", TRUE ~ term))

keepA <- c("AGE_group[40,59]","AGE_group[60+]","SEX1","BMI_groupUnderweight(<18.5)",
           "BMI_groupOverweight(22.9<)","CCI_TOTAL","Accumulate_vac>3","infected1","smoking1","alcohol1")
keepB <- c(setdiff(keepA, "infected1"), "covid_prev_n", "ever_sym_beforecovid2")
lvA <- c("Infected\n(vs. Control)","Age [40,59]\n(vs. [20,39])","Age [60+]\n(vs. [20,39])","Male\n(vs. Female)",
         "Underweight\n(vs. Normal)","Overweight\n(vs. Normal)","Charlson\nComorbidity Index","Smoking",
         "Alcohol","Vaccination >3 doses\n(vs. ≤3)")
lvB <- c(lvA[-1], "Number of prior\nCOVID infections", "Post-COVID onset\n(vs. Pre-existing)")

mkpanel <- function(ar, keep, lv) {
  pd <- ar %>% filter(term %in% keep) %>% ct() %>%
    mutate(symptom = factor(rn(symptom), levels = SYMPTOM_ORDER),
           TR_UCL_cap = pmin(TR_UCL, 5), TR_LCL_cap = pmax(TR_LCL, -1),
           term = factor(term, levels = lv))
  ggplot(pd, aes(symptom, TR, color = symptom)) +
    geom_errorbar(aes(ymin = TR_LCL_cap, ymax = TR_UCL_cap), width = 0.2, linewidth = 0.8) +
    geom_point(size = 2.6) + geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
    facet_grid(cols = vars(term), switch = "x") +
    scale_y_continuous(limits = c(0, 4), expand = c(0, 0)) +
    scale_color_manual(values = COL_NAMED) +
    labs(y = "Time Ratio (TR, 95% CI)", x = NULL) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_minimal(base_size = 13) +
    theme(panel.spacing.x = unit(0.5, "lines"), strip.text.x = element_text(size = 11, face = "bold"),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 14),
          panel.grid.minor = element_blank(), panel.border = element_rect(color = "gray70", fill = NA))
}
ttl <- function(p, t) p + ggtitle(t) +
  theme(plot.title = element_text(size = 24, face = "bold", margin = margin(b = 16)),
        plot.margin = margin(t = 12, r = 10, b = 6, l = 10))

pA  <- ttl(mkpanel(aft_A, keepA, lvA), "A. Total cohort (757 infected vs 558 uninfected)")
pB  <- ttl(mkpanel(aft_B, keepB, lvB), "B. Infection-only cohort (757 infected)")
fig <- ggarrange(pA, pB, ncol = 1, nrow = 2, common.legend = TRUE, legend = "bottom")

out <- file.path(FIG_DIR, "Figure_3_AFT_2panel.png")
ggsave(out, fig, width = 22, height = 12, dpi = 300, bg = "white", limitsize = FALSE)
write_csv(aft_A, file.path(TAB_DIR, "aft_panelA.csv"))
write_csv(aft_B, file.path(TAB_DIR, "aft_panelB.csv"))
cat("Saved", out, "\n")
cat("\nPanel A  infected Time Ratio:\n")
print(aft_A %>% filter(term == "infected1") %>%
        transmute(symptom = rn(symptom), TR = sprintf("%.2f (%.2f-%.2f)", TR, TR_LCL, TR_UCL)), n = 8)
