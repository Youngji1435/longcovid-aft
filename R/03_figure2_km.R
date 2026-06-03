## =====================================================================
## 03_figure2_km.R  ->  Figure 2
## Unadjusted Kaplan-Meier curves (time to symptom resolution),
## infected vs control, for the 8 modelled symptoms, combined into a
## single 4 x 2 grid with risk tables.
##
## Output: outputs/figures/Figure_2_KM.png
## =====================================================================
source("R/00_setup.R")
suppressMessages({library(survminer); library(ggpubr); library(ggplot2)})
cl <- load_main_cohort()

## minimal survival builder (group only) for KM
bs_km <- function(s) {
  d <- build_surv(cl, s)
  d %>% mutate(infected = factor(infected, levels = c(0, 1)))
}

sl  <- c("fatigue","cough","sputum","rhinorrhea_throat","SLE_DIS","weakness","arthritis","LOW_CONCENTRATE")
slb <- unname(SYMPTOM_LABEL[sl])

panels <- list()
for (i in seq_along(sl)) {
  d  <- bs_km(sl[i])
  kf <- survfit(Surv(time, 1 - censored) ~ infected, data = d)           # UNADJUSTED
  g  <- ggsurvplot(kf, data = d, pval = TRUE, pval.size = 4.3, conf.int = TRUE,
                   risk.table = TRUE, risk.table.y.text = TRUE, risk.table.y.text.col = FALSE, fontsize = 3.3,
                   xlab = "Days since first symptom", ylab = "Proportion without resolution",
                   legend.labs = c("Control","Infected"), legend.title = "Group",
                   palette = c(COL_CODE[[sl[i]]], COL_CODE[[sl[i]]]), linetype = c("solid","dashed"),
                   censor.size = 2.5, title = slb[i],
                   font.title = c(13,"bold"), font.x = c(11), font.y = c(11),
                   font.tickslab = c(9), font.legend = c(10),
                   ggtheme = theme_minimal(base_size = 11) +
                     theme(panel.grid = element_blank(),
                           panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                           legend.position = "bottom", plot.title = element_text(face = "bold")))
  g$table <- g$table + theme(plot.title = element_text(size = 10), axis.text.y = element_text(size = 8),
                             axis.text.x = element_text(size = 8), axis.title = element_text(size = 9))
  panels[[i]] <- ggarrange(g$plot, g$table, ncol = 1, nrow = 2, heights = c(2.6, 1))
}
combined <- ggarrange(plotlist = panels, ncol = 4, nrow = 2)
out <- file.path(FIG_DIR, "Figure_2_KM.png")
ggsave(out, combined, width = 17, height = 9, dpi = 300, bg = "white", limitsize = FALSE)
cat("Saved", out, "(4x2 KM grid, unadjusted)\n")
