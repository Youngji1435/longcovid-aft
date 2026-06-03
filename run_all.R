## =====================================================================
## run_all.R  --  reproduce every table and figure end to end.
## Run from the project root:  Rscript run_all.R
## (or open longcovid-aft.Rproj in RStudio and source this file)
## =====================================================================
scripts <- c(
  "R/01_build_cohort.R",
  "R/02_table1.R",
  "R/03_figure2_km.R",
  "R/04_figure3_aft_forest.R",
  "R/05_figureS1S2_ipw_balance.R",
  "R/06_figureS3_ipw_km.R",
  "R/sensitivity/07_common_censoring.R",
  "R/sensitivity/08_variant_era.R",
  "R/sensitivity/09_prior_infection.R",
  "R/sensitivity/10_interval_infection.R"
)
for (s in scripts) {
  cat("\n========================================================\n")
  cat("RUN:", s, "\n")
  cat("========================================================\n")
  source(s, local = new.env())   # fresh environment per script
}
cat("\nAll scripts completed. See outputs/figures and outputs/tables.\n")
