## Install all R packages required by this project.
## Run once:  Rscript install_dependencies.R
pkgs <- c(
  "dplyr", "tidyr", "purrr", "lubridate", "readr",   # data wrangling
  "survival",                                         # AFT (survreg), Cox, KM
  "survminer", "ggplot2", "ggpubr",                   # figures
  "MatchIt", "cobalt"                                 # propensity matching / balance
)
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install, repos = "https://cloud.r-project.org")
cat("Dependencies ready:\n"); print(pkgs)
