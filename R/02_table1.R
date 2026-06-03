## =====================================================================
## 02_table1.R
## Table 1: baseline characteristics, infected vs control, with
## unadjusted counts AND IPW-weighted (pseudo-population) counts.
##
## Output: outputs/tables/Table1_main758_IPW.csv
##         (columns: Control, Infected, Control_IPW, Infected_IPW)
## =====================================================================
source("R/00_setup.R")
cl <- load_main_cohort()

## one row per subject with baseline + ever-symptom indicators
u <- cl %>% group_by(SUBJ_ID) %>%
  summarise(infected = first(infected), AGE = first(AGE), SEX = first(SEX), BMI = first(BMI),
            alcohol = first(alcohol), smoking = first(smoking), Accumulate_vac = first(Accumulate_vac),
            CCI_TOTAL = first(CCI_TOTAL), covid_prev_n = first(covid_prev_n),
            across(all_of(ALL_SYMPTOMS),    ~ as.integer(any(. == 1, na.rm = TRUE))),
            across(all_of(BASELINE_DISEASE), ~ as.integer(any(. == 1, na.rm = TRUE))),
            .groups = "drop") %>%
  mutate(group     = factor(infected, levels = c(0, 1), labels = c("Control","Infected")),
         AGE_group = case_when(AGE <= 39 ~ "[20,39]", AGE <= 59 ~ "[40,59]", TRUE ~ "[60+]"),
         CCI_group = case_when(CCI_TOTAL == 0 ~ "None (0)", CCI_TOTAL %in% 1:2 ~ "Moderate (1-2)", TRUE ~ "Severe / High (>=3)"),
         BMI_group = case_when(BMI < 18.5 ~ "Underweight (<18.5)", BMI <= 22.9 ~ "Normal weight (18.5-22.9)", TRUE ~ "Overweight (>22.9)"),
         vac_group = case_when(Accumulate_vac == 0 ~ "0 (vac)", Accumulate_vac %in% 1:2 ~ "1-2 (vac)", Accumulate_vac == 3 ~ "3 (vac)", TRUE ~ ">3 (vac)"),
         SEX_label = ifelse(SEX == 0, "Female", "Male"),
         other_symptom = as.integer(rowSums(across(all_of(setdiff(ALL_SYMPTOMS, TARGET_SYMPTOMS)), ~ . == 1), na.rm = TRUE) > 0),
         other_disease = as.integer(rowSums(across(all_of(setdiff(BASELINE_DISEASE, TARGET_DISEASES)), ~ . == 1), na.rm = TRUE) > 0),
         priorinf = paste0("priorinf_", covid_prev_n))

## ---- IPW weights ----------------------------------------------------
ipw <- compute_ipw(cl)
u   <- u %>% left_join(ipw %>% select(SUBJ_ID, sipw), by = "SUBJ_ID")
uw  <- u %>% filter(!is.na(sipw))

## ---- count helpers (unweighted & weighted) --------------------------
catrow <- function(d, var)        d %>% count(group, lev = .data[[var]]) %>% transmute(variable = lev, group, n)
binrow <- function(d, var, label) d %>% group_by(group) %>% summarise(n = sum(.data[[var]] == 1, na.rm = TRUE), .groups = "drop") %>% mutate(variable = label)
wcat   <- function(d, var) d %>% filter(!is.na(.data[[var]])) %>% mutate(w = sipw, lev = as.character(.data[[var]])) %>%
  group_by(group) %>% mutate(wt = sum(w)) %>% group_by(group, lev) %>%
  summarise(wn = sum(w), wt = first(wt), .groups = "drop") %>% transmute(variable = lev, group, wn, wpct = wn / wt * 100)
wbin   <- function(d, var, label) d %>% mutate(v = suppressWarnings(as.numeric(.data[[var]])), w = sipw) %>%
  group_by(group) %>% summarise(wn = sum(w[v == 1], na.rm = TRUE), wt = sum(w[!is.na(v)]), .groups = "drop") %>%
  transmute(variable = label, group, wn, wpct = wn / wt * 100)

vars_cat <- c("CCI_group","SEX_label","AGE_group","BMI_group","vac_group","priorinf")
ft <- bind_rows(map_dfr(vars_cat, ~ catrow(u, .x)), binrow(u, "alcohol", "Alcohol"), binrow(u, "smoking", "Smoking"),
  map_dfr(TARGET_SYMPTOMS, ~ binrow(u, .x, .x)), binrow(u, "other_symptom", "Others_sym"),
  map_dfr(TARGET_DISEASES, ~ binrow(u, .x, .x)), binrow(u, "other_disease", "Others_disease"))
ftw <- bind_rows(map_dfr(vars_cat, ~ wcat(uw, .x)), wbin(uw, "alcohol", "Alcohol"), wbin(uw, "smoking", "Smoking"),
  map_dfr(TARGET_SYMPTOMS, ~ wbin(uw, .x, .x)), wbin(uw, "other_symptom", "Others_sym"),
  map_dfr(TARGET_DISEASES, ~ wbin(uw, .x, .x)), wbin(uw, "other_disease", "Others_disease"))

## ---- assemble wide table --------------------------------------------
nC <- sum(u$group == "Control"); nI <- sum(u$group == "Infected")
wide <- ft %>% pivot_wider(names_from = group, values_from = n, values_fill = 0, id_cols = variable) %>%
  mutate(across(c(Control, Infected), as.numeric))
for (j in c("Control","Infected")) {
  tot <- if (j == "Control") nC else nI
  wide[[j]] <- sprintf("%d (%.1f%%)", wide[[j]], wide[[j]] / tot * 100)
}
wideW <- ftw %>% mutate(cell = sprintf("%.0f (%.1f%%)", wn, wpct)) %>%
  select(variable, group, cell) %>% pivot_wider(names_from = group, values_from = cell) %>%
  rename(Control_IPW = Control, Infected_IPW = Infected)
nCW <- round(sum(uw$sipw[uw$group == "Control"])); nIW <- round(sum(uw$sipw[uw$group == "Infected"]))

final <- bind_rows(
  tibble(variable = "n", Control = as.character(nC), Infected = as.character(nI),
         Control_IPW = as.character(nCW), Infected_IPW = as.character(nIW)),
  wide %>% left_join(wideW, by = "variable"))

out <- file.path(TAB_DIR, "Table1_main758_IPW.csv")
write_excel_csv(final, out)
cat(sprintf("Saved %s  (Control %d -> IPW %d | Infected %d -> IPW %d)\n", out, nC, nCW, nI, nIW))
