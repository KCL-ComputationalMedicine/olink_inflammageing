# ============================================================
# Mediation Analysis: eGFR → Metabolite → Protein Pathways
# ============================================================

# --- Load Required Libraries ---
library(dplyr)
library(tidyr)
library(magrittr)
library(purrr)
library(lme4)
library(mediation)

# --- Load Custom Functions ---
source("~/Desktop/share/scripts/utlis/data.normalisation.R")
source("~/Desktop/share/scripts/utlis/return.lmer.coef.R")
source("~/Desktop/share/scripts/utlis/medsens.R")

# --- Load Input Data ---
load("~/Desktop/share/data/RF/RF_TwinsUK.RData")
egf <- read.csv("~/Desktop/share/data/eGFR/eGFR.csv")

# --- Load Significant Metabolites ---
metabolite_list <- read.csv("~/Desktop/share/results/Metabolites_eGFR_lmer.csv") %>%
  filter(q < 0.05)

# --- Map Metabolites to Metabolon IDs ---
metabolon_ids <- read.csv("~/Desktop/share/data/Metabolon/Metabolon_annotation.csv", check.names = FALSE)
anno <- metabolon_ids
metabolite_ids <- metabolon_ids %>%
  filter(name %in% metabolite_list$metabolite) %>%
  pull(metabolon.id)

# --- Load Significant Proteins ---
protein_list <- read.csv("~/Desktop/share/results/Olink_eGFR_lmer.csv") %>%
  filter(q < 0.05)

# --- Load CLPM Results ---
clpm <- read.csv("~/Desktop/share/results/clpm.csv") %>%
  filter(q_rev >= 0.05, q < 0.05)

# ------------------------------------------------------------
# Preprocess Longitudinal eGFR Dataset: Match Closest Olink Date
# ------------------------------------------------------------
egf_clean <- egf %>%
  merge(dataset) %>%
  nest(data = -SampleID) %>%
  mutate(data = map(data, ~ .x[which.min(abs(as.numeric(as.Date(.x$Date) - as.Date(.x$date_olink)))), ])) %>%
  unnest(data) %>%
  mutate(diffP = abs(as.numeric(as.Date(Date) - as.Date(date_olink)))) %>%
  filter(diffP < 10)

# ------------------------------------------------------------
# Run Mediation Analysis for Protein-Metabolite Pairs
# ------------------------------------------------------------
to_test <- clpm %>%
  filter(rhs %in% metabolite_list$metabolite, lhs %in% protein_list$protein)

med_out <- data.frame()

for (i in 1:nrow(to_test)) {
  set.seed(42)
  
  protein <- to_test$lhs[i]
  metabolite_name <- to_test$rhs[i]
  metabolite_id <- anno$metabolon.id[anno$name == metabolite_name]
  
  df <- egf_clean %>%
    filter(CKD == 'FALSE') %>%
    dplyr::select(iid, fid, Age, BMI, Freezing_time, !!metabolite_id, !!protein, eGFR) %>%
    dplyr::rename(m = !!metabolite_id, p = !!protein) %>%
    mutate(across(c(p, m, eGFR), ~ remove.outliers(., 4))) %>%
    na.omit() %>%
    nest(data = -c(iid, fid)) %>%
    mutate(data = map(data, ~ as.data.frame(t(colMeans(.))))) %>%
    unnest(data) %>%
    mutate_at(vars(c(p, m, eGFR, Age, BMI, Freezing_time)), ~as.numeric(scale(.)))
  
  # --- Mediation Model ---
  model_m <- lmer(inverse.normal(m) ~ eGFR + Age + BMI + Freezing_time + (1 | fid), data = df)
  model_p <- lmer(inverse.normal(p) ~ m + eGFR + Age + BMI + Freezing_time + (1 | fid), data = df)
  
  med <- mediate(model_m, model_p, treat = "eGFR", mediator = "m", sims = 1000)
  sum_med <- summary(med)
  
  # --- Robustness Check: OLS Sensitivity (medsens not compatible with lmer) ---
  model_m_lm <- lm(inverse.normal(m) ~ eGFR + Age + BMI + Freezing_time, data = df)
  model_p_lm <- lm(inverse.normal(p) ~ m + eGFR + Age + BMI + Freezing_time, data = df)
  
  med_lm <- mediate(model_m_lm, model_p_lm, treat = "eGFR", mediator = "m", sims = 1000)
  sens <- medsens(med_lm, rho.by = 0.1, sims = 1000)
  sum_sens <- summary(sens)
  
  # --- Collect Results ---
  med_out <- rbind(med_out, data.frame(
    protein = protein,
    metabolite = metabolite_name,
    estimate_ACME = sum_med$d0,
    lower_ACME = sum_med$d0.ci[1],
    upper_ACME = sum_med$d0.ci[2],
    p_ACME = ifelse(sum_med$d0.p == 0, 1/1001, sum_med$d0.p),
    estimate_ADE = sum_med$z0,
    lower_ADE = sum_med$z0.ci[1],
    upper_ADE = sum_med$z0.ci[2],
    p_ADE = sum_med$z0.p,
    estimate_TE = sum_med$tau.coef,
    lower_TE = sum_med$tau.ci[1],
    upper_TE = sum_med$tau.ci[2],
    p_TE = sum_med$tau.p,
    estimate_PM = sum_med$n0,
    lower_PM = sum_med$n0.ci[1],
    upper_PM = sum_med$n0.ci[2],
    p_PM = sum_med$n0.p,
    ACME_rho0 = sum_sens$err.cr.d
  ))
}

# --- Adjust p-values ---
med_out$bonferroni_PM <- p.adjust(med_out$p_ACME, method = "bonferroni")

# --- Export Results ---
write.csv(med_out, "~/Desktop/share/results/mediation.csv", row.names = FALSE)