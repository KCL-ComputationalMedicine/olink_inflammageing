# --------------------------------------------
# Libraries
# --------------------------------------------
library(lavaan)
library(dplyr)
library(tidyr)
library(magrittr)
library(purrr)

# --------------------------------------------
# Load functions and data
# --------------------------------------------
source("~/Desktop/share/scripts/utlis/data.normalisation.R")
load("~/Desktop/share/data/RF/RF_TwinsUK.RData")
load("~/Desktop/share/results/RF_summary.RData")

# --------------------------------------------
# Select significant metabolite-protein pairs
# --------------------------------------------
significant_pairs <- stats.TUK %>%
  filter(model == 'metabolites', bonferroni < 0.05) %>%
  merge(vip.TUK, by = intersect(names(stats.TUK), names(vip.TUK))) %>%
  filter(grepl("^M[0-9]+$", variable), p < 0.001)

# --------------------------------------------
# Cross-Lagged Panel Model (CLPM)
# --------------------------------------------
clpm_results <- data.frame()
fit_stats <- data.frame()

for (i in seq_len(nrow(significant_pairs))) {
  protein <- significant_pairs$protein[i]
  metabolite <- significant_pairs$variable[i]
  
  baseline <- dataset %>% filter(RF == "test") %>% mutate_at(vars(all_of(c(protein,metabolite))), ~remove.outliers(.,4))
  followup <- dataset %>% filter(RF == "longitudinal") %>% mutate_at(vars(all_of(c(protein,metabolite))), ~remove.outliers(.,4))

  # Merge data for longitudinal modeling
  baseline_data <- baseline %>% dplyr::select(iid, fid, Age, BMI, Freezing_time, all_of(metabolite), all_of(protein))
  followup_data <- followup %>% dplyr::select(iid, fid, Age, BMI, Freezing_time, all_of(metabolite), all_of(protein))
  merged_data <- merge(baseline_data, followup_data, by = "iid")
  
  # Rename columns for model input
  colnames(merged_data)[colnames(merged_data) == paste0(metabolite, ".x")] <- "m1"
  colnames(merged_data)[colnames(merged_data) == paste0(metabolite, ".y")] <- "m2"
  colnames(merged_data)[colnames(merged_data) == paste0(protein, ".x")] <- "p1"
  colnames(merged_data)[colnames(merged_data) == paste0(protein, ".y")] <- "p2"
  
  # Normalize outcomes
  merged_data$m2 <- inverse.normal(merged_data$m2)
  merged_data$p2 <- inverse.normal(merged_data$p2)
  
  # Scale predictors and covariates
  merged_data <- merged_data %>%
    mutate(across(c(m1, m2, p1, p2, Age.x, BMI.x, Freezing_time.x), ~ scale(.) %>% as.numeric()))
  
  # Define CLPM structure
  clpm_model <- '
    # Cross-lagged and autoregressive paths
    p2 ~ AR11 * p1 + CL21 * m1 + Age.x + BMI.x + Freezing_time.x
    m2 ~ AR22 * m1 + CL12 * p1 + Age.x + BMI.x + Freezing_time.x
    
    # Residual covariance
    p2 ~~ m2
  '
  
  # Fit SEM model
  fit <- sem(model = clpm_model, data = merged_data, fixed.x = FALSE, se = "robust")
  pe <- summary(fit, fit.measures = TRUE, standardized = TRUE)$pe
  
  # Extract forward and reverse cross-lagged paths
  forward <- pe %>% filter(label == "CL21" & lhs == "p2")
  reverse <- pe %>% filter(label == "CL12" & lhs == "m2")
  
  result_row <- data.frame(
    lhs = protein,
    rhs = anno$name[anno$metabolon.id == metabolite],
    est = forward$est,
    se = forward$se,
    z = forward$z,
    pvalue = forward$pvalue,
    est_rev = reverse$est,
    se_rev = reverse$se,
    z_rev = reverse$z,
    pvalue_rev = reverse$pvalue
  )
  
  clpm_results <- bind_rows(clpm_results, result_row)
  
  # Store overall fit measures
  fit_row <- data.frame(
    lhs = protein,
    rhs = anno$name[anno$metabolon.id == metabolite],
    t(as.data.frame(fitMeasures(fit)))
  )
  fit_stats <- bind_rows(fit_stats, fit_row)
}

# --------------------------------------------
# Adjust p-values (FDR)
# --------------------------------------------
clpm_results$q <- p.adjust(clpm_results$pvalue, method = "fdr")
clpm_results$q_rev <- p.adjust(clpm_results$pvalue_rev, method = "fdr")

# --- Save results ---
write.csv(clpm_results, "~/Desktop/share/results/clpm.csv", row.names = F)
