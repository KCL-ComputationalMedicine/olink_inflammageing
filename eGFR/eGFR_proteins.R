# ============================================================
# Association Between Olink Protein Levels and eGFR
# ============================================================

# --- Load Required Libraries ---
library(dplyr)
library(tidyr)
library(magrittr)
library(purrr)
library(lme4)

# --- Load Custom Functions ---
source("~/Desktop/share/scripts/utlis/data.normalisation.R")
source("~/Desktop/share/scripts/utlis/return.lmer.coef.R")

# --- Load Data ---
load("~/Desktop/share/results/RF_summary.RData")

egf <- read.csv("~/Desktop/share/data/eGFR/eGFR.csv")

# Pivot Olink data from long to wide format (Assays as columns)
olink_data <- read.csv("~/Desktop/share/data/Olink/Olink.csv", check.names = FALSE) %>%
  pivot_wider(
    names_from = Assay,
    values_from = NPX,
    id_cols = c(SampleID, iid, Age, BMI, Freezing_time, SEX, Ethnicity, date_olink)
  )

# --- Load Significant Metabolites (from prior analysis) ---
metabolite_list <- read.csv("~/Desktop/share/results/Metabolites_eGFR_lmer.csv") %>%
  filter(q < 0.05)

# Map significant metabolite names to metabolon IDs
metabolon_ids <- read.csv("~/Desktop/share/data/Metabolon/Metabolon_annotation.csv", check.names = FALSE) %>%
  filter(name %in% metabolite_list$metabolite) %>%
  pull(metabolon.id)

# --- Identify Proteins Associated with These Metabolites ---
protein_list <- stats.TUK %>%
  filter(model == "metabolites", bonferroni < 0.05) %>%
  inner_join(vip.TUK, by = intersect(names(stats.TUK), names(vip.TUK))) %>%
  filter(grepl("^M[0-9]+$", variable), p < 0.001) %>%
  filter(variable %in% metabolon_ids) %>%
  distinct(protein)

# --- Match eGFR and Olink Data by SampleID and Closest Dates (within 10 days) ---
egf_olink <- egf %>%
  dplyr::select(-Age) %>%
  merge(olink_data) %>%
  filter(Ethnicity == 'White') %>%
  nest(data = -SampleID) %>%
  mutate(data = map(data, ~ .[which.min(abs(as.Date(.$Date) - as.Date(.$date_olink))), ])) %>%
  unnest(data) %>%
  filter(abs(as.Date(Date) - as.Date(date_olink)) < 10)

# --- Initialize Output Data Frames ---
out_lmer <- data.frame()
out_percentile <- data.frame()

# ============================================================
# Loop Through Each Protein and Test Association with eGFR
# ============================================================
for (protein in protein_list$protein) {
  
  # -- Prepare and Clean Data --
  tmp <- egf_olink %>%
    dplyr::select(iid, all_of(protein), Age, BMI, Freezing_time, eGFR, CKD, SEX) %>%
    mutate(
      CKD = ifelse(CKD == 'FALSE', 0, 1),
      SEX = ifelse(SEX == 'F', 2, 1),
      fid = sub(".$", "", iid),
    ) %>%
    dplyr::rename(protein = all_of(protein)) %>%
    mutate(across(c(protein, eGFR), ~ remove.outliers(., 4))) %>%
    drop_na() %>%
    nest(data=c(-iid, -fid)) %>%
    mutate(data = map(data, ~as.data.frame(t(colMeans(.))))) %>%
    unnest(c(data)) %>%
    mutate(
      eGFR_unscaled = eGFR,
      protein_unscaled = protein,
    ) %>%
    mutate_at(vars(protein, eGFR, BMI, Age, Freezing_time), ~as.numeric(scale(.))) 
  
  N <- nrow(tmp)
  
  # -- Fit Linear Mixed-Effects Model --
  model_formula <- inverse.normal(protein) ~ eGFR + Age + SEX + BMI + Freezing_time + (1 | fid)
  model <- lmer(model_formula, data = tmp)
  eg <- unlist(return.coeff.lmer(model, "eGFR"))
  
  out_lmer <- bind_rows(out_lmer, data.frame(
    protein = protein,
    n = N,
    beta = eg[1],
    se = eg[2],
    p = eg[3]
  ))
  
  # ============================================================
  # Quantile Analysis in Individuals Without CKD
  # ============================================================
  tmp <- filter(tmp, CKD == 0) %>%
    mutate(
      protein_res = resid(lm(protein_unscaled ~ Age + BMI + Freezing_time + factor(SEX), data = .)),
      eGFR_res = resid(lm(eGFR_unscaled ~ Age + factor(SEX), data = .))
    )
  
  for (perc in c(0.25, 0.1)) {
    
    cutoffs <- quantile(tmp$eGFR_res, probs = c(perc, 1 - perc))
    low <- tmp$eGFR_res <= cutoffs[1]
    high <- tmp$eGFR_res >= cutoffs[2]
    
    pval_global <- wilcox.test(tmp$protein_res[low], tmp$protein_res[high], exact = FALSE)$p.value
    fold_change_global <- 2^(mean(tmp$protein_res[low]) - mean(tmp$protein_res[high]))
    
    # -- Permutation Test (1000 Iterations) --
    perm_results <- purrr::map_dfr(1:1000, function(i) {
      tmp_perm <- tmp[sample(nrow(tmp)), ]
      tmp_perm <- tmp_perm[!duplicated(tmp_perm$fid), ]
      cutoffs_perm <- quantile(tmp_perm$eGFR_res, probs = c(perc, 1 - perc))
      low_perm <- tmp_perm$eGFR_res <= cutoffs_perm[1]
      high_perm <- tmp_perm$eGFR_res >= cutoffs_perm[2]
      ml <- mean(tmp_perm$protein_res[low_perm], na.rm = TRUE)
      mh <- mean(tmp_perm$protein_res[high_perm], na.rm = TRUE)
      fc <- 2^(ml - mh)
      data.frame(
        MeanLow = ml,
        MeanHigh = mh,
        PercentageIncrease = (fc - 1) * 100
      )
    })
    
    # -- Confidence Interval for Fold Change --
    ci_mean <- mean(perm_results$PercentageIncrease, na.rm = TRUE)
    ci_sd <- sd(perm_results$PercentageIncrease, na.rm = TRUE)
    ci_low <- ci_mean - 1.96 * ci_sd
    ci_high <- ci_mean + 1.96 * ci_sd

    
    # -- Summarize and Append Results --
    summary_df <- perm_results %>%
      dplyr::summarise(across(everything(), mean, na.rm = TRUE)) %>%
      mutate(
        PercentageIncrease_low = ci_low,
        PercentageIncrease_high = ci_high
        )
    
    out_percentile <- bind_rows(out_percentile, data.frame(
      protein = protein,
      perc = perc,
      nlow = sum(low),
      nhigh = sum(high),
      summary_df,
      Pvalue_Global=pval_global
    ))
  }
}

# ============================================================
# Final Output and Save Results
# ============================================================
# -- Adjust p-values for eGFR association --
out_lmer <- out_lmer %>%
  mutate(
    p = 2 * pnorm(abs(beta) / se, lower.tail = FALSE),
    q = p.adjust(p, method = "fdr")
  )


# -- Adjust p-values for Quantile Test --
out_percentile <- out_percentile %>%
  filter(protein %in% out_lmer$protein[out_lmer$q<0.05]) %>%
  nest(data = -perc) %>%
  mutate(q = map(data, ~ p.adjust(.$Pvalue_Global, method = "fdr"))) %>%
  unnest(cols = c(data, q))

# --- Save results ---
write.csv(out_lmer, "~/Desktop/share/results/Olink_eGFR_lmer.csv", row.names = F)
write.csv(out_percentile, "~/Desktop/share/results/Olink_eGFR_percentiles.csv", row.names = F)
