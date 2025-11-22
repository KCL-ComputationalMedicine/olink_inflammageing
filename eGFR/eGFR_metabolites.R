# ============================================================
# Association Between Metabolon-Derived Metabolites and eGFR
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
metabolon_data <- read.csv("~/Desktop/share/data/Metabolon/Metabolon.csv", check.names = FALSE)
metabolon_ids = read.csv("~/Desktop/share/data/Metabolon/Metabolon_annotation.csv", check.names = FALSE)

# --- Pivot Metabolon Data to Wide Format ---
metabolon_data <- metabolon_data %>%
  pivot_wider(
    names_from = Metabolite,
    values_from = value,
    id_cols = c(iid, fid, Age, BMI, Freezing_time, SEX, date_metabolon)
  )

# --- Define Uremic Toxins (from literature and uremic toxins database) ---
uremic_toxins <- c(
  "dimethylarginine (SDMA + ADMA)", "guanidinosuccinate", "kynurenine", "guanidinoacetate", 
  "phenylacetylglutamine", "mannitol/sorbitol", "nicotinamide", "creatinine",
  "oxalate (ethanedioate)", "quinolinate", "N2,N2-dimethylguanosine", "orotidine",
  "pseudouridine", "urate", "erythritol", "trimethylamine N-oxide",
  "3-carboxy-4-methyl-5-propyl-2-furanpropanoate (CMPF)", "N1-methyladenosine",
  "p-cresol sulfate", "3-indoxyl sulfate", "N-acetylalanine", "N-acetylserine",
  "3-methylglutarylcarnitine (1)", "5-methylthioadenosine (MTA)", "7-methylguanine",
  "glycine", "imidazole propionate", "isobutyrylcarnitine", "N-acetylhistidine",
  "N-acetylneuraminate", "N6-carbamoylthreonyladenosine", "pro-hydroxy-pro", 
  "vanillylmandelate (VMA)"
)

# --- Merge and Align eGFR and Metabolon Samples by Closest Date (≤10 Days) ---
egf_metabo <- egf %>%
  dplyr::select(iid, Date, eGFR) %>%
  inner_join(metabolon_data, by = "iid") %>%
  nest(data = -c(iid, Age)) %>%
  mutate(data = map(data, ~ .x[which.min(abs(as.numeric(as.Date(.x$date_metabolon) - as.Date(.x$Date)))), ])) %>%
  unnest(data) %>%
  filter(abs(as.numeric(as.Date(date_metabolon) - as.Date(Date))) < 10)

# --- Identify Relevant Metabolites ---
significant_pairs <- stats.TUK %>%
  filter(model == "metabolites", bonferroni < 0.05) %>%
  inner_join(vip.TUK, by = intersect(names(stats.TUK), names(vip.TUK))) %>%
  filter(grepl("^M[0-9]+$", variable), p < 0.001) %>%
  filter(variable %in% metabolon_ids$metabolon.id[metabolon_ids$name %in% uremic_toxins])

# --- Run Mixed Effects Models for Each Significant Uremic Metabolite ---
out_lmer <- data.frame()

for (metabolite in unique(significant_pairs$variable)) {
  
  tmp <- egf_metabo %>%
    dplyr::select(iid, fid, all_of(metabolite), Age, BMI, Freezing_time, eGFR, SEX) %>%
    dplyr::rename(metabolite = all_of(metabolite)) %>%
    mutate(across(c(metabolite, eGFR), ~ remove.outliers(., 4))) %>%
    drop_na() %>%
    mutate(across(c(metabolite, eGFR, BMI, Age, Freezing_time), ~ as.numeric(scale(.))))
  
  N <- nrow(tmp)
  
  model_formula <- inverse.normal(metabolite) ~ eGFR + Age + SEX + BMI + Freezing_time + (1 | fid)
  model <- lmer(model_formula, data = tmp)
  eg <- unlist(return.coeff.lmer(model, "eGFR"))
  
  out_lmer <- bind_rows(out_lmer, data.frame(
    metabolite = metabolon_ids$name[metabolon_ids$metabolon.id == metabolite],
    n = N,
    beta = eg[1],
    se = eg[2],
    p = eg[3]
  ))
}

# --- Adjust p-values for Multiple Testing (FDR) ---
out_lmer <- out_lmer %>%
  mutate(
    p = 2 * pnorm(abs(beta) / se, lower.tail = FALSE),
    q = p.adjust(p, method = "fdr")
  )

# --- Save results ---
write.csv(out_lmer, "~/Desktop/share/results/Metabolites_eGFR_lmer.csv", row.names = F)
