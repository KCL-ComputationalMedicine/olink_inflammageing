# ============================================
# Libraries
# ============================================
library(lavaan)
library(dplyr)
library(tidyr)
library(magrittr)
library(purrr)


# ============================================
# Initialize storage objects
# ============================================
rffiles <- list.files(path = "~/Desktop/share/results/RF/", pattern = "*RData")

vip.TUK <- data.frame()
stats.TUK <- data.frame()
stats.QBB <- data.frame()
r.QBB <- data.frame()
  
# Extract unique model types
models <- unique(sapply(rffiles, function(x) {
  protein_name = sub("_.*$", "", x)
  return(sub(paste0(protein_name, "_"), "", sub(".RData", "", x)))
}))


# ============================================
# Process Random Forest model results
# ============================================
for (file in rffiles) {

  filepath <- file.path("~/Desktop/share/results/RF/", file)
  protein <- sub("_.*$", "", file)
    
  if (file.exists(filepath)) {
    load(filepath)
  } else {
    next
  }
  
  model=sub(paste0(protein, "_"), "", sub(".RData", "", file))
  
  # Extract R² and CIs for TUK
  stats_tuk <- results$stats %>%
    filter(stat == "Rsquared", set == "with_siblings") %>%
    dplyr::select(value, lower, upper, p)
    
  stats.TUK <- bind_rows(stats.TUK, data.frame(
    protein = protein,
    model = model,
    EV = stats_tuk$value,
    CI_lower = stats_tuk$lower,
    CI_upper = stats_tuk$upper,
    p = stats_tuk$p
  ))
    
  # Extract variable importance (VIP) for TUK
  if ("vip.P" %in% names(results)) {
    vip_entry <- results$vip.P %>%
      as.data.frame() %>%
      tibble::rownames_to_column("variable") %>%
      mutate(protein = protein, model = model) %>%
      mutate(importance=ifelse(importance < 0,0,importance)) %>%
      dplyr::rename(p = pvalue)
      
    vip.TUK <- bind_rows(vip.TUK, vip_entry)
  }
    
  # Extract QBB stats if available
  if ("stats.QBB" %in% names(results) && nrow(results$stats.QBB) > 0) {
    stats_qbb <- results$stats.QBB %>%
      filter(stat == "Rsquared" & sex != 'M') %>%
      dplyr::select(aptamerID, sex, value, lower, upper, p)
      
    r_qbb <- results$stats.QBB %>%
      filter(stat == "Pearson" & sex != 'M') %>%
      dplyr::select(aptamerID, sex, value, p)
      
    stats.QBB <- bind_rows(stats.QBB, data.frame(
      protein = protein,
      model = model,
      aptamer = stats_qbb$aptamerID,
      sex = stats_qbb$sex,
      EV = stats_qbb$value,
      CI_lower = stats_qbb$lower,
      CI_upper = stats_qbb$upper,
      p = stats_qbb$p
    ))
      
    r.QBB <- bind_rows(r.QBB, data.frame(
      protein = protein,
      model = model,
      aptamer = r_qbb$aptamerID,
      sex = r_qbb$sex,
      r = r_qbb$value,
      p = r_qbb$p
    ))
  }
}


# Effective n of independent test was previously estimated
meff=45
stats.TUK = stats.TUK %>%
  mutate_at(vars(EV, CI_lower, CI_upper, p), ~as.numeric(.)) %>%
  mutate(bonferroni=ifelse(p*meff>1, 1, p*meff))

# Select proteins with significant results in TUK using metabolite model
significant_proteins <- stats.TUK %>%
  filter(model == "metabolites", bonferroni < 0.05) %>%
  pull(protein)


vip.TUK = vip.TUK %>%
  filter(model == 'metabolites' & protein %in% significant_proteins)

# =================
# QBB replication
# =================
# Filter QBB stats for those proteins, select best probe per protein
stats.QBB.tmp <- stats.QBB %>%
  mutate(across(c(EV, CI_lower, CI_upper, p), as.numeric)) %>%
  filter(protein %in% significant_proteins,
         model == "metabolites_overlap",
         sex == "ALL") %>%
  group_by(protein, model) %>%
  slice_max(order_by = EV, n = 1) %>%
  ungroup() %>%
  left_join(r.QBB[, c("protein", "model", "aptamer", "sex", "r")], 
            by = c("protein", "model", "aptamer", "sex")) %>%
  mutate(q = p.adjust(p, method = "fdr"))

# Add null model statistics and sensitivity analysis in females only
stats.QBB = stats.QBB %>%
  anti_join(stats.QBB.tmp) %>%
  merge(stats.QBB.tmp[,c("protein", "aptamer")]) %>%
  plyr::rbind.fill(., stats.QBB.tmp)

# ============================================
# Save summary outputs
# ============================================
save(vip.TUK, stats.TUK, stats.QBB, file = "~/Desktop/share/results/RF_summary.RData")
