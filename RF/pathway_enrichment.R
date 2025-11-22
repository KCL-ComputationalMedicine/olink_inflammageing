# ============================================
# Pathway Enrichment Analysis
# ============================================

# --- Load Required Libraries ---
library(dplyr)
library(tidyr)
library(magrittr)
library(purrr)

# --- Load Data ---
load("~/Desktop/share/results/RF_summary.RData")
metabolon_ids <- read.csv("~/Desktop/share/data/Metabolon/Metabolon_annotation.csv", check.names = FALSE)

# --- Identify Relevant Predictive Metabolites ---
predictors <- stats.TUK %>%
  filter(model == "metabolites", bonferroni < 0.05) %>%
  dplyr::select(-p) %>%
  inner_join(vip.TUK, by = intersect(names(.), names(vip.TUK)))

# --- Initialize Results Storage ---
path_enr <- tibble(
  pathway = character(),
  p = numeric()
)

# --- Loop Over Unique Sub-Pathways ---
significant_variables <- unique(predictors$variable)
all_metabolites <- unique(metabolon_ids$metabolon.id)
paths <- unique(metabolon_ids$sub.pathway[metabolon_ids$metabolon.id %in% significant_variables])

for (path in paths) {
  
  # Get variables belonging to this pathway
  met <- unique(
    predictors$variable[
      predictors$variable %in% metabolon_ids$metabolon.id[metabolon_ids$sub.pathway == path]
    ]
  )
  
  # Require >1 metabolite for testing
  if (length(met) > 1) {
    sp <- predictors %>%
      filter(variable %in% met) %>%
      pull(importance) %>%
      as.numeric()
    
    np <- predictors %>%
      filter(!variable %in% met, variable %in% all_metabolites) %>%
      pull(importance) %>%
      as.numeric()
    
    # Wilcoxon test + effect size (difference in means)
    wt <- wilcox.test(sp, np, alternative = "greater")

    path_enr <- bind_rows(path_enr, tibble(
      pathway = path,
      p = wt$p.value
      ))
  }
}

# --- Add FDR Correction and Super-Pathway Info ---
path_enr <- path_enr %>%
  mutate(
    q = p.adjust(p, method = "fdr"),
    super_pathway = metabolon_ids$super.pathway[match(pathway, metabolon_ids$sub.pathway)]
  )

# --- Export Results ---
write.csv(path_enr, '~/Desktop/share/results/path_enrichment.csv', row.names = FALSE)
