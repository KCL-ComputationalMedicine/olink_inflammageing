# ====================================================
# Test Olink association with covariates
# ====================================================

# Load necessary libraries
library(tidyr)
library(purrr)
library(tidyverse)
library(dplyr)
library(clusterProfiler)
library(enrichplot)
library(lme4)
require(org.Hs.eg.db)
require(DOSE)

# Load utility functions
source("~/Desktop/share/scripts/utlis/return.lmer.coef.R")
source("~/Desktop/share/scripts/utlis/data.normalisation.R")
source("~/Desktop/share/scripts/utlis/estimate_meff.R")

# -------------------------------
# Load Olink protein data
# -------------------------------
olink_data <- read.csv("~/Desktop/share/data/Olink/Olink.csv", check.names = FALSE)
protein_list = unique(olink_data$Assay)
olink_data = olink_data %>%
  pivot_wider(names_from=Assay, values_from=NPX_noLOD, id_cols=c(SampleID, iid, Age, BMI, Freezing_time, SEX)) 

# -------------------------------
# Adjust for covariates: Age, Sex, BMI, Freezing time
# -------------------------------
results <- data.frame()

for (protein in protein_list) {
  
  # Select and preprocess data
  tmp <- olink_data %>%
    dplyr::select(iid, all_of(protein), Age, BMI, SEX, Freezing_time) %>%
    dplyr::rename(protein = all_of(protein)) %>%
    mutate(protein = remove.outliers(protein, 4)) %>%
    na.omit() %>%
    nest(data = c(-iid, -SEX)) %>%
    mutate(data = map(data, ~as.data.frame(t(colMeans(.))))) %>%
    unnest(data) %>%
    mutate(fid = sub('.$', '', iid))
  
  N <- nrow(tmp)
  
  # Fit linear mixed-effects model
  model_formula <- as.formula("inverse.normal(protein) ~ Age + BMI + SEX + Freezing_time + (1|fid)")
  model <- lmer(model_formula, data = tmp)
  
  # Extract coefficients
  age_effect  <- unlist(return.coeff.lmer(model, 'Age'))
  bmi_effect  <- unlist(return.coeff.lmer(model, 'BMI'))
  sex_effect  <- unlist(return.coeff.lmer(model, 'SEX'))
  ft_effect   <- unlist(return.coeff.lmer(model, 'Freezing_time'))
  
  # Append to results table
  results <- rbind(
    results, 
    data.frame(protein = protein, n = N, var = 'age', beta = age_effect[1], se = age_effect[2], p = age_effect[3]),
    data.frame(protein = protein, n = N, var = 'sex', beta = sex_effect[1], se = sex_effect[2], p = sex_effect[3]),
    data.frame(protein = protein, n = N, var = 'bmi', beta = bmi_effect[1], se = bmi_effect[2], p = bmi_effect[3]),
    data.frame(protein = protein, n = N, var = 'freezing_time', beta = ft_effect[1], se = ft_effect[2], p = ft_effect[3])
  )
}

# -------------------------------
# Multiple testing correction (MEFF)
# -------------------------------
# Estimate effective number of independent tests
meff_input <- olink_data %>%
  dplyr::select(all_of(protein_list)) %>%
  setNames(paste0("protein", seq_along(protein_list)))

meff <- estimate.meff(meff_input, method = "Li")

# Recalculate p-values and apply Bonferroni-like correction
results <- results %>%
  mutate(
    p = 2 * pnorm(abs(beta) / se, lower.tail = FALSE),
    bonferroni = ifelse(p*meff>1, 1, p*meff)
  )

# -------------------------------
# Output: wide-format summary table
# -------------------------------
export_table <- results %>%
  pivot_wider(names_from = var, values_from = c(n, beta, se, p, bonferroni))

# --- Save results ---
write.csv(export_table, "~/Desktop/share/results/covariates.csv", row.names = F)


# --------------------------------------------------
# Enrichment of proteins ssociated with storage time
# --------------------------------------------------
genes <- read.delim('~/Desktop/share/data/Olink/protein_gene_mapping.txt', sep = '\t', header = FALSE)
export_table$gene <- genes$V2[match(export_table$protein, genes$V1)]

# get entrez gene symbols
hs <- org.Hs.eg.db
my.symbols <- export_table$gene
r1 <- cbind(export_table, as.data.frame(bitr(my.symbols, 
                                             fromType="SYMBOL", 
                                             toType=c("ENTREZID", "SYMBOL"), 
                                             OrgDb="org.Hs.eg.db")
)
)

r1$group=r1$bonferroni_freezing_time<0.05

# perform enrichment analysis
p1 <- compareCluster(ENTREZID ~ group, data = r1, fun = "enrichGO", OrgDb = 'org.Hs.eg.db', pAdjustMethod = "bonferroni")
p2 <- compareCluster(ENTREZID ~ group, data = r1, fun = "enrichPathway", pAdjustMethod = "bonferroni")

# --- Save results ---
write.csv(p2@compareClusterResult, "~/Desktop/share/results/storage_Pathway.csv", row.names = F)
write.csv(p1@compareClusterResult, "~/Desktop/share/results/storage_GO", row.names = F)


# we want the log2 fold change 
original_gene_list <- abs(r1$beta_freezing_time/r1$se_freezing_time)

# name the vector
names(original_gene_list) <- r1$ENTREZID

# omit any NA values 
gene_list<-na.omit(original_gene_list)

# sort the list in decreasing order (required for clusterProfiler)
gene_list = sort(gene_list, decreasing = TRUE) ...0 enriched terms found
gse <- gseGO(geneList=gene_list, OrgDb = 'org.Hs.eg.db', pAdjustMethod = "bonferroni")

kegg_organism = "dme"
kk2 <- gseKEGG(geneList     = gene_list,
               nPerm        = 10000,
               minGSSize    = 3,
               maxGSSize    = 800,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none",
               keyType       = "ncbi-geneid")