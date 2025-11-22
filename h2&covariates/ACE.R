# -------------------------------
# Libraries
# -------------------------------
library(tidyr)
library(purrr)
library(tidyverse)
library(dplyr)
library(clusterProfiler)
library(enrichplot)
library(lme4)
require(org.Hs.eg.db)

# -------------------------------
# Load functions
# -------------------------------
source("~/Desktop/share/scripts/utlis/data.normalisation.R")

# -------------------------------
# Heritability function (ACE)
# -------------------------------
heritability <- function(il, df, model) {
  # Evaluates heritability (ACE model) of a protein using the provided formula.
  model <- as.formula(paste0(il, model))
  tmp <- na.omit(df[, c("fid", "Z", all.vars(model))])
  
  # Fix singleton families
  singleton_families <- table(tmp$fid)
  singleton_families <- singleton_families[singleton_families == 1]
  tmp$Z[tmp$fid %in% names(singleton_families)] <- "SG"
  
  # Keep only MZ and DZ twins
  tmp <- tmp[tmp$Z %in% c("MZ", "DZ"), ]
  
  r <- timesaveR::estimate.heritability(
    myformula = model, data = tmp,
    DZ = "DZ", zyg = "Z", fid = "fid",
    checks.CI = TRUE
  )
  
  best <- r$best
  res <- as.data.frame(cbind(il, rownames(r$estimate.best), best, r$estimate.best))
  colnames(res)[1:3] <- c("Protein", "Var", "Best")
  
  return(res)
}

# -------------------------------
# Load and prepare Olink data
# -------------------------------
olink_data <- read.csv("~/Desktop/share/data/Olink/Olink.csv", check.names = FALSE)
protein_list = unique(olink_data$Assay)
olink_data = olink_data %>%
  pivot_wider(names_from=Assay, values_from=NPX_noLOD, id_cols=c(SampleID, iid, Age, BMI, Freezing_time, SEX, Z, Anomaly)) 

# Extract phenotype data
pheno <- unique(olink_data[, c("iid", "SEX", "Z")])

# Preprocess and residualize protein levels
for (protein in protein_list) {
  tmp <- olink_data %>%
    dplyr::select(iid, all_of(protein), Age, BMI, Freezing_time, SEX, Z) %>%
    dplyr::rename(protein = all_of(protein)) %>%
    mutate_at(vars(protein), ~remove.outliers(., 4)) %>%
    na.omit() %>%
    nest(-iid, -SEX, -Z) %>%
    mutate(data = map(data, ~as.data.frame(t(colMeans(.))))) %>%
    unnest(data)
  
  # Residualize
  frm <- formula("inverse.normal(protein) ~ Age + BMI + Freezing_time + SEX")
  tmp[, protein] <- residuals(lm(frm, data = tmp), type = "pearson")
  tmp <- tmp[, c(protein, "iid")]
  
  # Merge back
  pheno <- merge(pheno, tmp, all.x = TRUE)
}

# Add family id and remove anomalies
pheno$fid <- sub(".$", "", pheno$iid)
tmp <- pheno[, c("fid", "iid", "Z")] %>%
  na.omit() %>%
  filter(iid %in% olink_data$iid[is.na(olink_data$Anomaly)])

# Fix singleton families
fams <- table(tmp$fid)
tmp$Z[tmp$fid %in% names(fams[fams == 1])] <- "SG"

# -------------------------------
# Estimate heritability
# -------------------------------
# Clean protein names for R compatibility
clean_names <- function(x) {
  x %>%
    gsub("-| ", "_", .) %>%
    gsub("^[0-9]{1}", "", .)
}

protein_list <- data.frame(original=protein_list, modified=clean_names(protein_list))
colnames(pheno) <- clean_names(colnames(pheno))

# Estimate ACE for all proteins
results <- lapply(protein_list$modified, heritability, df = pheno, model = "~ 1") %>%
  do.call(rbind, .) %>%
  as.data.frame()

# Clean result structure
results <- cbind(results, apply(results[, 4:6], 1, paste, collapse = "_"))
colnames(results) <- c("Protein", "Var", "Best", "Estimate", "Lower", "Upper", "string")

# Reshape and parse components
tmp <- reshape2::dcast(results[, c("Protein", "Var", "string")], Protein ~ Var)

parse_components <- function(comp) {
  t(sapply(comp, function(s) {
    if (is.na(s)) return(rep(0, 3))
    unlist(strsplit(s, split = "_"))
  }))
}

A <- parse_components(tmp$A)
C <- parse_components(tmp$C)
E <- parse_components(tmp$E)

# Combine into final results
r <- as.data.frame(cbind(A, C, E)) %>% apply(2, as.numeric)
colnames(r) <- unlist(lapply(c("A", "C", "E"), function(x) paste0(x, c("", ".L", ".U"))))
rownames(r) <- tmp$Protein

summary_df <- unique(results[, c("Protein", "Best")])
export_table <- merge(summary_df, r, by.x = "Protein", by.y = "row.names", all = TRUE)
export_table$Protein <- protein_list$original[match(export_table$Protein, protein_list$modified)]

# -------------------------------
# Enrichment of non-heritable proteins
# -------------------------------
genes <- read.delim('~/Desktop/share/data/Olink/protein_gene_mapping.txt', sep = '\t', header = FALSE)
export_table$gene <- genes$V2[match(export_table$Protein, genes$V1)]

# get entrez gene symbols
hs <- org.Hs.eg.db
my.symbols <- export_table$gene
r1 <- cbind(export_table, as.data.frame(bitr(my.symbols, 
                                      fromType="SYMBOL", 
                                      toType=c("ENTREZID", "SYMBOL"), 
                                      OrgDb="org.Hs.eg.db")
                                 )
            )

# perform enrichment analysis
p1 <- compareCluster(ENTREZID ~ Best, data = r1, fun = "enrichGO", OrgDb = 'org.Hs.eg.db', pAdjustMethod = "bonferroni")
p2 <- compareCluster(ENTREZID ~ Best, data = r1, fun = "enrichPathway", pAdjustMethod = "bonferroni")

# --- Save results ---
write.csv(export_table, "~/Desktop/share/results/h2.csv", row.names = F)
write.csv(p2@compareClusterResult, "~/Desktop/share/results/predictors_Pathway.csv", row.names = F)
write.csv(p1@compareClusterResult, "~/Desktop/share/results/predictors_GO", row.names = F)
