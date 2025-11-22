# ======================================================
# Random Forest Evaluation and GSEA on Freezing Effects
# ======================================================

# -------------------------------
# Load Required Libraries
# -------------------------------
library(dplyr)
library(ggplot2)
library(caret)
library(clusterProfiler)
library(enrichplot)
library(ReactomePA)
library(tidyr)
library(org.Hs.eg.db)


# -------------------------------
# Load Datasets
# -------------------------------
load("~/Desktop/share/data/RF/RF_TwinsUK.RData")
load("~/Desktop/share/results/RF_summary.RData")
cov <- read.csv("~/Desktop/share/results/covariates.csv")

# -------------------------------
# Filter for Full Model Results
# -------------------------------
stats.TUK <- stats.TUK %>% filter(model == "full")

# -------------------------------
# Helper Function: Data Preprocessing
# -------------------------------
preprocess_data <- function(data, response_var, features) {
  features_nogeno <- features[!grepl("^rs", features)]
  
  data %>%
    dplyr::rename(y = all_of(response_var)) %>%
    dplyr::select(y, iid, fid, all_of(features)) %>%
    na.omit() %>%
    mutate(across(c(all_of(features_nogeno), y), ~ as.numeric(scale(.))))
}

# -------------------------------
# Preprocessing
# -------------------------------

# Match genotype SNPs to dataset columns
genos <- genos[match(colnames(dataset), gsub(":", ".", genos$SNP)), ]
genos$SNP <- colnames(dataset)
genos$Tag[is.na(genos$set)] <- genos$SNP[is.na(genos$set)]
colnames(dataset) <- genos$Tag

# Extract family ID from individual ID
dataset$fid <- sub(".$", "", dataset$iid)

# Define feature groups
covariates <- c("BMI", "Freezing_time", "Age")
metabolites <- grep("^M[0-9]", colnames(dataset), value = TRUE)
overlap_metabolites <- metabolites[metabolites %in% map$metabolon.id.x]

# Split into training/testing sets
training <- dataset %>% filter(RF == "train")
testing  <- dataset %>% filter(RF == "test")

# -------------------------------
# Main Loop Over Proteins
# -------------------------------
results_df <- data.frame()

for (protein_name in unique(stats.TUK$protein)) {
  model_mode <- "full"
  
  # Special handling for LAP TGF-beta-1 naming
  trait_key <- ifelse(protein_name == "LAP TGF-beta-1", "LAP", protein_name)
  
  selected_genos <- geno_variable$Tag[geno_variable$TRAIT == trait_key]
  
  model_inputs <- list(
    full                = c(covariates, selected_genos, metabolites),
    metabolites         = c(covariates, metabolites),
    metabolites_overlap = c(covariates, overlap_metabolites),
    null                = covariates
  )
  
  if (length(selected_genos) > 0) {
    model_inputs[["genetics"]] <- c(covariates, selected_genos)
  }
  
  features <- model_inputs[[model_mode]]
  
  # Preprocess training and testing data
  train_df <- preprocess_data(training, protein_name, features)
  test_df  <- preprocess_data(testing, protein_name, features)
  
  # Load pre-trained RF model
  rf_model_file <- file.path('~/Desktop/share/results/RF/', paste0(protein_name, "_", model_mode, ".RData"))
  load(rf_model_file)  # loads `results$rfFit`
  
  # Evaluate performance across freezing-time windows
  time_windows <- c(10, 15)
  performance <- numeric(length(time_windows))
  
  for (j in seq_along(time_windows)) {
    i <- time_windows[j]
    
    testing_subset <- testing %>% filter(Freezing_time > i, Freezing_time < (i + 5))
    test_df_subset <- preprocess_data(testing_subset, protein_name, features)
    
    preds <- predict(results$rfFit, newdata = test_df_subset)
    perf <- postResample(pred = preds, obs = test_df_subset$y)
    
    performance[j] <- perf["Rsquared"]
  }
  
  preds <- predict(results$rfFit, newdata = test_df)
  perf <- postResample(pred = preds, obs = test_df$y)
  performance[length(time_windows)+1] <- perf["Rsquared"]
  
  or=results$stats$value[results$stats$stat=='Rsquared' & results$stats$set=='with_siblings']
  
  # Store results
  results_df <- rbind(
    results_df,
    data.frame(protein = protein_name, r2=c(performance, or), window=c(time_windows, 'all', 'original'))
  )
}
  
# -------------------------------
# Summarize and Visualize
# -------------------------------
results_df <- results_df %>%
  tidyr::spread(key = window, value = r2) %>%
  left_join(cov[, c("protein", "beta_freezing_time", "se_freezing_time", "p_freezing_time", "bonferroni_freezing_time")]) %>%
  left_join(stats.TUK)

# Statistical Comparison
wilcox.test(as.numeric(results_df$`10`) - as.numeric(results_df$`15`))

# Boxplot Comparison
boxplot(as.numeric(results_df$`10`), as.numeric(results_df$`15`), as.numeric(results_df$all),
        names = c("10-15", "15-20", "All"), ylab = "R²")

# Plot Freezing Time Effect for Bonferroni-Significant Proteins
g <- results_df %>%
  filter(bonferroni_freezing_time < 0.05) %>%
  dplyr::select(`10`, `15`) %>%
  `colnames<-`(c("10-15 years", "15-20 years")) %>%
  tidyr::gather(key = "Freezing_time", value = "EV") %>%
  ggplot(aes(x = Freezing_time, y = as.numeric(EV) * 100)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.35, width = 0.25) +
  geom_boxplot(width = 0.5, linewidth = 0.35, outlier.size = 0.15, outlier.color = NA, fill = "white") +
  geom_jitter(width = 0.15, shape = 21, alpha = 0.7, size = 2, stroke = 0.35) +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    panel.grid = element_blank(),
    panel.background = element_rect(color = "black", fill = NA, size = 0.45),
    axis.ticks = element_line(colour = "black", size = 0.25),
    aspect.ratio = 1
  ) +
  xlab("Freezing Time") +
  ylab("Explained Variance (EV %)")

png("~/Desktop/Fr_time.png", width = 86, height = 86, units = "mm", res = 400)
print(g)
dev.off()

# -------------------------------
# Gene Set Enrichment Analysis
# -------------------------------
genes <- read.delim("~/Desktop/share/data/Olink/protein_gene_mapping.txt", sep = "\t", header = FALSE)
cov$gene <- genes$V2[match(cov$protein, genes$V1)]

# Map gene symbols to Entrez IDs
symbol_df <- bitr(cov$gene, fromType = "SYMBOL", toType = c("ENTREZID", "SYMBOL"), OrgDb = org.Hs.eg.db)
r1 <- cbind(cov, as.data.frame(symbol_df))

# Build gene list: signed t-statistic
genelist <- r1$beta_freezing_time / r1$se_freezing_time
names(genelist) <- r1$ENTREZID
genelist <- sort(na.omit(genelist), decreasing = TRUE)

# GSEA using GO
gsea_result <- gseGO(
  geneList     = genelist,
  OrgDb        = org.Hs.eg.db,
  ont          = "ALL",
  keyType      = "ENTREZID",
  minGSSize    = 2,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  verbose      = TRUE,
  nPermSimple  = 1000
)

# GSEA using Reactome
fgsea_react <- gsePathway(
  geneList     = genelist,
  organism     = "human",
  minGSSize    = 2,
  maxGSSize    = 500,
  eps          = 0,
  pvalueCutoff = 0.05,
  nPermSimple  = 1000,
  seed         = TRUE
)
