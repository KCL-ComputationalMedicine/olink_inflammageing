# ------------------------------------------------------------------------------
# Random Forest Performance Evaluation Script (QBB)
# ------------------------------------------------------------------------------

# --- Load required packages ---
library(dplyr)
library(ggplot2)
library(caret)

# --- Parse command-line arguments ---
args <- commandArgs(trailingOnly = TRUE)
protein_name <- args[1]
model_dir <- args[2]
model_mode <- args[3]  # one of: "metabolites_overlap", "null"

print(args)

# --- Load data and trained RF models ---
load("~/Desktop/share/data/RF/RF_QBB.RData")  # base RF object
load(file.path(model_dir, paste0(protein_name, "_", model_mode, ".RData")))  # model output file

# --- Define covariates and metabolite predictors ---
covariates <- c("BMI", "Freezing_time", "Age")
metabolites <- grep("^M[0-9]", colnames(metabo), value = TRUE)

# --- Initialize results dataframe ---
stats <- data.frame()

# --- Loop over Somalogic aptamers associated with the target protein ---
for (apt in soma$Somalogic[soma$trait == protein_name]) {
  
  if (length(apt) == 0) next
  
  for (sex in c("M", "F", "ALL")) {
    
    # --- Subset data by sex ---
    te <- if (sex == "ALL") metabo else metabo[metabo$sex == sex,]
    
    # --- Prepare modeling data ---
    te <- te %>%
      dplyr::rename(y = all_of(apt)) %>%
      dplyr::select(all_of(c(covariates, metabolites)), y) %>%
      na.omit() %>%
      mutate(across(everything(), ~as.numeric(scale(.))))
    
    # --- Predict using pre-trained RF model ---
    predicted <- predict(results$rfFit, newdata = te)
    
    # --- Evaluate model accuracy ---
    perf <- postResample(pred = predicted, obs = te$y)
    cor_s <- cor.test(predicted, te$y, method = "spearman")
    cor_p <- cor.test(predicted, te$y, method = "pearson")
    
    # --- Initialize containers for bootstrapping and permutation testing ---
    n.it <- 1000
    boot.EV <- data.frame()
    perm.EV <- data.frame()
    
    for (i in 1:n.it) {
      # Bootstrapping: sample with replacement
      boot <- te[sample(1:nrow(te), replace = TRUE),]
      pred_boot <- predict(results$rfFit, newdata = boot)
      perf_boot <- t(as.data.frame(postResample(pred = pred_boot, obs = boot$y)))
      boot.EV <- rbind(boot.EV, cbind(perf_boot, set = sex, aptamerID = apt))
      
      # Permutation: shuffle outcome
      perm <- te
      perm$y <- sample(perm$y)
      pred_perm <- predict(results$rfFit, newdata = perm)
      perf_perm <- t(as.data.frame(postResample(pred = pred_perm, obs = perm$y)))
      perm.EV <- rbind(perm.EV, cbind(perf_perm, set = sex, aptamerID = apt))
    }
    
    boot.EV <- na.omit(boot.EV)
    perm.EV <- na.omit(perm.EV)
    
    # --- Confidence Intervals and p-values ---
    alpha <- 0.95
    pl <- ((1 - alpha) / 2) * 100
    pu <- (alpha + (1 - alpha) / 2) * 100
    
    for (stat in c("RMSE", "Rsquared", "MAE")) {
      if (stat == "Rsquared") {
        p.dist <- table(as.numeric(perm.EV[[stat]]) >= as.numeric(perf[stat]))["TRUE"]
      } else {
        p.dist <- table(as.numeric(perm.EV[[stat]]) <= as.numeric(perf[stat]))["TRUE"]
      }
      p.val <- (ifelse(is.na(p.dist), 0, p.dist) + 1) / (n.it + 1)
      lower <- max(0, quantile(as.numeric(boot.EV[[stat]]), probs = pl / 100, na.rm = TRUE))
      upper <- min(1, quantile(as.numeric(boot.EV[[stat]]), probs = pu / 100, na.rm = TRUE))
      
      stats <- rbind(stats, data.frame(
        stat = stat, value = perf[stat],
        lower = lower, upper = upper,
        p = p.val, sex = sex, aptamerID = apt
      ))
    }
    
    # --- Add correlation statistics ---
    stats <- rbind(stats, data.frame(
      stat = c("Pearson", "Spearman"),
      value = c(cor_p$estimate, cor_s$estimate),
      lower = NA, upper = NA,
      p = c(cor_p$p.value, cor_s$p.value),
      sex = sex, aptamerID = apt
    ))
  }
}

# --- Save results ---
results$stats.QBB <- stats
save(results, file = file.path(model_dir, sprintf("%s_%s.RData", protein_name, model_mode)))