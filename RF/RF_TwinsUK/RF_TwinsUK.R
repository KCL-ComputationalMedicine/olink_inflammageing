# ================================
# Random Forest model using caret
# ================================

library(dplyr)
library(ggplot2)
library(caret)

# -------------------------------
# Command-line arguments
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)
print(args)

protein_name <- args[1]
output_dir <- args[2]
model_mode <- args[3]  # one of: "full", "metabolites", "metabolites_overlap", "null", (optional) "genetics"

# -------------------------------
# Load dataset
# -------------------------------
load("~/Desktop/share/data/RF/RF_TwinsUK.RData")

# -------------------------------
# Preprocessing
# -------------------------------
# Match genotype IDs to dataset columns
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
selected_genos <- geno_variable$Tag[geno_variable$TRAIT == ifelse(protein_name == 'LAP TGF-beta-1', 'LAP', protein_name)]

# Split into training/testing
training <- dataset %>% filter(RF == "train")
testing  <- dataset %>% filter(RF == "test")

# -------------------------------
# Define model input sets
# -------------------------------
model_inputs <- list(
  full                = c(covariates, selected_genos, metabolites),
  metabolites         = c(covariates, metabolites),
  metabolites_overlap = c(covariates, overlap_metabolites),
  null                = c(covariates)
)

if (length(selected_genos) > 0) {
  model_inputs[["genetics"]] <- c(covariates, selected_genos)
}

if (!(model_mode %in% names(model_inputs))) {
  stop("Invalid model mode provided.")
}

# -------------------------------
# Cross-validation settings
# -------------------------------
fit_control <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 10,
  allowParallel = TRUE
)

# -------------------------------
# Prepare data
# -------------------------------
features <- model_inputs[[model_mode]]

preprocess_data <- function(data, response_var, features) {
  features_nogeno = features[-starts_with(match = "rs", vars = features)]
  data %>%
    dplyr::rename(y = all_of(response_var)) %>%
    dplyr::select(y, iid, fid, all_of(features)) %>%
    na.omit() %>%
    mutate(across(c(all_of(features_nogeno), y), ~as.numeric(scale(.))))
  
}

train_df <- preprocess_data(training, protein_name, features)
test_df  <- preprocess_data(testing, protein_name, features)

# -------------------------------
# Hyperparameter grid
# -------------------------------
n_features <- length(setdiff(features, "y"))
mtry_vals <- unique(floor(n_features * c(0.10, 0.33, 0.5)))
mtry_vals <- mtry_vals[mtry_vals >= 1 & mtry_vals < n_features]

rf_grid <- expand.grid(
  mtry = mtry_vals,
  min.node.size = 10,
  splitrule = "variance"
)

# -------------------------------
# Train the RF model
# -------------------------------
set.seed(42)
rf_fit <- train(
  y ~ .,
  data = train_df[, features],
  method = "ranger",
  trControl = fit_control,
  tuneGrid = rf_grid,
  na.action = na.exclude
)

# -------------------------------
# Predict on test set
# -------------------------------
test_preds <- predict(rf_fit, newdata = test_df)
test_preds_unique <- predict(rf_fit, newdata = test_df[!test_df$fid %in% train_df$fid, ])

# -------------------------------
# Model performance
# -------------------------------
perf_all <- postResample(pred = test_preds, obs = test_df$y)
perf_unique <- postResample(pred = test_preds_unique, obs = test_df$y[!test_df$fid %in% train_df$fid])

# -------------------------------
# Variable importance
# -------------------------------
best_params <- rf_fit$bestTune

set.seed(42)
rf_final <- train(
  y ~ .,
  data = train_df[, features],
  method = "ranger",
  trControl = trainControl(method = "none"),
  tuneGrid = best_params,
  importance = "permutation",
  na.action = na.exclude,
  metric = "Rsquared"
)

vip <- varImp(rf_final, scale = FALSE)

set.seed(42)
rf_perm <- ranger::ranger(
  y ~ .,
  data = train_df[, features],
  importance = "permutation",
  mtry = best_params$mtry,
  min.node.size = best_params$min.node.size,
  splitrule = best_params$splitrule
)

vip_pvals <- ranger::importance_pvalues(
  rf_perm,
  method = "altmann",
  num.permutations = 1000,
  formula = y ~ .,
  data = train_df[, features]
)

# -------------------------------
# Bootstrapping and Permutation Tests
# -------------------------------
n_iter <- 1000
boot_ev <- data.frame()
perm_ev <- data.frame()

for (i in seq_len(n_iter)) {
  # Bootstrap
  boot <- test_df[sample(nrow(test_df), replace = TRUE), ]
  boot_pred <- predict(rf_fit, newdata = boot)
  boot_pred_unique <- predict(rf_fit, newdata = boot[!boot$fid %in% train_df$fid, ])
  
  perf_b <- postResample(boot_pred, boot$y)
  perf_bu <- postResample(boot_pred_unique, boot$y[!boot$fid %in% train_df$fid])
  
  boot_ev <- bind_rows(
    boot_ev,
    as.data.frame(t(perf_b)) %>% mutate(set = "with_siblings"),
    as.data.frame(t(perf_bu)) %>% mutate(set = "without_siblings")
  )
  
  # Permutation
  perm <- test_df
  perm$y <- sample(perm$y)
  perm_pred <- predict(rf_fit, newdata = perm)
  perm_pred_unique <- predict(rf_fit, newdata = perm[!perm$fid %in% train_df$fid, ])
  
  perf_p <- postResample(perm_pred, perm$y)
  perf_pu <- postResample(perm_pred_unique, perm$y[!perm$fid %in% train_df$fid])
  
  perm_ev <- bind_rows(
    perm_ev,
    as.data.frame(t(perf_p)) %>% mutate(set = "with_siblings"),
    as.data.frame(t(perf_pu)) %>% mutate(set = "without_siblings")
  )
}

# -------------------------------
# Confidence intervals and p-values
# -------------------------------
metrics <- c("RMSE", "Rsquared", "MAE")
sets <- c("with_siblings", "without_siblings")
alpha <- 0.95
ci_lower <- (1 - alpha) / 2
ci_upper <- alpha + (1 - alpha) / 2

stat_table <- expand.grid(stat = metrics, set = sets) %>%
  mutate(value = NA, lower = NA, upper = NA, p = NA)

for (metric in metrics) {
  for (set in sets) {
    obs_val <- if (set == "with_siblings") perf_all[[metric]] else perf_unique[[metric]]
    dist <- perm_ev %>% filter(set == !!set) %>% pull(metric)
    boot_dist <- boot_ev %>% filter(set == !!set) %>% pull(metric)
    
    p_val <- if (metric == "Rsquared") {
      mean(dist >= obs_val)
    } else {
      mean(dist <= obs_val)
    }
    
    ci_l <- quantile(boot_dist, probs = ci_lower)
    ci_u <- quantile(boot_dist, probs = ci_upper)
    
    stat_table <- stat_table %>%
      mutate(
        value = ifelse(stat == metric & set == !!set, obs_val, value),
        lower = ifelse(stat == metric & set == !!set, ci_l, lower),
        upper = ifelse(stat == metric & set == !!set, ci_u, upper),
        p = ifelse(stat == metric & set == !!set, p_val, p)
      )
  }
}

# -------------------------------
# Save results
# -------------------------------
results <- list(
  rfFit = rf_fit,
  performance.rfFit = perf_all,
  performance.rfFitUni = perf_unique,
  vip.rfFitp = vip,
  vip.P = vip_pvals,
  perm.EV = boot_ev,
  boot.EV = perm_ev,
  stats = stat_table
)


save(results, file = file.path(output_dir, sprintf("%s_%s.RData", protein_name, model_mode)))
