# =========================
# Packages
# =========================
library(dplyr)
library(tidyr)
library(purrr)
library(fixest)
library(tibble)

# =========================
# 0) Setup & variable naming
# =========================
load("~/Desktop/share/data/RF/RF_TwinsUK.RData")
load("~/Desktop/share/results/RF_summary.RData")
source("~/Desktop/share/scripts/utlis/data.normalisation.R")

df <- dataset %>%
  filter(RF != "longitudinal") %>%
  mutate(
    PairID   = fid,                  # family/pair ID
    Zygosity = toupper(ZYGOSITY),    # "MZ" or "DZ"
    SEX      = factor(SEX)
  )

# Significant protein–metabolite pairs (TwinsUK)
pairs <- stats.TUK %>%
  filter(model == "metabolites", bonferroni < 0.05) %>%
  merge(vip.TUK, by = intersect(names(stats.TUK), names(vip.TUK))) %>%
  filter(grepl("^M[0-9]+$", variable), p < 0.001) %>%
  mutate(metabolite = variable) %>%
  dplyr::select(protein, metabolite) %>%
  tibble::as_tibble()

# Rename protein columns: replace "-" with "_"
proteins_new <- gsub("-", "_", pairs$protein)
names_map    <- setNames(proteins_new, pairs$protein)

# Apply renaming only if the column exists
for (old in names(names_map)) {
  if (old %in% names(df)) {
    names(df)[names(df) == old] <- names_map[[old]]
  }
}

# Update protein names in pairs
pairs <- pairs %>%
  mutate(protein = gsub("-", "_", protein)) %>%
  as_tibble()

# =========================
# 1) (Optional) Rank-IN transformation
#    — applied to both proteins and metabolites
# =========================
rin <- function(x) {
  r <- rank(remove.outliers(x,4), na.last = "keep", ties.method = "average")
  qnorm((r - 0.5) / sum(!is.na(r)))
}

df <- df %>%
  mutate(across(all_of(c(pairs$protein, pairs$metabolite)), rin))

# Indicator for DZ twins (used in the contrast model)
df <- df %>%
  mutate(DZ = as.integer(Zygosity == "DZ"))

# =========================
# 2) Utility: prepare complete data for a protein–metabolite pair
#    and retain only pairs with ≥2 valid observations
# =========================
prep_pair_data <- function(df, y, x) {
  required <- c("PairID", "Zygosity", "DZ", "Age", "BMI", "Freezing_time", y, x)
  df %>%
    dplyr::select(dplyr::all_of(required)) %>%
    tidyr::drop_na() %>%
    dplyr::group_by(PairID) %>%
    dplyr::filter(dplyr::n() >= 2) %>%   # at least 2 observations per pair
    dplyr::ungroup()
}

# =========================
# 3) Fixed effects within zygosity (MZ or DZ separately)
# =========================
fit_fe_stratum <- function(df, y, x, stratum = c("MZ", "DZ")) {
  stratum <- match.arg(stratum)
  d <- prep_pair_data(df, y, x) %>%
    filter(Zygosity == stratum)
  
  if (nrow(d) < 2) {
    return(
      tibble(
        protein     = y,
        metabolite  = x,
        Zygosity    = stratum,
        beta_within = NA_real_, se = NA_real_, p = NA_real_,
        r2_within   = NA_real_, r2_adj = NA_real_,
        n_obs       = nrow(d),
        n_pairs     = dplyr::n_distinct(d$PairID)
      )
    )
  }
  
  form <- as.formula(paste0(y, " ~ ", x, " + Age + BMI + Freezing_time | PairID"))
  m <- feols(form, data = d, cluster = ~ PairID)
  
  tibble(
    protein     = y,
    metabolite  = x,
    Zygosity    = stratum,
    beta_within = unname(coef(m)[x]),
    se          = unname(sqrt(diag(vcov(m)))[x]),
    p           = unname(summary(m)$coeftable[x, "Pr(>|t|)"]),
    r2_within   = fixest::fitstat(m, "wr2")$wr2,
    r2_adj      = fixest::fitstat(m, "ar2")$ar2,
    n_obs       = nobs(m),
    n_pairs     = length(fixest::fixef(m)$PairID)
  )
}

# =========================
# 4) Contrast MZ vs DZ in a unified model
#    Model: Y ~ X * DZ + covariates | PairID
#    -> beta_X = slope in MZ
#       beta_X:DZ = slope difference (DZ – MZ)
# =========================
fit_fe_contrast <- function(df, y, x) {
  d <- prep_pair_data(df, y, x)
  
  if (nrow(d) < 2) {
    return(
      tibble(
        protein    = y, metabolite = x,
        beta_MZ    = NA_real_, se_MZ = NA_real_, p_MZ = NA_real_,
        diff_DZ_minus_MZ = NA_real_, se_diff = NA_real_, p_diff = NA_real_,
        beta_DZ    = NA_real_, se_DZ = NA_real_, p_DZ = NA_real_,
        r2_within  = NA_real_, r2_adj = NA_real_,
        n_obs      = nrow(d),
        n_pairs    = dplyr::n_distinct(d$PairID)
      )
    )
  }
  
  form <- as.formula(paste0(y, " ~ ", x, " * DZ + Age + BMI + Freezing_time | PairID"))
  m <- feols(form, data = d, cluster = ~ PairID)
  
  # MZ slope (DZ = 0)
  b_MZ  <- unname(coef(m)[x])
  se_MZ <- unname(sqrt(diag(vcov(m)))[x])
  p_MZ  <- unname(summary(m)$coeftable[x, "Pr(>|t|)"])
  
  # Difference DZ – MZ (interaction term)
  int_name <- paste0(x, ":DZ")
  b_diff   <- unname(coef(m)[int_name])
  se_diff  <- unname(sqrt(diag(vcov(m)))[int_name])
  p_diff   <- unname(summary(m)$coeftable[int_name, "Pr(>|t|)"])
  
  # DZ slope = MZ + difference
  V    <- vcov(m)
  b_DZ <- b_MZ + b_diff
  se_DZ <- sqrt(V[x, x] + V[int_name, int_name] + 2 * V[x, int_name])
  z_DZ <- b_DZ / se_DZ
  p_DZ <- 2 * pnorm(-abs(z_DZ))
  
  tibble(
    protein    = y,
    metabolite = x,
    beta_MZ    = b_MZ,  se_MZ = se_MZ,  p_MZ = p_MZ,
    diff_DZ_minus_MZ = b_diff, se_diff = se_diff, p_diff = p_diff,
    beta_DZ    = b_DZ,  se_DZ = se_DZ,  p_DZ = p_DZ,
    r2_within  = fixest::fitstat(m, "wr2")$wr2,
    r2_adj     = fixest::fitstat(m, "ar2")$ar2,
    n_obs      = nobs(m),
    n_pairs    = length(fixest::fixef(m)$PairID)
  )
}

# =========================
# 5) Run models across all protein–metabolite pairs
# =========================
# Separate fixed effects models for MZ and DZ
res_MZ <- purrr::pmap_dfr(pairs, ~ fit_fe_stratum(df, ..1, ..2, stratum = "MZ")) %>%
  dplyr::mutate(q = p.adjust(p, method = "fdr"))

res_DZ <- purrr::pmap_dfr(pairs, ~ fit_fe_stratum(df, ..1, ..2, stratum = "DZ")) %>%
  dplyr::mutate(q = p.adjust(p, method = "fdr"))

# Contrast model (MZ vs DZ within a single specification)
res_contrast <- purrr::pmap_dfr(pairs, ~ fit_fe_contrast(df, ..1, ..2)) %>%
  dplyr::mutate(
    q_MZ   = p.adjust(p_MZ,  method = "fdr"),
    q_DZ   = p.adjust(p_DZ,  method = "fdr"),
    q_diff = p.adjust(p_diff, method = "fdr")
  )
