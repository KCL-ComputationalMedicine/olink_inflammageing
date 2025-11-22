#!/usr/bin/env Rscript

#-------------------------------------
#        Mendelian Randomization
#-------------------------------------
# Author: Niccolò Rossi
# Description: This script performs two-sample MR analysis using exposure and 
# outcome GWAS summary statistics with proxy handling, Steiger filtering, 
# and harmonization. 
#-------------------------------------

# Load required packages
suppressMessages({
  library(dplyr)
  library(MRPRESSO)
  library(IMRP)
  library(TwoSampleMR)
  library(MendelianRandomization)
  library(biomaRt)
})

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
i <- as.numeric(args[1])
output_dir <- args[2]
mart <- biomaRt::useMart("ENSEMBL_MART_SNP", dataset = "hsapiens_snp", host = "https://grch37.ensembl.org")

# Load helper functions and test set
source("~/Desktop/share/scripts/utlis/Fstatistics.R")
source("~/Desktop/share/scripts/utlis/IVs_utils.R")
source("~/Desktop/share/scripts/utlis/MR_data_formatter.R")
source("~/Desktop/share/scripts/utlis/MR_wrapper.R")

load("~/Desktop/share/data/MR/MR_IVs.RData")

# Set working directory for GWAS data
gwas_dir <- "~/Desktop/MR/GWAS_summary_stats"

# Extract relevant pair
exposure <- as.character(test_set$exposure[i])
outcome <- as.character(test_set$outcome[i])
what_exposure <- as.character(test_set$what_exposure[i])
what_outcome <- as.character(test_set$what_outcome[i])

cat(sprintf(">>> Running MR for: %s (exposure) → %s (outcome)\n", exposure, outcome))
cat(sprintf(">>> Output will be saved to: %s/%s_%s.RData\n", output_dir, exposure, outcome))

# Extract instrument variables (IVs)
IVs_subset <- IVs %>% filter(TRAIT == exposure) %>% distinct()

# Initialize data frames
exp_df <- out_df <- out_pr <- data.frame()

# Process IVs by chromosome
for (chr in unique(IVs_subset$CHR)) {
  cat(sprintf(">>> Processing chromosome %s...\n", chr))
  
  exp <- read.delim(gzfile(sprintf("%s/%s/%s_chr%s.gz", gwas_dir, exposure, exposure, chr)))
  out <- read.delim(gzfile(sprintf("%s/%s/%s_chr%s.gz", gwas_dir, outcome, outcome, chr)))
  
  exp <- fix_df(exp, exposure, what_exposure)
  out <- fix_df(out, outcome, what_outcome)
  
  for (rs in IVs_subset$SNP[IVs_subset$CHR == chr]) {
    if (!rs %in% exp$SNP) next
    
    top <- rs
    pos <- unique(as.numeric(exp$POSITION[exp$SNP == rs]))
    window <- 2.5e5
    
    exp_tmp <- exp %>%
      filter(as.numeric(POSITION) >= pos - window & as.numeric(POSITION) <= pos + window) %>%
      arrange(PVALUE, -abs(EFFECT) / SE) %>%
      filter(PVALUE < 1e-5, AL1 %in% c("A", "C", "T", "G"), AL2 %in% c("A", "C", "T", "G"))
    
    # Ensure rs is first in list
    if (exp_tmp$SNP[1] != rs & rs %in% exp_tmp$SNP) {
      warning(sprintf("Mismatch for %s: expected top SNP is not first. Fixing...", rs))
      exp_tmp <- rbind(exp_tmp[exp_tmp$SNP == rs, ], exp_tmp[exp_tmp$SNP != rs, ])
    }
    
    found <- FALSE
    while (!found & nrow(exp_tmp) > 0) {
      rs <- exp_tmp$SNP[1]
      
      # Resolve missing rsIDs or positions
      if (!grepl("^rs", rs)) {
        rs <- find_rs(chr, exp_tmp$POSITION[1], exp_tmp$AL1[1], exp_tmp$AL2[1])
        exp_tmp$SNP[1] <- rs
        pos <- exp_tmp$POSITION[1]
      } else {
        pos <- find_position(rs)
      }
      
      if (!is.character(rs) || is.logical(pos)) {
        warning(sprintf("Could not locate coordinates for SNP: %s", rs))
        break
      }
      
      # Check if SNP present in outcome GWAS or try proxy
      if (rs %in% out$SNP || (what_outcome == "metabolite" & pos %in% out$POSITION)) {
        cat(sprintf(">>> Found SNP %s in outcome GWAS\n", rs))
        out$SNP[out$POSITION == pos] <- rs
        exp_df <- rbind(exp_df, exp_tmp[1, ])
        out_df <- rbind(out_df, out[out$SNP == rs, ])
        found <- TRUE
      } else {
        cat(sprintf(">>> SNP %s not found. Searching proxies...\n", rs))
        proxy_info <- find_proxy(rs, token=token)
        
        if (what_outcome == "metabolite") {
          proxy_info$Coord <- sub("chr.*:", "", proxy_info$Coord)
          proxies <- out[out$POSITION %in% proxy_info$Coord, ]
          proxies$SNP <- proxy_info$RS_Number[match(proxies$POSITION, proxy_info$Coord)]
        } else {
          proxies <- out[out$SNP %in% proxy_info$RS_Number, ]
        }
        
        if (nrow(proxies) > 0) {
          cat(">>> Proxy found and used.\n")
          exp_df <- rbind(exp_df, exp_tmp[1, ])
          best_proxy <- proxies[which.min(proxies$PVALUE), ]
          out_pr <- rbind(out_pr, data.frame(best_proxy, target_SNP = rs))
          found <- TRUE
        } else {
          exp_tmp <- exp_tmp[-1, ]
        }
      }
    }
    
    if (found) {
      cat(sprintf(">>> Finished processing sentinel SNP: %s\n", top))
    } else {
      warning(sprintf("Failed to match sentinel SNP: %s\n", top))
    }
  }
}

# Skip MR if no SNPs remain
if ((nrow(out_df) + nrow(out_pr)) == 0) {
  cat(">>> No SNPs matched in outcome. Skipping MR.\n")
  mr_out <- list()
} else {
  
  # Format data
  exposure_dat <- format_data(
    unique(exp_df), type = "exposure", header = TRUE,
    phenotype_col = "TRAIT", snp_col = "SNP", beta_col = "EFFECT",
    se_col = "SE", eaf_col = "FREQ1", effect_allele_col = "AL1",
    other_allele_col = "AL2", pval_col = "PVALUE", samplesize_col = "N"
  )
  
  outcome_dat <- format_data(
    unique(out_df), type = "outcome", header = TRUE,
    phenotype_col = "TRAIT", snp_col = "SNP", beta_col = "EFFECT",
    se_col = "SE", eaf_col = "FREQ1", effect_allele_col = "AL1",
    other_allele_col = "AL2", pval_col = "PVALUE", samplesize_col = "N"
  )
  
  # Include proxy SNPs
  if (nrow(out_pr) > 0) {
    proxy_dat <- data.frame(
      SNP = out_pr$target_SNP,
      beta.outcome = out_pr$EFFECT,
      se.outcome = out_pr$SE,
      samplesize.outcome = out_pr$N,
      pval.outcome = out_pr$PVALUE,
      eaf.outcome = out_pr$FREQ1,
      proxy.outcome = TRUE,
      effect_allele.outcome = out_pr$AL1,
      other_allele.outcome = out_pr$AL2,
      outcome = unique(outcome_dat$outcome),
      pval_origin.outcome = TRUE,
      id.outcome = unique(outcome_dat$id.outcome),
      mr_keep.outcome = TRUE,
      target_snp.outcome = out_pr$target_SNP,
      proxy_snp.outcome = out_pr$SNP
    )
    
    outcome_dat <- plyr::rbind.fill(outcome_dat, proxy_dat)
  }
  
  # Harmonize and filter data
  df <- harmonise_data(exposure_dat, outcome_dat)
  df <- df[df$mr_keep == TRUE, ]
  df <- steiger_filtering(df)
  df <- calc_f_stat(df)
  
  cat(sprintf("\033[31m>>> Total IVs: %d\033[0m\n", nrow(df)))
  cat(sprintf("\033[31m>>> %d SNPs flagged as potentially pleiotropic.\033[0m\n",
              sum(df$steiger_dir == FALSE)))
  
  # Run MR
  mr_out <- list()
  mr_out[["any"]] <- run_mr(df)
}

# Save results
save_path <- file.path(output_dir, paste0(exposure, "_", outcome, ".RData"))
save(mr_out, file = save_path)
cat(sprintf(">>> MR results saved to: %s\n", save_path))
