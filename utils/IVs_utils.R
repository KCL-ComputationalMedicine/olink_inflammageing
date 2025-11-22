find_proxy <- function(rs=rs, r2 = 0.8, pop = "GBR", token=token, max.distance = 2.5e5, max_attempts = 10, wait_time = 2) {
  for (i in seq_len(max_attempts)) {
    message("Querying LDproxy... attempt ", i)
    tryCatch({
      snp_info <- timesaveR::LDproxy(
        rs,
        r2 = "r2",
        LDlinktoken = token,
        min.r2 = r2,
        max.distance = max.distance
      )
      return(snp_info)
    }, error = function(e) {
      message("Error: ", e$message)
      if (i == max_attempts) stop("Max attempts reached for LDproxy.")
      Sys.sleep(wait_time)
    })
  }
}

find_position <- function(rs, max_attempts = 10, wait_time = 2) {
  for (i in seq_len(max_attempts)) {
    message("Querying SNP position... attempt ", i)
    tryCatch({
      snp_info <- timesaveR::biomart.SNP.position(rs, mart, with.alleles = TRUE)
      snp_info <- snp_info[snp_info$CHR %in% 1:22, ]
      if (nrow(snp_info) > 1) {
        warning(nrow(snp_info), " SNPs found for ", rs)
        return(NA)
      }
      return(snp_info$BP)
    }, error = function(e) {
      message("Error: ", e$message)
      if (i == max_attempts) stop("Max attempts reached for SNP position.")
      Sys.sleep(wait_time)
    })
  }
}

find_rs <- function(chr, ps, allele0, allele1, max_attempts = 10, wait_time = 2) {
  for (i in seq_len(max_attempts)) {
    message("Querying rsID... attempt ", i)
    tryCatch({
      rs <- timesaveR::biomart.SNP.rsID(chr, ps, allele0, allele1, mart, with.alleles = TRUE)
      alleles <- unlist(strsplit(rs$Allele, "/"))
      if (nrow(rs) > 1) {
        warning(nrow(rs), " rsIDs found at position ", ps)
        return(NA)
      } else if (all(c(allele0, allele1) %in% alleles)) {
        return(rs$SNP)
      } else {
        return(NA)
      }
    }, error = function(e) {
      message("Error: ", e$message)
      if (i == max_attempts) stop("Max attempts reached for rsID.")
      Sys.sleep(wait_time)
    })
  }
}
