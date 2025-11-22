#' Calculate F-statistic
#'
#' Calculates the proportion of variance explained (PVE) and F-statistic for each SNP.
#' Falls back to approximate method (F = beta^2 / se^2) when data is incomplete.
#'
#' @param dat Data.frame returned by [do_mr()]
#' @param f_cutoff Numeric, minimum acceptable F-statistic (default: 10)
#' @param force_approx Logical, force use of approximate formula
#' @param verbose Logical, print warnings
#'
#' @return Modified `dat` with columns `maf.exposure`, `pve.exposure`, `f.stat.exposure`
#' @export
calc_f_stat <- function(dat, f_cutoff = 10, force_approx = FALSE, verbose = TRUE) {
  dat <- plyr::ddply(dat, "id.exposure", function(x) {
    use_full_f <- !force_approx &&
                  !any(is.na(x$eaf.exposure)) &&
                  !any(is.na(x$samplesize.exposure)) &&
                  length(unique(x$SNP)) > 1

    if (!use_full_f && verbose) {
      warning("Using approximate F-statistic due to missing data or single SNP.")
    }

    if (use_full_f) {
      x$maf.exposure <- ifelse(x$eaf.exposure < 0.5, x$eaf.exposure, 1 - x$eaf.exposure)
      x$pve.exposure <- mapply(.calc_pve,
                                x$beta.exposure,
                                x$maf.exposure,
                                x$se.exposure,
                                x$samplesize.exposure)
      x$f.stat.exposure <- ifelse(x$pve.exposure == -1, 0,
        ((x$samplesize.exposure - length(unique(x$SNP)) - 1) / length(unique(x$SNP))) *
        (x$pve.exposure / (1 - x$pve.exposure)))
    } else {
      x$maf.exposure <- NA
      x$pve.exposure <- NA
      x$f.stat.exposure <- x$beta.exposure^2 / x$se.exposure^2
    }

    return(x)
  })

  if (verbose && f_cutoff > 0) {
    n_removed <- sum(dat$f.stat.exposure < f_cutoff, na.rm = TRUE)
    message("SNPs below F threshold (", f_cutoff, "): ", n_removed)
  }

  return(dat)
}

#' Internal: Calculate Proportion of Variance Explained (PVE)
.calc_pve <- function(b, maf, se, n) {
  tryCatch({
    num <- 2 * b^2 * maf * (1 - maf)
    denom <- num + (se^2 * 2 * n * maf * (1 - maf))
    pve <- num / denom
  }, error = function(e) {
    pve <- -1
  })
  return(pve)
}
