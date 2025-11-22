fix_df <- function(data, trait, what) {
  variables <- c("POSITION", "SNP", "AL1", "AL2", "FREQ1", "TRAIT", "N", "EFFECT", "SE", "PVALUE")

  if (what == "eGFR") {
    data %>%
      mutate(TRAIT = trait) %>%
      mutate(across(c(ALLELE1, ALLELE0), toupper)) %>%
      dplyr::select(GENPOS, RSID, ALLELE1, ALLELE0, A1FREQ, TRAIT, N, BETA, SE, P) %>%
      setNames(variables) %>%
      filter(grepl("^rs", SNP))

  } else if (what == "protein") {
    data %>%
      mutate(TRAIT = trait) %>%
      dplyr::select(GENPOS, rsid, ALLELE1, ALLELE0, A1FREQ, TRAIT, N, BETA, SE, LOG10P) %>%
      mutate(LOG10P = 2 * pnorm(abs(BETA) / SE, lower.tail = FALSE)) %>%
      setNames(variables) %>%
      filter(grepl("^rs", SNP))

  } else if (what == "metabolite") {
    data %>%
      mutate(TRAIT = trait) %>%
      mutate(GENPOS = gsub(".*:([0-9]+):[A-Z]+.*", "\\1", MarkerName)) %>%
      mutate(CHR = gsub("^chr([0-9]+):.*$", "\\1", MarkerName)) %>%
      mutate(across(c(Allele1, Allele2), toupper)) %>%
      dplyr::select(GENPOS, MarkerName, Allele1, Allele2, Freq1, TRAIT, N, Effect, StdErr, P.value) %>%
      mutate(PVALUE = 2 * pnorm(abs(Effect) / StdErr, lower.tail = FALSE)) %>%
      setNames(variables)
  }
}
