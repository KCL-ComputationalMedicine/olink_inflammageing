mymr <- function(x) {
  tryCatch(
    withCallingHandlers(
      {
        error_text <- "No error."
        list(value = mr(x), error_text = error_text)
      },
      warning = function(w) {
        error_text <<- paste("WARNING:", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) list(value = NA, error_text = paste("ERROR:", conditionMessage(e)))
  )
}

mylasso <- function(x) {
  tryCatch(
    withCallingHandlers(
      {
        error_text <- "No error."
        list(value = mr_lasso(x), error_text = error_text)
      },
      warning = function(w) {
        error_text <<- paste("WARNING:", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) list(value = NA, error_text = paste("ERROR:", conditionMessage(e)))
  )
}


run_mr <- function(dat) {
  if (nrow(dat) == 0) return(list())

  res <- mymr(dat)
  het <- mr_heterogeneity(dat)
  lev <- mr_leaveoneout(dat)
  plt <- mr_pleiotropy_test(dat)
  sin <- mr_singlesnp(dat)
  dir <- directionality_test(dat)

  dat_lasso <- mr_input(dat$beta.exposure, dat$se.exposure, dat$beta.outcome, dat$se.outcome)
  res_lasso <- mylasso(dat_lasso)

  if (inherits(res_lasso$value, "MRLasso")) {
    valid <- as.numeric(gsub("snp_", "", res_lasso$value@ValidSNPs))
    if (length(valid) > 0) {
      dat.out <- dat[valid, ]
      res.out <- mymr(dat.out)
      het.out <- mr_heterogeneity(dat.out)
      plt.out <- mr_pleiotropy_test(dat.out)
    } else {
      dat.out <- dat
      res.out <- het.out <- plt.out <- data.frame()
    }
  } else {
    dat.out <- res.out <- het.out <- plt.out <- data.frame()
  }

  return(list(
    dat = dat,
    res = res,
    het = het,
    lev = lev,
    plt = plt,
    sin = sin,
    dir = dir,
    dat.outliers = dat.out,
    res.outliers = res.out,
    het.outliers = het.out,
    plt.outliers = plt.out,
    lasso = res_lasso
  ))
}
