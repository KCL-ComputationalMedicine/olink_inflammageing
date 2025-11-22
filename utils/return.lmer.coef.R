#' Extract Regression Coefficients from lmer Model
#'
#' Retrieves the beta estimate, standard error, and p-value for specified variables
#' from a fitted `lmer` model object.
#'
#' @param x A fitted `lmerMod` object from the `lme4` package.
#' @param var A character vector of variable names to extract coefficients for.
#'
#' @return A named list of numeric vectors (beta, SE, p-value) for each variable.
#' If the model is not an `lmerMod` object, returns NA for each statistic.
#'
#' @import lme4
#' @export
#'
#' @examples
#' \dontrun{
#' model <- lmer(y ~ x1 + x2 + (1 | subject), data = mydata)
#' return.coeff.lmer(model, c("x1", "x2"))
#' }
return.coeff.lmer <- function(x, var) {
  l <- vector("list", length(var))
  
  if (!inherits(x, "lmerMod")) {
    l[] <- list(c(NA, NA, NA))
  } else {
    vc <- vcov(x, useScale = FALSE)
    b <- fixef(x)
    se <- sqrt(diag(vc))
    z <- b / se
    p <- 2 * (1 - pnorm(abs(z)))
    
    for (i in seq_along(var)) {
      idx <- grep(var[[i]], names(b))
      l[[i]] <- c(b[idx], se[idx], p[idx])
    }
  }
  
  names(l) <- var
  return(l)
}