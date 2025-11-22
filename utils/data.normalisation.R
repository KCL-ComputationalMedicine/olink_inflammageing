#' Inverse Normal Transformation
#'
#' Applies an inverse normal (rank-based) transformation to a numeric or factor vector.
#'
#' @param data A numeric or factor vector.
#'
#' @return A numeric vector with values transformed to follow a standard normal distribution.
#'
#' @author Niccolò Rossi
#'
#' @examples
#' x <- c(5, 10, 2, 8, 3)
#' inverse.normal(x)
#'
inverse.normal <- function(data) {
  v <- as.numeric(as.character(data))
  # Rank-based quantile transformation
  v <- qnorm((rank(v, na.last = "keep") - 0.5) / sum(!is.na(v)))
  round(v, digits = 2)
}


#' Remove Outliers from Numeric Vector
#'
#' Replaces outliers (based on mean ± t * SD) in a numeric vector with NA.
#'
#' @param data A numeric or factor vector.
#' @param t A numeric threshold in standard deviations for defining outliers.
#'
#' @return A numeric vector with outliers replaced by NA.
#'
#' @author Niccolò Rossi
#'
#' @examples
#' x <- c(10, 12, 13, 100)
#' remove.outliers(x, t = 2)
#'
remove.outliers <- function(data, t) {
  v <- as.numeric(as.character(data))
  m <- mean(v, na.rm = TRUE)
  s <- sd(v, na.rm = TRUE) * t
  v <- ifelse(v > m + s | v < m - s, NA, v)
  return(v)
}
