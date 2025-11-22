#' Estimate Effective Number of Tests (Meff)
#'
#' Estimates the effective number of independent tests in a correlated dataset
#' using either the Cheverud or Li method.
#'
#' @param data   A numeric data matrix (samples x variables).
#' @param method Character string specifying the method: either "Cheverud" or "Li".
#'               The Li method is generally preferred.
#'
#' @return A single numeric value: the estimated effective number of tests.
#'
#' @references
#' Cheverud JM (2001). A simple correction for multiple comparisons in interval mapping
#' genome scans. Heredity, 87(1), 52–58.
#'
#' @author
#' Jonas Zierer
#'
#' @examples
#' # Simulated correlated data
#' set.seed(123)
#' x <- matrix(rnorm(1000), ncol = 10)
#' estimate.meff(x, method = "Li")
#'
estimate.meff <- function(data, method = c("Cheverud", "Li")) {
  method <- match.arg(method)
  
  M <- ncol(data)
  
  # Compute correlation matrix using Hmisc::rcorr (returns correlation and n/p-values)
  cor_mat <- Hmisc::rcorr(as.matrix(data))$r
  
  # Eigen decomposition
  eigen_vals <- eigen(cor_mat, symmetric = TRUE)$values
  
  # Compute Meff depending on method
  if (method == "Cheverud") {
    V_lambda <- sum((eigen_vals - 1)^2) / (M - 1)
    M_eff <- 1 + (M - 1) * (1 - (V_lambda / M))
    
  } else if (method == "Li") {
    eigen_vals <- abs(eigen_vals)
    M_eff <- sum(as.numeric(eigen_vals >= 1) + (eigen_vals - floor(eigen_vals)))
  }
  
  return(M_eff)
}
