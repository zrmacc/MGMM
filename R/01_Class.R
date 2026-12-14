# Purpose: Define custom classes.
# Updated: 2026-12-14

# -----------------------------------------------------------------------------

#' Multivariate Normal Model Class
#'
#' Defines a class to hold multivariate normal models.
#'
#' @slot Completed Completed data, with missing values imputed to their
#'   posterior expectations.
#' @slot Covariance Fitted covariance matrix.
#' @slot Data Original data, with missing values present.
#' @slot Mean Fitted mean vector.
#' @slot Objective Final value of the EM objective.
#' @slot FixedMeans Whether the component means were held fixed.
#' @name mvn-class
#' @rdname mvn-class
#' @exportClass mvn

methods::setClass(
  Class = "mvn", 
  representation = representation(
    Completed = "matrix",
    Covariance = "matrix",
    Data = "matrix",
    Mean = "vector", 
    FixedMeans = "logical",
    Objective = "numeric"
  )
)


#' Effective Sample Size for Gaussian Models
#'
#' @param object An \code{mvn} or \code{mix} fit.
#' @param ... Unused.
#' @return The number of rows with at least one observed coordinate.
#' @importFrom stats nobs
#' @export
nobs.mvn <- function(object, ...) {
  sum(rowSums(!is.na(object@Data)) > 0)
}

#' @rdname nobs.mvn
#' @export
nobs.mix <- function(object, ...) {
  nobs.mvn(object)
}


# Evaluate observed marginals at the final parameters. The EM working
# densities can use earlier mixing proportions and underflow in the tails.
ObservedLogLik <- function(object, means, covs, proportions) {
  fixed <- attr(object, "FixedMeans", exact = TRUE)
  if (length(fixed) != 1L || is.na(fixed)) {
    stop("Refit with FitGMM() to record whether means were fixed.")
  }
  x <- object@Data
  d <- ncol(x)
  k <- length(means)
  observed <- !is.na(x)
  counts <- rowSums(observed)
  n <- sum(counts > 0)
  if (!n) stop("At least one row must have observed values.")

  # Share each marginal covariance factorization across matching rows.
  groups <- list(which(counts == d))
  partial <- which(counts > 0 & counts < d)
  if (length(partial)) {
    pattern <- apply(observed[partial, , drop = FALSE], 1, paste0, collapse = "")
    groups <- c(groups, split(partial, pattern))
  }
  ll <- 0
  for (rows in groups) {
    if (!length(rows)) next
    cols <- observed[rows[1L], ]
    y <- x[rows, cols, drop = FALSE]
    # Accumulate the mixture on the log scale without an n by k matrix.
    total <- rep(-Inf, length(rows))
    for (j in which(proportions > 0)) {
      term <- log(proportions[j]) + mvnfast::dmvn(
        X = y, mu = means[[j]][cols],
        sigma = covs[[j]][cols, cols, drop = FALSE], log = TRUE
      )
      large <- pmax(total, term)
      small <- pmin(total, term)
      use <- is.finite(large)
      total <- large
      total[use] <- large[use] + log1p(exp(small[use] - large[use]))
    }
    ll <- ll + sum(total)
  }
  df <- k * d * (d + 1) / 2 + (k - 1)
  if (!fixed) df <- df + k * d
  structure(ll, df = df, nobs = n, class = "logLik")
}


#' Log-Likelihood for Fitted MVN Model
#'
#' Evaluates the marginal density of the observed coordinates of each row
#' at the fitted parameters. Entirely missing rows contribute neither to
#' the likelihood nor to the sample size. The EM objective remains in
#' \code{object@Objective}. Refit models saved before 1.0.2.0 to record
#' whether means were fixed.
#'
#' @param object A \code{mvn} object.
#' @param ... Unused.
#' @return A \code{logLik} object with \code{nobs} giving the number of
#'   nonempty rows and \code{df} counting free means, covariance entries
#'   and independent mixing proportions.
#' @export

logLik.mvn <- function(object, ...) {
  ObservedLogLik(object, list(object@Mean), list(object@Covariance), 1)
}


#' Mean for Fitted MVN Model
#'
#' @param x A \code{mvn} object.
#' @param ... Unused.
#' @return The estimated mean vector.
#' @export

mean.mvn <- function(x, ...) {
  return(x@Mean)
}


#' Print Fitted MVN Model
#'
#' @param x A \code{mvn} object.
#' @param ... Unused.
#' @return Invisibly returns \code{x}.
#' @export

print.mvn <- function(x, ...) {
  
  # Parameters.
  mu <- signif(x@Mean, digits = 3)
  sigma <- signif(x@Covariance, digits = 3)
  obj <- signif(x@Objective, digits = 3)
  
  # Display.
  cat(paste0("Multivariate Normal Model."), "\n\n")
  
  cat("Estimated mean:\n")
  print(mu)
  cat("\n")
  
  cat("Estimated covariance:\n")
  print(sigma)
  cat("\n")
  
  cat("Final Objective:\n")
  print(obj)
  cat("\n")
}


#' Covariance for Fitted MVN Model
#'
#' @param object A \code{mvn} object.
#' @param ... Unused.
#' @return The estimated covariance matrix.
#' @export

vcov.mvn <- function(object, ...) {
  return(object@Covariance)
}


#' Show for Multivariate Normal Models
#' @param object A \code{mvn} object.
#' @rdname mvn-method

methods::setMethod(
  f = "show", 
  signature = c(object = "mvn"), 
  definition = function(object) {print.mvn(x = object)}
)


# -----------------------------------------------------------------------------

#' Mixture Model Class
#'
#' Defines a class to hold Gaussian Mixture Models.
#'
#' @slot Assignments Maximum a posteriori assignments.
#' @slot Completed Completed data, with missing values imputed to their
#'   posterior expectations.
#' @slot Components Number of components.
#' @slot Covariances List of fitted cluster covariance matrices.
#' @slot Data Original data, with missing values present.
#' @slot Density Density of each component at each example.
#' @slot Means List of fitted cluster means.
#' @slot Objective Final value of the EM objective.
#' @slot FixedMeans Whether the component means were held fixed.
#' @slot Proportions Fitted cluster proportions.
#' @slot Responsibilities Posterior membership probabilities for each example.
#' @name mix-class
#' @rdname mix-class
#' @exportClass mix

methods::setClass(
  Class = "mix", 
  representation = representation(
    Assignments = "matrix", 
    Completed = "matrix",
    Components = "numeric", 
    Covariances = "list",
    Data = "matrix",
    Density = "matrix", 
    Means = "list", 
    FixedMeans = "logical",
    Objective = "numeric",
    Proportions = "numeric", 
    Responsibilities = "matrix"
    )
  )


#' Log-Likelihood for Fitted GMM
#'
#' Evaluates the marginal density of the observed coordinates of each row
#' at the fitted parameters. Entirely missing rows contribute neither to
#' the likelihood nor to the sample size. The EM objective remains in
#' \code{object@Objective}. Refit models saved before 1.0.2.0 to record
#' whether means were fixed.
#'
#' @param object A \code{mix} object.
#' @param ... Unused.
#' @return A \code{logLik} object with \code{nobs} giving the number of
#'   nonempty rows and \code{df} counting free means, covariance entries
#'   and independent mixing proportions.
#' @export

logLik.mix <- function(object, ...) {
  ObservedLogLik(object, object@Means, object@Covariances, object@Proportions)
}


#' Mean for Fitted GMM
#'
#' @param x A \code{mix} object.
#' @param ... Unused.
#' @return List of estimated cluster mean vectors.
#' @export

mean.mix <- function(x, ...) {
  return(x@Means)
}

#' Print Fitted GMM
#'
#' Print method for objects of class \code{mix}.
#'
#' @param x A \code{mix} object.
#' @param ... Unused.
#' @return Invisibly returns \code{x}.
#' @export

print.mix <- function(x, ...) {
  
  # Components
  k <- x@Components
  
  # Parameters
  pi <- signif(x@Proportions, digits = 3)
  q <- signif(x@Objective)
  
  # Display
  cat(paste0("Gaussian Mixture Model with ", k, " Components."), "\n\n")
  
  cat("Cluster Proportions:\n")
  print(pi)
  cat("\n")
  
  cat("Final Objective:\n")
  print(q)
  cat("\n")
}


#' Covariance for Fitted GMM
#'
#' @param object A \code{mix} object.
#' @param ... Unused.
#' @return List of estimated cluster covariance matrices.
#' @export

vcov.mix <- function(object, ...) {
  return(object@Covariances)
}


#' Show for Fitted Mixture Models
#' @param object A \code{mix} object.
#' @rdname mix-method

methods::setMethod(
  f = "show", 
  signature = c(object = "mix"), 
  definition = function(object) {print.mix(x = object)}
)

