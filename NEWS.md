## Version 1.0.2.0

* Use the observed-data log-likelihood in logLik(), BIC(), ClustQual()
  and ChooseK(). Count free means, distinct covariance entries and
  independent proportions. Refit saved models to record fixed means.
  The EM objective remains available in the Objective slot.
* Exclude entirely missing rows from the sample size and bootstrap draws.
  Preserve matrix dimensions for one-dimensional clustering.
* Select the smallest eligible cluster count for the one-SE rule.
  Return BIC even when empty clusters make distance metrics undefined.
* Report the number of informative rows with nobs().
* For a single Gaussian with complete observations, estimate the covariance
  about the fitted or fixed mean using the maximum likelihood divisor.

## Version 1.0.1.4

* Require matching estimates and covariances from at least two imputations when pooling.
* Identify fully missing records with row sums in PartitionData.

## 1.0.1.2

Added an optional ridge term `lambda`. If `lambda > 0`, an identity matrix scaled by `lambda` is added to the covariance matrices of all components both during initialization and estimation to ensure positive definiteness.
