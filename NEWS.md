## Version 1.0.1.4

* Require matching estimates and covariances from at least two imputations when pooling.
* Identify fully missing records with row sums in PartitionData.

## 1.0.1.2

Added an optional ridge term `lambda`. If `lambda > 0`, an identity matrix scaled by `lambda` is added to the covariance matrices of all components both during initialization and estimation to ensure positive definiteness.
