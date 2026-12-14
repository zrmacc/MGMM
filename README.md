# Missingness-Aware Gaussian Mixture Models

Zachary McCaw <br>
Updated: 2026-12-14

[![R-CMD-check](https://github.com/zrmacc/MGMM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/MGMM/actions/workflows/R-CMD-check.yaml)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/MGMM)](https://cran.r-project.org/package=MGMM)
[![](https://cranlogs.r-pkg.org/badges/grand-total/MGMM)](https://CRAN.R-project.org/package=MGMM)

MGMM fits Gaussian mixture models to incomplete observations using an extended EM algorithm. The fit can depend on initialization and the number of iterations. The main tasks are

* Maximum likelihood estimation of cluster means, covariances, and proportions.
* Calculation of cluster membership probabilities and maximum a posteriori classification of the input vectors.
* Deterministic completion of the input data, by imputing missing elements to their posterior means, and stochastic completion of the input data, by drawing missing elements from the fitted GMM.

The method is detailed in [Fitting Gaussian mixture models on incomplete data](https://pmc.ncbi.nlm.nih.gov/articles/PMC9158227/).

## Main Functions

* `FitGMM` estimates model parameters, performs classification and imputation.
* `rGMM` simulates observations from a GMM, potentially with missingness.
* `ChooseK` provides guidance on choosing the number of clusters.
* `GenImputation` performs stochastic imputation for multiple imputation-based inference.

## Choosing the number of components

For each row, `logLik(fit)` evaluates the mixture on its observed coordinates using the final means, covariance matrices and proportions. The calculation integrates over missing coordinates. Each partially observed row counts once in `nobs(fit)`. Entirely missing rows contribute no information and are excluded from bootstrap sampling.

`BIC(fit)` and `ClustQual(fit)$BIC` use the same observed-data likelihood. For a bivariate mixture with two components, the penalty counts four mean parameters, six covariance entries and one mixing proportion. Setting `fix_means = TRUE` reduces the count from 11 to 7. Refit models saved before version 1.0.2.0 to record whether the means were fixed.

Lower BIC favors a model. `ChooseK()` averages the criterion over the original fit and successful bootstrap fits at each candidate size. Its one-standard-error rule selects the smallest eligible model. For early-stopped or ridge-regularized fits, interpret BIC as a comparison at the returned parameters. The EM objective remains available as `fit@Objective` for monitoring convergence.

## Compact Example


```r
set.seed(101)
library(MGMM)

# Parameter settings.
mean_list <- list(
  c(1, 1),
  c(-1, -1)
)
cov_list <- list(
  matrix(c(1, -0.5, -0.5, 1), nrow = 2),
  matrix(c(1, 0.5, 0.5, 1), nrow = 2)
)

# Generate data.
data <- rGMM(
  n = 1e3,
  d = 2,
  k = 2,
  miss = 0.1,
  means = mean_list,
  covs = cov_list
)

# Original data.
head(data)
```

```
##           y1          y2
## 1  1.6512855  2.60621938
## 2 -0.5721069          NA
## 2 -2.0045376 -2.31888263
## 2 -0.6229388 -1.51543968
## 1  2.0258413  0.06921658
## 2 -1.3476380 -1.51915826
```

```r
# Choose cluster number.
choose_k <- ChooseK(
  data,
  k0 = 2,
  k1 = 4,
  boot = 10,
  maxit = 10,
  eps = 1e-4,
  report = TRUE
)
```

```
## Cluster size 2 complete. 11 fit(s) succeeded.
## Cluster size 3 complete. 11 fit(s) succeeded.
## Cluster size 4 complete. 11 fit(s) succeeded.
```

```r
# Cluster number recommendations.
show(choose_k$Choices)
```

```
##   Metric k_opt   Metric_opt k_1se   Metric_1se
## 1    BIC     2 5852.9461856     2 5852.9461856
## 2    CHI     4    4.5953812     4    4.5953812
## 3    DBI     2    0.7869714     2    0.7869714
## 4    SIL     2    0.4772942     2    0.4772942
```

```r
# Estimation.
fit <- FitGMM(
  data,
  k = 2,
  maxit = 10
)
```

```
## Objective increment:  11.6
## Objective increment:  2.72
## Objective increment:  2.43
## Objective increment:  2.02
## Objective increment:  1.73
## Objective increment:  1.49
## Objective increment:  1.29
## Objective increment:  1.12
## Objective increment:  0.979
## Objective increment:  0.86
## 10 update(s) performed without reaching tolerance limit.
```

```r
# BIC on the original observations and its inputs.
c(BIC = BIC(fit), n = nobs(fit), parameters = attr(logLik(fit), "df"))
```

```
##        BIC          n parameters
##   5873.463    988.000     11.000
```

```r
# Estimated means.
show(fit@Means)
```

```
## [[1]]
##        y1        y2
## 0.9515979 0.9609898
##
## [[2]]
##        y1        y2
## -1.036999 -1.052884
```

```r
# Estimated covariances.
show(fit@Covariances)
```

```
## [[1]]
##            y1         y2
## y1  0.9986800 -0.4598704
## y2 -0.4598704  0.9707609
##
## [[2]]
##           y1        y2
## y1 0.9647105 0.5370824
## y2 0.5370824 0.9778174
```

```r
# Cluster assignments.
head(fit@Assignments)
```

```
##   Assignments      Entropy
## 1           1 9.921032e-02
## 2           2 8.258841e-01
## 2           2 5.318370e-07
## 2           2 6.179668e-03
## 1           1 9.640208e-02
## 2           2 3.354176e-04
```

```r
# Deterministic imputation.
head(fit@Completed)
```

```
##           y1          y2
## 1  1.6512855  2.60621938
## 2 -0.5721069 -0.15672789
## 2 -2.0045376 -2.31888263
## 2 -0.6229388 -1.51543968
## 1  2.0258413  0.06921658
## 2 -1.3476380 -1.51915826
```

```r
# Stochastic imputation.
imp <- GenImputation(fit)
head(imp)
```

```
##           y1          y2
## 1  1.6512855  2.60621938
## 2 -0.5721069 -2.11204989
## 2 -2.0045376 -2.31888263
## 2 -0.6229388 -1.51543968
## 1  2.0258413  0.06921658
## 2 -1.3476380 -1.51915826
```

## Documentation

A detailed write-up with derivations and examples is available [here](https://github.com/zrmacc/MGMM/blob/master/inst/doc/Documentation.pdf).
