# Small independent reference using determinants and solves, one row at a time.
reference_ll <- function(fit) {
  sum(apply(fit@Data, 1, function(row) {
    obs <- !is.na(row)
    if (!any(obs)) return(0)
    density <- vapply(seq_along(fit@Proportions), function(j) {
      v <- fit@Covariances[[j]][obs, obs, drop = FALSE]
      r <- row[obs] - fit@Means[[j]][obs]
      exp(-sum(r * solve(v, r)) / 2) / sqrt((2 * pi)^length(r) * det(v))
    }, numeric(1))
    log(sum(fit@Proportions * density))
  }))
}

test_that("BIC uses observed marginals and the final mixture proportions", {
  withr::local_seed(811)
  x <- rbind(matrix(rnorm(90, -2), 30), matrix(rnorm(150, 2), 50))
  means <- list(rep(-2, 3), rep(2, 3))
  for (partial in c(FALSE, TRUE)) {
    if (partial) {
      x[1:4, 1] <- NA
      x[35:39, 2:3] <- NA
      x[26, c(1, 3)] <- NA
      x <- rbind(x, NA_real_, NA_real_)
    }
    for (fixed in c(FALSE, TRUE)) {
      fit <- FitGMM(x, k = 2, init_means = means, init_covs = list(diag(3), diag(3)),
                    init_props = c(0.5, 0.5), fix_means = fixed, maxit = 1, report = FALSE)
      expected <- reference_ll(fit)
      df <- if (fixed) 13 else 19
      ll <- logLik(fit)
      expect_s3_class(ll, "logLik")
      expect_equal(as.numeric(ll), expected, tolerance = 1e-10)
      expect_equal(attr(ll, "nobs"), 80)
      expect_equal(attr(ll, "df"), df)
      expect_equal(BIC(fit), -2 * expected + log(80) * df)
      expect_equal(ClustQual(fit)$BIC, BIC(fit))
      fit@Objective <- -1e8
      fit@Density[] <- 0
      fit@Completed[] <- 0
      expect_equal(as.numeric(logLik(fit)), expected)
    }
  }
})

test_that("single-component BIC uses ML covariance about the fitted or fixed mean", {
  x <- matrix(c(-2, 0, 1, 4, 5), ncol = 1)
  for (fixed in c(TRUE, FALSE)) {
    fit <- FitGMM(x, init_means = list(0), fix_means = fixed, report = FALSE)
    mu <- if (fixed) 0 else mean(x)
    sigma <- sqrt(mean((x - mu)^2))
    ll <- sum(dnorm(x, mu, sigma, log = TRUE))
    expect_equal(as.numeric(logLik(fit)), ll)
    expect_equal(BIC(fit), -2 * ll + log(5) * if (fixed) 1 else 2)
    padded <- FitGMM(rbind(x, NA_real_), init_means = list(0),
                     fix_means = fixed, report = FALSE)
    expect_equal(BIC(padded), BIC(fit))
  }
})

test_that("entirely missing rows stay out of the bootstrap population", {
  withr::local_seed(105)
  x <- rbind(matrix(rnorm(60, -3), 30), matrix(rnorm(60, 3), 30))
  choose <- function(z) {
    set.seed(204)
    ChooseK(z, k0 = 2, k1 = 2, boot = 3, init_means = list(c(-3, -3), c(3, 3)),
            fix_means = TRUE, init_covs = list(diag(2), diag(2)),
            init_props = c(0.5, 0.5), maxit = 3, report = FALSE)
  }
  res <- choose(x)
  expect_equal(choose(rbind(x, NA_real_, NA_real_)), res)
  set.seed(204)
  samples <- c(list(x), replicate(3, x[sample.int(60, 60, TRUE), ], simplify = FALSE))
  expected <- vapply(samples, function(z) {
    fit <- FitGMM(z, 2, list(c(-3, -3), c(3, 3)), TRUE, list(diag(2), diag(2)),
                  init_props = c(0.5, 0.5), maxit = 3, report = FALSE)
    -2 * reference_ll(fit) + 7 * log(60)
  }, numeric(1))
  expect_equal(res$Results$Mean[res$Results$Metric == "BIC"], mean(expected))
})

test_that("one-dimensional and extreme observations use stable log densities", {
  withr::local_seed(33)
  x <- matrix(c(rnorm(40, -3), rnorm(40, 3), NA_real_))
  fit <- FitGMM(x, 2, report = FALSE)
  expect_equal(ClustQual(fit)$BIC, -2 * reference_ll(fit) + log(80) * 5)
  fit@Data[1, 1] <- 1e3
  expect_true(is.finite(as.numeric(logLik(fit))))
  attr(fit, "FixedMeans") <- NULL
  expect_error(BIC(fit), "Refit")
})

test_that("one-SE recommendation selects the smallest eligible cluster count", {
  results <- data.frame(Metric = "BIC", Clusters = 2:4,
                        Mean = c(11, 12, 10), SE = 2.5)
  out <- ChooseKRecommend(results, "BIC")
  expect_equal(out$k_opt, 4)
  expect_equal(out$k_1se, 2)
})

test_that("BIC is available when no row is complete or only one group is assigned", {
  withr::local_seed(31)
  x <- matrix(rnorm(60), 30)
  x[cbind(1:30, rep(1:2, 15))] <- NA
  x <- rbind(x, NA_real_)
  fit <- FitGMM(x, 2, init_means = list(c(0, 0), c(0, 0)),
                init_covs = list(diag(2), diag(2)), init_props = c(0.5, 0.5),
                maxit = 2, report = FALSE)
  expect_equal(nobs(fit), 30)
  qual <- ClustQual(fit)
  expect_equal(qual$BIC, -2 * reference_ll(fit) + log(30) * 11)
  expect_true(all(is.na(unlist(qual[-1L]))))
  expect_error(ChooseK(matrix(NA_real_, 4, 2)), "observed")
})

test_that("partial single-component models use the observed submatrices", {
  withr::local_seed(153)
  x <- matrix(rnorm(60), 30)
  x[1:5, 2] <- NA
  x[30, ] <- NA
  fit <- FitGMM(x, fix_means = TRUE, init_means = list(c(0, 0)), report = FALSE)
  ref <- sum(dnorm(x[1:5, 1], 0, sqrt(fit@Covariance[1, 1]), log = TRUE)) +
    sum(mvnfast::dmvn(x[6:29, ], c(0, 0), fit@Covariance, log = TRUE))
  expect_equal(nobs(fit), 29)
  expect_equal(BIC(fit), -2 * ref + log(29) * 3)
})
