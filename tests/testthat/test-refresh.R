test_that("pooling needs matched imputations", {
  expect_error(CombineMIs(list(1), list(1)), "at least two")
  expect_error(CombineMIs(list(1, 3), list(1)), "one covariance")
  expect_equal(as.numeric(CombineMIs(list(1, 3), list(1, 3))$cov), 5)
  x <- rbind(c(NA, NA), c(1, NA), c(2, 3))
  expect_equal(ReconstituteData(PartitionData(x)), x)
})
