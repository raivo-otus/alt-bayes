test_that("calc_cohenD_post divides the difference by the pooled sd per draw", {
  # pooled sd = sqrt((1^2 + 7^2) / 2) = 5, so d is 10 / 5 and 20 / 5
  out <- calc_cohenD_post(c(11, 21), c(1, 1), c(1, 1), c(7, 7))
  expect_equal(out$d, 3)
  # 2.5% and 97.5% quantiles of c(2, 4)
  expect_equal(unname(out$ci), c(2.05, 3.95))
})

test_that("calc_cohenD_post changes sign when the groups are swapped", {
  a <- calc_cohenD_post(c(3, 4), c(1, 1), c(1, 1), c(1, 1))
  b <- calc_cohenD_post(c(1, 1), c(3, 4), c(1, 1), c(1, 1))
  expect_equal(a$d, -b$d)
})

test_that("calc_cohenD_post refuses standard deviations on the log scale", {
  expect_error(calc_cohenD_post(c(3, 4), c(1, 1), log(c(0.5, 0.6)), c(1, 1)),
               "must be positive")
})

test_that("calc_logfc_post is the log2 ratio of the means per draw", {
  # log2(4 / 2) = 1 and log2(16 / 2) = 3
  out <- calc_logfc_post(c(4, 16), c(2, 2))
  expect_equal(out$logfc, 2)
  expect_equal(unname(out$ci), c(1.05, 2.95))
})

test_that("calc_logfc_post is zero for equal means", {
  out <- calc_logfc_post(c(1.2, 1.5), c(1.2, 1.5))
  expect_equal(out$logfc, 0)
  expect_equal(unname(out$ci), c(0, 0))
})
