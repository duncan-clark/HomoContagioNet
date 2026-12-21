test_that("distribution ratios use exact common support", {
  expect_equal(
    .max_distribution_ratio(c(0.2, 0.8), c(0.5, 0.5)),
    1.6
  )
  expect_equal(
    .max_distribution_ratio(c(0, 0.25, 0.75), c(0, 0.5, 0.5)),
    1.5
  )
  expect_true(is.na(.max_distribution_ratio(c(0, 1), c(0.5, 0.5))))
  expect_true(is.na(.max_distribution_ratio(c(0.5, 0.5), c(0, 1))))
  expect_true(is.na(.max_distribution_ratio(c(0, 0), c(0, 0))))
})

test_that("invalid retained risks and strata remain unavailable", {
  expect_equal(.cde_risk_variation(c(0.4, NA), c(TRUE, FALSE)), 1)
  expect_true(is.na(
    .cde_risk_variation(c(0.4, NA), c(TRUE, TRUE))
  ))
})
