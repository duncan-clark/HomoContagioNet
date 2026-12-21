inference_audit_panel <- function() {
  panel <- expand.grid(U = c("0_0", "0_1", "1_0", "1_1"),
                       Yj_prev = 0:1, success = 0:1)
  panel$Yi_t <- panel$success
  panel$Yi_prev <- 0L
  panel$Aij <- 1L
  panel$Z <- panel$Yj_prev
  panel$i <- seq_len(nrow(panel))
  panel$j <- panel$i + nrow(panel)
  panel
}

test_that("confidence limits retain extreme upper-tail probabilities", {
  expected_normal <- exp(log(2) - 0.2 * (-stats::qnorm(1e-20)))
  expected_t <- exp(log(2) - 0.02 * (-stats::qt(1e-20, df = 20)))
  expect_equal(cde_lower_confidence_limit(2, 0.2, alpha = 1e-20),
               expected_normal)
  expect_gt(cde_lower_confidence_limit(2, 0.2, alpha = 1e-20), 0)
  expect_equal(cde_lower_confidence_limit(2, 0.02, alpha = 1e-20, df = 20),
               expected_t)
  expect_equal(cde_lower_confidence_limit(2, 0, c(1, 2), alpha = 1e-300,
                                          df = 0.001), c(2, 1))
  expect_error(cde_lower_confidence_limit(2, 1e-320, alpha = 1e-320, df = 1),
               "numerical range")
})

test_that("the panel interface rejects invalid values and ambiguous columns", {
  panel <- inference_audit_panel()
  fit <- estimate_connected_rr_dyadic
  expect_error(fit(transform(panel, Yi_t = 2)), "binary")
  expect_error(fit(transform(panel, Yi_t = as.character(Yi_t))), "numeric")
  expect_error(fit(transform(panel, Yi_t = factor(Yi_t))), "numeric")
  expect_error(fit(transform(panel, Yi_t = NA_real_)), "missing")
  expect_error(fit(panel[, names(panel) != "Yi_t"]), "missing required")
  expect_error(fit(panel, ego_col = c("i", "j")), "Column names")
})
