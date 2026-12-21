directed_variance_fixture <- function() {
  data.frame(
    i = c(1, 2, 2, 3, 3, 4, 1, 4),
    j = c(2, 1, 3, 2, 4, 3, 4, 1),
    Yi_t = c(1, 0, 1, 0, 0, 1, 0, 1),
    Yi_prev = 0,
    Yj_prev = c(1, 0, 1, 0, 1, 0, 1, 0),
    Aij = 1,
    U = "0_0"
  )
}

unequal_strata_fixture <- function() {
  data.frame(
    i = c(1, 2, 2, 3, 3, 4, 4, 5, 1, 5, 1, 3),
    j = c(2, 1, 3, 2, 4, 3, 5, 4, 5, 1, 3, 1),
    Yi_t = c(1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1),
    Yi_prev = c(rep("a", 4), rep("b", 8)),
    Yj_prev = rep(c(1, 0), 6),
    Aij = 1,
    U = "0_0"
  )
}

negative_variance_fixture <- function() {
  data.frame(
    i = c(1, 2, 2, 3, 3, 4),
    j = c(2, 1, 3, 2, 4, 3),
    Yi_t = c(1, 0, 0, 1, 1, 0),
    Yi_prev = 0,
    Yj_prev = c(1, 0, 1, 0, 1, 0),
    Aij = 1
  )
}

test_that("directed rows remain distinct in actor-sharing inference", {
  panel <- directed_variance_fixture()
  result <- estimate_connected_rr_dyadic(panel)

  expect_equal(result$rr_obs, 1)
  expect_equal(result$risk_exposed, 0.5)
  expect_equal(result$risk_unexposed, 0.5)
  expect_equal(result$variance_log_rr_raw, 1)
  expect_equal(result$variance_log_rr_psd, 2)
  expect_equal(result$variance_log_rr_actor_sum, 2)
  expect_equal(result$variance_log_rr_ie_raw, 1)
  expect_equal(result$variance_log_rr_pair_loading, 1)
  expect_equal(result$se_log_rr, sqrt(2))
  expect_equal(result$se_log_rr_actor_sum, sqrt(2))
  expect_equal(result$se_log_rr_ie, 1)
  expect_equal(result$tabord_df, 4)
  expect_equal(result$median_actor_degree, 2)
  expect_equal(result$max_actor_degree, 2)
  expect_equal(result$n_rows, 8)
  expect_equal(result$n_pairs, 4)
  expect_equal(result$n_actors, 4)
  expect_equal(result$variance_status, "ok")
  expect_equal(result$variance_status_ie, "ok_under_mh")
  expect_equal(result$inference_method, "fixed_design_actor_sum")
})

test_that("reciprocal and repeated rows group only for covariance", {
  panel <- directed_variance_fixture()
  repeated <- rbind(
    transform(panel, time = 1L),
    transform(panel, time = 2L)
  )

  once <- estimate_connected_rr_dyadic(panel)
  twice <- estimate_connected_rr_dyadic(repeated)

  expect_equal(twice$rr_obs, once$rr_obs)
  expect_equal(twice$variance_log_rr_raw, once$variance_log_rr_raw)
  expect_equal(
    twice$variance_log_rr_actor_sum,
    once$variance_log_rr_actor_sum
  )
  expect_equal(twice$n_rows, 2 * once$n_rows)
  expect_equal(twice$n_pairs, once$n_pairs)
})

test_that("Tabord degrees count bundles under unequal repeat multiplicity", {
  panel <- directed_variance_fixture()
  pair_12 <- panel[pmin(panel$i, panel$j) == 1 &
                     pmax(panel$i, panel$j) == 2, ]
  unbalanced <- rbind(
    transform(panel, time = 1L),
    transform(pair_12, time = 2L),
    transform(pair_12, time = 3L)
  )

  result <- estimate_connected_rr_dyadic(unbalanced)

  expect_equal(result$n_rows, 12)
  expect_equal(result$n_pairs, 4)
  expect_equal(result$median_actor_degree, 2)
  expect_equal(result$max_actor_degree, 2)
  expect_equal(result$tabord_df, 4)
})

test_that("unequal finite strata use fixed-design weights", {
  panel <- unequal_strata_fixture()
  dyadic <- estimate_connected_rr_dyadic(panel)

  expect_equal(dyadic$rr_obs, 2)
  expect_equal(dyadic$risk_exposed, 2 / 3)
  expect_equal(dyadic$risk_unexposed, 1 / 3)
  expect_equal(dyadic$variance_log_rr_ie_raw, 0.140625)
  expect_equal(dyadic$variance_log_rr_pair_loading, 0.703125)
  expect_equal(dyadic$variance_log_rr_actor_sum, 0.84375)
  expect_equal(dyadic$se_log_rr, sqrt(0.84375))
  expect_equal(dyadic$se_log_rr_ie, 0.375)
  expect_equal(dyadic$median_actor_degree, 2)
  expect_equal(dyadic$max_actor_degree, 3)
  expect_equal(dyadic$tabord_df, 10 / 3)
  expect_equal(dyadic$n_strata, 2)
})

test_that("row ordering does not change pair aggregation", {
  panel <- unequal_strata_fixture()
  set.seed(20260825)
  permuted <- panel[sample(seq_len(nrow(panel))), ]

  original <- estimate_connected_rr_dyadic(panel)
  reordered <- estimate_connected_rr_dyadic(permuted)

  expect_equal(reordered$rr_obs, original$rr_obs)
  expect_equal(
    reordered$variance_log_rr_raw,
    original$variance_log_rr_raw
  )
  expect_equal(
    reordered$variance_log_rr_actor_sum,
    original$variance_log_rr_actor_sum
  )
  expect_equal(reordered$n_pairs, original$n_pairs)
})

test_that("unsupported observed strata are omitted and weights renormalized", {
  panel <- directed_variance_fixture()
  unsupported <- data.frame(
    i = c(5, 6),
    j = c(6, 5),
    Yi_t = c(1, 0),
    Yi_prev = 1,
    Yj_prev = 1,
    Aij = 1,
    U = "0_0"
  )

  result <- estimate_connected_rr_dyadic(rbind(panel, unsupported))

  expect_equal(result$rr_obs, 1)
  expect_equal(result$n_rows, nrow(panel))
  expect_equal(result$n_strata, 1)
})

test_that("Tabord limit is suppressed when the median retained degree is zero", {
  panel <- directed_variance_fixture()
  unsupported <- data.frame(
    i = 5:10,
    j = 11:16,
    Yi_t = rep(c(1, 0), 3),
    Yi_prev = 1,
    Yj_prev = 1,
    Aij = 1,
    U = "0_0"
  )

  result <- estimate_connected_rr_dyadic(rbind(panel, unsupported))

  expect_equal(result$median_actor_degree, 0)
  expect_true(is.na(result$tabord_df))
  expect_true(is.finite(result$rr_lower_limit_normal))
  expect_true(is.na(result$rr_lower_limit_tabord))
})

test_that("fixed sensitivity factors rescale point and confidence limits", {
  panel <- directed_variance_fixture()
  result <- estimate_connected_rr_dyadic(
    panel,
    bias_factor = c(1, 1.5),
    alpha = 0.05
  )
  expected_normal_limit <- exp(-stats::qnorm(0.95) * sqrt(2))
  expected_tabord_limit <- exp(-stats::qt(0.95, df = 4) * sqrt(2))
  expected_normal_limit_ie <- exp(-stats::qnorm(0.95))
  expected_tabord_limit_ie <- exp(-stats::qt(0.95, df = 4))

  expect_equal(
    result$rr_lower_limit_normal,
    rep(expected_normal_limit, 2)
  )
  expect_equal(
    result$rr_lower_limit_tabord,
    rep(expected_tabord_limit, 2)
  )
  expect_equal(
    result$rr_lower_limit_normal_ie,
    rep(expected_normal_limit_ie, 2)
  )
  expect_equal(
    result$rr_lower_limit_tabord_ie,
    rep(expected_tabord_limit_ie, 2)
  )
  expect_equal(result$cde_point_lower_bound, c(1, 2 / 3))
  expect_equal(
    result$cde_lower_limit_normal,
    expected_normal_limit / c(1, 1.5)
  )
  expect_equal(
    result$cde_lower_limit_tabord,
    expected_tabord_limit / c(1, 1.5)
  )
  expect_equal(
    cde_lower_confidence_limit(1, sqrt(2), c(1, 1.5)),
    result$cde_lower_limit_normal
  )
  expect_equal(
    cde_lower_confidence_limit(1, sqrt(2), c(1, 1.5), df = 4),
    result$cde_lower_limit_tabord
  )
  expect_equal(
    result$cde_lower_limit_normal_ie,
    expected_normal_limit_ie / c(1, 1.5)
  )
  expect_equal(
    result$cde_lower_limit_tabord_ie,
    expected_tabord_limit_ie / c(1, 1.5)
  )
})

test_that("column aliases support substantive actor identifiers", {
  panel <- directed_variance_fixture()
  panel$member_i <- paste0("M", panel$i)
  panel$member_j <- paste0("M", panel$j)

  indexed <- estimate_connected_rr_dyadic(panel)
  labelled <- estimate_connected_rr_dyadic(
    panel,
    ego_col = "member_i",
    alter_col = "member_j"
  )

  expect_equal(labelled$rr_obs, indexed$rr_obs)
  expect_equal(
    labelled$variance_log_rr_raw,
    indexed$variance_log_rr_raw
  )
  expect_equal(
    labelled$variance_log_rr_actor_sum,
    indexed$variance_log_rr_actor_sum
  )
  expect_equal(labelled$n_pairs, indexed$n_pairs)
})

test_that("negative inclusion-exclusion variance does not suppress actor-sum inference", {
  result <- estimate_connected_rr_dyadic(negative_variance_fixture())

  expect_equal(result$rr_obs, 2)
  expect_equal(result$variance_log_rr_raw, -0.5)
  expect_equal(result$variance_log_rr_actor_sum, 1)
  expect_equal(result$variance_log_rr_pair_loading, 1.5)
  expect_equal(result$se_log_rr, 1)
  expect_true(is.na(result$se_log_rr_ie))
  expect_true(is.finite(result$rr_lower_limit_normal))
  expect_true(is.finite(result$rr_lower_limit_tabord))
  expect_true(is.finite(result$cde_lower_limit_normal))
  expect_true(is.finite(result$cde_lower_limit_tabord))
  expect_true(is.na(result$rr_lower_limit_normal_ie))
  expect_true(is.na(result$rr_lower_limit_tabord_ie))
  expect_equal(result$variance_status, "ok")
  expect_equal(result$variance_status_ie, "negative")
})

test_that("zero actor-sharing variance does not imply zero uncertainty", {
  result <- estimate_connected_rr_dyadic(
    transform(directed_variance_fixture(), Yi_t = 1)
  )

  expect_equal(result$rr_obs, 1)
  expect_equal(result$variance_log_rr_raw, 0)
  expect_equal(result$variance_log_rr_psd, 0)
  expect_equal(result$variance_log_rr_actor_sum, 0)
  expect_true(is.na(result$se_log_rr))
  expect_true(is.na(result$rr_lower_limit_normal))
  expect_true(is.na(result$rr_lower_limit_tabord))
  expect_equal(result$variance_status, "zero")
  expect_equal(result$variance_status_ie, "zero")
})

test_that("actor-sum variance is the PSD loading of inclusion-exclusion", {
  panels <- list(
    directed_variance_fixture(),
    unequal_strata_fixture(),
    negative_variance_fixture()
  )

  for (panel in panels) {
    result <- estimate_connected_rr_dyadic(panel)
    expect_equal(
      result$variance_log_rr_actor_sum,
      result$variance_log_rr_ie_raw +
        result$variance_log_rr_pair_loading
    )
    expect_gte(result$variance_log_rr_actor_sum, 0)
    expect_gte(
      result$variance_log_rr_actor_sum,
      result$variance_log_rr_ie_raw
    )
  }
})

test_that("score expansions isolate mean heterogeneity and PSD loading", {
  incidence <- matrix(
    c(
      1, 0, 0,
      1, 1, 0,
      0, 1, 1,
      0, 0, 1
    ),
    nrow = 4,
    byrow = TRUE
  )
  actor_kernel <- crossprod(incidence)
  ie_kernel <- actor_kernel - diag(3)
  innovations <- as.matrix(expand.grid(rep(list(c(-1, 1)), 4)))
  centered_scores <- cbind(
    innovations[, 1] + 0.5 * innovations[, 2],
    -0.25 * innovations[, 2] + innovations[, 3],
    0.75 * innovations[, 3] - innovations[, 4]
  )
  mean_shift <- c(1, -2, 1)
  empirical_scores <- sweep(centered_scores, 2, mean_shift, "+")
  quadratic_mean <- function(scores, kernel) {
    mean(rowSums((scores %*% kernel) * scores))
  }

  centered_variance <- mean(rowSums(centered_scores)^2)
  expected_ie <- quadratic_mean(empirical_scores, ie_kernel)
  expected_actor_sum <- quadratic_mean(empirical_scores, actor_kernel)
  pair_variance_sum <- sum(colMeans(centered_scores^2))

  expect_equal(
    expected_ie,
    centered_variance +
      drop(crossprod(mean_shift, ie_kernel %*% mean_shift))
  )
  expect_equal(
    expected_actor_sum,
    centered_variance + pair_variance_sum +
      drop(crossprod(mean_shift, actor_kernel %*% mean_shift))
  )
  expect_equal(
    expected_actor_sum - expected_ie,
    mean(rowSums(empirical_scores^2))
  )
  expect_equal(
    drop(crossprod(mean_shift, ie_kernel %*% mean_shift)),
    -2
  )
})

test_that("unsupported inference inputs fail clearly", {
  panel <- directed_variance_fixture()

  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, Yj_prev = 1)
    ),
    "both exposure arms"
  )
  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, j = i)
    ),
    "distinct"
  )
  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, i = replace(i, 1, NaN))
    ),
    "nonmissing"
  )
  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, j = replace(j, 1, NaN))
    ),
    "nonmissing"
  )
  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, Yi_prev = replace(Yi_prev, 1, NaN))
    ),
    "must not contain missing"
  )
  expect_error(
    estimate_connected_rr_dyadic(
      transform(panel, Yi_t = ifelse(Yj_prev == 1, 0, Yi_t))
    ),
    "strictly positive"
  )
  expect_error(
    estimate_connected_rr_dyadic(panel, bias_factor = 0.9),
    "greater than or equal to one"
  )
  expect_error(
    cde_lower_confidence_limit(1, -0.1),
    "nonnegative"
  )
  expect_error(
    cde_lower_confidence_limit(1, 0.1, df = 0),
    "finite positive"
  )
})

test_that("fixed-factor one-sided limits scale the Tabord endpoint", {
  panel <- directed_variance_fixture()
  bf <- (1.25 * 1.25 / 1.5)^2

  result <- estimate_connected_rr_dyadic(panel, bias_factor = c(1, bf))
  expect_equal(result$cde_point_lower_bound, result$rr_obs / c(1, bf))
  expect_equal(
    result$cde_lower_limit_tabord,
    result$rr_lower_limit_tabord / c(1, bf)
  )
  expect_true(result$cde_lower_limit_tabord[2] < result$cde_lower_limit_tabord[1])
})
