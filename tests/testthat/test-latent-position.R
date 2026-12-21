test_that("the latent network gradient matches central differences", {
  g <- matrix(0, 6L, 6L)
  g[cbind(1:5, 2:6)] <- 1
  objective <- .position_objective(g + t(g))
  x <- seq(-1, 1, length.out = 13L)
  eps <- 1e-5
  slope <- vapply(seq_along(x), function(i) {
    delta <- (seq_along(x) == i) * eps
    (objective(x + delta)$loss - objective(x - delta)$loss) / (2 * eps)
  }, numeric(1))
  expect_equal(objective(x)$gradient, slope, tolerance = 1e-7)
})

test_that("the measured-only regression recovers the empirical actor-sum fit", {
  g <- tarp_network()
  panel <- .network_panel(g, "vote1", "vote2", 0, "party", NULL)$panel
  ref <- estimate_connected_rr_dyadic(panel, stratum_col = "stratum")
  out <- .position_regression(panel, matrix(numeric(), 433L, 0L), ref$tabord_df, .05)
  expect_equal(out$rr, ref$rr_obs, tolerance = 1e-9)
  expect_equal(out$se_log_rr, ref$se_log_rr, tolerance = 1e-9)
  expect_equal(out$lower_limit, ref$rr_lower_limit_tabord, tolerance = 1e-9)
})

test_that("latent adjustment handles new networks and preserves the RNG state", {
  g <- network::network.initialize(40L, directed = FALSE)
  pair <- utils::combn(40L, 2)
  withr::local_seed(90)
  edges <- pair[, stats::runif(ncol(pair)) < .35]
  network::add.edges(g, edges[1, ], edges[2, ])
  network::set.vertex.attribute(g, "before", rep(0:1, 20))
  network::set.vertex.attribute(g, "after", rep(c(0, 1, 1, 0), 10))
  original <- .Random.seed
  fit <- latent_position_adjustment(g, "before", "after", seed = 25)
  expect_identical(.Random.seed, original)
  expect_equal(dim(fit$positions), c(40L, 2L))
  expect_equal(sum(fit$starts$selected), 1L)
  expect_equal(fit$starts$loss[fit$starts$selected], min(fit$starts$loss))
  expect_true(all(fit$estimates$lower_limit < fit$estimates$rr))
  expect_equal(fit$estimates$rr[1], contagion_sensitivity(g, "before", "after")$observed$rr_obs)
  expect_error(latent_position_adjustment(g, "before", "after", seed = NA), "seed")
  expect_error(latent_position_adjustment(g, "before", "before"), "distinct")
})
