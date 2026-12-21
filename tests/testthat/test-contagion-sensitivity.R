# Two groups of three, each with two baseline-zero egos and one baseline-one
# alter. No state attribute, identifiers or external files are needed.
small_network <- function(within_only = FALSE) {
  g <- network::network.initialize(6, directed = FALSE)
  edges <- utils::combn(6L, 2L)
  group <- rep(c("a_b", "c"), each = 3)
  if (within_only) {
    edges <- edges[, group[edges[1, ]] == group[edges[2, ]]]
  }
  network::add.edges(g, edges[1, ], edges[2, ])
  network::set.vertex.attribute(g, "group", group)
  network::set.vertex.attribute(g, "before", rep(c(FALSE, FALSE, TRUE), 2))
  network::set.vertex.attribute(g, "after", rep(c(1L, 0L, 1L), 2))
  g
}

test_that("the bundled TARP network matches the party calibration benchmarks", {
  g <- tarp_network()
  expect_true(network::is.network(g))
  expect_equal(network::network.size(g), 433L)
  expect_equal(network::network.edgecount(g), 5778L)
  expect_false(network::is.directed(g))
  fit <- contagion_sensitivity(g, "vote1", "vote2", ego_baseline = 0,
                               adjust = "party", benchmark = "party",
                               targets = c("connected", "forced_contact"))
  expect_s3_class(fit, "contagion_sensitivity")
  expect_equal(fit$counts$egos, 228L)
  a <- fit$observed
  expect_equal(c(a$n_rows, a$n_pairs, a$n_actors, a$n_strata, a$tabord_df),
               c(6043, 4343, 432, 4, 81.6))
  expect_equal(c(a$risk_exposed, a$risk_unexposed),
               c(.273455666369502, .236733431146268), tolerance = 1e-12)
  expect_equal(unname(unlist(fit$benchmark[startsWith(names(fit$benchmark), "R_")])),
               c(1.54375515980658, 1.82379357347394, 1.30349337483569,
                 1.30876599398952, 1.74576560292264, 1.97688665362097),
               tolerance = 1e-12)
  s <- fit$scenarios
  expect_equal(s$strength, rep(c(0, .25, .5, 1), 2))
  expect_equal(s$bias_factor, c(1, 1.02100628176719, 1.07075578634332, 1.2192659114671,
                                1, 1.07313607424179, 1.23599872122548, 1.72366332918513))
  expect_equal(s$point_bound, 1.15512061412461 / s$bias_factor)
  expect_equal(s$as_lower, 1.03920146931942 / s$bias_factor)
  expect_equal(s$ie_lower, 1.07316154957299 / s$bias_factor)
  expect_gt(s$ie_lower[6], 1)
  expect_equal(round(fit$crossings$strength * 100, 1),
               c(80.4, 35.5, 51.0, 38.8, 17.6, 25.0))
  expect_equal(sum(fit$strata$weight), 1)
  expect_output(print(fit), "Illustrative benchmark")
  expect_output(print(summary(fit)), "Degrees of freedom = 81.6")
})

test_that("additional covariates and ego baseline remain in the calibration strata", {
  g <- tarp_network()
  region <- rep(c("a_b", "c"), length.out = 433)
  network::set.vertex.attribute(g, "region", region)
  fit <- contagion_sensitivity(g, "vote1", "vote2", adjust = c("party", "region"),
                               benchmark = "party", targets = "forced_contact")
  expect_equal(nrow(fit$strata), 32L)
  expect_equal(fit$observed$n_rows, 11556L)
  expect_equal(nrow(fit$benchmark), 8L)
  # Independently enumerate all non-self pairs for one residual stratum.
  party <- network::get.vertex.attribute(g, "party")
  y <- network::get.vertex.attribute(g, "vote1")
  z <- network::get.vertex.attribute(g, "vote2")
  pairs <- expand.grid(i = which(y == 0 & region == "a_b"), j = which(region == "a_b"))
  pairs <- pairs[pairs$i != pairs$j, ]
  adjacent <- as.matrix(g, matrix.type = "adjacency")
  ties <- pairs[adjacent[cbind(pairs$i, pairs$j)] == 1, ]
  mix <- function(rows) prop.table(table(party[rows$i], party[rows$j]))
  risk <- function(arm) {
    i <- ties$i[y[ties$j] == arm]
    rates <- tapply(z[i], party[i], mean)
    max(rates) / min(rates)
  }
  b <- subset(fit$benchmark, ego_baseline == 0 & ego.region == "a_b" & alter.region == "a_b")
  expect_equal(c(b$R_CDE_y1, b$R_CDE_y0), c(risk(1), risk(0)))
  expect_equal(b$R_U1_sel, max(mix(ties) / mix(pairs)))
  expect_equal(b$R_U0_sel, max(mix(pairs) / mix(ties)))
  expect_equal(b$R_U1_conn, max(mix(ties[y[ties$j] == 1, ]) / mix(ties)))
  expect_equal(b$R_U0_conn, max(mix(ties) / mix(ties[y[ties$j] == 0, ])))
})

test_that("vertex order, labels and edge orientation leave the analysis unchanged", {
  g <- tarp_network()
  order <- rev(seq_len(network::network.size(g)))
  shuffled <- network::network.initialize(length(order), directed = FALSE)
  edge <- network::as.edgelist(g)
  network::add.edges(shuffled, match(edge[, 2], order), match(edge[, 1], order))
  for (attribute in c("vote1", "vote2", "party")) {
    values <- network::get.vertex.attribute(g, attribute)
    network::set.vertex.attribute(shuffled, attribute, values[order])
  }
  network::set.vertex.attribute(shuffled, "vertex.names", paste0("person_", order))
  result <- function(net) {
    contagion_sensitivity(net, "vote1", "vote2", ego_baseline = 1, benchmark = "party",
                          targets = c("connected", "forced_contact"))
  }
  original <- result(g)
  changed <- result(shuffled)
  expect_equal(original$observed$n_rows, 5513L)
  expect_equal(changed$observed, original$observed)
  expect_equal(changed$scenarios, original$scenarios)
  expect_equal(changed$benchmark, original$benchmark)
})

test_that("each arm uses its own maximal factor after scaling and composition", {
  ratios <- data.frame(R_CDE_y1 = c(3, 1), R_CDE_y0 = c(1, 4),
                       R_U1_conn = c(2, 1), R_U0_conn = c(1, 2),
                       R_U1_sel = c(4, 1), R_U0_sel = c(1, 5))
  B <- function(x, y) x * y / (x + y - 1)
  expect_equal(.benchmark_factor(ratios, "connected", .5),
               B(2, 1.5) * B(2.5, 1.5))
  expect_equal(.benchmark_factor(ratios, "forced_contact", .5),
               B(2, 1.5 * 2.5) * B(2.5, 1.5 * 3))
})

test_that("missing pair types only disable forced-contact calibration", {
  g <- small_network(within_only = TRUE)
  fit <- contagion_sensitivity(g, "before", "after", 0, benchmark = "group",
                               strengths = c(0, 1), targets = c("connected", "forced_contact"))
  expect_equal(fit$scenarios$bias_factor, c(1, 1, 1, NA_real_))
  expect_equal(fit$scenarios$status[4], "missing_pair_type")
  expect_equal(fit$observed$n_rows, 8)
  expect_equal(fit$observed$n_pairs, 6)
  expect_equal(fit$observed$n_actors, 6)
  expect_error(plot(fit, target = "forced_contact"), "Calibration unavailable")
})

test_that("a zero benchmark risk leaves the observed analysis available", {
  g <- small_network()
  network::set.vertex.attribute(g, "after", c(1L, 0L, 1L, 0L, 0L, 0L))
  fit <- contagion_sensitivity(g, "before", "after", 0, benchmark = "group")
  expect_equal(fit$benchmark$connected_status, "zero_benchmark_risk")
  expect_equal(fit$scenarios$bias_factor, c(1, NA, NA, NA))
  expect_true(is.finite(fit$observed$rr_obs))
  # The observed ratio already equals one at strength zero.
  expect_equal(fit$crossings$strength, c(0, NA, NA))
  expect_equal(fit$observed$variance_status_ie, "negative")
  expect_true(is.finite(fit$scenarios$as_lower[1]))
  expect_true(is.na(fit$scenarios$ie_lower[1]))
})

test_that("one-arm strata are listed, excluded and flagged in calibration", {
  g <- small_network()
  # Remove the ties from baseline-zero group a_b egos to the exposed c alter.
  network::delete.edges(g, c(network::get.edgeIDs(g, 1, alter = 6),
                             network::get.edgeIDs(g, 2, alter = 6)))
  expect_warning(fit <- contagion_sensitivity(g, "before", "after", 0,
                                               benchmark = "group"),
                 "4 ordered pairs excluded")
  expect_equal(fit$counts$eligible, 18L)
  expect_equal(fit$observed$n_rows, 14L)
  expect_equal(sum(fit$strata$weight), 1)
  expect_equal(fit$strata$weight[fit$strata$status == "missing_1"], 0)
  expect_equal(fit$benchmark$connected_status, "missing_exposure_arm")
  expect_true(is.na(fit$scenarios$bias_factor[2]))
})

test_that("supplied factors and reused calibrations have distinct interpretations", {
  g <- tarp_network()
  primary <- contagion_sensitivity(g, "vote1", "vote2", 0, benchmark = "party")
  network::delete.edges(g, 1:100)
  reused <- contagion_sensitivity(g, "vote1", "vote2", bias_factor = primary)
  expect_equal(reused$source, "reused")
  expect_equal(reused$benchmark, primary$benchmark)
  expect_equal(reused$scenarios$bias_factor, primary$scenarios$bias_factor)
  expect_false(isTRUE(all.equal(reused$observed$rr_obs, primary$observed$rr_obs)))
  expect_output(print(reused), "Illustrative benchmark")
  expect_error(contagion_sensitivity(g, "vote1", "vote2", 1, bias_factor = primary),
               "same attributes")
  supplied <- contagion_sensitivity(g, "vote1", "vote2", 0, adjust = "party",
                                    bias_factor = c(1, 1.01), alpha = .1)
  expect_equal(supplied$source, "supplied")
  expect_equal(supplied$observed$alpha, .1)
  expect_equal(supplied$scenarios$as_lower[2], supplied$observed$rr_lower_limit_tabord / 1.01)
  expect_equal(supplied$crossings$status[1], "no_crossing")
  expect_null(supplied$benchmark)
})

test_that("plots use the fitted curves, including a fixed factor and unavailable limits", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  fit <- contagion_sensitivity(tarp_network(), "vote1", "vote2", 0,
                               benchmark = "party", targets = c("connected", "forced_contact"))
  for (target in fit$targets) {
    points <- plot(fit, target = target)
    s <- fit$scenarios[fit$scenarios$target == target, ]
    expect_equal(points$as_lower[match(s$strength, points$strength)], s$as_lower)
  }
  expect_error(plot(fit, "unknown"), "fitted targets")
  g <- small_network()
  network::set.vertex.attribute(g, "after", rep(1L, 6))
  fixed <- contagion_sensitivity(g, "before", "after", 0)
  expect_equal(fixed$observed$variance_status, "zero")
  expect_equal(fixed$crossings$status, c("at_one", "endpoint_unavailable", "endpoint_unavailable"))
  expect_true(is.na(plot(fixed)$ie_lower))
})

test_that("invalid networks, vertex attributes and settings give specific errors", {
  fit <- function(g, ...) contagion_sensitivity(g, "before", "after", ...)
  g <- small_network()
  expect_error(fit(matrix(0, 3, 3)), "network object")
  expect_error(fit(network::network.initialize(3)), "undirected")
  expect_error(fit(network::network.initialize(3, directed = FALSE)), "no ties")
  expect_error(fit(g, adjust = "absent"), "absent")
  expect_error(fit(g, adjust = "after"), "distinct covariates")
  expect_error(fit(g, adjust = NULL, benchmark = "group"), "in adjust")
  expect_error(fit(g, benchmark = "group", bias_factor = 2), "either")
  expect_error(fit(g, strengths = 1), "require a benchmark")
  expect_error(fit(g, benchmark = "group", strengths = -1), "strengths")
  expect_error(fit(g, targets = "conn"), "targets")
  expect_error(fit(g, bias_factor = .5), "bias_factor")
  expect_error(fit(g, ego_baseline = 3), "ego_baseline")
  single_arm <- g
  network::set.vertex.attribute(single_arm, "before", rep(0L, 6))
  expect_error(fit(single_arm), "both exposure arms")
  expect_error(fit(single_arm, ego_baseline = 1), "No connected egos")
  network::set.vertex.attribute(g, "score", seq(.1, .6, by = .1))
  expect_error(fit(g, adjust = "score"), "discrete")
  network::set.vertex.attribute(g, "group", c("a", "a", NA, "b", "b", "b"))
  expect_error(fit(g, adjust = "group"), "missing")
  network::set.vertex.attribute(g, "after", c(0, NA, 1, 1, 0, 0))
  expect_error(fit(g), "after must be binary")
  network::set.edge.attribute(g, "na", TRUE, e = 1)
  expect_error(fit(g), "missing ties")
})
