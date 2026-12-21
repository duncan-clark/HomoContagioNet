#' Sensitivity analysis for contagion on a fixed network
#'
#' Compare an ego's second-wave risk for alters with first-wave values 1 and
#' 0. Adjust for measured characteristics of both actors. Optionally benchmark
#' residual confounding against a measured characteristic, or supply fixed
#' bias factors. The graph and its attributes are left unchanged.
#'
#' @param g A simple undirected [network::network] with complete ties. Edge
#'   presence defines contact. Edge attributes are ignored.
#' @param baseline,outcome Names of distinct binary vertex attributes for the
#'   first and second waves. Use numeric 0/1 or logical values.
#' @param ego_baseline Restrict egos to 0 or 1 at baseline. The default
#'   `NULL` includes both groups and stratifies by the ego's first outcome.
#'   This restriction never removes eligible alters.
#' @param adjust Character vector of discrete vertex attribute names. Each
#'   contributes an ordered pair of values to the adjustment stratum. Bin
#'   continuous attributes before fitting. Defaults to the benchmark, if given.
#' @param benchmark Name of one measured attribute in `adjust`, temporarily
#'   left out when estimating the calibration ratios. Use `NULL` for a
#'   fixed-factor analysis.
#' @param strengths Nonnegative fractions of each benchmark ratio's excess
#'   over one. Values above one extrapolate the benchmark.
#' @param targets One or both of `"connected"` (default) and `"forced_contact"`.
#'   Forced contact also requires transport of risks to pairs without a tie.
#' @param bias_factor Numeric vector of supplied factors at least one, applied
#'   to each requested target. Defaults to 1 when no benchmark is given.
#'   Alternatively, pass a benchmarked fit to reuse its calibration on another
#'   network with the same attribute names and ego restriction. In that case
#'   adjustment and strengths default to the original fit's settings.
#' @param alpha One-sided error probability between 0 and 0.5.
#'
#' @details
#' Each tie contributes both ordered directions before restricting egos.
#' The point estimator averages arm-specific risks with common weights
#' proportional to the number of ordered pairs in each retained stratum.
#' Strata without both exposure arms receive zero weight and trigger a warning.
#' [estimate_connected_rr_dyadic()] pools the two directions for variance
#' estimation. Actor sum (AS) is primary. Inclusion-exclusion (IE) requires
#' the additional mean-heterogeneity condition. Both use the finite-sample
#' t correction. An unavailable variance yields a missing endpoint.
#'
#' Calibration compares risks across ego benchmark levels in each exposure
#' arm and compares composition across ordered benchmark pairs. Other adjustment
#' attributes and ego baseline remain fixed. After scaling each ratio by
#' `1 + strength * (ratio - 1)`, the largest bias factor over the remaining
#' strata is taken separately for each arm. Forced contact also compares
#' connected pairs with all eligible non-self pairs, including isolates.
#' A zero group risk or a missing exposure arm prevents finite calibration.
#' A missing pair type in the network can leave just forced contact unavailable.
#'
#' Outcome-derived benchmarks are illustrative, including when reused.
#' Formal one-sided inference requires a sufficiently large factor specified
#' independently of the second outcomes and the paper's causal and sampling
#' assumptions. Supplying a number alone does not establish these conditions.
#'
#' @return An object of class `contagion_sensitivity`. Use `summary()` for the
#'   full report and `plot(fit, target = "connected")` for sensitivity curves.
#'   Components include:
#'   * `observed`: standardized risks, ratio, lower limits, counts, variance
#'     status and degrees of freedom before bias adjustment.
#'   * `strata`: arm counts, events, risks, weights and support for each stratum.
#'     Suffixes 1 and 0 refer to the alter's first outcome.
#'   * `benchmark`: six ratios and support by remaining stratum, or `NULL`.
#'   * `scenarios`: factors, point bounds and AS and IE endpoints by target.
#'   * `crossings`: where each curve reaches one, through at least full
#'     benchmark strength or through the largest supplied fixed factor.
#'   * `source`: whether factors were supplied, estimated or reused.
#' @examples
#' g <- tarp_network()
#' fit <- contagion_sensitivity(
#'   g, baseline = "vote1", outcome = "vote2", ego_baseline = 0,
#'   adjust = "party", benchmark = "party", strengths = c(0, .25, .5, 1),
#'   targets = c("connected", "forced_contact")
#' )
#' summary(fit)
#' plot(fit)
#' fit$crossings
#'
#' # A separate analysis using externally supplied factors
#' contagion_sensitivity(g, "vote1", "vote2", ego_baseline = 0,
#'                       adjust = "party", bias_factor = c(1, 1.05, 1.1))
#' @export
contagion_sensitivity <- function(
    g, baseline, outcome, ego_baseline = NULL, adjust = benchmark,
    benchmark = NULL, strengths = c(0, .25, .5, 1), targets = "connected",
    bias_factor = NULL, alpha = .05
) {
  if (!is.null(benchmark) && !is.null(bias_factor)) {
    stop("Choose either benchmark or bias_factor.", call. = FALSE)
  }
  reuse <- inherits(bias_factor, "contagion_sensitivity")
  if (reuse) {
    original <- bias_factor
    if (is.null(original$benchmark)) {
      stop("Only a benchmarked fit can supply a calibration.", call. = FALSE)
    }
    if (missing(adjust)) adjust <- original$adjust
    if (missing(strengths)) strengths <- original$strengths
    if (missing(ego_baseline)) ego_baseline <- original$ego_baseline
    if (!identical(baseline, original$baseline) || !identical(outcome, original$outcome) ||
        !setequal(adjust, original$adjust) ||
        !identical(as.numeric(ego_baseline), as.numeric(original$ego_baseline))) {
      stop("Reusing a benchmark requires the same attributes and ego restriction.",
           call. = FALSE)
    }
  }
  .check_attributes(baseline, outcome, ego_baseline, adjust)
  if (!is.null(benchmark) && (!.one_name(benchmark) || !benchmark %in% adjust)) {
    stop("benchmark must name one attribute in adjust.", call. = FALSE)
  }
  if (!is.character(targets) || !length(targets) || anyDuplicated(targets) ||
      !all(targets %in% c("connected", "forced_contact"))) {
    stop("Choose 'connected', 'forced_contact' or both for targets.", call. = FALSE)
  }
  if (!is.null(benchmark) || reuse) {
    if (!is.numeric(strengths) || !is.null(dim(strengths)) || !length(strengths) ||
        any(!is.finite(strengths)) || any(strengths < 0)) {
      stop("strengths must be finite, nonnegative numbers.", call. = FALSE)
    }
  } else {
    if (!missing(strengths)) stop("strengths require a benchmark.", call. = FALSE)
    strengths <- NULL
    if (is.null(bias_factor)) bias_factor <- 1
    if (!is.numeric(bias_factor) || !is.null(dim(bias_factor)) || !length(bias_factor) ||
        any(!is.finite(bias_factor)) || any(bias_factor < 1)) {
      stop("Supply finite bias_factor values at least one or a benchmarked fit.",
           call. = FALSE)
    }
  }

  design <- .network_panel(g, baseline, outcome, ego_baseline, adjust, benchmark)
  observed <- estimate_connected_rr_dyadic(design$panel, stratum_col = "stratum",
                                            alpha = alpha)
  ratios <- if (reuse) original$benchmark else design$ratios
  source <- if (reuse) "reused" else if (is.null(ratios)) "supplied" else "estimated"
  upper <- if (is.null(ratios)) max(bias_factor) else max(1, strengths)
  scenarios <- do.call(rbind, lapply(targets, function(target) {
    .sensitivity_grid(target, ratios, strengths, bias_factor)
  }))
  scenarios$point_bound <- observed$rr_obs / scenarios$bias_factor
  scenarios$as_lower <- observed$rr_lower_limit_tabord / scenarios$bias_factor
  scenarios$ie_lower <- observed$rr_lower_limit_tabord_ie / scenarios$bias_factor
  crossings <- do.call(rbind, lapply(targets, function(target) {
    .sensitivity_crossings(observed, target, ratios, upper)
  }))

  structure(list(
    baseline = baseline, outcome = outcome, ego_baseline = ego_baseline, adjust = adjust,
    benchmark_name = if (reuse) original$benchmark_name else benchmark,
    source = source, strengths = strengths, targets = targets, upper = upper,
    counts = design[c("vertices", "edges", "egos", "eligible")],
    observed = observed, strata = design$strata, benchmark = ratios,
    scenarios = scenarios, crossings = crossings
  ), class = "contagion_sensitivity")
}
