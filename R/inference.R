#' Actor-sharing inference for a connected-dyad risk ratio
#'
#' Estimates the connected-dyad risk ratio after standardizing the two
#' exposure-specific risks over a finite set of adjustment strata. The
#' observations remain directed: rows `(i, j, t)` and `(j, i, t)` contribute
#' separately to the point estimator. For the covariance calculation only,
#' reciprocal directions and repeated times are grouped into their common
#' unordered actor pair.
#'
#' Sampling inference is conditional on the complete pre-outcome design:
#' network, lagged outcomes, exposure labels, adjustment strata, and eligible
#' row frame. Consequently, standardization weights and exposure counts are
#' fixed. Directed and repeated rows are retained in the point estimator and
#' aggregated into their unordered-pair score only for covariance estimation.
#'
#' The formal default is the positive-semidefinite actor-sum variance. If `s_d`
#' is the fixed-design linearized score for unordered pair `d` and `S_g` is the
#' sum of scores over pairs containing actor `g`, this variance is
#' `sum_g S_g^2`. It gives conservative one-sided inference under conditional
#' actor dissociation even when pair conditional means are heterogeneous.
#'
#' The sharper inclusion-exclusion quantity
#' `sum_g S_g^2 - sum_d s_d^2` is also returned as a diagnostic and secondary
#' standard error. Exact studentization with that quantity requires an
#' additional mean-heterogeneity negligibility condition; it is not the formal
#' default.
#'
#' Strata without both exposure arms are omitted and the remaining stratum
#' weights are renormalized. Empty exposure arms or zero standardized risks
#' make log-risk-ratio inference undefined and produce an error. The function
#' reports both the asymptotic normal lower limit and the finite-sample
#' critical-value correction inspired by Tabord-Meehan. This correction is
#' ad hoc for the risk-ratio estimator, not a separate coverage theorem. Its
#' degrees of
#' freedom are the number of represented actors times the median retained
#' unordered-pair degree divided by the maximum degree. A nonpositive
#' inclusion-exclusion quantity suppresses only the sharper secondary limits;
#' it does not invalidate the nonnegative actor-sum procedure. The returned
#' data frame has one row for each supplied `bias_factor`. For backward
#' compatibility, `variance_log_rr_raw` aliases the raw inclusion-exclusion
#' quantity and `variance_log_rr_psd` aliases the actor-sum variance; new code
#' should use the explicit `*_ie_raw` and `*_actor_sum` names.
#'
#' @param panel A data frame containing directed dyad-transition rows.
#' @param bias_factor Fixed sensitivity bias factor or vector of fixed factors.
#'   The function does not account for estimation of these factors.
#' @param alpha One-sided error probability.
#' @param ego_col,alter_col Columns identifying the directed ego and alter.
#' @param outcome_col Binary ego outcome column.
#' @param exposure_col Binary lagged alter-outcome column.
#' @param stratum_col Finite adjustment-stratum column.
#' @param tie_col Binary tie column; only rows equal to one are used.
#'
#' @return A data frame with the standardized risk-ratio estimate,
#'   actor-sharing standard error on the log scale, one-sided lower limit, and
#'   the corresponding fixed-factor sensitivity lower bound and lower limit.
#' @export
estimate_connected_rr_dyadic <- function(
    panel,
    bias_factor = 1,
    alpha = 0.05,
    ego_col = "i",
    alter_col = "j",
    outcome_col = "Yi_t",
    exposure_col = "Yj_prev",
    stratum_col = "Yi_prev",
    tie_col = "Aij"
) {
  score <- .connected_rr_dyadic_scores(
    panel = panel,
    ego_col = ego_col,
    alter_col = alter_col,
    outcome_col = outcome_col,
    exposure_col = exposure_col,
    stratum_col = stratum_col,
    tie_col = tie_col
  )

  if (!is.numeric(bias_factor) || length(bias_factor) == 0L ||
      any(!is.finite(bias_factor)) || any(bias_factor < 1)) {
    stop("bias_factor must contain finite values greater than or equal to one.",
         call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 0.5) {
    stop("alpha must be one finite value strictly between zero and 0.5.",
         call. = FALSE)
  }

  rr_lower_normal <- if (is.finite(score$se_log_rr)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr,
      bias_factor = 1,
      alpha = alpha,
      df = Inf
    )
  } else {
    NA_real_
  }
  cde_lower_normal <- if (is.finite(score$se_log_rr)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr,
      bias_factor = bias_factor,
      alpha = alpha,
      df = Inf
    )
  } else {
    rep(NA_real_, length(bias_factor))
  }
  rr_lower_tabord <- if (is.finite(score$se_log_rr) &&
                         is.finite(score$tabord_df)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr,
      bias_factor = 1,
      alpha = alpha,
      df = score$tabord_df
    )
  } else {
    NA_real_
  }
  cde_lower_tabord <- if (is.finite(score$se_log_rr) &&
                          is.finite(score$tabord_df)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr,
      bias_factor = bias_factor,
      alpha = alpha,
      df = score$tabord_df
    )
  } else {
    rep(NA_real_, length(bias_factor))
  }
  rr_lower_normal_ie <- if (is.finite(score$se_log_rr_ie)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr_ie,
      bias_factor = 1,
      alpha = alpha,
      df = Inf
    )
  } else {
    NA_real_
  }
  cde_lower_normal_ie <- if (is.finite(score$se_log_rr_ie)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr_ie,
      bias_factor = bias_factor,
      alpha = alpha,
      df = Inf
    )
  } else {
    rep(NA_real_, length(bias_factor))
  }
  rr_lower_tabord_ie <- if (is.finite(score$se_log_rr_ie) &&
                            is.finite(score$tabord_df)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr_ie,
      bias_factor = 1,
      alpha = alpha,
      df = score$tabord_df
    )
  } else {
    NA_real_
  }
  cde_lower_tabord_ie <- if (is.finite(score$se_log_rr_ie) &&
                             is.finite(score$tabord_df)) {
    cde_lower_confidence_limit(
      rr = score$rr_obs,
      se_log_rr = score$se_log_rr_ie,
      bias_factor = bias_factor,
      alpha = alpha,
      df = score$tabord_df
    )
  } else {
    rep(NA_real_, length(bias_factor))
  }

  data.frame(
    rr_obs = rep(score$rr_obs, length(bias_factor)),
    log_rr = rep(log(score$rr_obs), length(bias_factor)),
    risk_exposed = rep(score$risk_exposed, length(bias_factor)),
    risk_unexposed = rep(score$risk_unexposed, length(bias_factor)),
    variance_log_rr_raw = rep(
      score$variance_log_rr_ie_raw,
      length(bias_factor)
    ),
    variance_log_rr_psd = rep(
      score$variance_log_rr_actor_sum,
      length(bias_factor)
    ),
    variance_log_rr_actor_sum = rep(
      score$variance_log_rr_actor_sum,
      length(bias_factor)
    ),
    variance_log_rr_ie_raw = rep(
      score$variance_log_rr_ie_raw,
      length(bias_factor)
    ),
    variance_log_rr_pair_loading = rep(
      score$variance_log_rr_pair_loading,
      length(bias_factor)
    ),
    se_log_rr = rep(score$se_log_rr, length(bias_factor)),
    se_log_rr_actor_sum = rep(
      score$se_log_rr,
      length(bias_factor)
    ),
    se_log_rr_ie = rep(score$se_log_rr_ie, length(bias_factor)),
    rr_lower_limit_normal = rep(rr_lower_normal, length(bias_factor)),
    rr_lower_limit_tabord = rep(rr_lower_tabord, length(bias_factor)),
    rr_lower_limit_normal_ie = rep(
      rr_lower_normal_ie,
      length(bias_factor)
    ),
    rr_lower_limit_tabord_ie = rep(
      rr_lower_tabord_ie,
      length(bias_factor)
    ),
    bias_factor = as.numeric(bias_factor),
    cde_point_lower_bound = score$rr_obs / bias_factor,
    cde_lower_limit_normal = cde_lower_normal,
    cde_lower_limit_tabord = cde_lower_tabord,
    cde_lower_limit_normal_ie = cde_lower_normal_ie,
    cde_lower_limit_tabord_ie = cde_lower_tabord_ie,
    alpha = rep(alpha, length(bias_factor)),
    tabord_df = rep(score$tabord_df, length(bias_factor)),
    median_actor_degree = rep(
      score$median_actor_degree,
      length(bias_factor)
    ),
    max_actor_degree = rep(score$max_actor_degree, length(bias_factor)),
    n_rows = rep(score$n_rows, length(bias_factor)),
    n_pairs = rep(score$n_pairs, length(bias_factor)),
    n_actors = rep(score$n_actors, length(bias_factor)),
    n_actors_active = rep(score$n_actors_active, length(bias_factor)),
    n_strata = rep(score$n_strata, length(bias_factor)),
    variance_status = rep(score$variance_status, length(bias_factor)),
    variance_status_ie = rep(
      score$variance_status_ie,
      length(bias_factor)
    ),
    inference_method = rep(
      "fixed_design_actor_sum",
      length(bias_factor)
    ),
    stringsAsFactors = FALSE
  )
}

#' One-sided lower confidence limit for a fixed-factor CDE bound
#'
#' Transfers a log-risk-ratio lower limit through a fixed sensitivity factor:
#' `exp(log(rr) - critical_value * se_log_rr) / bias_factor`. By default the
#' critical value is normal; a finite positive `df` uses a Student t critical
#' value.
#' An unrepresentable critical value produces an error; the function does not
#' approximate quantiles outside the finite numerical range. A supplied zero
#' standard error is handled without a critical value.
#' This is pointwise in the supplied factor and does not include uncertainty
#' from estimating or selecting that factor.
#'
#' @param rr Positive observed risk-ratio estimate.
#' @param se_log_rr Nonnegative standard error of the log risk ratio.
#' @param bias_factor Fixed sensitivity bias factor, at least one.
#' @param alpha One-sided error probability.
#' @param df Degrees of freedom for a Student t critical value, or `Inf` for a
#'   normal critical value.
#'
#' @return Numeric vector of one-sided lower confidence limits.
#' @export
cde_lower_confidence_limit <- function(
    rr,
    se_log_rr,
    bias_factor = 1,
    alpha = 0.05,
    df = Inf
) {
  if (!is.numeric(rr) || length(rr) != 1L || !is.finite(rr) || rr <= 0) {
    stop("rr must be one finite positive value.", call. = FALSE)
  }
  if (!is.numeric(se_log_rr) || length(se_log_rr) != 1L ||
      !is.finite(se_log_rr) || se_log_rr < 0) {
    stop("se_log_rr must be one finite nonnegative value.", call. = FALSE)
  }
  if (!is.numeric(bias_factor) || length(bias_factor) == 0L ||
      any(!is.finite(bias_factor)) || any(bias_factor < 1)) {
    stop("bias_factor must contain finite values greater than or equal to one.",
         call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 0.5) {
    stop("alpha must be one finite value strictly between zero and 0.5.",
         call. = FALSE)
  }
  if (!is.numeric(df) || length(df) != 1L || is.na(df) ||
      (!is.infinite(df) && (!is.finite(df) || df <= 0)) || df == -Inf) {
    stop("df must be one finite positive value or Inf.", call. = FALSE)
  }

  # Work directly in the upper tail: 1 - alpha rounds to one for small,
  # otherwise valid error probabilities. A zero SE needs no critical value.
  if (se_log_rr == 0) {
    return(rr / bias_factor)
  }
  critical_value <- if (is.infinite(df)) {
    stats::qnorm(alpha, lower.tail = FALSE)
  } else {
    stats::qt(alpha, df = df, lower.tail = FALSE)
  }
  if (!is.finite(critical_value)) {
    stop("The confidence critical value exceeds the finite numerical range.",
         call. = FALSE)
  }
  exp(log(rr) - critical_value * se_log_rr) / bias_factor
}

.connected_rr_dyadic_scores <- function(
    panel,
    ego_col,
    alter_col,
    outcome_col,
    exposure_col,
    stratum_col,
    tie_col
) {
  required <- list(
    ego_col, alter_col, outcome_col, exposure_col, stratum_col, tie_col
  )
  .validate_panel_columns(panel, required, nonmissing = FALSE)

  ego_raw <- panel[[ego_col]]
  alter_raw <- panel[[alter_col]]
  outcome <- panel[[outcome_col]]
  exposure <- panel[[exposure_col]]
  stratum_raw <- panel[[stratum_col]]
  tie <- panel[[tie_col]]

  if (anyNA(ego_raw) || anyNA(alter_raw)) {
    stop("ego and alter identifiers must be nonmissing and distinct.",
         call. = FALSE)
  }
  if (anyNA(stratum_raw)) {
    stop("The adjustment-stratum column must not contain missing values.",
         call. = FALSE)
  }

  ego <- as.character(ego_raw)
  alter <- as.character(alter_raw)
  stratum <- as.character(stratum_raw)
  if (any(ego == alter)) {
    stop("ego and alter identifiers must be nonmissing and distinct.",
         call. = FALSE)
  }
  .require_binary(outcome, outcome_col)
  .require_binary(exposure, exposure_col)
  .require_binary(tie, tie_col)

  connected <- tie == 1
  if (!any(connected)) {
    stop("No connected dyad rows are available.", call. = FALSE)
  }

  strata <- sort(unique(stratum[connected]))
  p_c <- vapply(
    strata,
    function(cc) sum(connected & stratum == cc),
    numeric(1)
  )
  q_1c <- vapply(
    strata,
    function(cc) sum(connected & stratum == cc & exposure == 1),
    numeric(1)
  )
  q_0c <- vapply(
    strata,
    function(cc) sum(connected & stratum == cc & exposure == 0),
    numeric(1)
  )
  keep <- p_c > 0 & q_1c > 0 & q_0c > 0
  if (!any(keep)) {
    stop("No adjustment stratum contains both exposure arms.", call. = FALSE)
  }

  strata <- strata[keep]
  p_c <- p_c[keep]
  q_1c <- q_1c[keep]
  q_0c <- q_0c[keep]
  analysis_row <- connected & stratum %in% strata
  total_p <- sum(p_c)
  w_c <- p_c / total_p

  risk_1c <- vapply(
    strata,
    function(cc) mean(outcome[connected & stratum == cc & exposure == 1]),
    numeric(1)
  )
  risk_0c <- vapply(
    strata,
    function(cc) mean(outcome[connected & stratum == cc & exposure == 0]),
    numeric(1)
  )
  risk_exposed <- sum(w_c * risk_1c)
  risk_unexposed <- sum(w_c * risk_0c)
  rr_obs <- risk_exposed / risk_unexposed

  if (!is.finite(rr_obs) || risk_exposed <= 0 || risk_unexposed <= 0) {
    stop("Both standardized risks must be finite and strictly positive.",
         call. = FALSE)
  }

  # The complete pre-outcome row frame is fixed. Therefore neither the
  # stratum weights nor the exposure counts contribute sampling variation.
  # Only residual second-wave outcomes enter the fixed-design score.
  row_eta_1 <- numeric(nrow(panel))
  row_eta_0 <- numeric(nrow(panel))
  for (k in seq_along(strata)) {
    in_c <- connected & stratum == strata[k]
    in_1c <- in_c & exposure == 1
    in_0c <- in_c & exposure == 0
    row_eta_1[in_1c] <-
      w_c[k] * (outcome[in_1c] - risk_1c[k]) / q_1c[k]
    row_eta_0[in_0c] <-
      w_c[k] * (outcome[in_0c] - risk_0c[k]) / q_0c[k]
  }
  row_score <- row_eta_1 / risk_exposed - row_eta_0 / risk_unexposed

  actor_levels <- unique(c(ego, alter))
  ego_id <- match(ego, actor_levels)
  alter_id <- match(alter, actor_levels)
  pair_low <- pmin(ego_id, alter_id)
  pair_high <- pmax(ego_id, alter_id)
  pair_key <- paste(pair_low, pair_high, sep = ":")

  used <- analysis_row
  pair_score <- rowsum(
    row_score[used],
    group = pair_key[used],
    reorder = FALSE
  )[, 1L]
  pair_rows <- !duplicated(pair_key[used])
  pair_low_used <- pair_low[used][pair_rows]
  pair_high_used <- pair_high[used][pair_rows]

  actor_score <- numeric(length(actor_levels))
  actor_totals <- rowsum(
    c(pair_score, pair_score),
    group = c(pair_low_used, pair_high_used),
    reorder = FALSE
  )[, 1L]
  actor_score[as.integer(names(actor_totals))] <- actor_totals

  # Tabord-Meehan's correction uses the number of retained unordered dyad
  # bundles incident to each actor, not the number of directed or repeated rows.
  actor_degree <- tabulate(
    c(pair_low_used, pair_high_used),
    nbins = length(actor_levels)
  )
  median_actor_degree <- stats::median(actor_degree)
  max_actor_degree <- max(actor_degree)
  tabord_df <- if (median_actor_degree > 0 && max_actor_degree > 0) {
    length(actor_levels) * median_actor_degree / max_actor_degree
  } else {
    NA_real_
  }

  actor_sum <- sum(actor_score^2)
  pair_sum <- sum(pair_score^2)
  variance_ie <- actor_sum - pair_sum
  tolerance <- 100 * .Machine$double.eps * max(1, actor_sum, pair_sum)
  if (actor_sum <= tolerance) {
    se_log_rr <- NA_real_
    variance_status <- "zero"
  } else {
    se_log_rr <- sqrt(actor_sum)
    variance_status <- "ok"
  }
  if (variance_ie <= tolerance) {
    se_log_rr_ie <- NA_real_
    variance_status_ie <- if (variance_ie < -tolerance) {
      "negative"
    } else {
      "zero"
    }
  } else {
    se_log_rr_ie <- sqrt(variance_ie)
    variance_status_ie <- "ok_under_mh"
  }

  list(
    rr_obs = rr_obs,
    risk_exposed = risk_exposed,
    risk_unexposed = risk_unexposed,
    variance_log_rr_actor_sum = actor_sum,
    variance_log_rr_ie_raw = variance_ie,
    variance_log_rr_pair_loading = pair_sum,
    se_log_rr = se_log_rr,
    se_log_rr_ie = se_log_rr_ie,
    variance_status = variance_status,
    variance_status_ie = variance_status_ie,
    tabord_df = tabord_df,
    median_actor_degree = median_actor_degree,
    max_actor_degree = max_actor_degree,
    n_rows = sum(analysis_row),
    n_pairs = length(pair_score),
    n_actors = length(actor_levels),
    n_actors_active = sum(actor_degree > 0),
    n_strata = length(strata),
    strata = strata
  )
}

.require_binary <- function(x, column_name) {
  if (!(is.numeric(x) || is.logical(x)) || !is.null(dim(x)) ||
      anyNA(x) || !all(x %in% c(0, 1))) {
    stop(sprintf("%s must be binary and nonmissing (numeric or logical).", column_name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.validate_panel_columns <- function(panel, columns, nonmissing = TRUE) {
  valid_names <- vapply(as.list(columns), function(column) {
    is.character(column) && length(column) == 1L &&
      !is.na(column) && nzchar(column)
  }, logical(1))
  if (!all(valid_names)) {
    stop("Column names must each be one nonempty character string.",
         call. = FALSE)
  }
  columns <- unlist(columns, use.names = FALSE)
  if (!is.data.frame(panel)) {
    stop("panel must be a data frame.", call. = FALSE)
  }
  missing_columns <- setdiff(columns, names(panel))
  if (length(missing_columns)) {
    stop("panel is missing required columns: ",
         paste(missing_columns, collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(names(panel))) {
    stop("panel column names must be unique.", call. = FALSE)
  }
  if (!nrow(panel)) {
    stop("panel must contain at least one row.", call. = FALSE)
  }
  for (column in unique(columns)) {
    value <- panel[[column]]
    if (!is.atomic(value) || !is.null(dim(value)) ||
        length(value) != nrow(panel)) {
      stop(column, " must be an atomic vector with one value per row.",
           call. = FALSE)
    }
    if (nonmissing && anyNA(value)) {
      stop(column, " must not contain missing values.", call. = FALSE)
    }
    if (is.numeric(value) && any(is.infinite(value))) {
      stop(column, " must contain finite values.", call. = FALSE)
    }
  }
  invisible(TRUE)
}
