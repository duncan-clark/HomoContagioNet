# One row of counts per ordered benchmark type, within one stratum of
# the remaining measured covariates. The outcome comparison uses ego
# types only. The distribution comparisons use both endpoints.
.benchmark_ratios <- function(counts, ego_type, possible, total) {
  ego <- rowsum(as.matrix(counts), ego_type, reorder = FALSE)
  risk_ratio <- function(arm) {
    events <- ego[, paste0("events_", arm)]
    n <- ego[, paste0("n_", arm)]
    .cde_risk_variation(events / n)
  }
  r1 <- risk_ratio(1)
  r0 <- risk_ratio(0)
  share <- function(n) n / sum(n)
  connected <- share(counts$n_1 + counts$n_0)
  exposed <- share(counts$n_1)
  unexposed <- share(counts$n_0)
  full <- possible / total
  status <- "ok"
  if (any(counts$n_1 == 0 | counts$n_0 == 0)) {
    status <- "missing_exposure_arm"
  } else if (!is.finite(r1) || !is.finite(r0)) {
    status <- "zero_benchmark_risk"
  }

  # Missing types must not disappear through normalization over observed
  # ties. Their absence affects selection, even when both arms are observed.
  selection <- total > 0 && all(possible > 0) && sum(possible) == total
  data.frame(
    R_CDE_y1 = r1, R_CDE_y0 = r0,
    R_U1_conn = .max_distribution_ratio(exposed, connected),
    R_U0_conn = .max_distribution_ratio(connected, unexposed),
    R_U1_sel = if (selection) .max_distribution_ratio(connected, full) else NA_real_,
    R_U0_sel = if (selection) .max_distribution_ratio(full, connected) else NA_real_,
    connected_status = status,
    forced_contact_status = if (status == "ok" && !selection) "missing_pair_type" else status
  )
}

# Scale each of the four (or six) ratios separately. Different remaining
# strata can give the largest factor in each arm.
.benchmark_factor <- function(ratios, target, s) {
  arm <- function(y) {
    risk <- ratios[[paste0("R_CDE_y", y)]]
    mix <- ratios[[paste0("R_U", y, "_conn")]]
    selection <- if (target == "forced_contact") {
      ratios[[paste0("R_U", y, "_sel")]]
    } else {
      rep(1, length(risk))
    }
    if (anyNA(c(risk, mix, selection))) return(rep(NA_real_, length(s)))
    factors <- lapply(seq_along(risk), function(k) {
      a <- 1 + s * (risk[k] - 1)
      b <- (1 + s * (mix[k] - 1)) * (1 + s * (selection[k] - 1))
      # Algebraically a*b/(a+b-1), evaluated without the product a*b.
      small <- pmin(a, b)
      small / (1 + (small - 1) / pmax(a, b))
    })
    Reduce(pmax, factors)
  }
  factor <- arm(1) * arm(0)
  factor[s == 0] <- 1
  factor
}

.sensitivity_grid <- function(target, ratios, strengths, bias_factor) {
  if (is.null(ratios)) {
    return(data.frame(target = target, strength = NA_real_,
                      bias_factor = bias_factor, status = "ok"))
  }
  factor <- .benchmark_factor(ratios, target, strengths)
  reason <- unique(ratios[[paste0(target, "_status")]])
  reason <- paste(setdiff(reason, "ok"), collapse = ", ")
  if (!nzchar(reason)) reason <- "numeric_overflow"
  factor[!is.finite(factor)] <- NA_real_
  data.frame(target = target, strength = strengths, bias_factor = factor,
             status = ifelse(is.na(factor), reason, "ok"))
}

.sensitivity_crossings <- function(observed, target, ratios, upper) {
  values <- c(point = observed$rr_obs, AS = observed$rr_lower_limit_tabord,
              IE = observed$rr_lower_limit_tabord_ie)
  calibrated <- !is.null(ratios)
  factor <- function(x) if (calibrated) .benchmark_factor(ratios, target, x) else x
  limit <- factor(upper)
  rows <- lapply(names(values), function(curve) {
    value <- values[[curve]]
    strength <- NA_real_
    status <- if (!is.finite(value)) {
      "endpoint_unavailable"
    } else if (value < 1) {
      "already_below_one"
    } else if (value == 1) {
      if (calibrated) strength <- 0
      "at_one"
    } else if (!is.finite(limit)) {
      "benchmark_unavailable"
    } else if (value > limit) {
      "no_crossing"
    } else {
      if (calibrated) {
        strength <- stats::uniroot(function(s) factor(s) - value,
                                   c(0, upper), tol = 1e-12)$root
      }
      "crosses"
    }
    data.frame(target = target, curve = curve, strength = strength,
               bias_factor = if (status %in% c("crosses", "at_one")) value else NA_real_,
               status = status)
  })
  do.call(rbind, rows)
}
