#' @export
print.contagion_sensitivity <- function(x, ..., digits = 4) {
  a <- x$observed
  fmt <- function(z) format(signif(z, digits), trim = TRUE)
  cat("Contagion sensitivity for", x$baseline, "to", x$outcome, "\n")
  cat("Ego baseline", if (is.null(x$ego_baseline)) "0 and 1" else as.integer(x$ego_baseline),
      " |  Additional adjustment at both endpoints =",
      if (length(x$adjust)) paste(x$adjust, collapse = ", ") else "none", "\n")
  cat(a$n_rows, "of", x$counts$eligible, "eligible ordered pairs  | ",
      a$n_pairs, "unordered pairs  | ", a$n_strata, "retained strata\n")
  cat("Standardized risks by alter baseline   1 =", fmt(a$risk_exposed),
      "  0 =", fmt(a$risk_unexposed), "\n")
  cat("Observed RR =", fmt(a$rr_obs), "  |  One-sided", paste0(100 * (1 - a$alpha), "%"),
      "lower limits   AS =", fmt(a$rr_lower_limit_tabord),
      "  IE =", fmt(a$rr_lower_limit_tabord_ie), "\n")
  if (a$variance_status != "ok" || a$variance_status_ie != "ok_under_mh") {
    cat("Variance status   AS =", a$variance_status, "  IE =", a$variance_status_ie, "\n")
  }
  if (!is.finite(a$tabord_df)) {
    cat("Finite-sample limits unavailable because median retained degree is zero.\n")
  }
  if (is.null(x$benchmark)) {
    cat("\nSupplied factors. Coverage requires valid prespecified bounds.\n")
  } else {
    cat("\nIllustrative benchmark (", x$source, ") using ", x$benchmark_name,
        " and second-wave outcomes.\n", sep = "")
  }
  scenarios <- x$scenarios
  if (is.null(x$benchmark)) scenarios$strength <- NULL
  if (all(scenarios$status == "ok")) scenarios$status <- NULL
  print(scenarios, digits = digits, row.names = FALSE)
  invisible(x)
}

#' @export
summary.contagion_sensitivity <- function(object, ...) {
  class(object) <- "summary.contagion_sensitivity"
  object
}

#' @export
print.summary.contagion_sensitivity <- function(x, ..., digits = 4) {
  print.contagion_sensitivity(x, digits = digits)
  a <- x$observed
  cat("\n", x$counts$vertices, " vertices, ", x$counts$edges, " ties, ",
      x$counts$egos, " eligible egos with ties.\n", sep = "")
  cat(a$n_actors, "actors in the eligible pairs,", a$n_actors_active,
      "in retained pairs. Degrees of freedom =", signif(a$tabord_df, digits), "\n")
  cat("AS uses actor sums. IE uses inclusion-exclusion and requires the additional\n",
      "condition on heterogeneity of pair means.\n", sep = "")
  cat("\nAdjustment strata (1 and 0 refer to the alter's baseline)\n")
  print(x$strata, digits = digits, row.names = FALSE)
  if (!is.null(x$benchmark)) {
    cat("\nBenchmark ratios by remaining stratum\n")
    print(x$benchmark, digits = digits, row.names = FALSE)
  }
  if ("forced_contact" %in% x$targets) {
    cat("\nForced contact assumes risks transport to eligible pairs without ties.\n")
  }
  if (!is.null(x$benchmark) || x$upper > 1) {
    cat("\nWhere the estimated bound and lower endpoints reach one\n")
    crossings <- x$crossings
    if (is.null(x$benchmark)) crossings$strength <- NULL
    print(crossings, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

#' Plot a contagion sensitivity analysis
#'
#' Draw the estimated lower bound and available one-sided lower endpoints
#' on a continuous grid. Dots show where each curve reaches one. For a
#' benchmarked fit the horizontal axis gives a percentage of the benchmark.
#' When space permits, the legend shows the percentage where each curve
#' reaches one. Exact values are available in `x$crossings`.
#' With supplied factors it gives the bias factor itself.
#'
#' @param x A fit from [contagion_sensitivity()].
#' @param target One target in `x$targets`. Defaults to the first requested.
#' @param ... Additional graphical arguments passed to [graphics::plot.default()].
#' @param main,xlab,ylab,ylim Optional title, axis labels and vertical range.
#' @return The plotted data frame, invisibly.
#' @examples
#' fit <- contagion_sensitivity(tarp_network(), "vote1", "vote2",
#'                               ego_baseline = 0, benchmark = "party")
#' plot(fit)
#' @export
plot.contagion_sensitivity <- function(x, target = x$targets[1L], ...,
                                       main = NULL, xlab = NULL, ylab = "Risk ratio",
                                       ylim = NULL) {
  if (!is.character(target) || length(target) != 1L || !target %in% x$targets) {
    stop("Choose one of the fitted targets (", paste(x$targets, collapse = ", "), ").",
         call. = FALSE)
  }
  calibrated <- !is.null(x$benchmark)
  if (calibrated) {
    strength <- seq(0, x$upper, length.out = 401)
    factor <- .benchmark_factor(x$benchmark, target, strength)
    if (any(!is.finite(factor))) {
      stop("Calibration unavailable for ", target, ". See $benchmark for support.",
           call. = FALSE)
    }
    horizontal <- 100 * strength
    if (is.null(xlab)) xlab <- paste0("Strength relative to ", x$benchmark_name, " (%)")
  } else {
    factor <- if (x$upper > 1) seq(1, x$upper, length.out = 401) else 1
    horizontal <- factor
    if (is.null(xlab)) xlab <- "Bias factor"
  }
  a <- x$observed
  curves <- data.frame(point_bound = a$rr_obs / factor,
                       as_lower = a$rr_lower_limit_tabord / factor,
                       ie_lower = a$rr_lower_limit_tabord_ie / factor)
  available <- is.finite(as.numeric(curves[1, ]))
  if (is.null(main)) {
    main <- if (target == "connected") "Connected pairs" else "Forced contact"
  }
  colours <- c("#135789", "#B04722", "#00745D")
  styles <- c("solid", "42", "13")
  labels <- c("Point bound", "AS lower", "IE lower")
  limits <- range(c(1, unlist(curves)), finite = TRUE)
  gap <- max(diff(limits), .05)
  if (is.null(ylim)) ylim <- limits + c(-.05, .19) * gap
  graphics::plot.default(horizontal, curves$point_bound, type = "n", xlab = xlab,
                         ylab = ylab, ylim = ylim, ...)
  graphics::title(main = main, line = 2.2)
  note <- if (calibrated) "Illustrative benchmark" else "Supplied factors"
  graphics::mtext(paste0(note, "  |  One-sided ", 100 * (1 - a$alpha),
                         "% lower endpoints"), side = 3, line = .7, cex = .87)
  graphics::abline(h = 1, col = "grey55", lty = 3)
  for (k in which(available)) {
    graphics::lines(horizontal, curves[[k]], col = colours[k], lty = styles[k],
                    lwd = 2.5, type = if (length(horizontal) == 1L) "p" else "l", pch = 16)
  }
  roots <- x$crossings[x$crossings$target == target, ]
  at <- if (calibrated) 100 * roots$strength else roots$bias_factor
  graphics::points(at, rep(1, length(at)), pch = 16, col = colours)
  # Place crossing percentages in the legend to keep the curves unobstructed.
  if (calibrated) {
    show <- is.finite(at)
    annotated <- labels
    annotated[show] <- sprintf("%s (%.1f%%)", labels[show], at[show])
    key <- graphics::legend("top", legend = annotated[available], lty = styles[available],
                            plot = FALSE, horiz = TRUE, cex = .85)
    if (key$rect$w < diff(graphics::par("usr")[1:2])) {
      labels <- annotated
    }
  }
  graphics::legend("top", legend = labels[available], col = colours[available],
                   lty = styles[available], lwd = 2.5, bty = "n", horiz = TRUE, cex = .85)
  invisible(data.frame(strength = if (calibrated) strength else NA_real_,
                       bias_factor = factor, curves))
}
