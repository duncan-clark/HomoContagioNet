#' Exploratory adjustment for two-dimensional network positions
#'
#' Estimate positions from all unordered pairs in a fixed network. Compare
#' standardised outcome risks with and without both actors' positions in
#' a dyadic logistic regression. This is the model comparison in Section 8.4.
#'
#' @inheritParams contagion_sensitivity
#' @param adjust Names of discrete measured attributes of both endpoints.
#'   By default only the ego baseline defines the strata.
#' @param seed Integer seed for the two perturbed starts on a new network.
#'   The example [tarp_network()] includes the study's initial perturbations
#'   as a network attribute. Supplying a seed explicitly replaces them.
#'
#' @details The network logit is an intercept minus the Euclidean distance
#' smoothed by adding 0.01 to its square. The objective subtracts 0.125
#' times the sum of squared coordinates from the log likelihood. Three
#' starts use the degree-normalised adjacency matrix. The fit with the
#' smallest penalised loss is used. All vertices, including isolates,
#' enter this step. Memory grows quadratically with the vertex count.
#'
#' The outcome regression includes one intercept and one exposure slope
#' per retained stratum. Both risks average over the same ordered pairs.
#' The actor-sum standard error conditions on the fitted positions.
#' The lower limit is exploratory and does not account for uncertainty
#' about the network model or its fitted positions.
#'
#' @return A list with \code{estimates} (risk under each alter state, risk
#'   ratio, log-scale standard error and one-sided lower limit),
#'   \code{positions} in vertex order, \code{starts} with convergence
#'   diagnostics, \code{intercept}, \code{df} and \code{n_rows}.
#' @examples
#' \dontrun{
#' fit <- latent_position_adjustment(tarp_network(), "vote1", "vote2",
#'                                   ego_baseline = 0, adjust = "party")
#' fit$estimates
#' }
#' @seealso [contagion_sensitivity()]
#' @export
latent_position_adjustment <- function(g, baseline, outcome, ego_baseline = NULL,
                                       adjust = NULL, alpha = .05, seed = 314159L) {
  .check_attributes(baseline, outcome, ego_baseline, adjust)
  design <- .network_panel(g, baseline, outcome, ego_baseline, adjust, NULL)
  panel <- design$panel
  ref <- estimate_connected_rr_dyadic(panel, stratum_col = "stratum", alpha = alpha)
  panel <- panel[design$strata$status[panel$stratum] == "retained", ]
  tab <- design$strata[design$strata$status == "retained", ]
  if (any(tab$risk_0 %in% c(0, 1) | tab$risk_1 %in% c(0, 1))) {
    stop("Each retained stratum needs both outcomes in each arm for logistic fitting.")
  }
  if (!is.finite(ref$tabord_df)) stop("The retained network has no usable t correction.")
  n <- design$vertices
  if (n < 4L || design$edges == choose(n, 2L)) {
    stop("Use a non-complete network with at least four vertices.")
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != floor(seed) || abs(seed) > .Machine$integer.max) {
    stop("seed must be a single integer.")
  }
  offsets <- if (missing(seed)) network::get.network.attribute(g, "latent_offsets")
  if (is.null(offsets)) {
    offsets <- withr::with_seed(seed, cbind(
      matrix(stats::rnorm(2L * n, sd = .25), n, 2L),
      matrix(stats::rnorm(2L * n, sd = .60), n, 2L)
    ))
  }
  if (!is.matrix(offsets) || !is.numeric(offsets) || nrow(offsets) != n ||
      ncol(offsets) != 4L || any(!is.finite(offsets))) {
    stop("Invalid latent_offsets attribute. Supply a seed to regenerate the starts.")
  }

  adjacency <- matrix(0, n, n)
  adjacency[.network_edges(g)[, 1:2, drop = FALSE]] <- 1
  geometry <- .fit_positions(adjacency + t(adjacency), offsets)
  measured <- .position_regression(panel, matrix(numeric(), n, 0L), ref$tabord_df, alpha)
  adjusted <- .position_regression(panel, geometry$positions, ref$tabord_df, alpha)
  estimates <- data.frame(model = c("measured", "latent positions"),
                          rbind(measured, adjusted), row.names = NULL)
  list(estimates = estimates, positions = geometry$positions,
       starts = geometry$starts, intercept = geometry$intercept,
       df = ref$tabord_df, n_rows = nrow(panel))
}

# Each unordered pair contributes once, in the order returned by dist().
# Cache a single evaluation for optim's separate loss and gradient calls.
.position_objective <- function(adjacency) {
  n <- nrow(adjacency)
  lower <- which(lower.tri(adjacency), arr.ind = TRUE)
  left <- lower[, 1L] + n * (lower[, 2L] - 1L)
  right <- lower[, 2L] + n * (lower[, 1L] - 1L)
  ties <- adjacency[left]
  previous <- value <- NULL
  function(x) {
    if (identical(x, previous)) return(value)
    z <- matrix(x[-1L], n, 2L)
    distance <- sqrt(as.numeric(stats::dist(z))^2 + .01)
    eta <- x[1L] - distance
    loss <- sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - ties * eta) + .125 * sum(z^2)
    residual <- stats::plogis(eta) - ties
    # Off-diagonal entries weight the neighbours' coordinates in the
    # derivative. The diagonal includes the quadratic penalty derivative.
    w <- matrix(0, n, n)
    w[left] <- w[right] <- residual / distance
    diag(w) <- .25 - rowSums(w)
    previous <<- x
    value <<- list(loss = loss, gradient = c(sum(residual), w %*% z))
    value
  }
}

.fit_positions <- function(adjacency, offsets) {
  n <- nrow(adjacency)
  scale <- sqrt(pmax(rowSums(adjacency), 1))
  normalised <- adjacency / outer(scale, scale)
  z <- eigen(normalised, symmetric = TRUE)$vectors[, 3:2]
  # Fix the orientation before jittering. Eigenvector signs vary by LAPACK.
  for (k in 1:2) {
    pivot <- which.max(abs(z[, k]))
    z[, k] <- z[, k] * sign(z[pivot, k]) * c(-1, 1)[k]
  }
  z <- round(z * sqrt(n / 2) * 1.5, 10)
  intercept <- stats::qlogis(mean(adjacency[lower.tri(adjacency)])) + mean(stats::dist(z))
  evaluate <- .position_objective(adjacency)
  fit_one <- function(start) {
    stats::optim(c(intercept, start), function(x) evaluate(x)$loss,
                 function(x) evaluate(x)$gradient, method = "L-BFGS-B",
                 control = list(maxit = 3000L, lmm = 10L, factr = 10, pgtol = 1e-7))
  }
  runs <- lapply(list(z, z + offsets[, 1:2], z + offsets[, 3:4]), fit_one)
  starts <- data.frame(start = 1:3, loss = vapply(runs, "[[", numeric(1), "value"),
                       convergence = vapply(runs, "[[", integer(1), "convergence"))
  best <- which.min(starts$loss)
  if (!length(best) || starts$convergence[best] != 0L) {
    stop("The best latent-position fit did not converge.")
  }
  starts$selected <- starts$start == best
  par <- runs[[best]]$par
  list(positions = matrix(par[-1L], n, 2L), starts = starts, intercept = par[1L])
}

# Appendix G.2. Standardise both arms, then project each score onto the
# derivative of the log risk ratio through the observed information.
.position_regression <- function(panel, positions, df, alpha) {
  i <- panel$i
  j <- panel$j
  groups <- match(panel$stratum, unique(panel$stratum))
  cells <- diag(max(groups))[groups, , drop = FALSE]
  controls <- cbind(positions[i, , drop = FALSE], positions[j, , drop = FALSE])
  x <- cbind(cells, cells * panel$Yj_prev, controls)
  fit <- stats::glm.fit(x, panel$Yi_t, family = stats::binomial(),
                        control = stats::glm.control(epsilon = 1e-12, maxit = 100L))
  if (fit$rank != ncol(x) || !fit$converged || fit$boundary ||
      any(fit$fitted.values <= 1e-12 | fit$fitted.values >= 1 - 1e-12)) {
    stop("The outcome regression is singular, separated or did not converge.")
  }
  arm <- function(y) {
    design <- cbind(cells, cells * y, controls)
    p <- stats::plogis(drop(design %*% fit$coefficients))
    list(risk = mean(p), gradient = colSums(design * (p * (1 - p))) / sum(p))
  }
  one <- arm(1)
  zero <- arm(0)
  rr <- one$risk / zero$risk
  p <- fit$fitted.values
  information <- crossprod(x, x * (p * (1 - p)))
  direction <- solve(information, one$gradient - zero$gradient)
  score <- drop(x %*% direction) * (panel$Yi_t - p)
  # Both orientations enter the same two actors' totals before squaring.
  totals <- rowsum(c(score, score), c(i, j), reorder = FALSE)
  se <- sqrt(sum(totals^2))
  data.frame(risk_1 = one$risk, risk_0 = zero$risk, rr = rr, se_log_rr = se,
             lower_limit = cde_lower_confidence_limit(rr, se, alpha = alpha, df = df))
}
