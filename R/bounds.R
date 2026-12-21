.has_common_support <- function(num, den) {
  if (
    length(num) != length(den) ||
      !length(num) ||
      any(!is.finite(num)) ||
      any(!is.finite(den)) ||
      any(num < 0) ||
      any(den < 0)
  ) {
    return(FALSE)
  }
  if (
    !is.null(names(num)) &&
      !is.null(names(den)) &&
      !identical(names(num), names(den))
  ) {
    return(FALSE)
  }

  support_num <- num > 0
  support_den <- den > 0
  any(support_num) && all(support_num == support_den)
}

.max_distribution_ratio <- function(num, den) {
  if (!.has_common_support(num, den)) {
    return(NA_real_)
  }
  support <- num > 0
  max(max(num[support] / den[support]), 1)
}

.cde_risk_variation <- function(x, support = rep(TRUE, length(x))) {
  if (
    length(x) != length(support) ||
      !length(x) ||
      any(is.na(support)) ||
      !any(support)
  ) {
    return(NA_real_)
  }
  retained <- x[support]
  if (any(!is.finite(retained)) || any(retained <= 0)) {
    return(NA_real_)
  }
  max(retained) / min(retained)
}
