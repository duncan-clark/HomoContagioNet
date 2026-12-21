#' House votes and the TARP collaboration network
#'
#' A fixed, undirected network with 433 legislators and 5,778 ties from the
#' primary cosponsorship definition. Vertex attributes `vote1` and `vote2` code
#' Yea as 1 and Nay as 0 in House roll calls 674 and 681 of 2008. The discrete
#' attribute `party` is D or R. Vertex numbers index the frozen roster.
#'
#' @details Each tie links a sponsor and a cosponsor of a non-commemorative
#' House bill with fewer than ten active cosponsors by September 29, 2008.
#' The network attribute 'latent_offsets' stores the two sets of starting
#' perturbations for [latent_position_adjustment()]. No fitted positions or
#' outcomes enter these perturbations.
#' @source [House roll call 674](https://clerk.house.gov/evs/2008/roll674.xml),
#' [House roll call 681](https://clerk.house.gov/evs/2008/roll681.xml),
#' [Congress bill records](https://github.com/unitedstates/congress-data) and
#' [legislator identifiers](https://github.com/unitedstates/congress-legislators).
#' @return A [network::network] object, including one isolate.
#' @examples
#' g <- tarp_network()
#' network::network.size(g)
#' table(network::get.vertex.attribute(g, "party"))
#' @seealso [contagion_sensitivity()]
#' @export
tarp_network <- function() {
  read_table <- function(file) {
    path <- system.file("extdata", file, package = "HomoContagioNet", mustWork = TRUE)
    utils::read.csv(path, stringsAsFactors = FALSE)
  }
  vertices <- read_table("tarp_vertices.csv")
  edges <- read_table("tarp_edges.csv")
  g <- network::network.initialize(nrow(vertices), directed = FALSE)
  network::add.edges(g, edges$i, edges$j)
  for (name in names(vertices)) {
    network::set.vertex.attribute(g, name, vertices[[name]])
  }
  # These are perturbations of the spectral starts, before any optimisation.
  offsets <- as.matrix(read_table("tarp_offsets.csv"))
  network::set.network.attribute(g, "latent_offsets", offsets)
  g
}

.network_edges <- function(g) {
  if (!network::is.network(g)) {
    stop("g must be a network object from the network package.", call. = FALSE)
  }
  if (network::is.directed(g) || network::is.bipartite(g) ||
      network::is.hyper(g) || network::is.multiplex(g) || network::has.loops(g)) {
    stop("Use a simple undirected, one-mode network without loops or multiple edges.",
         call. = FALSE)
  }
  if (network::network.naedgecount(g) > 0) {
    stop("Resolve missing ties before analysis.", call. = FALSE)
  }
  edges <- network::as.edgelist(g)
  if (!nrow(edges)) stop("The network has no ties.", call. = FALSE)
  if (any(edges[, 1] == edges[, 2]) || anyDuplicated(edges, MARGIN = 1)) {
    stop("The network contains loops or repeated ties.", call. = FALSE)
  }
  edges
}

.vertex_values <- function(g, name, binary = FALSE) {
  if (!name %in% network::list.vertex.attributes(g)) {
    stop("Vertex attribute '", name, "' was not found.", call. = FALSE)
  }
  values <- network::get.vertex.attribute(g, name, unlist = FALSE)
  scalar <- function(x) {
    length(x) == 1L && is.null(dim(x)) &&
      (is.character(x) || is.factor(x) || is.numeric(x) || is.logical(x))
  }
  if (!all(vapply(values, scalar, logical(1)))) {
    stop("Vertex attribute '", name, "' must have one value per vertex.", call. = FALSE)
  }
  x <- unlist(values, use.names = FALSE)
  if (binary) {
    .require_binary(x, name)
    return(as.integer(x))
  }
  if (anyNA(x) || any(!nzchar(trimws(as.character(x)))) ||
      (is.numeric(x) && any(!is.finite(x)))) {
    stop("Vertex attribute '", name, "' has missing or invalid values.", call. = FALSE)
  }
  if ((is.numeric(x) && any(x != floor(x))) || !anyDuplicated(x)) {
    stop("Use discrete categories for '", name,
         "'. Group continuous values or identifiers before adjustment.", call. = FALSE)
  }
  as.character(x)
}

# Integer codes keep e.g. ("a_b", "c") distinct from ("a", "b_c") without
# constructing a Cartesian product of all attribute levels.
.group_id <- function(...) {
  keys <- do.call(paste, lapply(list(...), function(x) match(x, unique(x))))
  match(keys, unique(keys))
}

# In a given group each eligible ego has every alter in the requested category
# as a possible partner, except itself. Count from vertices, including isolates.
.possible_pairs <- function(i, j, ego, alter) {
  as.double(tabulate(ego)[ego[i]]) *
    (tabulate(alter)[alter[j]] - (alter[i] == alter[j]))
}

.arm_counts <- function(group, exposure, outcome) {
  count <- function(keep) tabulate(group[keep], nbins = max(group))
  data.frame(n_1 = count(exposure == 1), n_0 = count(exposure == 0),
             events_1 = count(exposure == 1 & outcome == 1),
             events_0 = count(exposure == 0 & outcome == 1))
}

.network_panel <- function(g, baseline, outcome, ego_baseline, adjust, benchmark) {
  edges <- .network_edges(g)
  y <- .vertex_values(g, baseline, binary = TRUE)
  z <- .vertex_values(g, outcome, binary = TRUE)
  x <- stats::setNames(lapply(adjust, function(name) .vertex_values(g, name)), adjust)

  i <- c(edges[, 1], edges[, 2])
  j <- c(edges[, 2], edges[, 1])
  if (!is.null(ego_baseline)) {
    keep <- y[i] == ego_baseline
    i <- i[keep]
    j <- j[keep]
  }
  if (!length(i)) stop("No connected egos meet ego_baseline.", call. = FALSE)

  # The ego's own baseline always defines a stratum, even when unrestricted.
  # Only the benchmark is set aside for the calibration step.
  other <- setdiff(adjust, benchmark)
  alter <- if (length(other)) do.call(.group_id, unname(x[other])) else rep(1L, length(y))
  ego <- .group_id(y, alter)
  full_alter <- if (is.null(benchmark)) alter else .group_id(alter, x[[benchmark]])
  full_ego <- .group_id(y, full_alter)
  group <- .group_id(full_ego[i], full_alter[j])
  panel <- data.frame(i = i, j = j, Yi_t = z[i], Yj_prev = y[j], Aij = 1L,
                      stratum = group)
  counts <- .arm_counts(group, y[j], z[i])
  first <- !duplicated(group)
  i <- i[first]
  j <- j[first]
  labels <- data.frame(ego_baseline = y[i])
  for (name in adjust) {
    labels[[paste0("ego.", name)]] <- x[[name]][i]
    labels[[paste0("alter.", name)]] <- x[[name]][j]
  }

  retained <- counts$n_1 > 0 & counts$n_0 > 0
  if (!any(retained)) {
    stop("No adjustment stratum contains both exposure arms. Check the ego restriction and adjustment categories.",
         call. = FALSE)
  }
  n <- counts$n_1 + counts$n_0
  strata <- data.frame(labels, counts,
    risk_1 = ifelse(counts$n_1 > 0, counts$events_1 / counts$n_1, NA_real_),
    risk_0 = ifelse(counts$n_0 > 0, counts$events_0 / counts$n_0, NA_real_),
    weight = ifelse(retained, n / sum(n[retained]), 0),
    status = ifelse(retained, "retained", ifelse(counts$n_1 == 0, "missing_1", "missing_0")),
    check.names = FALSE
  )
  if (any(!retained)) {
    warning(sum(n[!retained]), " ordered pairs excluded from ", sum(!retained),
            " strata missing an exposure arm. See $strata.", call. = FALSE)
  }

  ratios <- NULL
  if (!is.null(benchmark)) {
    calibration <- .group_id(ego[i], alter[j])
    full <- .possible_pairs(i, j, full_ego, full_alter)
    total <- .possible_pairs(i, j, ego, alter)
    by_group <- split(seq_along(i), calibration)
    # Keep partially supported groups visible, even if one of their pair
    # types is excluded from the observed estimate.
    by_group <- Filter(function(k) any(retained[k]), by_group)
    vars <- setdiff(names(labels), paste0(c("ego.", "alter."), benchmark))
    ratios <- do.call(rbind, lapply(by_group, function(k) {
      row <- k[1L]
      values <- .benchmark_ratios(counts[k, ], x[[benchmark]][i[k]],
                                  full[k], total[row])
      cbind(labels[row, vars, drop = FALSE], values)
    }))
    rownames(ratios) <- NULL
  }
  list(panel = panel, strata = strata, ratios = ratios,
       vertices = length(y), edges = nrow(edges),
       egos = length(unique(panel$i)), eligible = nrow(panel))
}

.one_name <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)

.check_attributes <- function(baseline, outcome, ego_baseline, adjust) {
  if (!.one_name(baseline) || !.one_name(outcome) || baseline == outcome) {
    stop("baseline and outcome must name distinct vertex attributes.", call. = FALSE)
  }
  if (!is.null(ego_baseline)) {
    .require_binary(ego_baseline, "ego_baseline")
    if (length(ego_baseline) != 1L) stop("Choose one ego_baseline or NULL.", call. = FALSE)
  }
  if (!is.null(adjust) && (!is.character(adjust) || anyNA(adjust) ||
      any(!nzchar(adjust)) || anyDuplicated(adjust) ||
      any(adjust %in% c(baseline, outcome)))) {
    stop("adjust must name distinct covariates separate from both outcomes.", call. = FALSE)
  }
}
