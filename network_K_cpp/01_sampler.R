# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# K-GROUP CLUSTERED CONTACT SAMPLER: R wrapper around sampler.cpp
#
# Drop-in replacement for network_K/01_sampler.R. build_network() keeps the
# same arguments and the same `net` object (people environments, remaining,
# venue / exclude filters); the person loop, fill_person() and the depth-first
# set_contacts() run in C++ (build_network_cpp in sampler.cpp).
#
# The C++ code uses R's random number stream exactly as the R version does
# (same draws, same order), so for a given seed the two build identical
# networks. 13_test_cpp_vs_r.R checks this.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

Rcpp::sourceCpp("network_K_cpp/sampler.cpp")

# rho_boost may be a scalar or a K x K matrix (row = my group, col = block h)
as_boost_matrix <- function(rho_boost, K) {
  if (length(rho_boost) == 1) return(matrix(rho_boost, K, K))
  stopifnot(is.matrix(rho_boost), all(dim(rho_boost) == K))
  rho_boost
}

# -----------------------------------------------------------------------------
# build the whole network (same arguments as network_K/01_sampler.R)
#   person_order = "random" : outer loop in random order
#                  "id"     : 1..N (as in 06_runIt.R)
#   block_order  = "random" / "fixed"
#   net$exclude  : optional list of ids per person (other setting layers)
#   net$venue    : optional venue id per person (NA = none)
# -----------------------------------------------------------------------------
build_network <- function(net, rho_baseline = 1, rho_boost = 0,
                          person_order = c("random", "id"),
                          block_order = c("random", "fixed"),
                          freeze_nn = TRUE, verbose = FALSE) {
  person_order <- match.arg(person_order)
  block_order  <- match.arg(block_order)
  rho <- as_boost_matrix(rho_boost, net$K)
  storage.mode(rho) <- "double"

  ids <- if (person_order == "random") sample.int(net$N) else seq_len(net$N)

  rem <- net$remaining
  storage.mode(rem) <- "integer"
  # contacts as they are (C++ converts numeric ids to integer)
  contacts <- lapply(net$people, function(p) p$contacts)

  venue <- if (is.null(net$venue)) NULL else as.integer(net$venue)
  exclude <- if (is.null(net$exclude)) NULL else
    lapply(net$exclude, as.integer)

  res <- build_network_cpp(as.integer(ids), as.integer(net$group), rem,
                           contacts, rho_baseline, rho,
                           block_order == "random", freeze_nn,
                           venue, exclude)

  # write back through each person's environment (no copy of the list;
  # `net$people[[i]]$contacts <- x` would copy the whole list every time)
  people <- net$people
  for (i in seq_len(net$N)) {
    p <- people[[i]]
    p$contacts <- res$contacts[[i]]
  }
  net$remaining[] <- res$remaining
  if (verbose) cat("built network for", net$N, "people\n")
  invisible(net)
}

# undirected edge list (i < j) with groups
# (vectorised; same result as network_K/01_sampler.R)
get_edges_K <- function(net) {
  js   <- lapply(net$people, function(p) unlist(p$contacts))
  ids  <- vapply(net$people, function(p) as.integer(p$id), integer(1))
  from <- rep(ids, lengths(js))
  to   <- unlist(js)
  if (is.null(to)) to <- integer(0)
  keep <- to > from
  e <- data.frame(from = from[keep], to = to[keep])
  e <- e[order(e$from, e$to), , drop = FALSE]
  rownames(e) <- NULL
  e$g_from <- net$group[e$from]
  e$g_to   <- net$group[e$to]
  e
}
