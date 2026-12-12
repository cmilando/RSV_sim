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
#
# What the sampler does (details in sampler.cpp): every person has open slots
# toward each age group (net$remaining). People are visited in turn; each
# one's slots are filled with candidates from the right age group who still
# have room toward the person's own group, preferring friends of friends
# (weight rho_baseline + rho_boost * shared contacts). From each person
# filled, the sampler moves on depth first through their new contacts.
#
#   as_boost_matrix()  scalar or K x K rho_boost -> K x K matrix
#   build_network()    fill a network object's open slots (C++)
#   get_edges_K()      the network as an edge list (one row per contact)
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# compile sampler.cpp and make build_network_cpp() available (the first call
# in a session takes a few seconds; later calls reuse the compiled code)
Rcpp::sourceCpp("network_K_cpp/sampler.cpp")

# rho_boost may be a scalar or a K x K matrix (row = my group, col = block h)
# e.g. a matrix lets school-age pairs cluster more strongly than adult pairs
# returns a K x K matrix
as_boost_matrix <- function(rho_boost, K) {
  if (length(rho_boost) == 1) return(matrix(rho_boost, K, K))
  stopifnot(is.matrix(rho_boost), all(dim(rho_boost) == K))
  rho_boost
}

# -----------------------------------------------------------------------------
# build the whole network (same arguments as network_K/01_sampler.R)
#   net          : network object from build_people() (00_people.R); it is
#                  changed in place (contacts and remaining are filled)
#   rho_baseline : base weight of every candidate
#   rho_boost    : extra weight per shared contact (scalar or K x K)
#   person_order = "random" : outer loop in random order
#                  "id"     : 1..N (as in 06_runIt.R)
#   block_order  = "random" / "fixed"  (order of target groups per person)
#   freeze_nn    : count shared contacts once per person (TRUE) or again
#                  for every target group (FALSE)
#   net$exclude  : optional list of ids per person (other setting layers)
#   net$venue    : optional venue id per person (NA = none)
# returns net, invisibly
#
# Calling it again on the same net fills only slots that are still open; this
# is how the spillover pass works (09_venues.R): first with net$venue set,
# then again with net$venue removed.
# -----------------------------------------------------------------------------
build_network <- function(net, rho_baseline, rho_boost, person_order,
                          block_order, freeze_nn, verbose = FALSE) {
  # no defaults: the values come from 00_config.R (cfg$rho_baseline,
  # cfg$rho_boost[[setting]], cfg$person_order, cfg$block_order,
  # cfg$freeze_nn) through the calling function
  person_order <- match.arg(person_order, c("random", "id"))
  block_order  <- match.arg(block_order, c("random", "fixed"))
  rho <- as_boost_matrix(rho_boost, net$K)
  storage.mode(rho) <- "double"

  # the person order is drawn here in R, before the C++ call, exactly as the
  # R version does; this keeps the random number stream the same
  ids <- if (person_order == "random") sample.int(net$N) else seq_len(net$N)

  rem <- net$remaining
  storage.mode(rem) <- "integer"
  # contacts as they are (C++ converts numeric ids to integer)
  contacts <- lapply(net$people, function(p) p$contacts)

  venue <- if (is.null(net$venue)) NULL else as.integer(net$venue)
  exclude <- if (is.null(net$exclude)) NULL else
    lapply(net$exclude, as.integer)

  # the C++ sampler returns the new contacts and open slots; it does not
  # touch the R objects itself
  res <- build_network_cpp(as.integer(ids), as.integer(net$group), rem,
                           contacts, rho_baseline, rho,
                           block_order == "random", freeze_nn,
                           venue, exclude)

  # write back through each person's environment (no copy of the list;
  # `net$people[[i]]$contacts <- x` would copy the whole list every time)
  # `people` and `net$people` hold the SAME environments, so setting
  # p$contacts below changes the person inside net as well. Assigning
  # through net$people[[i]] instead makes R copy the list of N people for
  # each person, which is slow for large N (about 15 s at N = 20,000).
  people <- net$people
  for (i in seq_len(net$N)) {
    p <- people[[i]]
    p$contacts <- res$contacts[[i]]
  }
  # [] keeps the matrix's dimensions and column names
  net$remaining[] <- res$remaining
  if (verbose) cat("built network for", net$N, "people\n")
  invisible(net)
}

# -----------------------------------------------------------------------------
# undirected edge list (i < j) with groups
# (vectorised; same result as network_K/01_sampler.R)
# Each contact is stored on both people, so only the copy with from < to is
# kept. Returns a data.frame: from, to (person ids), g_from, g_to (their age
# groups), sorted by from, then to.
# -----------------------------------------------------------------------------
get_edges_K <- function(net) {
  # all contacts of each person (all groups), and the person's own id
  js   <- lapply(net$people, function(p) unlist(p$contacts))
  ids  <- vapply(net$people, function(p) as.integer(p$id), integer(1))
  # one row per (person, contact) pair
  from <- rep(ids, lengths(js))
  to   <- unlist(js)
  if (is.null(to)) to <- integer(0)            # a network with no contacts
  keep <- to > from                            # each contact once
  e <- data.frame(from = from[keep], to = to[keep])
  e <- e[order(e$from, e$to), , drop = FALSE]
  rownames(e) <- NULL
  e$g_from <- net$group[e$from]
  e$g_to   <- net$group[e$to]
  e
}
