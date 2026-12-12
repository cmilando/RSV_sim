# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VALIDATION of a built K-group network
#
#   realized_counts(net)      contacts made per person and age group (N x K)
#   check_integrity(net)      stops if the bookkeeping is inconsistent
#   realized_C(net)           mean contacts of a g-person with group h
#   target_C(net)             mean TARGET contacts of a g-person with group h
#   degree_summary(net)       targets vs realized, per group
#   as_igraph(net)            the network as an igraph graph
#   clustering_summary(net)   transitivity, triangles, components, cliques
#   validate_network(net, C)  all of the above, printed
#   plot_network_K(net)       picture of the network, coloured by age group
#
# All functions take a network object built by build_people() (00_people.R)
# and filled by build_network() (01_sampler.R).
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({library(igraph); library(data.table)})

# realized contacts: N x K
# entry [i, h] = number of contacts person i has made with group h
realized_counts <- function(net) {
  # (matrix(..., byrow) rather than t(vapply()) so K = 1 also works)
  matrix(unlist(lapply(net$people, function(p) lengths(p$contacts))),
         ncol = net$K, byrow = TRUE)
}

# -----------------------------------------------------------------------------
# check_integrity(): stop with an error if anything is inconsistent
#   - nobody is their own contact
#   - no contact is listed twice
#   - every contact is filed under its own age group
#   - every contact is listed on BOTH people (i lists j and j lists i)
#   - open slots = targets - contacts made, and never negative
# returns TRUE invisibly if all checks pass
# -----------------------------------------------------------------------------
check_integrity <- function(net) {
  # vectorised version of the network_K/ check (same conditions):
  # one row per (person i, group h, contact j)
  js <- lapply(net$people, function(p) p$contacts)
  d <- rbindlist(lapply(seq_len(net$K), function(h) {
    # x[[i]] = person i's contacts in group h
    x <- lapply(js, `[[`, h)
    n <- lengths(x)
    if (sum(n) == 0) return(NULL)
    data.table(i = rep(seq_len(net$N), n), h = h, j = as.integer(unlist(x)))
  }))
  if (nrow(d)) {
    # (data.table: d[, .(i, h, j)] selects those columns; .() means list())
    stopifnot(
      all(d$i != d$j),                            # no self-loops
      !anyDuplicated(d[, .(i, h, j)]),            # no duplicate ties
      all(net$group[d$j] == d$h)                  # filed under the right group
    )
    # reciprocity: j lists i under i's group for every i -> j
    # (`back` is every row turned around; all of it must already be in d)
    back <- d[, .(i = j, h = net$group[i], j = i)]
    stopifnot(nrow(fsetdiff(back, d[, .(i, h, j)])) == 0)
  }
  R <- realized_counts(net)
  stopifnot(
    all(net$remaining == net$target - R),         # bookkeeping matches
    all(net$remaining >= 0)                       # nobody over target
  )
  invisible(TRUE)
}

# mean over people in g of contacts with h (K x K)
# (rowsum() adds up the rows of R per age group; dividing by the number of
#  people in each group gives the mean)
realized_C <- function(net) {
  R <- realized_counts(net)
  out <- rowsum(R, net$group, reorder = TRUE) /
    as.vector(table(factor(net$group, levels = seq_len(net$K))))
  dimnames(out) <- list(colnames(net$target), colnames(net$target))
  out
}

# the same for the targets: what the network was ASKED to make
target_C <- function(net) {
  out <- rowsum(net$target, net$group, reorder = TRUE) /
    as.vector(table(factor(net$group, levels = seq_len(net$K))))
  dimnames(out) <- list(colnames(net$target), colnames(net$target))
  out
}

# -----------------------------------------------------------------------------
# degree_summary(): one row per age group
#   mean_target / mean_realized  contacts per person asked for / made
#   frac_exact                   share of people with every slot filled
#   n                            people in the group
#   slots_filled                 contacts made / contacts asked for
# -----------------------------------------------------------------------------
degree_summary <- function(net) {
  R <- realized_counts(net)
  tg <- rowSums(net$target)
  rl <- rowSums(R)
  full <- apply(net$remaining == 0, 1, all)    # no open slot left at all
  d <- data.frame(
    group          = colnames(net$target)[net$group],
    target         = tg,
    realized       = rl,
    exact          = full
  )
  out <- aggregate(cbind(target, realized, exact) ~ group, data = d, FUN = mean)
  names(out) <- c("group", "mean_target", "mean_realized", "frac_exact")
  out$n <- as.vector(table(d$group)[out$group])
  out$slots_filled <- aggregate(realized ~ group, d, sum)$realized /
    aggregate(target ~ group, d, sum)$target
  # back in age order (aggregate() sorts the labels alphabetically)
  out[match(colnames(net$target), out$group), ]
}

# the network as an undirected igraph graph; every person is a vertex (also
# people with no contacts), with their age group as a vertex attribute
as_igraph <- function(net) {
  e <- get_edges_K(net)
  g <- graph_from_data_frame(e[, c("from", "to")], directed = FALSE,
                             vertices = data.frame(name = seq_len(net$N),
                                                   group = net$group))
  g
}

# -----------------------------------------------------------------------------
# clustering_summary(): how clustered the network is
#   global_transitivity  share of connected triples that are closed triangles
#   mean_local_cc        average, over people, of the share of their contacts
#                        who are also each other's contacts (0 for people
#                        with fewer than 2 contacts)
#   n_triangles, components, largest_clique (slow for big networks, so it
#   can be switched off with max_clique = FALSE)
# returns a list
# -----------------------------------------------------------------------------
clustering_summary <- function(net, max_clique = TRUE) {
  g <- as_igraph(net)
  loc <- transitivity(g, type = "local", isolates = "zero")
  comp <- components(g)
  per_group <- tapply(loc, net$group, mean)
  names(per_group) <- colnames(net$target)[as.integer(names(per_group))]
  list(
    n_edges            = ecount(g),
    global_transitivity = transitivity(g, type = "global"),
    mean_local_cc      = mean(loc),
    local_cc_by_group  = per_group,
    # count_triangles() counts each triangle once per corner, hence / 3
    n_triangles        = sum(count_triangles(g)) / 3,
    n_components       = comp$no,
    component_sizes    = sort(table(comp$csize), decreasing = FALSE),
    largest_component  = max(comp$csize),
    largest_clique     = if (max_clique) clique_num(g) else NA
  )
}

# -----------------------------------------------------------------------------
# validate_network(): run all the checks above and (optionally) print them
#   C      : the input contact matrix, printed for comparison (optional)
#   digits : rounding for printed matrices
# returns a list (target_C, realized_C, degrees, clustering[, input_C]),
# invisibly
# -----------------------------------------------------------------------------
validate_network <- function(net, C = NULL, digits = 2, print = TRUE) {
  check_integrity(net)
  out <- list(
    target_C   = target_C(net),
    realized_C = realized_C(net),
    degrees    = degree_summary(net),
    clustering = clustering_summary(net)
  )
  if (!is.null(C)) out$input_C <- C
  if (print) {
    cat("== integrity: OK\n")
    if (!is.null(C)) {
      cat("\n== input C (expected targets)\n")
      print(round(C, digits))
    }
    cat("\n== mean drawn targets per group\n")
    print(round(out$target_C, digits))
    cat("\n== realized contact matrix\n")
    print(round(out$realized_C, digits))
    cat("\n== realized / target (per block)\n")
    print(round(out$realized_C / out$target_C, digits))
    cat("\n== degrees per group\n")
    print(out$degrees, row.names = FALSE, digits = 3)
    cl <- out$clustering
    cat("\n== clustering\n")
    cat("edges:", cl$n_edges, " triangles:", cl$n_triangles,
        " global transitivity:", round(cl$global_transitivity, 3),
        " mean local CC:", round(cl$mean_local_cc, 3), "\n")
    cat("local CC by group:", paste(names(cl$local_cc_by_group),
                                     round(cl$local_cc_by_group, 3), sep = "=",
                                     collapse = "  "), "\n")
    cat("components:", cl$n_components, " largest:", cl$largest_component,
        " largest clique:", cl$largest_clique, "\n")
  }
  invisible(out)
}

# -----------------------------------------------------------------------------
# plot with vertices coloured by age group
#   edge_color = "grey"  : all edges grey
#                "group" : within-group edges in that group's colour,
#                          between-group edges light grey
#   labels     = TRUE    : print person ids on the vertices
#   drop_isolates        : leave out people with no contacts
# The layout is computed with its own seed (layout_seed), so the RNG stream
# used for building is not affected by plotting order.
# Extra arguments (...) are passed on to igraph's plot().
# returns the igraph graph, invisibly
# -----------------------------------------------------------------------------

# one colour per age group (a palette with more distinct colours above 8)
age_palette <- function(K) {
  if (K <= 8) hcl.colors(K, "Dark 3") else hcl.colors(K, "Spectral")
}

plot_network_K <- function(net, layout_seed = 123, vertex.size = 4,
                           edge_color = c("grey", "group"), labels = FALSE,
                           drop_isolates = FALSE, main = NULL,
                           legend_pos = "topleft", ...) {

  edge_color <- match.arg(edge_color)

  g <- as_igraph(net)

  if (drop_isolates) g <- delete_vertices(g, which(degree(g) == 0))

  pal <- age_palette(net$K)
  vg  <- V(g)$group

  if (edge_color == "group") {
    # ends_m[k, ] = the two vertices of edge k (positions in the graph)
    ends_m <- ends(g, E(g), names = FALSE)
    same <- vg[ends_m[, 1]] == vg[ends_m[, 2]]
    ecol <- ifelse(same, pal[vg[ends_m[, 1]]], "grey80")
    ewid <- ifelse(same, 1.8, 1)
  } else {
    ecol <- "grey40"
    ewid <- 1
  }

  # the layout is random: save the random number state, use layout_seed,
  # then restore the state, so plotting never changes later simulation runs
  old_seed <- if (exists(".Random.seed", envir = globalenv()))
    get(".Random.seed", envir = globalenv()) else NULL
  set.seed(layout_seed)
  lay <- layout_with_fr(g)
  if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())

  plot(g, layout = lay, vertex.size = vertex.size,
       vertex.label = if (labels) V(g)$name else NA, vertex.label.cex = 0.6,
       vertex.color = pal[vg], vertex.frame.color = "grey20",
       edge.color = ecol, edge.width = ewid, main = main, ...)

  # legend with the number of people in each age group
  n_g <- tabulate(net$group, nbins = net$K)
  legend(legend_pos, legend = paste0(colnames(net$target), " (", n_g, ")"),
         pt.bg = pal, pch = 21, pt.cex = 1.5, bty = "n", cex = 0.8,
         title = "age group (n)")
  invisible(g)
}
