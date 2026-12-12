# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SETTING LAYERS (functions only)
#
# One population (age group + single-year age per person) and one network
# layer per Epistorm-Mix setting (Household, School, Work, Other). Each layer
# is built with the network_K sampler from that setting's contact matrix,
# made reciprocal for the simulated group sizes, with its own rho_boost.
#
# No overlap: a pair of people is connected in at most one setting, as in
# the survey (each reported contact has one setting). Layers are built in
# order, and each layer excludes pairs already connected in earlier layers
# (net$exclude, used in fill_person()). Because of this the layers add up to
# the Total network, and Total = sum of the setting matrices.
#
#   setting_matrices()  Epistorm-Mix matrix per setting (+ Total)
#   make_population()   group sizes, groups, single-year ages
#   build_layers()      one network per setting, no overlap
#   layer_edges()       edge list with a setting column
#   layer_overlap()     number of pairs in more than one layer (should be 0)
#   union_igraph()      all layers as one igraph (edge attribute: setting)
#   clustering_of_graph() transitivity, triangles and mean degree of a graph
#   contacts_of()       who a person contacts, optionally by setting
#
# build_layers() is the version WITHOUT venues (08_run_layers.R). The final
# pipeline uses build_venue_layers() in 09_venues.R, which follows the same
# pattern (one network per setting, no overlap) and adds households, school
# levels, workplaces and spillover.
#
# Needs 00_people.R, 01_sampler.R, 06_epistorm.R.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# -----------------------------------------------------------------------------
# setting_matrices(): the Epistorm-Mix contact matrix for every setting and
# for Total, with the 02_EpistormMix.R estimator (epistorm_fct_matrix())
# ep: load_epistorm() output;  cut_fun / lev: the age groups
# returns a named list of K x K matrices: Household, School, Work, Other,
# Total (the four settings add up to Total)
# -----------------------------------------------------------------------------
setting_matrices <- function(ep, cut_fun, lev,
                             settings) {
  out <- lapply(c(settings, "Total"), function(L)
    to_matrix(epistorm_fct_matrix(ep$resp, ep$cont, cut_fun, L), lev))
  setNames(out, c(settings, "Total"))
}

# -----------------------------------------------------------------------------
# make_population(): a population of N people with Census age groups
# (exactly N_g people per group, in random order) and single-year ages
# caller sets the seed
# (the final pipeline builds the population from households instead:
#  households_population() in 09_venues.R)
# returns list(N, K, lev, props, N_g, group, age)
# -----------------------------------------------------------------------------
make_population <- function(N, census, lev) {
  K     <- length(lev)
  props <- cut_props(census, lev)
  N_g   <- group_counts(N, props)
  group <- sample(rep(seq_len(K), N_g))
  age   <- assign_ages(group, census, K)
  list(N = N, K = K, lev = lev, props = props, N_g = N_g,
       group = group, age = age)
}

# -----------------------------------------------------------------------------
# build_layers(): one network per setting on the same population
# pop:       make_population() output
# D_list:    setting_matrices() output (survey matrices per setting)
# rho_boost: named list (or vector), one entry per setting; each entry a
#            scalar or a K x K matrix
# order:     build order. Earlier layers get first pick of each pair, so put
#            the most clustered / most constrained setting first.
# targets:   "block" (draw_targets_blocks) or "person" (draw_targets)
# totals:    "poisson" or "expected" block totals (00_people.R)
# returns a named list of network objects, one per setting; each also
# carries its target matrix (C), setting name and the people's ages
# -----------------------------------------------------------------------------
build_layers <- function(pop, D_list, rho_boost, order, rho_baseline,
                         targets, totals, person_order, block_order,
                         freeze_nn, no_overlap = TRUE, verbose = FALSE) {

  # no defaults: every decision is passed in (00_config.R)
  targets <- match.arg(targets, c("block", "person"))

  totals  <- match.arg(totals, c("poisson", "expected"))

  stopifnot(all(order %in% names(D_list)), all(order %in% names(rho_boost)))

  # excl[[i]] = people already connected to i in an earlier layer
  excl   <- replicate(pop$N, integer(0), simplify = FALSE)
  layers <- list()

  for (L in order) {
    # this setting's target: the survey matrix made reciprocal for the
    # simulated group sizes (see symmetrize_C() in 00_people.R)
    C_L <- symmetrize_C(D_list[[L]], pop$N_g)
    target <- if (targets == "block") {
      draw_targets_blocks(pop$group, C_L, totals)
    } else {
      draw_targets(pop$group, C_L)
    }

    # a fresh network object for this setting, then fill it
    net <- build_people(pop$group, target, K = pop$K)
    if (no_overlap) net$exclude <- excl
    build_network(net, rho_baseline = rho_baseline,
                  rho_boost = rho_boost[[L]],
                  person_order = person_order, block_order = block_order,
                  freeze_nn = freeze_nn, verbose = verbose)
    # keep what the reports need; the exclusion list is no longer needed
    net$exclude <- NULL
    net$C       <- C_L
    net$setting <- L
    net$age     <- pop$age
    layers[[L]] <- net

    # add this layer's contacts to everyone's exclusion list, so later
    # layers cannot connect the same pair again
    if (no_overlap) {
      for (p in net$people) {
        js <- unlist(p$contacts)
        if (length(js)) excl[[p$id]] <- c(excl[[p$id]], js)
      }
    }
    if (verbose) cat("built layer", L, "\n")
  }
  layers
}

# all layers' contacts in one table: from, to, g_from, g_to, setting
# (each contact once, from < to)
layer_edges <- function(layers) {
  rbindlist(lapply(names(layers), function(L) {
    e <- as.data.table(get_edges_K(layers[[L]]))
    e[, setting := L]
    e
  }))
}

# number of pairs connected in more than one setting (must be 0)
layer_overlap <- function(layers) {
  e <- layer_edges(layers)
  sum(duplicated(e[, .(from, to)]))
}

# all layers as one undirected igraph graph: every person is a vertex (with
# their age group), every contact an edge with its setting as an attribute
union_igraph <- function(layers) {
  e <- layer_edges(layers)
  N <- layers[[1]]$N
  graph_from_data_frame(e[, .(from, to, setting)], directed = FALSE,
                        vertices = data.frame(name = seq_len(N),
                                              group = layers[[1]]$group))
}

# a few clustering measures of any igraph graph (see clustering_summary() in
# 02_validate.R for what they mean); returns a named numeric vector
clustering_of_graph <- function(g) {
  c(transitivity = transitivity(g, type = "global"),
    mean_local_cc = mean(transitivity(g, type = "local", isolates = "zero")),
    triangles = sum(count_triangles(g)) / 3,
    mean_degree = mean(degree(g)))
}

# -----------------------------------------------------------------------------
# who does a person contact?
#   contacts: the contact table (from, to, setting), e.g. layer_edges(layers)
#             or the `contacts` saved by vignette_100k.Rmd
#   id:       one or more person ids
#   setting:  NULL (all settings) or e.g. "Other", c("School", "Work")
#   people:   optional people table (with an `id` column); if given, the
#             contact's attributes (age, household, ...) are joined on
# returns one row per (person, contact): id, contact_id, setting, [attributes]
# Each contact is stored once (from < to), so both columns are searched.
# Example:
#   pop <- readRDS("network_K_cpp/output/population_99948.rds")
#   contacts_of(1, pop$contacts, setting = "Other", people = pop$people)
# -----------------------------------------------------------------------------
contacts_of <- function(id, contacts, setting = NULL, people = NULL) {
  ct <- as.data.table(contacts)
  # copy the arguments: inside ct[...] `setting` and `id` would mean columns
  want_set <- setting
  want_id  <- id
  sel <- if (is.null(want_set)) ct else ct[ct[["setting"]] %in% want_set]
  # the person can be on either side of a contact: take both, with the
  # person always in `id` and the other person in `contact_id`
  out <- rbind(
    sel[from %in% want_id, .(id = from, contact_id = to,   setting)],
    sel[to   %in% want_id, .(id = to,   contact_id = from, setting)]
  )
  setorder(out, id, setting, contact_id)
  if (!is.null(people)) {
    # join the CONTACT's attributes (rename id so it matches contact_id)
    pp <- as.data.table(people)
    setnames(pp, "id", "contact_id")
    out <- pp[out, on = "contact_id"]
    setcolorder(out, c("id", "contact_id", "setting"))
  }
  out[]
}
