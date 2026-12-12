# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# LAYER VALIDATION AND PLOTS (functions only)
#
# Shared by 08_run_layers.R (layers without venues) and 11_run_venues.R
# (households + school/work venues).
#
#   layer_matrices()   survey (D), target (C, reciprocal) and simulated (S)
#                      matrices per setting and for Total. S comes from the
#                      02_EpistormMix.R method applied to the simulated people.
#   layer_table()      validation table: simulated vs target per setting
#   layer_long()       long table of all matrices (for csv and plots)
#   layer_plots()      heatmaps, differences, per-cell scatter, row sums
#   plot_layers_network() one picture of all settings, edges coloured by
#                      setting
#   spillover_summary() share of contacts made between different venues
#
# The three kinds of matrix (each K x K, rows = respondent age group,
# columns = contact age group, entry = mean contacts per person):
#   D  survey     the Epistorm-Mix estimate (02_EpistormMix.R method)
#   C  target     D made reciprocal for the population's group sizes; this is
#                 what the network is built to reproduce
#   S  simulated  the same survey estimator applied to the simulated people,
#                 each treated as a respondent (weight 1) who reports all of
#                 their contacts
# VALIDATION compares S with C. C - D (the reciprocity adjustment) is shown
# for context only: it comes from the survey and no network can remove it.
#
# Needs 00_people.R, 01_sampler.R, 02_validate.R, 06_epistorm.R, 07_layers.R.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# -----------------------------------------------------------------------------
# layer_matrices(): survey, target and simulated matrices for every setting
#
# layers:  named list of nets (build_layers() / build_venue_layers())
# D_list:  survey matrices per setting and Total (setting_matrices())
# age:     single-year age per person (needed to group the contacts' ages)
# N_g:     people per age group in the population
# cut_fun, lev: the age grouping used for the survey matrices
# returns  list(D = survey, C = target, S = simulated), each a named list
#          of K x K matrices: one per setting plus Total
# -----------------------------------------------------------------------------
layer_matrices <- function(layers, D_list, age, N_g, cut_fun, lev) {
  settings <- names(layers)
  # every simulated person as a survey respondent: one row per person and
  # one row per contact, with the layer name as the contact setting
  sv <- net_to_survey(layers, age)

  # targets: each layer stores its own; Total is their sum, which must
  # equal the reciprocal Total matrix (the settings add up to Total)
  C_list <- lapply(layers, function(net) net$C)
  C_list$Total <- Reduce(`+`, C_list)
  stopifnot(isTRUE(all.equal(C_list$Total,
                             symmetrize_C(D_list$Total, N_g))))

  # simulated: the survey estimator on the simulated respondents, per
  # setting and for all contacts together
  S_list <- lapply(setNames(nm = c(settings, "Total")), function(L)
    to_matrix(epistorm_fct_matrix(sv$resp, sv$cont, cut_fun, L), lev))

  list(D = D_list[c(settings, "Total")], C = C_list, S = S_list)
}

# -----------------------------------------------------------------------------
# layer_table(): the validation table, one row per setting plus Total
#
# mats:      layer_matrices() output
# rho_boost: closure strength per setting (reported for reference)
# pass_cor, pass_fill: PASS if the correlation between simulated and target
#            cells is at least pass_cor AND at least pass_fill of the contact
#            slots were filled; otherwise CHECK
# Columns:
#   mean_target     target mean contacts per person
#   mean_sim        simulated mean contacts per person (mean degree)
#   slots_filled    contacts made / contact slots asked for
#   cor_sim_target  correlation between simulated and target cells
#   mad_ / max_sim_target  mean / largest absolute difference per cell
#   transitivity, mean_local_cc, triangles   clustering of the network
#   mad_target_data mean |target - survey|: the reciprocity adjustment
# -----------------------------------------------------------------------------
layer_table <- function(layers, mats, N_g, rho_boost, pass_cor, pass_fill) {
  settings <- names(layers)
  N <- sum(N_g)
  # all settings as one graph, for the Total row's clustering
  g_all <- union_igraph(layers)

  rbindlist(lapply(c(settings, "Total"), function(L) {
    S <- mats$S[[L]]; C <- mats$C[[L]]; D <- mats$D[[L]]
    if (L == "Total") {
      tgt  <- sum(sapply(layers, function(n) sum(n$target)))
      real <- sum(sapply(layers, function(n) sum(realized_counts(n))))
      g    <- g_all
    } else {
      tgt  <- sum(layers[[L]]$target)
      real <- sum(realized_counts(layers[[L]]))
      g    <- as_igraph(layers[[L]])
    }
    # clustering and mean degree of this setting's network (07_layers.R)
    cl <- clustering_of_graph(g)
    fill <- real / tgt
    cr <- cor(as.vector(S), as.vector(C))
    data.table(
      setting        = L,
      rho_boost      = if (L == "Total") NA else
        if (length(rho_boost[[L]]) == 1) rho_boost[[L]] else NA,
      mean_target    = round(sum(rowSums(C) * N_g) / N, 2),
      mean_sim       = round(cl[["mean_degree"]], 2),
      slots_filled   = round(fill, 3),
      cor_sim_target = round(cr, 3),
      mad_sim_target = round(mean(abs(S - C)), 3),
      max_sim_target = round(max(abs(S - C)), 3),
      result         = ifelse(cr >= pass_cor & fill >= pass_fill,
                              "PASS", "CHECK"),
      transitivity   = round(cl[["transitivity"]], 3),
      mean_local_cc  = round(cl[["mean_local_cc"]], 3),
      triangles      = cl[["triangles"]],
      mad_target_data = round(mean(abs(C - D)), 3)
    )
  }))
}

# -----------------------------------------------------------------------------
# layer_long(): all matrices as one long table, for the csv and the plots
#
# returns one row per (setting, kind of matrix, respondent group, contact
#         group): resp_grp, cont_grp, ncont (mean contacts), what (survey /
#         target / simulated) and setting. as.vector() reads a matrix
#         column by column, so the respondent group varies fastest.
# -----------------------------------------------------------------------------
layer_long <- function(mats, lev) {
  K <- length(lev)
  settings <- names(mats$C)
  long_of <- function(M, what, L) {
    data.table(resp_grp = factor(rep(lev, times = K), levels = lev),
               cont_grp = factor(rep(lev, each = K), levels = lev),
               ncont = as.vector(M), what = what, setting = L)
  }
  out <- rbindlist(lapply(settings, function(L) rbind(
    long_of(mats$D[[L]], "data (02_EpistormMix)", L),
    long_of(mats$C[[L]], "target (reciprocal)",   L),
    long_of(mats$S[[L]], "simulated network",     L)
  )))
  out[, what := factor(what, levels = c("data (02_EpistormMix)",
                                        "target (reciprocal)",
                                        "simulated network"))]
  out[, setting := factor(setting, levels = settings)]
  out
}

# -----------------------------------------------------------------------------
# layer_plots(): the standard validation figures (returned, not printed)
#
# all_long:    layer_long() output
# title_extra: text added to the first title, e.g. ", N = 5,015"
# returns a list of ggplots:
#   heat     the three matrices (columns) for every setting (rows), on a
#            square-root colour scale so small cells stay visible
#   diff     left: simulated - target (the validation; should be near 0
#            everywhere); right: target - survey (the reciprocity
#            adjustment); both on the same colour scale
#   scatter  every cell, simulated vs target, with the 1:1 line
#   rows     mean contacts per person by respondent age (row sums), for the
#            survey, the target and the simulation
# -----------------------------------------------------------------------------
layer_plots <- function(all_long, title_extra = "") {
  axis_theme <- theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          axis.text.y = element_text(size = 6))

  p_heat <- ggplot(all_long) +
    geom_tile(aes(x = resp_grp, y = cont_grp, fill = ncont)) +
    facet_grid(setting ~ what) +
    scale_fill_viridis_c(trans = "sqrt") +
    coord_fixed() +
    labs(title = paste("Contact matrices by setting", title_extra),
         x = "Respondent age", y = "Contact age",
         fill = "contacts\n(sqrt scale)") +
    axis_theme

  # wide form: one row per cell, with the three matrices side by side
  w <- dcast(all_long, setting + resp_grp + cont_grp ~ what,
             value.var = "ncont")
  d <- rbind(
    w[, .(setting, resp_grp, cont_grp,
          diff = `simulated network` - `target (reciprocal)`,
          vs = "VALIDATION: simulated - target (reciprocal)")],
    w[, .(setting, resp_grp, cont_grp,
          diff = `target (reciprocal)` - `data (02_EpistormMix)`,
          vs = "CONTEXT: target - survey data (reciprocity adjustment)")]
  )
  d[, vs := factor(vs, levels = unique(vs))]
  # symmetric colour limits, so 0 is white and red / blue are comparable
  lim <- max(abs(d$diff))
  p_diff <- ggplot(d) +
    geom_tile(aes(x = resp_grp, y = cont_grp, fill = diff)) +
    facet_grid(setting ~ vs) +
    scale_fill_gradient2(limits = c(-lim, lim)) +
    coord_fixed() +
    labs(title = "Differences by setting", x = "Respondent age",
         y = "Contact age", fill = "difference") +
    axis_theme

  p_scatter <- ggplot(w) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(aes(x = `target (reciprocal)`, y = `simulated network`),
               alpha = 0.5, size = 0.8) +
    facet_wrap(~ setting, scales = "free", nrow = 1) +
    labs(title = "Each cell: simulated vs target (reciprocal), by setting",
         x = "target", y = "simulated") +
    theme_bw()

  p_rows <- all_long[, .(mean_contacts = sum(ncont)),
                     by = .(setting, resp_grp, what)] |>
    ggplot(aes(x = resp_grp, y = mean_contacts, colour = what, group = what)) +
    geom_line() + geom_point(size = 0.8) +
    facet_wrap(~ setting, scales = "free_y", nrow = 1) +
    labs(title = "Mean contacts per person by respondent age, by setting",
         x = "Respondent age", y = "contacts", colour = NULL) +
    axis_theme + theme(legend.position = "bottom")

  list(heat = p_heat, diff = p_diff, scatter = p_scatter, rows = p_rows)
}

# -----------------------------------------------------------------------------
# plot_layers_network(): all settings in one igraph picture
#
# Vertices are grey; edges are coloured by setting. People with no contact
# are left out. Meant for small populations (a few hundred people).
# The layout uses its own seed (layout_seed), and the caller's random number
# state is saved and restored, so drawing a picture does not change any
# later random draws.
# -----------------------------------------------------------------------------
plot_layers_network <- function(layers, main, layer_order = names(layers),
                                layout_seed = 123) {
  g <- union_igraph(layers)
  cols <- setNames(hcl.colors(length(layer_order), "Dark 3"), layer_order)
  g <- delete_vertices(g, which(degree(g) == 0))
  old <- if (exists(".Random.seed", envir = globalenv()))
    get(".Random.seed", envir = globalenv()) else NULL
  set.seed(layout_seed)
  lay <- layout_with_fr(g)
  if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
  par(mar = c(0, 0, 3, 0))
  plot(g, layout = lay, vertex.size = 2.5, vertex.label = NA,
       vertex.color = "grey30", vertex.frame.color = NA,
       edge.color = cols[E(g)$setting], edge.width = 1.2, main = main)
  legend("topleft", legend = layer_order, col = cols, lwd = 3, bty = "n")
  invisible(g)
}

# -----------------------------------------------------------------------------
# SPILLOVER: share of contacts that link two DIFFERENT venues of the same
# setting (filled in the second, cross-venue pass of build_venue_layers()).
#
#   spillover_summary(layers)                 one row per setting
#   spillover_summary(layers, by = "age")     per setting and age group
#   spillover_summary(layers, by = "level")   per setting and school level
#                                             (settings whose venue ids carry
#                                             a "level" attribute)
#
# A contact is "spillover" when its two people have different venue ids in
# that setting (households never have any; Other has no venues).
#
# Counted per contact (edge) for by = "setting"; for "age" and "level" each
# contact counts once for each of its two people, so a person's share is the
# share of THEIR contacts that are spillover. Settings without venues (Other)
# are reported with NA.
# -----------------------------------------------------------------------------
spillover_summary <- function(layers, by = c("setting", "age", "level")) {
  by <- match.arg(by)
  rbindlist(lapply(names(layers), function(L) {
    net <- layers[[L]]
    v   <- net$venue_id
    e   <- get_edges_K(net)
    if (is.null(v)) {
      if (by != "setting") return(NULL)
      return(data.table(setting = L, contacts = nrow(e), inside = NA_integer_,
                        spillover = NA_integer_, spillover_pct = NA_real_))
    }
    # one flag per contact (edge): both people in the same venue?
    inside <- !is.na(v[e$from]) & !is.na(v[e$to]) & v[e$from] == v[e$to]

    if (by == "setting") {
      return(data.table(setting = L, contacts = nrow(e), inside = sum(inside),
                        spillover = sum(!inside),
                        spillover_pct = round(100 * mean(!inside), 1)))
    }

    # each contact counted for both of its people
    ends <- data.table(person = c(e$from, e$to), spill = c(!inside, !inside))
    if (by == "age") {
      ends[, grp := factor(colnames(net$target)[net$group[person]],
                           levels = colnames(net$target))]
    } else {
      lv <- attr(v, "level")
      if (is.null(lv)) return(NULL)
      ends[, grp := factor(lv[v[person]], levels = unique(lv))]  # system order
    }
    # contacts and spillover contacts per group (people's contact ends)
    out <- ends[, .(contacts = .N, spillover = sum(spill)), by = grp]
    if (by == "level") out[, grp := as.character(grp)][
      , grp := factor(grp, levels = unique(lv))]
    out[, `:=`(setting = L, inside = contacts - spillover,
               spillover_pct = round(100 * spillover / contacts, 1))]
    setnames(out, "grp", if (by == "age") "age_group" else "level")
    setorderv(out, if (by == "age") "age_group" else "level")
    setcolorder(out, c("setting", setdiff(names(out), "setting")))
    out[]
  }), fill = TRUE)
}
