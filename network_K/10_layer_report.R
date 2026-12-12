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
#
# Needs 00_people.R, 01_sampler.R, 02_validate.R, 06_epistorm.R, 07_layers.R.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

layer_matrices <- function(layers, D_list, age, N_g, cut_fun, lev) {
  settings <- names(layers)
  sv <- net_to_survey(layers, age)

  C_list <- lapply(layers, function(net) net$C)
  C_list$Total <- Reduce(`+`, C_list)
  stopifnot(isTRUE(all.equal(C_list$Total,
                             symmetrize_C(D_list$Total, N_g))))

  S_list <- lapply(setNames(nm = c(settings, "Total")), function(L)
    to_matrix(epistorm_fct_matrix(sv$resp, sv$cont, cut_fun, L), lev))

  list(D = D_list[c(settings, "Total")], C = C_list, S = S_list)
}

layer_table <- function(layers, mats, N_g, rho_boost,
                        pass_cor = 0.99, pass_fill = 0.99) {
  settings <- names(layers)
  N <- sum(N_g)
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
