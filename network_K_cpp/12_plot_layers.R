# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# PLOT EACH SETTING'S NETWORK (igraph), for a visual check
#
# Run from the repo root:  Rscript network_K_cpp/12_plot_layers.R
#
# Builds a small population with the same method and settings as
# 11_run_venues.R, then draws one page per setting plus the combined network:
#   - vertices coloured by age group (4 broad bands for readability)
#   - edges inside a venue (household / school / workplace) in dark grey,
#     spillover edges (to another venue of the same setting) in red, dashed
#   - School and Work: each venue in its own cell of a grid, with a shaded
#     outline (coloured by school level) and a label; cells scale with
#     venue size, and spillover edges run between the cells
#   - people with no contact in that setting are left out
# Output: figures/venues_layers_igraph.pdf
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})

source("network_K_cpp/00_people.R")
source("network_K_cpp/01_sampler.R")
source("network_K_cpp/02_validate.R")
source("network_K_cpp/06_epistorm.R")
source("network_K_cpp/07_layers.R")
source("network_K_cpp/09_venues.R")
source("network_K_cpp/venue_sizes.R")
source("network_K_cpp/school_system_us.R")

# -----------------------------------------------------------------------------
# PARAMETERS (same model settings as 11_run_venues.R, smaller population)
# -----------------------------------------------------------------------------
Npeople     <- 600
seed        <- 12245
lambda_hh   <- 1e-5
rho_boost   <- list(Household = 0, School = 100, Work = 100, Other = 10)
layer_order <- c("Household", "School", "Work", "Other")
venue_spec  <- list(School = list(system = SCHOOL_SYSTEM_US),
                    Work   = list(sizes = WORK_MEDIAN_SIZE, max_size = Inf))
layout_seed <- 123

# broad age bands for vertex colour
band_breaks <- c(0, 5, 18, 65, 120)
band_labels <- c("0-4", "5-17", "18-64", "65+")
band_cols   <- setNames(hcl.colors(4, "Dark 3"), band_labels)

# -----------------------------------------------------------------------------
# build (same steps as 11_run_venues.R)
# -----------------------------------------------------------------------------
cut_fun <- make_cut_fun(CUT_BREAKS_02)
lev     <- levels(cut_fun(0:100))
ep      <- load_epistorm()
D_list  <- setting_matrices(ep, cut_fun, lev)
census  <- census_by_cut(cut_fun)
props   <- cut_props(census, lev)

tmpl <- household_templates(ep, cut_fun, lev)
fit  <- fit_households(tmpl, props, symmetrize_C(D_list$Household, props),
                       lambda = lambda_hh)

set.seed(seed)
pop <- households_population(Npeople, tmpl, fit$y, census, lev)
layers <- build_venue_layers(pop, D_list, rho_boost, ep, cut_fun, venue_spec,
                             order = layer_order, spillover = TRUE,
                             totals = "expected")

band <- cut(pop$age, band_breaks, labels = band_labels, right = FALSE)

# -----------------------------------------------------------------------------
# plotting
# -----------------------------------------------------------------------------
layer_graph <- function(net) {
  e <- get_edges_K(net)
  graph_from_data_frame(e[, c("from", "to")], directed = FALSE,
                        vertices = data.frame(name = seq_len(net$N)))
}

# -----------------------------------------------------------------------------
# Layout that keeps venues apart: each venue gets its own cell in a grid
# (ordered by school level, then venue id), laid out from its within-venue
# edges only; cells are scaled by venue size. Returns coordinates in
# [-1, 1] plus the cell centres and labels for drawing.
# -----------------------------------------------------------------------------
venue_layout <- function(g, inside, vv, lv = NULL) {
  g_in <- delete_edges(g, which(!inside))
  us <- unique(vv)
  ord_key <- if (is.null(lv)) us else
    order(match(lv[us], unique(lv)), us)
  us <- if (is.null(lv)) sort(us) else us[ord_key]
  n  <- length(us)
  nc <- ceiling(sqrt(n)); nr <- ceiling(n / nc)
  sizes <- as.integer(table(factor(vv, levels = us)))
  lay <- matrix(0, vcount(g), 2)
  centres <- matrix(0, n, 2)
  for (k in seq_len(n)) {
    idx <- which(vv == us[k])
    cx <- (k - 1) %% nc; cy <- nr - 1 - (k - 1) %/% nc
    centres[k, ] <- c(cx, cy)
    r <- 0.42 * sqrt(sizes[k] / max(sizes))          # cell radius by size
    if (length(idx) == 1) { lay[idx, ] <- c(cx, cy); next }
    sub <- induced_subgraph(g_in, idx)
    set.seed(layout_seed)
    l <- layout_with_fr(sub)
    l <- sweep(l, 2, colMeans(l))
    l <- l / max(abs(l)) * r
    lay[idx, ] <- sweep(l, 2, c(cx, cy), "+")
  }
  # map the grid to [-1, 1] on both axes
  rng_x <- c(-0.5, nc - 0.5); rng_y <- c(-0.5, nr - 0.5)
  to1 <- function(x, r) 2 * (x - r[1]) / diff(r) - 1
  lay[, 1] <- to1(lay[, 1], rng_x); lay[, 2] <- to1(lay[, 2], rng_y)
  centres[, 1] <- to1(centres[, 1], rng_x)
  centres[, 2] <- to1(centres[, 2], rng_y)
  lab <- if (is.null(lv)) paste("venue", us) else
    paste0(lv[us], " #", us)
  list(layout = lay, venues = us, centres = centres, labels = lab,
       half_cell = 1 / nr)
}

draw_layer <- function(g, venue, title, separate_venues = FALSE) {
  g <- delete_vertices(g, which(degree(g) == 0))
  ids <- as.integer(V(g)$name)

  ends_ <- ends(g, E(g), names = TRUE)
  a <- as.integer(ends_[, 1]); b <- as.integer(ends_[, 2])
  inside <- if (is.null(venue)) rep(TRUE, ecount(g)) else
    !is.na(venue[a]) & !is.na(venue[b]) & venue[a] == venue[b]

  if (separate_venues && !is.null(venue)) {
    # one cell per venue, a shaded outline around each, labelled
    lv <- attr(venue, "level")
    vl <- venue_layout(g, inside, venue[ids], lv)
    groups <- lapply(vl$venues, function(u) which(venue[ids] == u))
    lvl_cols <- if (is.null(lv)) rep("grey60", length(vl$venues)) else {
      pal <- setNames(hcl.colors(length(unique(lv)), "Pastel 1"), unique(lv))
      pal[lv[vl$venues]]
    }
    plot(g, layout = vl$layout, rescale = FALSE,
         xlim = c(-1, 1), ylim = c(-1.05, 1.05),
         vertex.size = 2.2, vertex.label = NA, vertex.frame.color = NA,
         vertex.color = band_cols[as.character(band[ids])],
         edge.color = ifelse(inside, "grey35", adjustcolor("red", 0.45)),
         edge.lty = ifelse(inside, 1, 2),
         edge.width = ifelse(inside, 0.7, 0.6),
         mark.groups = groups, mark.shape = 1, mark.expand = 6,
         mark.col = adjustcolor(lvl_cols, 0.35),
         mark.border = adjustcolor(lvl_cols, 0.9),
         main = title)
    text(vl$centres[, 1], vl$centres[, 2] + 0.92 * vl$half_cell,
         vl$labels, cex = 0.55, col = "grey20")
  } else {
    set.seed(layout_seed)
    lay <- layout_with_fr(g)
    plot(g, layout = lay,
         vertex.size = 2.8, vertex.label = NA, vertex.frame.color = NA,
         vertex.color = band_cols[as.character(band[ids])],
         edge.color = ifelse(inside, "grey35", "red"),
         edge.lty = ifelse(inside, 1, 2),
         edge.width = ifelse(inside, 0.8, 0.8),
         main = title)
  }

  n_v <- if (is.null(venue)) NA else length(unique(venue[!is.na(venue)]))
  lv  <- attr(venue, "level")
  if (!is.null(lv)) {
    # one line per level: number of venues and members
    used <- venue[!is.na(venue)]
    tab  <- table(factor(lv[used], levels = unique(lv)))
    nv   <- tapply(unique(used), factor(lv[unique(used)], levels = unique(lv)),
                   length)
    # one entry per level, wrapped onto as many lines as needed
    txt <- sprintf("%s: %d venue(s), %d members", names(tab),
                   as.integer(nv), as.integer(tab))
    per_line <- 3
    lines_ <- split(txt, ceiling(seq_along(txt) / per_line))
    for (k in seq_along(lines_))
      mtext(paste(lines_[[k]], collapse = "   "), side = 1,
            line = k - 1, cex = 0.6)
  }
  sub <- sprintf("%d people with a contact, %d edges%s%s",
                 vcount(g), ecount(g),
                 if (is.na(n_v)) "" else sprintf(", %d venues", n_v),
                 if (is.null(venue)) "" else
                   sprintf(", %.0f%% of edges inside a venue",
                           100 * mean(inside)))
  mtext(sub, side = 1, line = -1, cex = 0.8)
  legend("topleft", legend = band_labels, pt.bg = band_cols, pch = 21,
         pt.cex = 1.4, bty = "n", title = "age", cex = 0.8)
  if (!is.null(venue) && any(!inside))
    legend("topright", legend = c("inside venue", "spillover (other venue)"),
           col = c("grey35", "red"), lty = c(1, 2), bty = "n", cex = 0.8)
}

draw_combined <- function() {
  # combined: edges coloured by setting
  g_all <- union_igraph(layers)
  g_all <- delete_vertices(g_all, which(degree(g_all) == 0))
  set_cols <- setNames(hcl.colors(length(layer_order), "Set 2"), layer_order)
  set.seed(layout_seed)
  plot(g_all, layout = layout_with_fr(g_all),
       vertex.size = 2.8, vertex.label = NA, vertex.frame.color = NA,
       vertex.color = band_cols[as.character(band[as.integer(V(g_all)$name)])],
       edge.color = set_cols[E(g_all)$setting], edge.width = 0.8,
       main = "All settings combined (edge colour = setting)")
  legend("topleft", legend = band_labels, pt.bg = band_cols, pch = 21,
         pt.cex = 1.4, bty = "n", title = "age", cex = 0.8)
  legend("topright", legend = layer_order, col = set_cols, lwd = 3,
         bty = "n", cex = 0.8)
}

draw_settings <- function() {
  for (L in layer_order) {
    net <- layers[[L]]
    draw_layer(layer_graph(net), net$venue_id,
               sprintf("%s (%d people in population)", L, pop$N),
               separate_venues = L %in% c("School", "Work"))
  }
}

# one page per setting + combined
dir.create("network_K_cpp/figures", showWarnings = FALSE)
pdf("network_K_cpp/figures/venues_layers_igraph.pdf", width = 10, height = 10)
par(mar = c(2.5, 0, 3, 0))
draw_settings()
draw_combined()
dev.off()

# PNGs for METHODS.md: the four settings in a 2 x 2 grid, and the combined
dir.create("network_K_cpp/figures/methods", recursive = TRUE,
           showWarnings = FALSE)
png("network_K_cpp/figures/methods/fig_networks.png", width = 12, height = 12,
    units = "in", res = 200)
par(mfrow = c(2, 2), mar = c(2.5, 0, 2.5, 0))
draw_settings()
dev.off()
png("network_K_cpp/figures/methods/fig_network_combined.png", width = 8,
    height = 8, units = "in", res = 200)
par(mar = c(1, 0, 3, 0))
draw_combined()
dev.off()

cat("Population", pop$N, "people;",
    "plots: network_K_cpp/figures/venues_layers_igraph.pdf and",
    "figures/methods/fig_networks.png, fig_network_combined.png\n")
