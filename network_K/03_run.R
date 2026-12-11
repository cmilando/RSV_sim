# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# DRIVER: clustered contact network across K age groups
#
# Run from the repo root (RSV_sim.Rproj). Steps:
#   1. contact matrix C collapsed to K groups (age_breaks sets K)
#   2. group sizes from the Census, reciprocity fix, Poisson targets
#   3. sampler: no boost, one global rho_boost, then a K x K rho_boost
#   4. validation for each
#
# Every build resets the seed and rebuilds the population from scratch
# (people are environments, modified in place).
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

source("network_K/00_people.R")
source("network_K/01_sampler.R")
source("network_K/02_validate.R")

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------

# lower bounds of the age groups (multiples of 5, up to 80). K = length.
age_breaks <- c(0, 5, 20, 65)          # 0-4, 5-19, 20-64, 65+  -> K = 4
# age_breaks <- seq(0, 80, by = 5)     # all 17 five-year groups

Npeople       <- 1000
contact_scale <- 1        # multiply C (e.g. 0.3 for ~2-3 contacts per person)
rho_baseline  <- 1
seed          <- 12245
verbose       <- FALSE

# -----------------------------------------------------------------------------
# one full build: population -> targets -> network
# -----------------------------------------------------------------------------
make_network <- function(N, age_breaks, rho_boost, seed,
                         contact_scale = 1, rho_baseline = 1,
                         symmetrize = TRUE, targets = c("block", "person"),
                         person_order = "random", block_order = "random",
                         freeze_nn = TRUE, verbose = FALSE) {
  set.seed(seed)

  C0    <- load_contact_matrix(age_breaks) * contact_scale
  props <- census_props(age_breaks)
  N_g   <- group_counts(N, props)
  C     <- if (symmetrize) symmetrize_C(C0, N_g) else C0

  group  <- sample(rep(seq_along(N_g), N_g))     # shuffled group labels
  targets <- match.arg(targets)
  target <- if (targets == "block") draw_targets_blocks(group, C) else
    draw_targets(group, C)

  net <- build_people(group, target)
  build_network(net, rho_baseline = rho_baseline, rho_boost = rho_boost,
                person_order = person_order, block_order = block_order,
                freeze_nn = freeze_nn, verbose = verbose)
  net$C   <- C
  net$C0  <- C0
  net$N_g <- N_g
  net
}

K <- length(age_breaks)
cat("K =", K, "groups:", age_labels(age_breaks), "\n")
print(round(load_contact_matrix(age_breaks) * contact_scale, 2))

# -----------------------------------------------------------------------------
# STEP 2: contact matrix only, no clustering boost
# -----------------------------------------------------------------------------
net0 <- make_network(Npeople, age_breaks, rho_boost = 0, seed = seed,
                     contact_scale = contact_scale, verbose = verbose)
cat("\n######## rho_boost = 0 ########\n")
v0 <- validate_network(net0, C = net0$C)

# -----------------------------------------------------------------------------
# STEP 3a: one global rho_boost (per shared contact)
# -----------------------------------------------------------------------------
net1 <- make_network(Npeople, age_breaks, rho_boost = 100, seed = seed,
                     contact_scale = contact_scale, verbose = verbose)
cat("\n######## rho_boost = 100 ########\n")
v1 <- validate_network(net1, C = net1$C)

# -----------------------------------------------------------------------------
# STEP 3b: K x K rho_boost (row = my group, column = group I'm choosing from)
# e.g. strong closure among school-age, weak among adults
# -----------------------------------------------------------------------------
rho_mat <- matrix(10, K, K, dimnames = list(age_labels(age_breaks),
                                            age_labels(age_breaks)))
school <- which(age_breaks >= 5 & age_breaks < 20)
rho_mat[school, school] <- 1000
print(rho_mat)

net2 <- make_network(Npeople, age_breaks, rho_boost = rho_mat, seed = seed,
                     contact_scale = contact_scale, verbose = verbose)
cat("\n######## rho_boost = K x K matrix ########\n")
v2 <- validate_network(net2, C = net2$C)

# -----------------------------------------------------------------------------
# SWEEP: clustering vs rho_boost (same seed, rebuilt every time)
# -----------------------------------------------------------------------------
sweep <- do.call(rbind, lapply(c(0, 1, 10, 100, 1000, 10000), function(rb) {
  net <- make_network(Npeople, age_breaks, rho_boost = rb, seed = seed,
                      contact_scale = contact_scale)
  cl <- clustering_summary(net, max_clique = TRUE)
  dg <- degree_summary(net)
  data.frame(rho_boost = rb,
             transitivity = round(cl$global_transitivity, 3),
             mean_local_cc = round(cl$mean_local_cc, 3),
             triangles = cl$n_triangles,
             largest_clique = cl$largest_clique,
             components = cl$n_components,
             slots_filled = round(sum(rowSums(realized_counts(net))) /
                                    sum(net$target), 3))
}))
cat("\n######## sweep over global rho_boost ########\n")
print(sweep, row.names = FALSE)

# -----------------------------------------------------------------------------
# PLOTS: vertices coloured by age group
# Small networks so they are readable. Same seed for every build, so the
# population and targets are the same in each panel; only rho_boost changes.
# Saved to network_K/figures/network_by_age.pdf (and shown in RStudio).
# -----------------------------------------------------------------------------
N_plot     <- 150
scale_plot <- 0.3     # ~2-3 contacts per person
boost_set  <- list("rho_boost = 0"     = 0,
                   "rho_boost = 100"   = 100,
                   "rho_boost = K x K" = rho_mat)

plot_nets <- lapply(boost_set, function(rb)
  make_network(N_plot, age_breaks, rho_boost = rb, seed = seed,
               contact_scale = scale_plot))

draw_age_figures <- function() {
  # page 1: rho_boost settings side by side, grey edges
  par(mfrow = c(1, length(plot_nets)), mar = c(0, 0, 3, 0))
  for (nm in names(plot_nets)) {
    cl <- clustering_summary(plot_nets[[nm]], max_clique = FALSE)
    plot_network_K(plot_nets[[nm]], vertex.size = 5,
                   main = sprintf("%s\ntransitivity %.2f, %d triangles",
                                  nm, cl$global_transitivity, cl$n_triangles))
  }
  # page 2: same networks, within-group edges coloured by group
  for (nm in names(plot_nets)) {
    plot_network_K(plot_nets[[nm]], vertex.size = 5, edge_color = "group",
                   main = paste(nm, "\nwithin-group edges coloured"))
  }
}

# one larger panel with ids, isolates dropped (own square page)
draw_age_detail <- function() {
  par(mfrow = c(1, 1), mar = c(0, 0, 3, 0))
  plot_network_K(plot_nets[["rho_boost = 100"]], vertex.size = 3.5,
                 edge_color = "group", labels = TRUE, drop_isolates = TRUE,
                 main = "rho_boost = 100 (isolates dropped)")
}

dir.create("network_K/figures", showWarnings = FALSE)
pdf("network_K/figures/network_by_age.pdf", width = 15, height = 6)
draw_age_figures()
dev.off()
pdf("network_K/figures/network_by_age_detail.pdf", width = 10, height = 10)
draw_age_detail()
dev.off()
cat("\nAge-group plots: network_K/figures/network_by_age.pdf",
    "and network_by_age_detail.pdf\n")

if (interactive()) { draw_age_figures(); draw_age_detail() }
