# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# TEST + BENCHMARK: C++ sampler vs the R sampler in network_K/
#
# Run from the repo root:  Rscript network_K_cpp/13_test_cpp_vs_r.R
#
# The R version (network_K/) and the C++ version (network_K_cpp/) are loaded
# into separate environments. Each test resets the seed, builds the same
# network with both, and requires identical() edge lists:
#   1. 06_runIt.R style: K = 2, Z only, id order, fixed blocks
#   2. one layer, K = 4 and K = 17, several rho_boost / order / freeze_nn
#   3. setting layers with no overlap (08_run_layers.R)
#   4. households + school levels + work venues + spillover (11_run_venues.R)
# Then times the full venue build in both.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})

load_version <- function(dir, sampler) {
  e <- new.env(parent = globalenv())
  for (f in c("00_people.R", sampler, "02_validate.R", "06_epistorm.R",
              "07_layers.R", "09_venues.R", "venue_sizes.R",
              "school_system_us.R"))
    sys.source(file.path(dir, f), envir = e)
  e
}
R_ <- load_version("network_K",     "01_sampler.R")
C_ <- load_version("network_K_cpp", "01_sampler.R")
stopifnot(!identical(R_$build_network, C_$build_network))

results <- list()
check <- function(name, run) {
  set.seed(2024); a <- run(R_)
  set.seed(2024); b <- run(C_)
  ok <- identical(a, b)
  results[[length(results) + 1]] <<- data.frame(test = name, identical = ok,
                                                edges = nrow(a))
  if (!ok) cat("MISMATCH:", name, "\n")
}

# -----------------------------------------------------------------------------
# 1. 06_runIt.R style
# -----------------------------------------------------------------------------
for (deg in list(rep(2, 20), rep(3, 20), c(2, 3, 4)[(0:20 %% 3) + 1])) {
  check(sprintf("Z only, N = %d, degree %s", length(deg),
                paste(unique(deg), collapse = "/")), function(E) {
    net <- E$build_people(rep(1L, length(deg)), cbind(Z = deg, M = 0L), K = 2)
    E$build_network(net, rho_baseline = 1, rho_boost = 10000,
                    person_order = "id", block_order = "fixed")
    E$get_edges_K(net)[, c("from", "to")]
  })
}

# -----------------------------------------------------------------------------
# 2. one layer, Total matrix
# -----------------------------------------------------------------------------
cut_fun <- R_$make_cut_fun(R_$CUT_BREAKS_02)
lev17   <- levels(cut_fun(0:100))
ep      <- R_$load_epistorm()
D17     <- R_$setting_matrices(ep, cut_fun, lev17)
census  <- R_$census_by_cut(cut_fun)

D4  <- R_$load_contact_matrix(c(0, 5, 20, 65))
rho_mat <- matrix(10, 4, 4); rho_mat[2, 2] <- 1000

cases <- list(
  list(K = 4,  rho = 0,       po = "random", bo = "random", fz = TRUE),
  list(K = 4,  rho = 100,     po = "random", bo = "random", fz = TRUE),
  list(K = 4,  rho = rho_mat, po = "random", bo = "random", fz = TRUE),
  list(K = 4,  rho = 100,     po = "id",     bo = "fixed",  fz = TRUE),
  list(K = 4,  rho = 100,     po = "random", bo = "random", fz = FALSE),
  list(K = 17, rho = 100,     po = "random", bo = "random", fz = TRUE)
)
for (cs in cases) {
  check(sprintf("one layer K = %d, rho %s, %s/%s, freeze_nn %s", cs$K,
                if (length(cs$rho) > 1) "matrix" else cs$rho, cs$po, cs$bo,
                cs$fz), function(E) {
    N <- 1000
    if (cs$K == 4) {
      N_g <- E$group_counts(N, E$census_props(c(0, 5, 20, 65)))
      C <- E$symmetrize_C(D4, N_g)
    } else {
      N_g <- E$group_counts(N, E$cut_props(census, lev17))
      C <- E$symmetrize_C(D17$Total, N_g)
    }
    group <- sample(rep(seq_along(N_g), N_g))
    net <- E$build_people(group, E$draw_targets_blocks(group, C))
    E$build_network(net, rho_boost = cs$rho, person_order = cs$po,
                    block_order = cs$bo, freeze_nn = cs$fz)
    E$get_edges_K(net)[, c("from", "to")]
  })
}

# -----------------------------------------------------------------------------
# 3. setting layers (no overlap)
# -----------------------------------------------------------------------------
rho_set <- list(Household = 1000, School = 100, Work = 100, Other = 10)
check("setting layers, N = 2000", function(E) {
  pop <- E$make_population(2000, census, lev17)
  L <- E$build_layers(pop, D17, rho_set, totals = "expected")
  as.data.frame(E$layer_edges(L))
})

# -----------------------------------------------------------------------------
# 4. venues: households, school levels, work, other, spillover
# -----------------------------------------------------------------------------
props <- R_$cut_props(census, lev17)
tmpl  <- R_$household_templates(ep, cut_fun, lev17)
fit   <- R_$fit_households(tmpl, props,
                           R_$symmetrize_C(D17$Household, props), 1e-5)
venue_run <- function(N) function(E) {
  spec <- list(School = list(system = E$SCHOOL_SYSTEM_US),
               Work   = list(sizes = E$WORK_MEDIAN_SIZE, max_size = Inf))
  pop <- E$households_population(N, tmpl, fit$y, census, lev17)
  L <- E$build_venue_layers(pop, D17, list(Household = 0, School = 100,
                                           Work = 100, Other = 10),
                            ep, cut_fun, spec, spillover = TRUE,
                            totals = "expected")
  as.data.frame(E$layer_edges(L))
}
check("venues, N = 2000", venue_run(2000))
check("venues, N = 5000", venue_run(5000))

res <- do.call(rbind, results)
print(res, row.names = FALSE)
stopifnot(all(res$identical))
cat("\nAll", nrow(res), "tests: C++ and R build identical networks\n")

# -----------------------------------------------------------------------------
# BENCHMARK: full venue build (population + all four settings)
# -----------------------------------------------------------------------------
bench <- function(E, N) {
  set.seed(1)
  t <- system.time(venue_run(N)(E))[["elapsed"]]
  round(t, 2)
}
cat("\nSeconds for the full venue build:\n")
tim <- data.frame(N = c(5000, 20000))
tim$R   <- sapply(tim$N, function(N) bench(R_, N))
tim$Cpp <- sapply(tim$N, function(N) bench(C_, N))
tim$speedup <- round(tim$R / tim$Cpp, 1)
print(tim, row.names = FALSE)
