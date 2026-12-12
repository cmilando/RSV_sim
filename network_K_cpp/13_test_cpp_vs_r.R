# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# TEST + BENCHMARK: C++ sampler vs the R sampler in network_K/
#
# Run from the repo root:  Rscript network_K_cpp/13_test_cpp_vs_r.R
#
# Why: the C++ sampler (sampler.cpp) must build exactly the same network as
# the R sampler for the same seed, so the C++ version can replace the R one
# without changing any result.
#
# Two environments load the same model code (the network_K_cpp/ files)
# and differ only in the sampler: the all-R sampler (network_K/01_sampler.R)
# or the C++ one (network_K_cpp/01_sampler.R + sampler.cpp). Every input and
# model setting comes from 00_config.R. Each test resets the seed, builds
# the same network with both, and requires identical() edge lists:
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

# 00_config.R holds every file input and model decision (list `cfg`)
source("network_K_cpp/00_config.R")

# -----------------------------------------------------------------------------
# load_version(): source the model code with one sampler into its own
# environment, so both versions can be loaded at once without overwriting
# each other.
#   sampler_file: network_K/01_sampler.R (all-R sampler) or
#                 network_K_cpp/01_sampler.R (C++ sampler)
# The model files (targets, venues, households) are the same network_K_cpp/
# files in both, so any difference can only come from the sampler.
# -----------------------------------------------------------------------------
load_version <- function(sampler_file) {
  e <- new.env(parent = globalenv())
  for (f in c("network_K_cpp/00_people.R", sampler_file,
              "network_K_cpp/02_validate.R", "network_K_cpp/06_epistorm.R",
              "network_K_cpp/07_layers.R", "network_K_cpp/09_venues.R"))
    sys.source(f, envir = e)
  e
}
R_ <- load_version("network_K/01_sampler.R")       # all-R sampler
C_ <- load_version("network_K_cpp/01_sampler.R")   # C++ sampler
# sanity check: the two environments really hold different samplers
stopifnot(!identical(R_$build_network, C_$build_network))

# -----------------------------------------------------------------------------
# check(): run one build with each version from the same seed and compare.
#   name: label for the results table
#   run:  function(E) that builds a network with the functions in E and
#         returns its edge list
# The edge lists must be identical(): same contacts, in the same order,
# with the same types. A MISMATCH means the C++ sampler no longer draws
# the same random numbers in the same order as the R sampler (or the two
# folders' model code has drifted apart); the script stops at the end.
# -----------------------------------------------------------------------------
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
# The original two-group set-up (06_runIt.R): one group (Z), regular
# degree 2, 3, or a 2/3/4 mix, people in id order, blocks in fixed order,
# and a very strong closure boost (10000) so cliques form.
for (deg in list(rep(2, 20), rep(3, 20), c(2, 3, 4)[(0:20 %% 3) + 1])) {
  check(sprintf("Z only, N = %d, degree %s", length(deg),
                paste(unique(deg), collapse = "/")), function(E) {
    net <- E$build_people(rep(1L, length(deg)), cbind(Z = deg, M = 0L), K = 2)
    E$build_network(net, rho_baseline = 1, rho_boost = 10000,
                    person_order = "id", block_order = "fixed",
                    freeze_nn = TRUE)
    E$get_edges_K(net)[, c("from", "to")]
  })
}

# -----------------------------------------------------------------------------
# 2. one layer, Total matrix
# -----------------------------------------------------------------------------
# Data shared by the remaining tests: the 17 age groups, the survey
# matrices and the Census (loaded once, from the R environment).
cut_fun <- R_$make_cut_fun(cfg$cut_breaks)
lev17   <- levels(cut_fun(0:100))
ep      <- R_$load_epistorm(cfg$survey_dir, cfg$survey_resp_file,
                            cfg$survey_cont_file)
D17     <- R_$setting_matrices(ep, cut_fun, lev17, cfg$settings)
census  <- R_$census_by_cut(cut_fun, cfg$census_file)

D4  <- R_$load_contact_matrix(c(0, 5, 20, 65), cfg$contact_matrix_file,
                              cfg$census_file)
rho_mat <- matrix(10, 4, 4); rho_mat[2, 2] <- 1000

# Each case varies one option of build_network():
#   rho = 0 / 100 / a 4 x 4 matrix (closure strength)
#   po  = person order ("random" or "id")
#   bo  = block order ("random" or "fixed")
#   fz  = freeze_nn (shared-contact counts once per person or per block)
#   K   = 4 groups (Total-M matrix) or 17 groups (Epistorm-Mix Total)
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
      N_g <- E$group_counts(N, E$census_props(c(0, 5, 20, 65),
                                               cfg$census_file))
      C <- E$symmetrize_C(D4, N_g)
    } else {
      N_g <- E$group_counts(N, E$cut_props(census, lev17))
      C <- E$symmetrize_C(D17$Total, N_g)
    }
    group <- sample(rep(seq_along(N_g), N_g))
    net <- E$build_people(group,
                          E$draw_targets_blocks(group, C, totals = "poisson"))
    E$build_network(net, rho_baseline = 1, rho_boost = cs$rho,
                    person_order = cs$po, block_order = cs$bo,
                    freeze_nn = cs$fz)
    E$get_edges_K(net)[, c("from", "to")]
  })
}

# -----------------------------------------------------------------------------
# 3. setting layers (no overlap)
# -----------------------------------------------------------------------------
# Four settings on one population, built in order with no pair allowed
# in two settings: exercises the sampler's exclude filter.
rho_set <- list(Household = 1000, School = 100, Work = 100, Other = 10)
check("setting layers, N = 2000", function(E) {
  pop <- E$make_population(2000, census, lev17)
  L <- E$build_layers(pop, D17, rho_set, order = cfg$settings,
                      rho_baseline = 1, targets = "block",
                      totals = "expected", person_order = "random",
                      block_order = "random", freeze_nn = TRUE)
  as.data.frame(E$layer_edges(L))
})

# -----------------------------------------------------------------------------
# 4. venues: households, school levels, work, other, spillover
# -----------------------------------------------------------------------------
# The full model as in 11_run_venues.R: households, school levels, work
# venues and spillover. Exercises the venue filter and the second
# (spillover) pass on an existing network. The household fit is done once
# and shared, so both versions draw from the same household mix.
props <- R_$cut_props(census, lev17)
tmpl  <- R_$household_templates(ep, cut_fun, lev17,
                                max_size = cfg$hh_max_size)
fit   <- R_$fit_households(tmpl, props,
                           R_$symmetrize_C(D17$Household, props),
                           lambda = cfg$hh_lambda,
                           w_people = cfg$hh_w_people)
venue_run <- function(N) function(E) {
  pop <- E$households_population(N, tmpl, fit$y, census, lev17)
  L <- E$build_venue_layers(pop, D17, cfg$rho_boost, ep, cut_fun,
                            cfg$venue_spec, order = cfg$layer_order,
                            spillover = cfg$spillover,
                            rho_baseline = cfg$rho_baseline,
                            totals = cfg$block_totals,
                            membership_floor = cfg$membership_floor,
                            person_order = cfg$person_order,
                            block_order = cfg$block_order,
                            freeze_nn = cfg$freeze_nn)
  as.data.frame(E$layer_edges(L))
}
check("venues, N = 2000", venue_run(2000))
check("venues, N = 5000", venue_run(5000))

# One row per test; all must be TRUE.
res <- do.call(rbind, results)
print(res, row.names = FALSE)
stopifnot(all(res$identical))
cat("\nAll", nrow(res), "tests: C++ and R build identical networks\n")

# -----------------------------------------------------------------------------
# BENCHMARK: full venue build (population + all four settings)
# -----------------------------------------------------------------------------
# Times the same full venue build (test 4) with each version at two
# population sizes. Only the sampler differs, so the speed-up is the
# sampler's. Timings vary from machine to machine.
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
