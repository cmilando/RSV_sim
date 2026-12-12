# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# CONFIGURATION: every file input and model decision, in one place
#
# Every script in network_K_cpp/ (and the vignette) starts with
#
#   source("network_K_cpp/00_config.R")
#
# which creates one list, `cfg`. The scripts read their inputs and settings
# from `cfg` and pass them on to the functions explicitly; the functions in
# 00_people.R ... 10_layer_report.R have no built-in file paths or model
# defaults.
#
# To apply the model in a new context (another survey, another country,
# other venue sizes), change the values here. To try a different value for
# one run without editing this file, change it after sourcing, e.g.
#
#   source("network_K_cpp/00_config.R")
#   cfg$n_people <- 20000
#   cfg$rho_boost$Work <- 10
#
# All paths are relative to the repo root (the RSV_sim.Rproj folder), which
# is the working directory the scripts expect.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

cfg <- list()

# -----------------------------------------------------------------------------
# 1. FILE INPUTS
# -----------------------------------------------------------------------------
# Contact survey (Epistorm-Mix, imputed files): one row per respondent (age,
# survey weight) and one row per reported contact (respondent id, contact
# age, contact setting). A different survey works if it has these columns:
#   respondents: resp_id, resp_age, weight
#   contacts:    resp_id, cont_age, cont_setting
cfg$survey_dir <-
  "~/Documents/GitHub/Epistorm-Mix/tutorials/data-analysis/data/"
cfg$survey_resp_file <- "imputed_resp.csv"
cfg$survey_cont_file <- "imputed_cont.csv"

# Population by single year of age (U.S. Census Bureau, Vintage 2024
# national estimates; columns SEX, AGE, POPESTIMATE2024). Gives the age
# distribution the households are fitted to and each person's exact age.
cfg$census_file <- "nc-est2024-agesex-res.csv"

# A precomputed 5-year contact matrix (Total-M-by5_80-df.csv). Only used by
# load_contact_matrix() in the C++-vs-R test (13_test_cpp_vs_r.R); the main
# pipeline estimates its matrices from the survey files above.
cfg$contact_matrix_file <- "Total-M-by5_80-df.csv"

# Venue sizes (NCES / BLS tables) and the school system (levels by age).
# To use another country, copy school_system_us.R, edit it, and point
# school_system_file at the copy.
cfg$venue_sizes_file   <- "network_K_cpp/venue_sizes.R"
cfg$school_system_file <- "network_K_cpp/school_system_us.R"

# -----------------------------------------------------------------------------
# 2. OUTPUT LOCATIONS
# -----------------------------------------------------------------------------
cfg$figures_dir     <- "network_K_cpp/figures"
cfg$methods_fig_dir <- file.path(cfg$figures_dir, "methods")
cfg$output_dir      <- "network_K_cpp/output"   # saved populations (.rds)

# The saved population that 01_timeseries.R (repo root) simulates on. The
# vignette names its file population_<N>.rds, where N is the number of
# people it built (close to, not exactly, cfg$n_people).
cfg$population_file <- file.path(cfg$output_dir, "population_99948.rds")

# METHODS.md and the LaTeX header that keeps its figures in place
cfg$methods_md     <- "network_K_cpp/METHODS.md"
cfg$methods_header <- "network_K_cpp/methods_pdf_header.tex"

# -----------------------------------------------------------------------------
# 3. SETTINGS AND AGE GROUPS
# -----------------------------------------------------------------------------
# The survey's contact settings, which are also the network's layers. The
# Total matrix is the sum over these.
cfg$settings <- c("Household", "School", "Work", "Other")

# Order in which the layers are built. Earlier layers get first pick of each
# pair of people (no pair is connected in two settings), so the most
# constrained setting (complete households) goes first.
cfg$layer_order <- c("Household", "School", "Work", "Other")

# Age groups: breaks for cut(..., include.lowest = TRUE), as in
# 02_EpistormMix.R. Right-closed: [0,5], (5,10], ..., (75,80], (80,120], i.e.
# ages 0-5, 6-10, ..., 76-80 and 81 and over (17 groups).
cfg$cut_breaks <- c(seq(0, 80, by = 5), 120)

# -----------------------------------------------------------------------------
# 4. POPULATION SIZE AND SEEDS
# -----------------------------------------------------------------------------
cfg$n_people       <- 100000  # main population (vignette, methods figures)
cfg$n_people_check <- 5000    # quick validation run (11_run_venues.R)
cfg$n_people_plot  <- 600     # small population for network pictures
cfg$seed           <- 12245   # random seed for every build
cfg$layout_seed    <- 123     # seed for network picture layouts

# -----------------------------------------------------------------------------
# 5. HOUSEHOLDS (complete groups; fit_households() in 09_venues.R)
# -----------------------------------------------------------------------------
# lambda:   pull of the household fit toward the survey's own household mix.
#           1e-5 gives an exact fit; larger values (1e-3, 1e-1) keep the mix
#           closer to the survey at the cost of fit.
# w_people: weight of the "people per age group = Census" conditions
#           relative to the contact-matrix conditions.
# max_size: households larger than this are dropped from the templates (one
#           Epistorm-Mix respondent reports 16 people).
cfg$hh_lambda   <- 1e-5
cfg$hh_w_people <- 5
cfg$hh_max_size <- 12

# -----------------------------------------------------------------------------
# 6. SCHOOL AND WORK VENUES
# -----------------------------------------------------------------------------
# Who is a member: the survey share of each age group with any contact in
# the setting, but at least this much, so every row of the target can be
# met.
cfg$membership_floor <- 0.02

# Venue definitions (the size tables and the school system are data files):
#   School: one set of venues per level of the school system
#   Work:   every workplace the size of the median worker's (73)
source(cfg$venue_sizes_file)     # SCHOOL_SIZES, WORK_SIZES, ..._SIZE
source(cfg$school_system_file)   # SCHOOL_SYSTEM_US
cfg$venue_spec <- list(
  School = list(system = SCHOOL_SYSTEM_US),
  Work   = list(sizes = WORK_MEDIAN_SIZE, max_size = Inf)
)

# Spillover: after contacts are made inside venues, fill the slots a venue
# cannot hold with members of other venues of the same setting.
cfg$spillover <- TRUE

# -----------------------------------------------------------------------------
# 7. CONTACT SAMPLER
# -----------------------------------------------------------------------------
# rho_boost: extra weight per shared contact (triadic closure), per
#            setting; a scalar or a K x K matrix by pair of age groups.
#            Households are complete groups already, so 0.
# rho_baseline: base weight of every candidate.
cfg$rho_boost    <- list(Household = 0, School = 100, Work = 100, Other = 10)
cfg$rho_baseline <- 1

# block_totals: "expected" fixes each pair of age groups' total contacts at
#               its expected value (randomly rounded); "poisson" draws it.
cfg$block_totals <- "expected"

# person_order: "random" (default) or "id" (1..N, as in the old 06_runIt.R)
# block_order:  "random" order of target age groups, or "fixed" (1..K)
# freeze_nn:    count shared contacts once per person (TRUE) or per block
cfg$person_order <- "random"
cfg$block_order  <- "random"
cfg$freeze_nn    <- TRUE

# -----------------------------------------------------------------------------
# 8. VALIDATION
# -----------------------------------------------------------------------------
# A setting PASSes if the correlation between its simulated and target
# matrices is at least pass_cor and at least pass_fill of its contact slots
# are filled.
cfg$pass_cor  <- 0.99
cfg$pass_fill <- 0.99
