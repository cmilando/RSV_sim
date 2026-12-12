# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VENUES: households + schools + workplaces, validated per setting
#
# Run from the repo root:  Rscript network_K_cpp/11_run_venues.R
#
#   1. Survey matrices per setting (02_EpistormMix.R method).
#   2. HOUSEHOLDS: fit how many households of each survey composition are
#      needed so that people per age group match the Census and the
#      complete-clique household matrix matches the target. Draw the
#      households and fill them with people; the population is the people in
#      the households.
#   3. SCHOOL / WORK: members by age (survey share with any contact in the
#      setting), split into venues with NCES / BLS size distributions, sampler
#      within each venue, then spillover for slots a venue cannot fill.
#      OTHER: no venues (as in 08_run_layers.R).
#   4. VALIDATION per setting and Total: simulated vs target (reciprocal),
#      plus venue diagnostics (household sizes, share within venue, share of
#      each age group with any contact).
#
# Output: figures/venues_validation.pdf, venues_validation_extra.pdf,
#         venues_network.pdf, venues_validation.csv
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# -----------------------------------------------------------------------------
# PACKAGES AND FUNCTION FILES
# data.table: fast tables (survey data, edge lists, summaries)
# ggplot2:    validation plots
# igraph:     graph summaries (clustering) and the network picture
# The numbered files only define functions; nothing runs until it is
# called below. 01_sampler.R compiles the C++ sampler (sampler.cpp) the
# first time it is sourced in an R session, which takes a few seconds.
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

# 00_config.R holds every file input and model decision, in one list `cfg`
source("network_K_cpp/00_config.R")
source("network_K_cpp/00_people.R")
source("network_K_cpp/01_sampler.R")
source("network_K_cpp/02_validate.R")
source("network_K_cpp/06_epistorm.R")
source("network_K_cpp/07_layers.R")
source("network_K_cpp/09_venues.R")
source("network_K_cpp/10_layer_report.R")

# -----------------------------------------------------------------------------
# PARAMETERS: all taken from 00_config.R (change them there, or change
# cfg$... after sourcing it). Short local names keep the code readable.
# -----------------------------------------------------------------------------
# cut_breaks:   age-group boundaries (17 groups, as in 02_EpistormMix.R)
# Npeople:      rough population size for this quick check (households are
#               whole, so the final size is close to it, not exactly it);
#               below about 2,000 the household matrix gets noticeably
#               less accurate (see 16_validate_households.R)
# seed:         makes the whole build reproducible
# lambda_hh:    pull of the household fit toward the survey's household mix
# rho_boost:    extra selection weight per shared contact, per setting
# layer_order:  settings are built in this order (households first)
# venue_spec:   School by school-system level, Work of one size
# block_totals: "expected" keeps each age pair's total on target
# spillover:    fill slots a venue cannot hold from other venues
# pass_cor / pass_fill: thresholds for PASS in the validation table
cut_breaks   <- cfg$cut_breaks
Npeople      <- cfg$n_people_check
seed         <- cfg$seed
lambda_hh    <- cfg$hh_lambda
rho_boost    <- cfg$rho_boost
layer_order  <- cfg$layer_order
venue_spec   <- cfg$venue_spec
block_totals <- cfg$block_totals
spillover    <- cfg$spillover
pass_cor     <- cfg$pass_cor
pass_fill    <- cfg$pass_fill

# -----------------------------------------------------------------------------
# 1. survey matrices
# -----------------------------------------------------------------------------
# Read the Epistorm-Mix survey and estimate one contact matrix per setting
# (Household, School, Work, Other) plus Total, with the same estimator as
# 02_EpistormMix.R. census / props: the 2024 Census share of each age
# group, used for the household fit and to size the population.
cut_fun <- make_cut_fun(cut_breaks)
lev <- levels(cut_fun(0:100))
K   <- length(lev)

ep     <- load_epistorm(cfg$survey_dir, cfg$survey_resp_file,
                        cfg$survey_cont_file)
D_list <- setting_matrices(ep, cut_fun, lev, cfg$settings)
census <- census_by_cut(cut_fun, cfg$census_file)
props  <- cut_props(census, lev)

# -----------------------------------------------------------------------------
# 2. households
# -----------------------------------------------------------------------------
# Households are complete groups. Their age make-ups come from the survey
# (each respondent + their household contacts); fit_households() decides
# how many of each make-up to create so that the population's ages match
# the Census and the household contact matrix matches its target. The
# printed line reports how close the fit is (it should be exact).
tmpl <- household_templates(ep, cut_fun, lev, max_size = cfg$hh_max_size)
# reciprocal for the Census shares
C_hh <- symmetrize_C(D_list$Household, props)
fit  <- fit_households(tmpl, props, C_hh, lambda = lambda_hh,
                       w_people = cfg$hh_w_people)
cat(sprintf(paste0("Household fit: %d of %d survey compositions used; people ",
                   "per age group %.3f-%.3f of Census; cor(fit, target) %.4f, ",
                   "max |diff| %.3f\n"),
            fit$n_types_used, nrow(tmpl$M), min(fit$people_fit),
            max(fit$people_fit), cor(as.vector(fit$C_fit), as.vector(C_hh)),
            max(abs(fit$C_fit - C_hh))))

set.seed(seed)
# Draw whole households (randomly rounded counts) and fill them with
# people, each with a single-year age drawn from the Census.
pop <- households_population(Npeople, tmpl, fit$y, census, lev)
cat("Population:", pop$N, "people in", length(pop$hh_sizes), "households\n")

# -----------------------------------------------------------------------------
# 3. layers
# -----------------------------------------------------------------------------
# Build the four settings on this one population (build_venue_layers() in
# 09_venues.R): households from the drawn households, School and Work
# inside venues (then spillover across venues), Other across everyone.
t0 <- Sys.time()
layers <- build_venue_layers(pop, D_list, rho_boost, ep, cut_fun, venue_spec,
                             order = layer_order, spillover = spillover,
                             rho_baseline = cfg$rho_baseline,
                             totals = block_totals,
                             membership_floor = cfg$membership_floor,
                             person_order = cfg$person_order,
                             block_order = cfg$block_order,
                             freeze_nn = cfg$freeze_nn)
cat("Built", length(layers), "layers in",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")

# Bookkeeping checks; any failure stops the script:
#   check_integrity(): every contact is recorded for both people, nobody
#     has more contacts than their targets, no duplicates or self-contacts
#   layer_overlap():   no pair of people is connected in two settings
for (L in names(layers)) check_integrity(layers[[L]])
stopifnot(layer_overlap(layers) == 0)

# households are complete cliques
hh_edges <- nrow(get_edges_K(layers$Household))
stopifnot(hh_edges == sum(pop$hh_sizes * (pop$hh_sizes - 1) / 2))
cat("Households: all complete cliques; no pair in more than one setting\n")

# -----------------------------------------------------------------------------
# 4. validation
# -----------------------------------------------------------------------------
# The main validation: every simulated person is treated as a survey
# respondent who reports all their contacts, and the survey's own
# estimator is applied. The result is compared with each setting's
# reciprocal target. Read the table as: mean_target vs mean_sim (contacts
# per person), slots_filled (share of target contacts placed), cor and
# max |diff| per cell, and PASS / CHECK (thresholds pass_cor, pass_fill).
# mad_target_data is the reciprocity adjustment (target vs raw survey),
# which is in the data and does not shrink with population size.
mats <- layer_matrices(layers, D_list, pop$age, pop$N_g, cut_fun, lev)
summ <- layer_table(layers, mats, pop$N_g, rho_boost, pass_cor, pass_fill)
cat("\n######## validation: simulated vs target, per setting ########\n")
print(summ)

# venue diagnostics and spillover (spillover_summary() in 10_layer_report.R)
# venues: how many venues each setting has and how many members.
# spillover: share of contacts that link two different venues of the
# same setting. High values mean the venues cannot hold the contacts
# their members need (e.g. rare age groups in a workplace).
venue_diag <- rbindlist(lapply(layer_order, function(L) {
  v <- layers[[L]]$venue_id
  data.table(setting = L,
             venues  = if (is.null(v)) NA else uniqueN(v[!is.na(v)]),
             members = if (is.null(v)) NA else sum(!is.na(v)))
}))
spill <- spillover_summary(layers)
cat("\n######## venues and spillover",
    "(contacts between different venues) ########\n")
print(venue_diag[spill, on = "setting"])
cat("\n######## spillover by school level ########\n")
print(spillover_summary(layers, by = "level"))
cat("\n######## spillover by age group ########\n")
print(dcast(spillover_summary(layers, by = "age"), age_group ~ setting,
            value.var = "spillover_pct"))

# share of each age group with any contact in the setting: survey vs sim
# Membership check: for School and Work this should match the survey
# closely (membership is set from the survey). Other has no membership
# step, so more simulated people have an Other contact than in the
# survey, even though the Other matrix itself matches.
any_tab <- rbindlist(lapply(layer_order, function(L) {
  surv <- membership_probs(ep, cut_fun, lev, L, floor_p = 0)
  deg  <- rowSums(realized_counts(layers[[L]]))
  sim  <- tapply(deg > 0, factor(pop$group, levels = seq_len(K)), mean)
  data.table(setting = L, grp = factor(lev, levels = lev),
             survey = as.numeric(surv), simulated = as.numeric(sim))
}))

# household size: share of people by household size, survey vs simulated
# The survey's household size for a respondent is their number of
# household contacts + 1; sizes of 8 and above are pooled.
hh_n <- as.data.table(ep$cont)[cont_setting == "Household", .N, by = resp_id]
rs <- hh_n[as.data.table(ep$resp), on = "resp_id"][is.na(N), N := 0]
hh_size_tab <- rbind(
  rs[, .(share = sum(weight)), by = .(size = pmin(N + 1, 8))][
    , `:=`(share = share / sum(share), source = "survey (contacts + 1)")],
  data.table(size = pmin(pop$hh_sizes[pop$hh], 8))[
    , .(share = .N / pop$N), by = size][, source := "simulated"]
)

# all matrices (survey, target, simulated) in long form, also saved as
# a csv so results can be compared between runs (cmp the two files)
all_long <- layer_long(mats, lev)
dir.create(cfg$figures_dir, showWarnings = FALSE)
fwrite(all_long, file.path(cfg$figures_dir, "venues_validation.csv"))

# -----------------------------------------------------------------------------
# PLOTS
# -----------------------------------------------------------------------------
# pl$heat:    survey / target / simulated matrices by setting
# pl$diff:    simulated - target (validation) and target - survey
#             (reciprocity adjustment), on one colour scale
# pl$scatter: every matrix cell, simulated vs target
# pl$rows:    mean contacts per person by age group
pl <- layer_plots(all_long, sprintf(", venues, N = %d", pop$N))

# share of each age group with any contact, survey vs simulated
p_any <- ggplot(melt(any_tab, id.vars = c("setting", "grp"),
                     variable.name = "source", value.name = "share")) +
  geom_line(aes(x = grp, y = share, colour = source, group = source)) +
  geom_point(aes(x = grp, y = share, colour = source), size = 0.8) +
  facet_wrap(~ factor(setting, levels = layer_order), nrow = 1) +
  labs(title = "Share of each age group with any contact in the setting",
       x = "Age group", y = "share", colour = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        legend.position = "bottom")

# share of people by household size, survey vs simulated
p_hh <- ggplot(hh_size_tab) +
  geom_col(aes(x = factor(size), y = share, fill = source),
           position = "dodge") +
  scale_x_discrete(labels = function(x) ifelse(x == "8", "8+", x)) +
  labs(title = "Share of people by household size",
       x = "household size", y = "share of people", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")

set.seed(seed)
# A small separate population (about 300 people), only for the network
# picture: at this size individual households and venues are visible.
pop_small <- households_population(300, tmpl, fit$y, census, lev)
layers_small <- build_venue_layers(pop_small, D_list, rho_boost, ep, cut_fun,
                                   venue_spec, order = layer_order,
                                   spillover = spillover,
                                   rho_baseline = cfg$rho_baseline,
                                   totals = block_totals,
                                   membership_floor = cfg$membership_floor,
                                   person_order = cfg$person_order,
                                   block_order = cfg$block_order,
                                   freeze_nn = cfg$freeze_nn)

# write the three PDFs (paths printed at the end)
pdf(file.path(cfg$figures_dir, "venues_validation.pdf"),
    width = 12, height = 16)
print(pl$heat)
print(pl$diff)
dev.off()
pdf(file.path(cfg$figures_dir, "venues_validation_extra.pdf"),
    width = 16, height = 5)
print(pl$scatter)
print(pl$rows)
print(p_any)
print(p_hh)
dev.off()
pdf(file.path(cfg$figures_dir, "venues_network.pdf"),
    width = 10, height = 10)
plot_layers_network(layers_small, sprintf(
  "%d people in households, schools, workplaces (isolates dropped)",
  pop_small$N))
dev.off()

cat("\nPlots in", cfg$figures_dir, ": venues_validation.pdf,",
    "venues_validation_extra.pdf, venues_network.pdf",
    "\nCells: venues_validation.csv\n")
