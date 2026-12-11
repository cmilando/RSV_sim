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

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

source("network_K_cpp/00_people.R")
source("network_K_cpp/01_sampler.R")
source("network_K_cpp/02_validate.R")
source("network_K_cpp/06_epistorm.R")
source("network_K_cpp/07_layers.R")
source("network_K_cpp/09_venues.R")
source("network_K_cpp/10_layer_report.R")
source("network_K_cpp/venue_sizes.R")
source("network_K_cpp/school_system_us.R")   # school levels (edit for other countries)

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
cut_breaks <- CUT_BREAKS_02
Npeople    <- 5000          # approximate: the population is the household members
seed       <- 12245

lambda_hh  <- 1e-5          # pull of the household fit toward the survey mix
rho_boost  <- list(Household = 0,       # households are complete cliques
                   School    = 100,
                   Work      = 100,
                   Other     = 10)
layer_order <- c("Household", "School", "Work", "Other")
# venue sizes (venue_sizes.R): one size for every venue, the venue size of
# the median student (SCHOOL_MEDIAN_SIZE, 658) and median worker
# (WORK_MEDIAN_SIZE, 73). Alternatives: per-venue means (SCHOOL_MEAN_SIZE,
# WORK_MEAN_SIZE) or the full distributions (SCHOOL_SIZES, WORK_SIZES).
# School: one set of venues per level of the school system
# (school_system_us.R: child care, elementary, middle, high, college).
# Work: one size for every workplace.
venue_spec <- list(School = list(system = SCHOOL_SYSTEM_US),
                   Work   = list(sizes = WORK_MEDIAN_SIZE, max_size = Inf))
block_totals <- "expected"   # or "poisson"
# spillover: slots a venue cannot fill are filled with members of OTHER
# venues of the same setting. These can be read as contacts with people
# outside the workplace (or school) who interact with someone there, e.g.
# customers, clients, delivery or visitors. share_within_venue in the
# output says how many contacts stay inside the venue.
spillover  <- TRUE

pass_cor  <- 0.99
pass_fill <- 0.99

# -----------------------------------------------------------------------------
# 1. survey matrices
# -----------------------------------------------------------------------------
cut_fun <- make_cut_fun(cut_breaks)
lev <- levels(cut_fun(0:100))
K   <- length(lev)

ep     <- load_epistorm()
D_list <- setting_matrices(ep, cut_fun, lev)
census <- census_by_cut(cut_fun)
props  <- cut_props(census, lev)

# -----------------------------------------------------------------------------
# 2. households
# -----------------------------------------------------------------------------
tmpl <- household_templates(ep, cut_fun, lev)
C_hh <- symmetrize_C(D_list$Household, props)       # reciprocal for Census shares
fit  <- fit_households(tmpl, props, C_hh, lambda = lambda_hh)
cat(sprintf(paste0("Household fit: %d of %d survey compositions used; people ",
                   "per age group %.3f-%.3f of Census; cor(fit, target) %.4f, ",
                   "max |diff| %.3f\n"),
            fit$n_types_used, nrow(tmpl$M), min(fit$people_fit),
            max(fit$people_fit), cor(as.vector(fit$C_fit), as.vector(C_hh)),
            max(abs(fit$C_fit - C_hh))))

set.seed(seed)
pop <- households_population(Npeople, tmpl, fit$y, census, lev)
cat("Population:", pop$N, "people in", length(pop$hh_sizes), "households\n")

# -----------------------------------------------------------------------------
# 3. layers
# -----------------------------------------------------------------------------
t0 <- Sys.time()
layers <- build_venue_layers(pop, D_list, rho_boost, ep, cut_fun, venue_spec,
                             order = layer_order, spillover = spillover,
                             totals = block_totals)
cat("Built", length(layers), "layers in",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")

for (L in names(layers)) check_integrity(layers[[L]])
stopifnot(layer_overlap(layers) == 0)

# households are complete cliques
hh_edges <- nrow(get_edges_K(layers$Household))
stopifnot(hh_edges == sum(pop$hh_sizes * (pop$hh_sizes - 1) / 2))
cat("Households: all complete cliques; no pair in more than one setting\n")

# -----------------------------------------------------------------------------
# 4. validation
# -----------------------------------------------------------------------------
mats <- layer_matrices(layers, D_list, pop$age, pop$N_g, cut_fun, lev)
summ <- layer_table(layers, mats, pop$N_g, rho_boost, pass_cor, pass_fill)
cat("\n######## validation: simulated vs target, per setting ########\n")
print(summ)

# venue diagnostics
venue_diag <- rbindlist(lapply(layer_order, function(L) {
  net <- layers[[L]]
  v <- net$venue_id
  real <- sum(realized_counts(net))
  data.table(
    setting      = L,
    venues       = if (is.null(v)) NA else uniqueN(v[!is.na(v)]),
    members      = if (is.null(v)) NA else sum(!is.na(v)),
    mean_venue_size_per_member = if (is.null(v)) NA else
      round(mean(table(v)[as.character(v[!is.na(v)])]), 1),
    share_within_venue = if (is.null(v)) NA else round(net$within_venue / real, 3)
  )
}))
cat("\n######## venues ########\n")
print(venue_diag)

# school venues by level: members, venues, share of their contacts in-venue
sch   <- layers$School
v     <- sch$venue_id
vlev  <- attr(v, "level")
e_sch <- get_edges_K(sch)
inside <- !is.na(v[e_sch$from]) & v[e_sch$from] == v[e_sch$to]
school_levels <- rbindlist(lapply(SCHOOL_SYSTEM_US$level, function(l) {
  mem <- which(!is.na(v) & vlev[v] == l)
  touch <- e_sch$from %in% mem | e_sch$to %in% mem
  data.table(level = l,
             venue_size = SCHOOL_SYSTEM_US$venue_size[SCHOOL_SYSTEM_US$level == l],
             members = length(mem),
             venues = uniqueN(v[mem]),
             contacts = sum(touch),
             share_within_venue = round(mean(inside[touch]), 3))
}))
cat("\n######## school venues by level ########\n")
print(school_levels)

# share of each age group with any contact in the setting: survey vs sim
any_tab <- rbindlist(lapply(layer_order, function(L) {
  surv <- membership_probs(ep, cut_fun, lev, L, floor_p = 0)
  deg  <- rowSums(realized_counts(layers[[L]]))
  sim  <- tapply(deg > 0, factor(pop$group, levels = seq_len(K)), mean)
  data.table(setting = L, grp = factor(lev, levels = lev),
             survey = as.numeric(surv), simulated = as.numeric(sim))
}))

# household size: share of people by household size, survey vs simulated
hh_n <- as.data.table(ep$cont)[cont_setting == "Household", .N, by = resp_id]
rs <- hh_n[as.data.table(ep$resp), on = "resp_id"][is.na(N), N := 0]
hh_size_tab <- rbind(
  rs[, .(share = sum(weight)), by = .(size = pmin(N + 1, 8))][
    , `:=`(share = share / sum(share), source = "survey (contacts + 1)")],
  data.table(size = pmin(pop$hh_sizes[pop$hh], 8))[
    , .(share = .N / pop$N), by = size][, source := "simulated"]
)

all_long <- layer_long(mats, lev)
dir.create("network_K_cpp/figures", showWarnings = FALSE)
fwrite(all_long, "network_K_cpp/figures/venues_validation.csv")

# -----------------------------------------------------------------------------
# PLOTS
# -----------------------------------------------------------------------------
pl <- layer_plots(all_long, sprintf(", venues, N = %d", pop$N))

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

p_hh <- ggplot(hh_size_tab) +
  geom_col(aes(x = factor(size), y = share, fill = source),
           position = "dodge") +
  scale_x_discrete(labels = function(x) ifelse(x == "8", "8+", x)) +
  labs(title = "Share of people by household size",
       x = "household size", y = "share of people", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")

set.seed(seed)
pop_small <- households_population(300, tmpl, fit$y, census, lev)
layers_small <- build_venue_layers(pop_small, D_list, rho_boost, ep, cut_fun,
                                   venue_spec, order = layer_order,
                                   spillover = spillover, totals = block_totals)

pdf("network_K_cpp/figures/venues_validation.pdf", width = 12, height = 16)
print(pl$heat)
print(pl$diff)
dev.off()
pdf("network_K_cpp/figures/venues_validation_extra.pdf", width = 16, height = 5)
print(pl$scatter)
print(pl$rows)
print(p_any)
print(p_hh)
dev.off()
pdf("network_K_cpp/figures/venues_network.pdf", width = 10, height = 10)
plot_layers_network(layers_small, sprintf(
  "%d people in households, schools, workplaces (isolates dropped)",
  pop_small$N))
dev.off()

cat("\nPlots: network_K_cpp/figures/venues_validation.pdf,",
    "venues_validation_extra.pdf, venues_network.pdf",
    "\nCells: network_K_cpp/figures/venues_validation.csv\n")
