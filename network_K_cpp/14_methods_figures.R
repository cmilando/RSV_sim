# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# FIGURES FOR METHODS.md / METHODS.pdf
#
# Run from the repo root:  Rscript network_K_cpp/14_methods_figures.R
#
# Rebuilds the same ~100,000-person population as vignette_100k.Rmd (same
# seed and settings) and saves PNG figures to network_K_cpp/figures/methods/:
#   fig_survey_matrices.png   survey contact matrices per setting
#   fig_validation_heat.png   survey / target / simulated matrices
#   fig_validation_diff.png   simulated - target, and target - survey
#   fig_validation_scatter.png every cell, simulated vs target
#   fig_validation_rows.png   mean contacts by age, per setting
#   fig_any_contact.png       share with any contact by age, per setting
#   fig_population.png        age distribution and household sizes
#   fig_spillover_age.png     % of School / Work contacts that are
#                             spillover, by age
# The network pictures (fig_networks.png, fig_network_combined.png) come from
# 12_plot_layers.R, which this script runs at the end.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

# Function files (nothing runs until called). 01_sampler.R compiles the
# C++ sampler the first time it is sourced in a session.
# 00_config.R holds every file input and model decision (list `cfg`)
source("network_K_cpp/00_config.R")
for (f in c("00_people.R", "01_sampler.R", "02_validate.R", "06_epistorm.R",
            "07_layers.R", "09_venues.R", "10_layer_report.R")) {
  source(file.path("network_K_cpp", f))
}

# -----------------------------------------------------------------------------
# PARAMETERS: from 00_config.R, the same settings the vignette uses
# -----------------------------------------------------------------------------
# The vignette and this script both read 00_config.R, so the figures and
# the numbers in METHODS.md describe the same population. See 00_config.R
# for what each parameter does.
n_people    <- cfg$n_people
seed        <- cfg$seed
rho_boost   <- cfg$rho_boost
layer_order <- cfg$layer_order
venue_spec  <- cfg$venue_spec
lambda_hh   <- cfg$hh_lambda

# All figures go to figures/methods/, which METHODS.md refers to.
# save_png(): save a ggplot at a fixed size (inches) and 200 dpi on a
# white background, so the PDF looks the same on every run.
out_dir <- cfg$methods_fig_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_png <- function(p, name, width, height) {
  ggsave(file.path(out_dir, name), p, width = width, height = height,
         dpi = 200, bg = "white")
}

# -----------------------------------------------------------------------------
# build
# -----------------------------------------------------------------------------
# The full model, as in the vignette: survey matrices, household fit,
# households and people, then the four settings. With 100,000 people
# this takes about 10-20 seconds.
ep      <- load_epistorm(cfg$survey_dir, cfg$survey_resp_file,
                         cfg$survey_cont_file)
cut_fun <- make_cut_fun(cfg$cut_breaks)
lev     <- levels(cut_fun(0:100))
K       <- length(lev)
D_list  <- setting_matrices(ep, cut_fun, lev, cfg$settings)
census  <- census_by_cut(cut_fun, cfg$census_file)
props   <- cut_props(census, lev)

tmpl <- household_templates(ep, cut_fun, lev, max_size = cfg$hh_max_size)
fit  <- fit_households(tmpl, props, symmetrize_C(D_list$Household, props),
                       lambda = lambda_hh, w_people = cfg$hh_w_people)

set.seed(seed)
pop <- households_population(n_people, tmpl, fit$y, census, lev)
layers <- build_venue_layers(pop, D_list, rho_boost, ep, cut_fun, venue_spec,
                             order = layer_order,
                             spillover = cfg$spillover,
                             rho_baseline = cfg$rho_baseline,
                             totals = cfg$block_totals,
                             membership_floor = cfg$membership_floor,
                             person_order = cfg$person_order,
                             block_order = cfg$block_order,
                             freeze_nn = cfg$freeze_nn)
# survey, target and simulated matrices per setting, and the standard
# validation plots (layer_plots() in 10_layer_report.R)
mats <- layer_matrices(layers, D_list, pop$age, pop$N_g, cut_fun, lev)
all_long <- layer_long(mats, lev)
pl <- layer_plots(all_long, sprintf(", N = %s", format(pop$N, big.mark = ",")))
cat("Population", pop$N, "\n")

# 17 age-group labels per axis: small, rotated text keeps them readable
small_axes <- theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
                    axis.text.y = element_text(size = 5))

# -----------------------------------------------------------------------------
# survey matrices
# -----------------------------------------------------------------------------
# Figure 1 of METHODS.md: the Epistorm-Mix matrices themselves
surv <- all_long[what == "data (02_EpistormMix)"]
p_surv <- ggplot(surv) +
  geom_tile(aes(resp_grp, cont_grp, fill = ncont)) +
  facet_wrap(~ setting, nrow = 1) +
  scale_fill_viridis_c(trans = "sqrt") +
  coord_fixed() +
  labs(x = "Respondent age", y = "Contact age",
       fill = "contacts\n(sqrt scale)") +
  theme_bw() + small_axes
save_png(p_surv, "fig_survey_matrices.png", 13, 3.6)

# -----------------------------------------------------------------------------
# validation
# -----------------------------------------------------------------------------
# Matrices, differences, per-cell scatter and row sums. Titles are
# removed because METHODS.md gives each figure a caption. The difference
# figure's panel titles are shortened so they fit their columns.
save_png(pl$heat + labs(title = NULL) + small_axes,
         "fig_validation_heat.png", 10, 11.5)
short_vs <- c(
  "VALIDATION: simulated - target (reciprocal)" = "Simulated - target",
  "CONTEXT: target - survey data (reciprocity adjustment)" =
    "Target - survey (reciprocity)")
save_png(pl$diff + labs(title = NULL) + small_axes +
           facet_grid(setting ~ vs, labeller = labeller(vs = short_vs)),
         "fig_validation_diff.png", 10, 11.5)
save_png(pl$scatter + labs(title = NULL), "fig_validation_scatter.png", 13, 3.2)
save_png(pl$rows + labs(title = NULL) + small_axes,
         "fig_validation_rows.png", 13, 3.8)

# Share of each age group with any contact in each setting: the survey
# (weighted share of respondents) vs the simulated population.
any_tab <- rbindlist(lapply(layer_order, function(L) {
  sv  <- membership_probs(ep, cut_fun, lev, L, floor_p = 0)
  deg <- rowSums(realized_counts(layers[[L]]))
  sim <- tapply(deg > 0, factor(pop$group, levels = seq_len(K)), mean)
  data.table(setting = factor(L, levels = layer_order),
             grp = factor(lev, levels = lev),
             survey = as.numeric(sv), simulated = as.numeric(sim))
}))
p_any <- ggplot(melt(any_tab, id.vars = c("setting", "grp"),
                     variable.name = "source", value.name = "share")) +
  geom_line(aes(grp, share, colour = source, group = source)) +
  geom_point(aes(grp, share, colour = source), size = 0.7) +
  facet_wrap(~ setting, nrow = 1) +
  labs(x = "Age group", y = "share with any contact", colour = NULL) +
  theme_bw() + small_axes + theme(legend.position = "bottom")
save_png(p_any, "fig_any_contact.png", 13, 3.6)

# spillover by age group (spillover_summary() in 10_layer_report.R)
sp_age <- spillover_summary(layers, by = "age")[
  setting %in% c("School", "Work")]
p_sp <- ggplot(sp_age, aes(age_group, spillover_pct, fill = setting)) +
  geom_col(position = "dodge") +
  labs(x = "Age group", y = "% of contacts that are spillover", fill = NULL) +
  theme_bw() + small_axes + theme(legend.position = "bottom")
save_png(p_sp, "fig_spillover_age.png", 10, 3.6)
# the tables quoted in the Results section of METHODS.md
spill_tab   <- spillover_summary(layers)
spill_level <- spillover_summary(layers, by = "level")
print(spill_tab); print(spill_level)

# population: ages and household sizes
# Age distribution (simulated vs Census) and people by household size
# (simulated vs survey); the two panels are saved side by side.
age_check <- data.table(grp = factor(lev, levels = lev),
                        `2024 Census` = as.numeric(props),
                        simulated = as.numeric(pop$N_g / pop$N))
p_age <- ggplot(melt(age_check, id.vars = "grp")) +
  geom_col(aes(grp, value, fill = variable), position = "dodge") +
  labs(title = "Age distribution", x = NULL, y = "share of people",
       fill = NULL) +
  theme_bw() + small_axes + theme(legend.position = "bottom")
hh_n <- as.data.table(ep$cont)[cont_setting == "Household", .N, by = resp_id]
rs <- hh_n[as.data.table(ep$resp), on = "resp_id"][is.na(N), N := 0]
hh_sizes <- rbind(
  rs[, .(share = sum(weight)), by = .(size = pmin(N + 1, 8))][
    , `:=`(share = share / sum(share), source = "survey (contacts + 1)")],
  data.table(size = pmin(pop$hh_sizes[pop$hh], 8))[
    , .(share = .N / pop$N), by = size][, source := "simulated"])
p_hh <- ggplot(hh_sizes) +
  geom_col(aes(factor(size), share, fill = source), position = "dodge") +
  scale_x_discrete(labels = function(x) ifelse(x == "8", "8+", x)) +
  labs(title = "People by household size", x = "household size",
       y = "share of people", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
png(file.path(out_dir, "fig_population.png"), width = 12, height = 4,
    units = "in", res = 200)
gridExtra::grid.arrange(p_age, p_hh, nrow = 1, widths = c(1.4, 1))
dev.off()

# -----------------------------------------------------------------------------
# network pictures (small population): 12_plot_layers.R
# -----------------------------------------------------------------------------
# 12_plot_layers.R builds its own small population (about 600 people)
# and saves fig_networks.png and fig_network_combined.png. It reuses
# some variable names (pop, layers), so it is run last.
source("network_K_cpp/12_plot_layers.R")
cat("Figures in", out_dir, ":\n")
print(list.files(out_dir))
