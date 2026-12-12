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

for (f in c("00_people.R", "01_sampler.R", "02_validate.R", "06_epistorm.R",
            "07_layers.R", "09_venues.R", "10_layer_report.R",
            "venue_sizes.R", "school_system_us.R")) {
  source(file.path("network_K_cpp", f))
}

# same settings as vignette_100k.Rmd
n_people    <- 100000
seed        <- 12245
rho_boost   <- list(Household = 0, School = 100, Work = 100, Other = 10)
layer_order <- c("Household", "School", "Work", "Other")
venue_spec  <- list(School = list(system = SCHOOL_SYSTEM_US),
                    Work   = list(sizes = WORK_MEDIAN_SIZE, max_size = Inf))
lambda_hh   <- 1e-5

out_dir <- "network_K_cpp/figures/methods"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_png <- function(p, name, width, height) {
  ggsave(file.path(out_dir, name), p, width = width, height = height,
         dpi = 200, bg = "white")
}

# -----------------------------------------------------------------------------
# build
# -----------------------------------------------------------------------------
ep      <- load_epistorm()
cut_fun <- make_cut_fun(CUT_BREAKS_02)
lev     <- levels(cut_fun(0:100))
K       <- length(lev)
D_list  <- setting_matrices(ep, cut_fun, lev)
census  <- census_by_cut(cut_fun)
props   <- cut_props(census, lev)

tmpl <- household_templates(ep, cut_fun, lev)
fit  <- fit_households(tmpl, props, symmetrize_C(D_list$Household, props),
                       lambda = lambda_hh)

set.seed(seed)
pop <- households_population(n_people, tmpl, fit$y, census, lev)
layers <- build_venue_layers(pop, D_list, rho_boost, ep, cut_fun, venue_spec,
                             order = layer_order, spillover = TRUE,
                             totals = "expected")
mats <- layer_matrices(layers, D_list, pop$age, pop$N_g, cut_fun, lev)
all_long <- layer_long(mats, lev)
pl <- layer_plots(all_long, sprintf(", N = %s", format(pop$N, big.mark = ",")))
cat("Population", pop$N, "\n")

small_axes <- theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
                    axis.text.y = element_text(size = 5))

# -----------------------------------------------------------------------------
# survey matrices
# -----------------------------------------------------------------------------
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
spill_tab   <- spillover_summary(layers)
spill_level <- spillover_summary(layers, by = "level")
print(spill_tab); print(spill_level)

# population: ages and household sizes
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
source("network_K_cpp/12_plot_layers.R")
cat("Figures in", out_dir, ":\n")
print(list.files(out_dir))
