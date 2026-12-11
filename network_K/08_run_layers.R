# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SETTING LAYERS: build one network per Epistorm-Mix setting and validate
#
# Run from the repo root:  Rscript network_K/08_run_layers.R
#
#   1. Epistorm-Mix contact matrix per setting (Household, School, Work,
#      Other) and Total, with the 02_EpistormMix.R method. Check that the
#      settings add up to Total.
#   2. One population (age groups + single-year ages from the 2024 Census).
#   3. One layer per setting (07_layers.R): reciprocal target from that
#      setting's matrix, block targets, its own rho_boost, no pair in more
#      than one setting.
#   4. Every simulated person reports all contacts, with the layer as the
#      contact setting. The 02 method is applied per setting and for Total.
#   5. VALIDATION per setting and for Total: simulated vs target (reciprocal).
#      CONTEXT: target vs survey (reciprocity adjustment).
#
# Output: figures/layers_validation.pdf, figures/layers_validation.csv
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

source("network_K/00_people.R")
source("network_K/01_sampler.R")
source("network_K/02_validate.R")
source("network_K/06_epistorm.R")
source("network_K/07_layers.R")
source("network_K/10_layer_report.R")

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
cut_breaks <- CUT_BREAKS_02            # 02_EpistormMix.R groups, K = 17
Npeople    <- 5000
seed       <- 12245

# closure per setting (per shared contact, within the layer). Scalars here;
# a K x K matrix also works for any setting.
rho_boost <- list(Household = 1000,
                  School    = 100,
                  Work      = 100,
                  Other     = 10)
layer_order <- c("Household", "School", "Work", "Other")  # build order

# block totals: "expected" (no Poisson noise in each block's total, so the
# matrix stays on target) or "poisson" (earlier behaviour)
block_totals <- "expected"

pass_cor  <- 0.99
pass_fill <- 0.99

# -----------------------------------------------------------------------------
# 1. survey matrices
# -----------------------------------------------------------------------------
cut_fun <- make_cut_fun(cut_breaks)
lev <- levels(cut_fun(0:100))
K   <- length(lev)

ep <- load_epistorm()
D_list <- setting_matrices(ep, cut_fun, lev)

D_sum <- Reduce(`+`, D_list[EPISTORM_SETTINGS])
stopifnot(isTRUE(all.equal(D_sum, D_list$Total)))
cat("Survey: settings add up to Total\n")
cat("Survey mean contacts per person (population-weighted):\n")

census <- census_by_cut(cut_fun)
props  <- cut_props(census, lev)
print(round(sapply(D_list, function(D) sum(rowSums(D) * props)), 2))

# -----------------------------------------------------------------------------
# 2-3. population and layers
# -----------------------------------------------------------------------------
set.seed(seed)
pop <- make_population(Npeople, census, lev)

t0 <- Sys.time()
layers <- build_layers(pop, D_list, rho_boost, order = layer_order,
                       totals = block_totals)
cat("Built", length(layers), "layers in",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")

for (L in names(layers)) check_integrity(layers[[L]])
n_overlap <- layer_overlap(layers)
cat("Pairs connected in more than one setting:", n_overlap, "\n")
stopifnot(n_overlap == 0)

# -----------------------------------------------------------------------------
# 4-5. apply the 02 method to the simulated population; validation table
# (functions in 10_layer_report.R)
# -----------------------------------------------------------------------------
mats <- layer_matrices(layers, D_list, pop$age, pop$N_g, cut_fun, lev)
summ <- layer_table(layers, mats, pop$N_g, rho_boost, pass_cor, pass_fill)
cat("\n######## validation: simulated vs target, per setting ########\n")
print(summ)

all_long <- layer_long(mats, lev)
dir.create("network_K/figures", showWarnings = FALSE)
fwrite(all_long, "network_K/figures/layers_validation.csv")

# -----------------------------------------------------------------------------
# PLOTS
# -----------------------------------------------------------------------------
pl <- layer_plots(all_long, sprintf(", N = %d", Npeople))

# small multilayer network, edges coloured by setting
set.seed(seed)
pop_small <- make_population(300, census, lev)
layers_small <- build_layers(pop_small, D_list, rho_boost, order = layer_order,
                             totals = block_totals)

pdf("network_K/figures/layers_validation.pdf", width = 12, height = 16)
print(pl$heat)
print(pl$diff)
dev.off()
pdf("network_K/figures/layers_validation_extra.pdf", width = 16, height = 5)
print(pl$scatter)
print(pl$rows)
dev.off()
pdf("network_K/figures/layers_network.pdf", width = 10, height = 10)
plot_layers_network(layers_small,
                    "300 people, edges coloured by setting (isolates dropped)")
dev.off()

cat("\nPlots: network_K/figures/layers_validation.pdf,",
    "layers_validation_extra.pdf, layers_network.pdf",
    "\nCells: network_K/figures/layers_validation.csv\n")
