# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VALIDATION: survey contact matrix vs the same method on a simulated network
#
# Run from the repo root:  Rscript network_K/05_validate_vs_epistorm.R
#
#   1. DATA: the age-group contact matrix from 02_EpistormMix.R
#      (age_matrix_s_fct, ncont = weighted contacts / weighted respondents).
#      The method is rewritten as a function, epistorm_fct_matrix(), and
#      checked against 02_EpistormMix.R itself (step 1b).
#   2. BUILD: a clustered network with the network_K sampler. Targets come
#      from the SAME data matrix (made reciprocal for the simulated group
#      sizes), and each person gets a single-year age from the 2024 Census
#      within their group.
#   3. SIM: every simulated person is treated as a survey respondent
#      (weight = 1) reporting all of their network contacts, and
#      epistorm_fct_matrix() is applied to them.
#   4. COMPARE, cell by cell, for several rho_boost values:
#        VALIDATION: simulated vs target (the reciprocal matrix the network
#                    was built from). This is the pass/fail check.
#        CONTEXT:    target vs data. An undirected network must have
#                    N_g C[g,h] = N_h C[h,g]; the survey does not, so the
#                    target differs from the survey by the reciprocity
#                    adjustment (symmetrize_C). No population size fixes this.
#      Output: figures/validate_vs_epistorm.pdf and a csv.
#
# Note on bins: 02_EpistormMix.R uses cut(breaks = c(seq(0, 80, 5), 120),
# include.lowest = TRUE), which is right-closed: [0,5], (5,10], ..., (80,120].
# Total-M-by5_80-df.csv is labelled 0-4, 5-9, ... . This script uses the 02
# cut throughout so data and simulation are binned identically.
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

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
xdir       <- "~/Documents/GitHub/Epistorm-Mix/tutorials/data-analysis/data/"
setting    <- "Total"       # or "household", "work", "school", "other"

# age groups, in the 02_EpistormMix.R style (right-closed cut breaks)
cut_breaks   <- c(seq(0, 80, by = 5), 120)    # same as 02 -> K = 17
# cut_breaks <- c(0, 4, 19, 64, 120)          # coarser: [0,4] (4,19] (19,64] (64,120]

Npeople      <- 5000
rho_set      <- c(0, 100, 1000)
seed         <- 12245
check_vs_02  <- TRUE        # step 1b: rerun 02_EpistormMix.R and compare
targets_method <- "block"   # "block" (edge counts per group pair) or "person"
compare_person <- TRUE      # also run "person" targets for the summary table
pass_cor     <- 0.99        # validation passes if cor(sim, target) >= this
pass_fill    <- 0.99        # ... and this share of target slots is filled

cut_fun <- function(age_vec) cut(age_vec, breaks = cut_breaks,
                                 include.lowest = TRUE)

# /////////////////////////////////////////////////////////////////////////////
# 1. THE 02_EpistormMix.R METHOD AS A FUNCTION
# /////////////////////////////////////////////////////////////////////////////
# resp: resp_id, resp_age, weight
# cont: resp_id, cont_age, cont_setting
# returns long table: resp_grp, cont_grp, weighted_sum, n, ncont
epistorm_fct_matrix <- function(resp, cont, cut_fun, setting = "Total") {
  resp <- as.data.table(copy(resp))
  cont <- as.data.table(copy(cont))

  resp[, resp_grp := cut_fun(resp_age)]
  n_fct <- resp[, .(n = sum(weight, na.rm = TRUE)), by = resp_grp]

  cont[, cont_grp := cut_fun(cont_age)]
  cont <- cont[!is.na(cont_setting) & !is.na(cont_age)]

  m <- resp[cont, on = "resp_id"]
  if (setting == "Total") {
    m[, binary_col := 1]
  } else {
    m[, binary_col := as.numeric(tolower(cont_setting) == tolower(setting))]
  }

  grid <- setDT(expand.grid(resp_grp = levels(m$resp_grp),
                            cont_grp = levels(m$cont_grp)))
  s <- m[, .(weighted_sum = sum(weight * binary_col, na.rm = TRUE)),
         by = .(cont_grp, resp_grp)]
  s <- s[grid, on = c("cont_grp", "resp_grp")]
  s[is.na(weighted_sum), weighted_sum := 0]
  s <- s[n_fct, on = "resp_grp"]
  s[, ncont := weighted_sum / n]
  s[]
}

# long table -> K x K matrix (rows = respondent group, cols = contact group)
to_matrix <- function(s, lev) {
  M <- matrix(0, length(lev), length(lev), dimnames = list(lev, lev))
  M[cbind(match(as.character(s$resp_grp), lev),
          match(as.character(s$cont_grp), lev))] <- s$ncont
  M
}

# -----------------------------------------------------------------------------
# 1a. data matrix
# -----------------------------------------------------------------------------
resp_imp <- read.csv(file.path(xdir, "imputed_resp.csv"))
cont_imp <- read.csv(file.path(xdir, "imputed_cont.csv"))

lev <- levels(cut_fun(0:100))
K   <- length(lev)
data_long <- epistorm_fct_matrix(resp_imp, cont_imp, cut_fun, setting)
D <- to_matrix(data_long, lev)
cat("K =", K, "groups:", lev, "\n")

# -----------------------------------------------------------------------------
# 1b. check the function against 02_EpistormMix.R itself
# Runs 02 up to the line that computes age_matrix_s_fct$ncont, with xenv set
# to `setting` (02 hard-codes "household" after "Total"). The GAM fit and
# predict() are skipped; they do not feed age_matrix_s_fct.
# Only meaningful when cut_breaks is the 02 default.
# -----------------------------------------------------------------------------
if (check_vs_02 && identical(cut_breaks, c(seq(0, 80, by = 5), 120))) {
  e02 <- new.env()
  exprs <- parse("02_EpistormMix.R")
  for (ex in exprs) {
    txt <- paste(deparse(ex), collapse = " ")
    if (grepl("^xenv (=|<-)", txt)) { e02$xenv <- setting; next }
    if (grepl("gam\\(|predict\\(", txt)) next
    eval(ex, envir = e02)
    if (grepl("age_matrix_s_fct\\[, `?:=`?\\(ncont", txt)) break
  }
  ref <- e02$age_matrix_s_fct
  ref <- data.table(resp_grp = ref$resp_age_by5_80,
                    cont_grp = ref$cont_age_by5_80, ncont = ref$ncont)
  D02 <- to_matrix(ref, lev)
  stopifnot(isTRUE(all.equal(D, D02)))
  cat("1b: epistorm_fct_matrix() matches age_matrix_s_fct from 02_EpistormMix.R",
      "(setting =", setting, ")\n")
}

# /////////////////////////////////////////////////////////////////////////////
# 2. BUILD: population with single-year ages, targets from the data matrix
# /////////////////////////////////////////////////////////////////////////////
census <- read.csv("nc-est2024-agesex-res.csv")
census <- census[census$SEX == 0 & census$AGE < 999, c("AGE", "POPESTIMATE2024")]
census$grp <- as.integer(cut_fun(census$AGE))

props <- tapply(census$POPESTIMATE2024, census$grp, sum)
props <- setNames(as.numeric(props / sum(props)), lev)

make_sim <- function(N, rho_boost, seed, targets = c("block", "person")) {
  targets <- match.arg(targets)
  set.seed(seed)
  N_g   <- group_counts(N, props)
  C     <- symmetrize_C(D, N_g)                 # reciprocity for sim sizes
  group <- sample(rep(seq_len(K), N_g))

  # single-year age within the group, Census-weighted
  age <- integer(N)
  for (g in seq_len(K)) {
    cg <- census[census$grp == g, ]
    who <- which(group == g)
    age[who] <- cg$AGE[sample.int(nrow(cg), length(who), replace = TRUE,
                                  prob = cg$POPESTIMATE2024)]
  }

  # "block": edges per pair of groups, so both sides ask for the same number
  # "person": independent Poisson per person (leaves ~5% of slots unfilled)
  target <- if (targets == "block") draw_targets_blocks(group, C) else
    draw_targets(group, C)
  net <- build_people(group, target)
  build_network(net, rho_baseline = 1, rho_boost = rho_boost)
  net$age <- age
  net$C <- C
  net$N_g <- N_g
  net
}

# network -> survey-style tables (each person reports all their contacts)
net_to_survey <- function(net) {
  resp <- data.table(resp_id = seq_len(net$N), resp_age = net$age, weight = 1)
  cont <- rbindlist(lapply(net$people, function(p) {
    js <- unlist(p$contacts)
    if (length(js) == 0) return(NULL)
    data.table(resp_id = p$id, cont_age = net$age[js], cont_setting = "sim")
  }))
  list(resp = resp, cont = cont)
}

# /////////////////////////////////////////////////////////////////////////////
# 3-4. SIMULATE, APPLY THE METHOD, COMPARE
# /////////////////////////////////////////////////////////////////////////////
long_of <- function(M, what, rho = NA) {
  data.table(resp_grp = factor(rep(lev, times = K), levels = lev),
             cont_grp = factor(rep(lev, each = K), levels = lev),
             ncont = as.vector(M), what = what, rho_boost = rho)
}

results <- list()
summary_rows <- list()
methods_run <- unique(c(targets_method, if (compare_person) "person"))
for (tm in methods_run) for (rb in rho_set) {
  net <- make_sim(Npeople, rb, seed, targets = tm)
  check_integrity(net)
  sv  <- net_to_survey(net)
  S   <- to_matrix(epistorm_fct_matrix(sv$resp, sv$cont, cut_fun, "Total"), lev)
  Cm  <- net$C
  cl  <- clustering_summary(net, max_clique = FALSE)

  # target slots asked for by g toward h vs by h toward g (block: equal)
  Tgh <- rowsum(net$target, net$group, reorder = TRUE)
  asym <- max(abs(Tgh - t(Tgh)))

  fill   <- sum(realized_counts(net)) / sum(net$target)
  cor_st <- cor(as.vector(S), as.vector(Cm))
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    targets            = tm,
    rho_boost          = rb,
    transitivity       = round(cl$global_transitivity, 3),
    max_slot_asymmetry = asym,
    slots_filled       = round(fill, 3),
    # validation: simulated vs target
    mean_contacts_target = round(sum(Cm * net$N_g) / sum(net$N_g), 2),
    mean_contacts_sim    = round(mean(rowSums(realized_counts(net))), 2),
    cor_sim_target     = round(cor_st, 3),
    mad_sim_target     = round(mean(abs(S - Cm)), 3),
    max_sim_target     = round(max(abs(S - Cm)), 3),
    result             = ifelse(cor_st >= pass_cor && fill >= pass_fill,
                                "PASS", "CHECK"),
    # context: reciprocity adjustment, target vs survey
    mad_target_data    = round(mean(abs(Cm - D)), 3),
    max_target_data    = round(max(abs(Cm - D)), 3)
  )

  if (tm != targets_method) next

  results[[length(results) + 1]] <- rbind(
    long_of(D,  "data (02_EpistormMix)", rb),
    long_of(Cm, "target (reciprocal)",   rb),
    long_of(S,  "simulated network",     rb)
  )

  cat("\n######## targets =", tm, " rho_boost =", rb, "########\n")
  cat("row sums (mean contacts per person, by respondent group)\n")
  print(round(rbind(target = rowSums(Cm), simulated = rowSums(S),
                    `survey data` = rowSums(D)), 2))
}
summary_tab <- do.call(rbind, summary_rows)
cat("\n######## summary ########\n")
cat("validation = simulated vs target (reciprocal input matrix);",
    "target_data = size of the reciprocity adjustment\n")
print(summary_tab, row.names = FALSE)

all_long <- rbindlist(results)
what_levels <- c("data (02_EpistormMix)", "target (reciprocal)",
                 "simulated network")
all_long[, what := factor(what, levels = what_levels)]
dir.create("network_K/figures", showWarnings = FALSE)
fwrite(all_long, "network_K/figures/validate_vs_epistorm.csv")

# -----------------------------------------------------------------------------
# PLOTS
# -----------------------------------------------------------------------------
heat <- function(dt, title) {
  ggplot(dt) +
    geom_tile(aes(x = resp_grp, y = cont_grp, fill = ncont)) +
    facet_wrap(~ what, nrow = 1) +
    scale_fill_viridis_c() +
    coord_fixed() +
    labs(title = title, x = "Respondent age", y = "Contact age",
         fill = "contacts") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
}

# left: validation (simulated - target); right: reciprocity adjustment
# (target - data). Same colour scale, so the sizes can be compared.
# simulated - data is the sum of the two.
diff_heat <- function(dt, title) {
  w <- dcast(dt, resp_grp + cont_grp ~ what, value.var = "ncont")
  d <- rbind(
    w[, .(resp_grp, cont_grp, diff = `simulated network` - `target (reciprocal)`,
          vs = "VALIDATION: simulated - target (reciprocal)")],
    w[, .(resp_grp, cont_grp, diff = `target (reciprocal)` - `data (02_EpistormMix)`,
          vs = "CONTEXT: target - survey data (reciprocity adjustment)")]
  )
  d[, vs := factor(vs, levels = unique(vs))]   # validation panel first
  lim <- max(abs(d$diff))
  ggplot(d) +
    geom_tile(aes(x = resp_grp, y = cont_grp, fill = diff)) +
    facet_wrap(~ vs, nrow = 1) +
    scale_fill_gradient2(limits = c(-lim, lim)) +
    coord_fixed() +
    labs(title = title, x = "Respondent age", y = "Contact age",
         fill = "difference") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7))
}

wide <- dcast(all_long, resp_grp + cont_grp + rho_boost ~ what,
              value.var = "ncont")
scatter <- ggplot(wide) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(aes(x = `target (reciprocal)`, y = `simulated network`),
             alpha = 0.6) +
  facet_wrap(~ paste("rho_boost =", rho_boost)) +
  coord_fixed() +
  labs(title = "Each cell of the contact matrix: simulated vs target (reciprocal)",
       x = "target (reciprocal input matrix)", y = "simulated network") +
  theme_bw()

rowsum_plot <- all_long[, .(mean_contacts = sum(ncont)),
                        by = .(resp_grp, what, rho_boost)] |>
  ggplot(aes(x = resp_grp, y = mean_contacts, colour = what, group = what)) +
  geom_line() + geom_point() +
  facet_wrap(~ paste("rho_boost =", rho_boost)) +
  labs(title = "Mean contacts per person by respondent age group",
       x = "Respondent age", y = "contacts", colour = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        legend.position = "bottom")

pdf("network_K/figures/validate_vs_epistorm.pdf", width = 14, height = 7)
for (rb in rho_set) {
  sub <- all_long[rho_boost == rb]
  print(heat(sub, sprintf("Contact matrix (%s), N = %d, rho_boost = %s, targets = %s",
                          setting, Npeople, rb, targets_method)))
  print(diff_heat(sub, sprintf("Differences, rho_boost = %s", rb)))
}
print(scatter)
print(rowsum_plot)
dev.off()

cat("\nPlots: network_K/figures/validate_vs_epistorm.pdf",
    "\nCells: network_K/figures/validate_vs_epistorm.csv\n")
