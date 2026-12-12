# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VALIDATION OF THE HOUSEHOLD FIT (quadprog)
#
# Run from the repo root:  Rscript network_K_cpp/16_validate_households.R
#
# Households are complete groups whose make-ups are fitted (fit_households()
# in 09_venues.R) so that the population's ages and the household contact
# matrix both hit their targets. This script checks every step:
#
#   1. Templates     the survey household make-ups and their frequencies
#                    (household_templates())
#   2. The fit       non-negative; the quadprog solution is optimal (KKT
#                    conditions); people per age group and the household
#                    matrix match their targets; recomputing the fit two
#                    independent ways agrees; how far the fit moved away
#                    from the survey's own household mix
#   3. lambda        how the pull toward the survey mix changes the fit
#   4. Rounding      drawing whole households (households_population()) at
#                    several population sizes and seeds: how close the
#                    realised matrix and age distribution stay to target
#   5. End to end    the household layer built by the sampler, re-estimated
#                    with the survey's own estimator, equals the matrix
#                    implied by the drawn households (and every household is
#                    a complete group)
#
# Stops with an error if a check fails. Output:
#   figures/households_validation.pdf   plots
#   figures/households_validation.csv   lambda and rounding tables
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
})

for (f in c("00_people.R", "01_sampler.R", "02_validate.R", "06_epistorm.R",
            "07_layers.R", "09_venues.R", "10_layer_report.R")) {
  source(file.path("network_K_cpp", f))
}

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
lambda_used <- 1e-5                     # as in 11_run_venues.R / the vignette
lambda_grid <- c(0, 1e-7, 1e-5, 1e-3, 1e-2, 1e-1, 1)
N_grid      <- c(1000, 5000, 20000, 100000)
seeds       <- 1:5
N_end2end   <- 20000
seed        <- 12245

# tolerances for the checks
tol_kkt     <- 1e-6     # KKT conditions, relative to max |d|
tol_people  <- 1e-3     # people per age group: |fit / Census - 1|
tol_cor     <- 0.9999   # household matrix: correlation fit vs target

checks <- list()
check <- function(name, ok, detail = "") {
  checks[[length(checks) + 1]] <<- data.table(check = name, pass = ok,
                                              detail = detail)
  cat(sprintf("[%s] %s %s\n", if (ok) "PASS" else "FAIL", name, detail))
}

# -----------------------------------------------------------------------------
# SETUP
# -----------------------------------------------------------------------------
ep      <- load_epistorm()
cut_fun <- make_cut_fun(CUT_BREAKS_02)
lev     <- levels(cut_fun(0:100))
K       <- length(lev)
D_list  <- setting_matrices(ep, cut_fun, lev)
census  <- census_by_cut(cut_fun)
props   <- cut_props(census, lev)
C_hh    <- symmetrize_C(D_list$Household, props)   # reciprocal target

# /////////////////////////////////////////////////////////////////////////////
# 1. TEMPLATES
# /////////////////////////////////////////////////////////////////////////////
cat("\n######## 1. templates ########\n")
tmpl <- household_templates(ep, cut_fun, lev)
T_ <- nrow(tmpl$M)
cat("make-ups:", T_, " sizes:", paste(range(tmpl$size), collapse = "-"), "\n")

check("template frequencies sum to 1", isTRUE(all.equal(sum(tmpl$freq), 1)))
check("templates are distinct", !anyDuplicated(apply(tmpl$M, 1, paste,
                                                     collapse = ",")))

# person-level size distribution implied by the templates (freq x size)
# must equal the survey's weighted share of respondents by household size
# (household contacts with a known age + 1): weight / size x size = weight.
# Households larger than max_size (12) are dropped by household_templates(),
# so they are dropped here too, and the dropped share is reported.
hh_n <- as.data.table(ep$cont)[cont_setting == "Household" & !is.na(cont_age),
                                .N, by = resp_id]
rs <- hh_n[as.data.table(ep$resp), on = "resp_id"][is.na(N), N := 0]
rs[, size := N + 1]
dropped <- rs[size > 12, sum(weight)] / rs[, sum(weight)]
cat(sprintf(paste0("households over 12 people (dropped): %d respondent(s),",
                   " %.2f%% of weight, sizes %s\n"),
            rs[size > 12, .N], 100 * dropped,
            paste(rs[size > 12, size], collapse = ", ")))
surv_size <- rs[size <= 12, .(share = sum(weight)), by = size][
  , share := share / sum(share)][order(size)]
tmpl_size <- data.table(size = tmpl$size, w = tmpl$freq * tmpl$size)[
  , .(share = sum(w)), by = size][, share := share / sum(share)][order(size)]
m <- merge(surv_size, tmpl_size, by = "size", suffixes = c("_survey", "_tmpl"))
check("templates reproduce the survey's people-by-household-size",
      isTRUE(all.equal(m$share_survey, m$share_tmpl)),
      sprintf("(max diff %.2e)", max(abs(m$share_survey - m$share_tmpl))))

# /////////////////////////////////////////////////////////////////////////////
# 2. THE FIT
# /////////////////////////////////////////////////////////////////////////////
cat("\n######## 2. the fit (lambda =", lambda_used, ") ########\n")
fit <- fit_households(tmpl, props, C_hh, lambda = lambda_used, keep_qp = TRUE)
qp  <- fit$qp

# 2a. non-negativity
check("all household counts are non-negative", all(fit$y >= 0))

# 2b. optimality (KKT) of the quadratic program
#     minimise 1/2 z'Dz - d'z  s.t. z >= 0  is solved at z if the gradient
#     g = Dz - d is (about) 0 where z > 0, and >= 0 where z = 0 (raising
#     those z could not lower the objective)
g <- as.vector(qp$D %*% qp$z - qp$d)
scale_g <- max(abs(qp$d))
active <- qp$z > 1e-10
kkt_pos  <- max(abs(g[active])) / scale_g
kkt_zero <- if (any(!active)) max(pmax(-g[!active], 0)) / scale_g else 0
check("KKT: gradient ~0 where households > 0", kkt_pos < tol_kkt,
      sprintf("(max |g| / max |d| = %.1e)", kkt_pos))
check("KKT: gradient >= 0 where households = 0", kkt_zero < tol_kkt,
      sprintf("(max violation = %.1e)", kkt_zero))

# 2c. targets met
check("people per age group = Census",
      max(abs(fit$people_fit - 1)) < tol_people,
      sprintf("(fit / Census %.4f-%.4f)", min(fit$people_fit),
              max(fit$people_fit)))
cor_fit <- cor(as.vector(fit$C_fit), as.vector(C_hh))
check("household matrix = target", cor_fit >= tol_cor,
      sprintf("(cor %.6f, max |diff| %.4f)", cor_fit,
              max(abs(fit$C_fit - C_hh))))

# 2d. the same fit computed two independent ways:
#     (i)  from the stacked linear system A y (what quadprog saw), undoing
#          the row weights and scaling
#     (ii) by summing clique_contacts() over make-ups (fit$C_fit)
Ay <- as.vector(qp$A %*% fit$y)
people_i <- Ay[1:K] / qp$w_people
C_i <- matrix(Ay[-(1:K)], K, K)
check("fit from A y equals fit from summed households",
      isTRUE(all.equal(people_i, fit$people_fit, check.attributes = FALSE)) &&
        isTRUE(all.equal(C_i, fit$C_fit, check.attributes = FALSE)),
      sprintf("(max diff %.1e)", max(abs(c(people_i - fit$people_fit,
                                           C_i - fit$C_fit)))))

# reciprocity: total g->h household contacts = total h->g
tot <- fit$C_fit * props
check("fitted household matrix is reciprocal",
      isTRUE(all.equal(tot, t(tot), check.attributes = FALSE)))

# 2e. how far the fit moved from the survey's own household mix
#     (household-level shares; total variation distance in [0, 1])
hh_share <- function(y) y / sum(y)
tv <- 0.5 * sum(abs(hh_share(fit$y) - hh_share(qp$y0)))
cat(sprintf(paste0("make-ups used: %d of %d; total variation distance from ",
                   "the survey's household mix: %.3f\n"),
            fit$n_types_used, T_, tv))
chg <- data.table(makeup = apply(tmpl$M, 1, function(r)
                    paste(paste0(lev[r > 0], " x", r[r > 0]), collapse = ", ")),
                  size = tmpl$size,
                  survey = hh_share(qp$y0), fitted = hh_share(fit$y))
chg[, change := fitted - survey]
cat("\nlargest increases (household share, survey -> fitted):\n")
print(chg[order(-change)][1:6, .(makeup, size, survey = round(survey, 4),
                                  fitted = round(fitted, 4))])
cat("\nlargest decreases:\n")
print(chg[order(change)][1:6, .(makeup, size, survey = round(survey, 4),
                                 fitted = round(fitted, 4))])

# /////////////////////////////////////////////////////////////////////////////
# 3. LAMBDA
# /////////////////////////////////////////////////////////////////////////////
cat("\n######## 3. lambda ########\n")
lam_tab <- rbindlist(lapply(lambda_grid, function(lam) {
  f <- fit_households(tmpl, props, C_hh, lambda = lam)
  y0 <- tmpl$freq / sum(tmpl$freq * tmpl$size)
  data.table(lambda = lam, makeups_used = f$n_types_used,
             people_min = round(min(f$people_fit), 4),
             people_max = round(max(f$people_fit), 4),
             cor = round(cor(as.vector(f$C_fit), as.vector(C_hh)), 5),
             max_abs_diff = round(max(abs(f$C_fit - C_hh)), 4),
             tv_from_survey_mix = round(0.5 * sum(abs(hh_share(f$y) -
                                                         hh_share(y0))), 3),
             mean_household_size = round(sum(f$y * tmpl$size) / sum(f$y), 3))
}))
# the survey mix itself (no fit), for comparison
y0 <- tmpl$freq / sum(tmpl$freq * tmpl$size)
C0 <- Reduce(`+`, lapply(seq_len(T_), function(t)
  y0[t] * clique_contacts(tmpl$M[t, ]))) / props
p0 <- as.vector(t(tmpl$M) %*% y0) / props
lam_tab <- rbind(data.table(lambda = NA, makeups_used = T_,
                            people_min = round(min(p0), 4),
                            people_max = round(max(p0), 4),
                            cor = round(cor(as.vector(C0), as.vector(C_hh)), 5),
                            max_abs_diff = round(max(abs(C0 - C_hh)), 4),
                            tv_from_survey_mix = 0,
                            mean_household_size = round(sum(y0 * tmpl$size) /
                                                          sum(y0), 3)),
                 lam_tab)
lam_tab[, label := ifelse(is.na(lambda), "survey mix (no fit)",
                          format(lambda, scientific = TRUE))]
print(lam_tab[, .(label, makeups_used, people_min, people_max, cor,
                  max_abs_diff, tv_from_survey_mix, mean_household_size)])

# /////////////////////////////////////////////////////////////////////////////
# 4. ROUNDING TO WHOLE HOUSEHOLDS
# /////////////////////////////////////////////////////////////////////////////
cat("\n######## 4. rounding to whole households ########\n")
# matrix implied by the drawn households (no sampler involved)
realised <- function(pop) {
  cnt <- tabulate(pop$hh_type, nbins = T_)
  Ctot <- Reduce(`+`, lapply(which(cnt > 0), function(t)
    cnt[t] * clique_contacts(tmpl$M[t, ])))
  Ctot / pop$N_g
}
round_tab <- rbindlist(lapply(N_grid, function(N) rbindlist(lapply(seeds,
  function(sd) {
    set.seed(sd)
    pop <- households_population(N, tmpl, fit$y, census, lev)
    Cr  <- realised(pop)
    data.table(N = N, seed = sd, people = pop$N,
               households = length(pop$hh_sizes),
               max_abs_diff = max(abs(Cr - C_hh)),
               mean_abs_diff = mean(abs(Cr - C_hh)),
               cor = cor(as.vector(Cr), as.vector(C_hh)),
               max_age_share_diff = max(abs(pop$N_g / pop$N - props)))
  }))))
round_sum <- round_tab[, .(people = round(mean(people)),
                           max_abs_diff = round(mean(max_abs_diff), 4),
                           mean_abs_diff = round(mean(mean_abs_diff), 5),
                           cor = round(mean(cor), 5),
                           max_age_share_diff =
                             round(mean(max_age_share_diff), 5)),
                       by = N]
print(round_sum)
# the error from rounding should shrink as the population grows
check("rounding error shrinks with population size",
      all(diff(round_sum$mean_abs_diff) < 0))

# /////////////////////////////////////////////////////////////////////////////
# 5. END TO END: sampler + survey estimator
# /////////////////////////////////////////////////////////////////////////////
cat("\n######## 5. end to end (N =", N_end2end, ") ########\n")
set.seed(seed)
pop <- households_population(N_end2end, tmpl, fit$y, census, lev)
L <- build_venue_layers(pop, D_list, list(Household = 0), ep, cut_fun,
                        venue_spec = list(), order = "Household",
                        spillover = FALSE, totals = "expected")
net <- L$Household
check_integrity(net)
check("every household is a complete group",
      nrow(get_edges_K(net)) == sum(pop$hh_sizes * (pop$hh_sizes - 1) / 2))
check("every household target slot is filled", all(net$remaining == 0))

sv <- net_to_survey(list(Household = net), pop$age)
S  <- to_matrix(epistorm_fct_matrix(sv$resp, sv$cont, cut_fun, "Household"),
                lev)
Cr <- realised(pop)
check("survey estimator on the network = matrix of the drawn households",
      isTRUE(all.equal(S, Cr, check.attributes = FALSE)))
cat(sprintf("simulated vs target: cor %.5f, max |diff| %.4f\n",
            cor(as.vector(S), as.vector(C_hh)), max(abs(S - C_hh))))

# /////////////////////////////////////////////////////////////////////////////
# PLOTS AND TABLES
# /////////////////////////////////////////////////////////////////////////////
long_mat <- function(Mx, what) data.table(
  resp_grp = factor(rep(lev, times = K), levels = lev),
  cont_grp = factor(rep(lev, each = K), levels = lev),
  value = as.vector(Mx), what = what)
axis_small <- theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
                    axis.text.y = element_text(size = 5))

mats <- rbind(long_mat(D_list$Household, "survey"),
              long_mat(C_hh, "target (reciprocal)"),
              long_mat(fit$C_fit, "fitted households"),
              long_mat(S, sprintf("simulated, N = %s",
                                  format(pop$N, big.mark = ","))))
mats[, what := factor(what, levels = unique(what))]
p_mat <- ggplot(mats) +
  geom_tile(aes(resp_grp, cont_grp, fill = value)) +
  facet_wrap(~ what, nrow = 1) +
  scale_fill_viridis_c(trans = "sqrt") + coord_fixed() +
  labs(title = "Household contact matrix", x = "Respondent age",
       y = "Contact age", fill = "contacts") +
  theme_bw() + axis_small

diffs <- rbind(long_mat(fit$C_fit - C_hh, "fitted - target"),
               long_mat(S - C_hh, "simulated - target"),
               long_mat(C0 - C_hh, "survey mix (no fit) - target"))
diffs[, what := factor(what, levels = unique(what))]
lim <- max(abs(diffs$value))
p_diff <- ggplot(diffs) +
  geom_tile(aes(resp_grp, cont_grp, fill = value)) +
  facet_wrap(~ what, nrow = 1) +
  scale_fill_gradient2(limits = c(-lim, lim)) + coord_fixed() +
  labs(title = "Differences from the target household matrix",
       x = "Respondent age", y = "Contact age", fill = "difference") +
  theme_bw() + axis_small

ages <- rbind(data.table(grp = lev, share = props, source = "2024 Census"),
              data.table(grp = lev, share = props * p0, source = "survey mix"),
              data.table(grp = lev, share = props * fit$people_fit,
                         source = "fitted households"),
              data.table(grp = lev, share = pop$N_g / pop$N,
                         source = "simulated"))
ages[, grp := factor(grp, levels = lev)]
ages[, share := share / sum(share), by = source]
p_age <- ggplot(ages) +
  geom_col(aes(grp, share, fill = source), position = "dodge") +
  labs(title = "Age distribution", x = NULL, y = "share of people",
       fill = NULL) +
  theme_bw() + axis_small + theme(legend.position = "bottom")

size_dist <- function(y, src) data.table(size = pmin(tmpl$size, 8),
                                         w = y * tmpl$size)[
  , .(share = sum(w)), by = size][, `:=`(share = share / sum(share),
                                         source = src)]
sizes <- rbind(size_dist(qp$y0, "survey mix"),
               size_dist(fit$y, "fitted households"),
               data.table(size = pmin(pop$hh_sizes[pop$hh], 8))[
                 , .(share = .N / pop$N), by = size][, source := "simulated"])
p_size <- ggplot(sizes) +
  geom_col(aes(factor(size), share, fill = source), position = "dodge") +
  scale_x_discrete(labels = function(x) ifelse(x == "8", "8+", x)) +
  labs(title = "People by household size", x = "household size",
       y = "share of people", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")

lam_plot <- melt(lam_tab[!is.na(lambda) & lambda > 0,
                         .(lambda, `max |diff| (matrix)` = max_abs_diff,
                           `distance from survey mix (TV)` = tv_from_survey_mix,
                           `people fit: max |fit/Census - 1|` =
                             pmax(abs(people_min - 1), abs(people_max - 1)))],
                 id.vars = "lambda")
p_lam <- ggplot(lam_plot, aes(lambda, value)) +
  geom_line() + geom_point() +
  geom_vline(xintercept = lambda_used, linetype = 2, colour = "grey50") +
  scale_x_log10() + facet_wrap(~ variable, scales = "free_y") +
  labs(title = "Effect of lambda (dashed: value used)", x = "lambda",
       y = NULL) + theme_bw()

p_round <- ggplot(round_tab, aes(N, mean_abs_diff)) +
  geom_point(alpha = 0.5) +
  stat_summary(fun = mean, geom = "line") +
  scale_x_log10(labels = scales::comma) + scale_y_log10() +
  labs(title = "Rounding to whole households: realised vs target matrix",
       subtitle = "mean |difference| per cell, 5 seeds per population size",
       x = "population size", y = "mean |diff| per cell") + theme_bw()

p_shift <- ggplot(chg, aes(survey, fitted, size = size)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.4) +
  scale_size_continuous(range = c(0.5, 3)) +
  labs(title = "Household make-ups: survey share vs fitted share",
       x = "survey (household-level share)",
       y = "fitted (household-level share)", size = "household size") +
  theme_bw()

dir.create("network_K_cpp/figures", showWarnings = FALSE)
pdf("network_K_cpp/figures/households_validation.pdf", width = 13, height = 4.5)
print(p_mat); print(p_diff)
gridExtra::grid.arrange(p_age, p_size, nrow = 1, widths = c(1.4, 1))
print(p_lam)
gridExtra::grid.arrange(p_round, p_shift, nrow = 1)
dev.off()

fwrite(rbind(lam_tab[, .(table = "lambda", label, makeups_used, people_min,
                         people_max, cor, max_abs_diff, tv_from_survey_mix,
                         mean_household_size)],
             fill = TRUE),
       "network_K_cpp/figures/households_validation.csv")
fwrite(round_tab, "network_K_cpp/figures/households_validation.csv",
       append = TRUE, col.names = TRUE)

# -----------------------------------------------------------------------------
# SUMMARY
# -----------------------------------------------------------------------------
checks <- rbindlist(checks)
cat("\n######## summary ########\n")
print(checks)
cat("\nPlots: network_K_cpp/figures/households_validation.pdf",
    "\nTables: network_K_cpp/figures/households_validation.csv\n")
stopifnot(all(checks$pass))
