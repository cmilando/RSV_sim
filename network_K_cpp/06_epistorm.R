# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# EPISTORM-MIX HELPERS (functions only)
#
#   epistorm_fct_matrix()  the age_matrix_s_fct method of 02_EpistormMix.R
#   to_matrix()            long table -> K x K matrix (rows = respondent group)
#   load_epistorm()        read imputed_resp.csv / imputed_cont.csv
#   census_by_cut()        2024 Census single-year ages with group labels
#   cut_props()            population share of each group
#   assign_ages()          single-year age per person, Census-weighted in group
#   net_to_survey()        network(s) -> survey-style resp / cont tables
#
# Used by 05_validate_vs_epistorm.R and the setting layers (07_, 08_).
# Needs data.table.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages(library(data.table))

EPISTORM_DIR <- "~/Documents/GitHub/Epistorm-Mix/tutorials/data-analysis/data/"
EPISTORM_SETTINGS <- c("Household", "School", "Work", "Other")

# the 02_EpistormMix.R age groups: [0,5], (5,10], ..., (75,80], (80,120]
CUT_BREAKS_02 <- c(seq(0, 80, by = 5), 120)
make_cut_fun <- function(cut_breaks = CUT_BREAKS_02) {
  force(cut_breaks)
  function(age_vec) cut(age_vec, breaks = cut_breaks, include.lowest = TRUE)
}

# -----------------------------------------------------------------------------
# the 02_EpistormMix.R method
# resp: resp_id, resp_age, weight
# cont: resp_id, cont_age, cont_setting
# setting: "Total" (all contacts with a known setting) or one setting name
# returns long table: resp_grp, cont_grp, weighted_sum, n, ncont
# -----------------------------------------------------------------------------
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

to_matrix <- function(s, lev) {
  M <- matrix(0, length(lev), length(lev), dimnames = list(lev, lev))
  M[cbind(match(as.character(s$resp_grp), lev),
          match(as.character(s$cont_grp), lev))] <- s$ncont
  M
}

load_epistorm <- function(xdir = EPISTORM_DIR) {
  list(resp = read.csv(file.path(xdir, "imputed_resp.csv")),
       cont = read.csv(file.path(xdir, "imputed_cont.csv")))
}

# -----------------------------------------------------------------------------
# Census
# -----------------------------------------------------------------------------
census_by_cut <- function(cut_fun, census_file = "nc-est2024-agesex-res.csv") {
  census <- read.csv(census_file)
  census <- census[census$SEX == 0 & census$AGE < 999,
                   c("AGE", "POPESTIMATE2024")]
  census$grp <- as.integer(cut_fun(census$AGE))
  census
}

cut_props <- function(census, lev) {
  props <- tapply(census$POPESTIMATE2024, census$grp, sum)
  setNames(as.numeric(props / sum(props)), lev)
}

# single-year age within each person's group, Census-weighted
assign_ages <- function(group, census, K = max(census$grp)) {
  age <- integer(length(group))
  for (g in seq_len(K)) {
    cg <- census[census$grp == g, ]
    who <- which(group == g)
    age[who] <- cg$AGE[sample.int(nrow(cg), length(who), replace = TRUE,
                                  prob = cg$POPESTIMATE2024)]
  }
  age
}

# -----------------------------------------------------------------------------
# network(s) -> survey tables. Every person is a respondent (weight 1) and
# reports all of their contacts. `nets` is one net or a named list of layer
# nets on the same people; the layer name becomes cont_setting.
# -----------------------------------------------------------------------------
net_to_survey <- function(nets, age) {
  if (is.environment(nets)) nets <- list(sim = nets)
  N <- nets[[1]]$N
  resp <- data.table(resp_id = seq_len(N), resp_age = age, weight = 1)
  # vectorised (one table per layer, not per person); same rows and order
  cont <- rbindlist(lapply(names(nets), function(L) {
    js <- lapply(nets[[L]]$people, function(p) unlist(p$contacts))
    n  <- lengths(js)
    if (sum(n) == 0) return(NULL)
    data.table(resp_id = rep(seq_len(N), n), cont_age = age[unlist(js)],
               cont_setting = L)
  }))
  list(resp = resp, cont = cont)
}
