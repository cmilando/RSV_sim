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
#
# The key idea for validation: the SAME estimator, epistorm_fct_matrix(), is
# applied both to the survey and to the simulated population (after
# net_to_survey() turns the network into survey-style tables), so the two
# matrices are directly comparable.
#
# data.table idioms used below:
#   dt[, col := value]         add or change a column in place
#   dt[, .(a = f(x)), by = g]  summarise per group (.() means list())
#   x[y, on = "key"]           join: every row of y, matched to x by key
#   dt[]                       return dt so it prints normally
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

suppressPackageStartupMessages(library(data.table))

# The survey's location, its settings and the age-group breaks are set in
# 00_config.R (cfg$survey_dir, cfg$settings, cfg$cut_breaks) and passed in.

# make_cut_fun(): returns a function that turns ages into age-group factors
# with the given breaks, so every part of the code groups ages the same way
# cut_breaks: e.g. cfg$cut_breaks = c(seq(0, 80, by = 5), 120), the
#             02_EpistormMix.R groups [0,5], (5,10], ..., (80,120]
make_cut_fun <- function(cut_breaks) {
  # force() fixes the breaks now (R arguments are otherwise evaluated late)
  force(cut_breaks)
  function(age_vec) cut(age_vec, breaks = cut_breaks, include.lowest = TRUE)
}

# -----------------------------------------------------------------------------
# the 02_EpistormMix.R method
# resp: resp_id, resp_age, weight
# cont: resp_id, cont_age, cont_setting
# setting: "Total" (all contacts with a known setting) or one setting name
# returns long table: resp_grp, cont_grp, weighted_sum, n, ncont
#
#   ncont[g, h] = (weighted number of contacts that respondents in g report
#                  with people in h, in this setting)
#                 / (weighted number of respondents in g)
#
# Respondents with no contacts still count in the denominator. Contacts with
# a missing setting or age are dropped, exactly as in 02_EpistormMix.R.
# 05_validate_vs_epistorm.R checks that this gives the same numbers as
# running 02_EpistormMix.R itself.
# -----------------------------------------------------------------------------
epistorm_fct_matrix <- function(resp, cont, cut_fun, setting = "Total") {
  # copies, so the caller's tables are not changed by := below
  resp <- as.data.table(copy(resp))
  cont <- as.data.table(copy(cont))

  # weighted number of respondents per age group (the denominator)
  resp[, resp_grp := cut_fun(resp_age)]
  n_fct <- resp[, .(n = sum(weight, na.rm = TRUE)), by = resp_grp]

  cont[, cont_grp := cut_fun(cont_age)]
  cont <- cont[!is.na(cont_setting) & !is.na(cont_age)]

  # one row per contact, with its respondent's age group and weight
  m <- resp[cont, on = "resp_id"]
  # binary_col = 1 for contacts that count toward this setting's matrix
  if (setting == "Total") {
    m[, binary_col := 1]
  } else {
    m[, binary_col := as.numeric(tolower(cont_setting) == tolower(setting))]
  }

  # every (respondent group, contact group) pair, so empty cells become 0
  grid <- setDT(expand.grid(resp_grp = levels(m$resp_grp),
                            cont_grp = levels(m$cont_grp)))
  # weighted number of contacts per cell (the numerator)
  s <- m[, .(weighted_sum = sum(weight * binary_col, na.rm = TRUE)),
         by = .(cont_grp, resp_grp)]
  s <- s[grid, on = c("cont_grp", "resp_grp")]
  s[is.na(weighted_sum), weighted_sum := 0]
  s <- s[n_fct, on = "resp_grp"]
  s[, ncont := weighted_sum / n]
  s[]
}

# -----------------------------------------------------------------------------
# to_matrix(): the long table from epistorm_fct_matrix() -> K x K matrix
# rows = respondent age group, columns = contact age group, values = ncont
# lev: the group labels, in order (e.g. levels(cut_fun(0:100)))
# -----------------------------------------------------------------------------
to_matrix <- function(s, lev) {
  M <- matrix(0, length(lev), length(lev), dimnames = list(lev, lev))
  # matrix indexing with a 2-column (row, column) matrix fills each cell
  M[cbind(match(as.character(s$resp_grp), lev),
          match(as.character(s$cont_grp), lev))] <- s$ncont
  M
}

# read the two survey files: respondents (age, weight) and contacts
# (respondent id, contact age, setting); returns list(resp, cont)
# survey_dir, resp_file, cont_file: cfg$survey_dir, cfg$survey_resp_file,
#                                   cfg$survey_cont_file (00_config.R)
load_epistorm <- function(survey_dir, resp_file, cont_file) {
  list(resp = read.csv(file.path(survey_dir, resp_file)),
       cont = read.csv(file.path(survey_dir, cont_file)))
}

# -----------------------------------------------------------------------------
# Census
# census_by_cut(): the 2024 Census population by single year of age (both
# sexes; the all-ages row AGE 999 is dropped; AGE 100 is 100 and over), with
# each age's group number (grp) from cut_fun
# returns a data.frame: AGE, POPESTIMATE2024, grp
# -----------------------------------------------------------------------------
# census_file: cfg$census_file (00_config.R)
census_by_cut <- function(cut_fun, census_file) {
  census <- read.csv(census_file)
  census <- census[census$SEX == 0 & census$AGE < 999,
                   c("AGE", "POPESTIMATE2024")]
  census$grp <- as.integer(cut_fun(census$AGE))
  census
}

# share of the population in each age group (sums to 1), named with lev
cut_props <- function(census, lev) {
  props <- tapply(census$POPESTIMATE2024, census$grp, sum)
  setNames(as.numeric(props / sum(props)), lev)
}

# -----------------------------------------------------------------------------
# single-year age within each person's group, Census-weighted
# e.g. a person in group (5,10] gets age 6, 7, 8, 9 or 10, each with
# probability proportional to its Census population
# group: age group per person;  returns an integer vector of ages
# -----------------------------------------------------------------------------
assign_ages <- function(group, census, K = max(census$grp)) {
  age <- integer(length(group))
  for (g in seq_len(K)) {
    cg <- census[census$grp == g, ]            # single-year ages in group g
    who <- which(group == g)                   # people in group g
    age[who] <- cg$AGE[sample.int(nrow(cg), length(who), replace = TRUE,
                                  prob = cg$POPESTIMATE2024)]
  }
  age
}

# -----------------------------------------------------------------------------
# network(s) -> survey tables. Every person is a respondent (weight 1) and
# reports all of their contacts. `nets` is one net or a named list of layer
# nets on the same people; the layer name becomes cont_setting.
# age: single-year age per person (used for respondent and contact ages)
# returns list(resp, cont) in the same format as load_epistorm(), ready for
# epistorm_fct_matrix()
# -----------------------------------------------------------------------------
net_to_survey <- function(nets, age) {
  if (is.environment(nets)) nets <- list(sim = nets)
  N <- nets[[1]]$N
  resp <- data.table(resp_id = seq_len(N), resp_age = age, weight = 1)
  # vectorised (one table per layer, not per person); same rows and order
  cont <- rbindlist(lapply(names(nets), function(L) {
    # js[[i]] = all of person i's contacts in this layer
    js <- lapply(nets[[L]]$people, function(p) unlist(p$contacts))
    n  <- lengths(js)
    if (sum(n) == 0) return(NULL)
    # one row per (person, contact); each contact appears for both people,
    # as both would report it in a survey
    data.table(resp_id = rep(seq_len(N), n), cont_age = age[unlist(js)],
               cont_setting = L)
  }))
  list(resp = resp, cont = cont)
}
