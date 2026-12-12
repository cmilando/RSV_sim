# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VENUES (functions only)
#
#   SETTING (layer)  ->  VENUE (one household / school / workplace)  ->  CLIQUE
#
# A venue restricts the sampler's candidates to people in the same venue
# (net$venue, used in fill_person()). Priority throughout: each setting's
# simulated contact matrix must match its target (the reciprocal survey
# matrix for that setting).
#
# HOUSEHOLDS (special case: every household is a complete clique)
#   household_templates()  household compositions from the survey: each
#                          respondent + the ages of their household contacts
#   fit_households()       how many households of each composition, so that
#                          (a) people per age group match the population and
#                          (b) the complete-clique household contact matrix
#                          matches the target household matrix.
#                          Non-negative least squares (quadprog) with a small
#                          pull toward the survey's own composition mix.
#   households_population() draw the households, then fill them with people
#                          (the population is defined by the households)
#
# SCHOOLS / WORKPLACES
#   membership_probs()     share of each age group with any contact in the
#                          setting (survey, weighted) -> who joins a venue
#   assign_level_venues()  schools: members split by school-system level
#                          (by single-year age; staff spread over levels),
#                          then into venues of each level's size
#   assign_venues()        members split into venues with sizes drawn from a
#                          size-class distribution (NCES / BLS, venue_sizes.R)
#   venue_targets()        per-member targets (target / membership share),
#                          block draw over all members
#   build_venue_layers()   Household + venue settings + Other, no overlap,
#                          optional spillover: slots that cannot be filled
#                          inside the venue are filled across venues.
#                          Spillover contacts can represent people outside
#                          the workplace (or school) interacting with someone
#                          there: customers, clients, deliveries, visitors.
#
#
# HOW THE PIECES FIT TOGETHER (build_venue_layers())
#   1. The population comes from households_population(): everyone lives in
#      exactly one household, and households are complete groups.
#   2. Each setting is then built in turn, on that same population:
#        Household  venues = households, targets = the other members
#        School     venues = school levels (or sized venues), members chosen
#                   by age from the survey, targets drawn over all members
#        Work       as School, with workplaces of one size
#        Other      no venues: targets drawn for everyone
#   3. For every setting the sampler (01_sampler.R / sampler.cpp) first fills
#      contacts inside each person's venue; for School and Work a second
#      "spillover" pass then fills what a venue could not hold, with members
#      of other venues of the same setting.
#   4. A pair of people is connected in at most one setting: each layer
#      excludes the pairs already connected in earlier layers.
#
# Needs 00_people.R, 01_sampler.R, 06_epistorm.R, quadprog.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# -----------------------------------------------------------------------------
# HOUSEHOLDS
#
# Households are complete groups: every member is a contact of every other
# member. The household contact matrix is therefore fixed by WHICH households
# exist (their age make-up), and nothing is left to the sampler. The three
# steps are:
#   1. household_templates(): the household make-ups seen in the survey
#   2. fit_households():      how many households of each make-up (per
#                             person) so the population's ages and the
#                             household contact matrix both hit their targets
#   3. households_population(): draw that many households and fill them with
#                             people
# 16_validate_households.R checks each step.
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# household_templates(): household make-ups from the survey
#
# Each respondent's household is reconstructed as the respondent plus the
# ages of the contacts they report in the Household setting (all recorded as
# "Person [My Child Lives/I Live] With"). A make-up ("template") is the count
# of members in each age group, e.g. two people aged (30,35] and one aged
# (5,10] -> a K-vector with 2 and 1 in those positions.
#
# Frequencies: a household of size n has n chances to contain a respondent,
# so the survey over-represents large households. Each respondent therefore
# contributes weight / n (survey weight divided by household size) to its
# make-up's frequency, which estimates how common each make-up is among
# HOUSEHOLDS (not among people).
#
# ep:       load_epistorm() output (resp, cont)
# cut_fun:  age grouping (make_cut_fun()); lev: its group labels
# max_size: households larger than this are dropped. In Epistorm-Mix one
#           respondent reports a 16-person household (15 household contacts,
#           0.08% of the survey weight); the default 12 drops it, and the
#           largest make-up kept has 10 people
# returns   M    T x K matrix, one row per distinct make-up
#           size members per make-up (rowSums(M))
#           freq household-level frequency of each make-up (sums to 1)
# -----------------------------------------------------------------------------
household_templates <- function(ep, cut_fun, lev, max_size) {
  K <- length(lev)
  resp <- as.data.table(ep$resp)
  # household contacts with a known age (a member with no age cannot be placed
  # in an age group and is left out of the make-up)
  cont <- as.data.table(ep$cont)[cont_setting == "Household" & !is.na(cont_age)]

  resp[, g := as.integer(cut_fun(resp_age))]
  cont[, g := as.integer(cut_fun(cont_age))]

  # members of each respondent's household: the respondent + their contacts
  members <- rbind(resp[, .(resp_id, g)], cont[, .(resp_id, g)])
  # count members per age group -> one K-vector per respondent
  comp <- members[, .(g = list(tabulate(g, nbins = K))), by = resp_id]
  comp <- comp[resp[, .(resp_id, weight)], on = "resp_id"]

  M <- do.call(rbind, comp$g)
  size <- rowSums(M)
  keep <- size <= max_size
  M <- M[keep, , drop = FALSE]; size <- size[keep]
  # a respondent samples a household with prob ~ size: weight / size is the
  # household-level frequency
  w_hh <- comp$weight[keep] / size

  # collapse identical make-ups: one row per distinct composition, frequency
  # = sum of weight / size over the respondents who have it
  comp_key <- apply(M, 1, paste, collapse = ",")
  agg <- data.table(comp_key = comp_key, w = w_hh)[
    , .(freq = sum(w)), by = comp_key]
  Mt <- do.call(rbind, lapply(strsplit(agg$comp_key, ","), as.integer))
  colnames(Mt) <- lev
  list(M = Mt, size = rowSums(Mt), freq = agg$freq / sum(agg$freq))
}

# -----------------------------------------------------------------------------
# clique_contacts(m): the K x K contact counts of ONE complete household with
# make-up m (members per age group).
#   entry [g, h] = number of (person in g, contact in h) pairs
#                = m[g] * m[h]          for g != h
#                = m[g] * (m[g] - 1)    for g == h (nobody contacts themself)
# Example: m = 2 adults + 1 child -> adult-adult 2 (each adult has 1 adult
# contact), adult-child 2, child-adult 2, child-child 0.
# Summed over households and divided by the number of people in g, this is
# the household contact matrix (mean contacts of a g-person with h).
# -----------------------------------------------------------------------------
clique_contacts <- function(m) {
  outer(m, m) - diag(m, nrow = length(m))
}

# -----------------------------------------------------------------------------
# fit_households(): how many households of each make-up
#
# Unknowns: y[t] >= 0, households of make-up t PER PERSON in the population.
# Conditions (both linear in y):
#   people per age group:  sum_t y[t] M[t, g]                  = props[g]
#   household contacts:    sum_t y[t] clique_contacts(M[t,])[g,h]
#                            = props[g] C_hh[g,h]
# Each row is divided by props[g], so people rows equal 1 and contact rows
# equal C_hh[g, h] (mean household contacts of a g-person with h).
# With A the stacked coefficients and b the right-hand sides:
#
#   minimise  || W (A y - b) ||^2  +  lambda || (y - y0) / s ||^2,  y >= 0
#
#   W:  people rows x w_people (the age distribution should hold even if the
#       contact rows cannot all be met exactly)
#   y0: the survey's own make-up frequencies, scaled to one person per person
#       (y0[t] = freq[t] / sum(freq * size)); among the many exact solutions
#       the ridge picks the one closest to the survey's household mix
#   s:  mean(y0), so the unknowns z = y / s are of order 1
#
# In z this is the quadratic program solved by quadprog::solve.QP():
#   minimise  1/2 z' D z - d' z   subject to  z >= 0
#   D = (A s)' (A s) + lambda I,   d = (A s)' b + lambda z0
# (expanding the objective above gives 2 x this, plus a constant).
# solve.QP() needs D positive definite; the ridge guarantees it. With
# lambda = 0 a tiny ridge (1e-8 x mean diagonal) is used instead.
#
# tmpl:     household_templates() output
# props:    Census share per age group (cut_props())
# C_hh:     target household matrix, made reciprocal for props
#           (symmetrize_C(D_household, props))
# lambda:   pull toward the survey's make-up mix (0 = pure fit). The scripts
#           use 1e-5, which fits exactly; larger values trade fit for
#           closeness to the survey mix.
# w_people: weight of the people rows relative to the contact rows
# keep_qp:  also return the quadratic program (A, b, D, d, z, z0, s, ...) so
#           16_validate_households.R can check the solution
# returns   y            households per person of each make-up
#           people_fit   fitted people per age group / Census (1 = exact)
#           C_fit        fitted household contact matrix
#           n_types_used make-ups with y > 1e-9
# -----------------------------------------------------------------------------
fit_households <- function(tmpl, props, C_hh, lambda, w_people,
                           keep_qp = FALSE) {
  M <- tmpl$M
  T_ <- nrow(M); K <- ncol(M)

  # rows: K people rows + K*K contact rows, each divided by props_g
  A_p <- t(M) / props                            # K x T, target 1
  b_p <- rep(1, K)
  # contact rows: column t = clique_contacts of make-up t, flattened
  # column-major, so row (g, h) is at position g + (h - 1) K
  A_c <- matrix(0, K * K, T_)
  for (tt in seq_len(T_)) A_c[, tt] <- as.vector(clique_contacts(M[tt, ]))
  rowg <- rep(seq_len(K), times = K)             # as.vector is column-major
  A_c <- A_c / props[rowg]                       # divide row (g, h) by props_g
  b_c <- as.vector(C_hh)

  A <- rbind(w_people * A_p, A_c)                # W applied to the people rows
  b <- c(w_people * b_p, b_c)

  # prior: survey composition mix, scaled to one person per person
  y0 <- tmpl$freq / sum(tmpl$freq * tmpl$size)
  s  <- mean(y0)                                 # work in z = y / s
  As <- A * s
  z0 <- y0 / s

  # a tiny ridge keeps D positive definite when lambda = 0
  lam_eff <- max(lambda, 1e-8 * mean(diag(crossprod(As))))
  D <- crossprod(As) + lam_eff * diag(T_)
  d <- as.vector(crossprod(As, b)) + lam_eff * z0
  # constraints: Amat' z >= bvec, i.e. I z >= 0
  sol <- quadprog::solve.QP(Dmat = D, dvec = d, Amat = diag(T_),
                            bvec = rep(0, T_))
  z <- pmax(sol$solution, 0)                     # clear round-off negatives
  y <- z * s

  # fitted margins, recomputed from y
  fit_people  <- as.vector(t(M) %*% y)           # people per person, by group
  fit_C <- matrix(0, K, K)
  for (tt in which(y > 0)) {
    fit_C <- fit_C + y[tt] * clique_contacts(M[tt, ])
  }
  fit_C <- fit_C / props
  out <- list(y = y, people_fit = fit_people / props, C_fit = fit_C,
              n_types_used = sum(y * 1e6 > 1e-3))
  if (keep_qp) {
    out$qp <- list(A = A, b = b, D = D, d = d, z = z, z0 = z0, y0 = y0,
                   s = s, lambda = lambda, lambda_eff = lam_eff,
                   w_people = w_people, value = sol$value)
  }
  out
}

# -----------------------------------------------------------------------------
# households_population(): draw the households and fill them with people
#
# N y[t] households of make-up t are needed for about N people. These are
# rounded to whole households at random (floor, plus 1 with probability
# equal to the fraction), so the expected number of each make-up is exactly
# N y[t]. The households are then filled with new people of the required age
# groups; each person gets a single-year age within their group from the
# Census (assign_ages()). The population is the people in these households,
# so its size is close to, not exactly, N.
#
# returns   N          people in the population
#           group, age age group and single-year age per person
#           hh         household id per person
#           hh_target  N x K household targets: the other members of the
#                      person's household in each age group (used as the
#                      sampler's targets, which with the household as venue
#                      makes every household a complete group)
#           hh_sizes   size of each household
#           hh_type    make-up (row of tmpl$M) of each household
# -----------------------------------------------------------------------------
households_population <- function(N, tmpl, y, census, lev) {
  K <- length(lev)
  x <- N * y
  # randomized rounding: E[n_hh] = N y exactly
  n_hh <- floor(x) + rbinom(length(x), 1, x - floor(x))
  types <- rep(seq_along(n_hh), n_hh)
  types <- types[sample.int(length(types))]      # random household order

  comps <- tmpl$M[types, , drop = FALSE]
  sizes <- rowSums(comps)
  Ntot  <- sum(sizes)

  # person i: household id and age group, filled household by household
  hh    <- rep(seq_along(types), sizes)
  group <- unlist(lapply(seq_along(types), function(k)
    rep(seq_len(K), comps[k, ])))

  # shuffle ids so household members are not consecutive ids
  perm  <- sample.int(Ntot)
  hh    <- hh[perm]; group <- group[perm]
  age   <- assign_ages(group, census, K)

  # household targets: other members of each age group
  target <- matrix(0L, Ntot, K, dimnames = list(NULL, lev))
  members <- split(seq_len(Ntot), factor(hh, levels = seq_along(types)))
  for (k in seq_along(types)) {
    who <- members[[k]]
    if (length(who) < 2) next
    m <- comps[k, ]
    for (i in who) {
      ti <- m; ti[group[i]] <- ti[group[i]] - 1L   # everyone but me
      target[i, ] <- ti
    }
  }

  list(N = Ntot, K = K, lev = lev,
       N_g = setNames(tabulate(group, nbins = K), lev),
       group = group, age = age, hh = hh, hh_target = target,
       hh_sizes = sizes, hh_type = types)
}

# -----------------------------------------------------------------------------
# SCHOOLS / WORKPLACES
#
# School and Work use the same three steps:
#   1. WHO is a member: each age group joins with the survey share of
#      respondents in that group who report any contact in the setting
#      (membership_probs(), select_members()).
#   2. WHICH venue: members are split into venues, either one size for every
#      venue (assign_venues()) or by school-system level (assign_level_venues())
#   3. HOW MANY contacts: per-member targets are the setting's reciprocal
#      matrix divided by the membership share, drawn once over all members
#      (venue_targets()); the sampler then places them, first inside venues,
#      then across venues (spillover).
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# membership_probs(): share of each age group that belongs to a setting
#
# For each age group, the survey-weighted share of respondents who report at
# least one contact in `setting` (e.g. 60% of 5-10 year olds report a School
# contact, 1% of 40-45 year olds do). These are used as the probabilities of
# being a School or Work member.
#
# ep:      load_epistorm() output
# cut_fun: age grouping; lev: its labels
# setting: "School", "Work", ... (matched case-insensitively to cont_setting)
# floor_p: minimum share. A group with no survey members but a non-zero row
#          in the (reciprocal) target matrix would otherwise have nobody to
#          carry those contacts, so every group gets at least floor_p.
#          Use floor_p = 0 to see the raw survey shares.
# returns  named vector, one share per age group
# -----------------------------------------------------------------------------
membership_probs <- function(ep, cut_fun, lev, setting, floor_p) {
  resp <- as.data.table(ep$resp)
  cont <- as.data.table(ep$cont)[tolower(cont_setting) == tolower(setting)]
  # number of contacts each respondent reports in this setting
  any_c <- cont[, .N, by = resp_id]
  resp <- any_c[resp, on = "resp_id"]
  # respondents with no contact in the setting get 0
  resp[is.na(N), N := 0]
  resp[, g := factor(cut_fun(resp_age), levels = lev)]
  # weighted share with at least one contact, per age group
  p <- resp[, .(p = sum(weight * (N > 0)) / sum(weight)), by = g]
  out <- setNames(p$p[match(lev, as.character(p$g))], lev)
  # age groups with no respondents at all get 0 (then the floor)
  out[is.na(out)] <- 0
  pmax(out, floor_p)        # floor so every row of the target can be met
}

# -----------------------------------------------------------------------------
# draw_venue_sizes(): venue sizes that add up to exactly n_needed members
#
# n_needed: number of members to place
# max_size: no venue may be larger (e.g. the number of members available)
# returns   integer vector of venue sizes summing to n_needed; the last venue
#           is shortened so the total is exact
# -----------------------------------------------------------------------------
# sizes: a single number (every venue that size, e.g. the mean from
#        venue_sizes.R), or data.frame(lower, upper, weight) with
#        weight = share of venues in each size class (upper capped at max_size)
draw_venue_sizes <- function(n_needed, sizes, max_size) {
  # one size for every venue: as many full venues as needed, the last one
  # holding whatever is left
  if (is.numeric(sizes) && length(sizes) == 1) {
    s   <- max(1L, min(as.integer(round(sizes)), max_size))
    out <- rep(s, ceiling(n_needed / s))
    out[length(out)] <- out[length(out)] - (sum(out) - n_needed)
    return(out[out > 0])
  }
  # a size-class table: draw a class (weighted by its share of venues), then
  # a size uniformly within the class, until enough members are covered
  out <- integer(0)
  while (sum(out) < n_needed) {
    k  <- sample.int(nrow(sizes), 1, prob = sizes$weight)
    lo <- sizes$lower[k]; hi <- min(sizes$upper[k], max_size)
    s  <- if (hi <= lo) lo else sample(lo:hi, 1)
    out <- c(out, s)
  }
  # trim the last venue so the sizes add up to exactly n_needed
  out[length(out)] <- out[length(out)] - (sum(out) - n_needed)
  out[out > 0]
}

# -----------------------------------------------------------------------------
# select_members(): which people belong to a setting
#
# p_member: membership share per age group (membership_probs())
# returns   ids of the members (in age-group order; callers shuffle them)
#
# totals = "poisson":  each person joins with probability p (Bernoulli)
#          "expected": exactly N_g * p_g members per age group (randomly
#                      rounded), so the number of members, and with it the
#                      number of contact slots, does not drift from target
select_members <- function(pop, p_member, totals) {
  if (totals == "expected") {
    # per age group: the expected number of members, rounded at random
    # (integer part, plus one with probability = the fractional part), drawn
    # without replacement from that group's people
    unlist(lapply(seq_len(pop$K), function(g) {
      who <- which(pop$group == g)
      x <- length(who) * p_member[g]
      n <- min(length(who), floor(x) + rbinom(1, 1, x - floor(x)))
      who[sample.int(length(who), n)]
    }))
  } else {
    # one coin flip per person
    which(rbinom(pop$N, 1, p_member[pop$group]) == 1)
  }
}

# -----------------------------------------------------------------------------
# assign_venues(): members split into venues of a given size (Work)
#
# sizes:    one number (every venue that size, e.g. WORK_MEDIAN_SIZE) or a
#           size-class table (see draw_venue_sizes())
# max_size: upper limit on venue size
# totals:   "expected" or "poisson" membership (select_members())
# returns   venue id per person, NA for people who are not members. Venue ids
#           are 1, 2, ... in the order the venues were filled.
# -----------------------------------------------------------------------------
assign_venues <- function(pop, p_member, sizes, max_size, totals) {
  ids <- select_members(pop, p_member, totals)
  # members are shuffled, so each venue gets a random mix of ages
  ids <- ids[sample.int(length(ids))]
  sz <- draw_venue_sizes(length(ids), sizes,
                         max_size = min(max_size, length(ids)))
  # the first sz[1] shuffled members go to venue 1, the next sz[2] to venue
  # 2, and so on
  venue <- rep(NA_integer_, pop$N)
  venue[ids] <- rep(seq_along(sz), sz)
  venue
}

# -----------------------------------------------------------------------------
# venues split by LEVEL of a school system (school_system_us.R or another
# country's file). system: data.frame(level, age_min, age_max, venue_size).
#   - members are chosen exactly as in assign_venues() (survey share with any
#     school contact, by age group)
#   - a member whose single-year age falls in a level's age range attends
#     that level (child care, elementary, middle, high, college, ...)
#   - members outside every age range (staff, e.g. teachers) are placed in a
#     level at random, in proportion to that level's number of students
#   - each level is split into venues of that level's venue_size
# returns the venue id per person (NA = not a member), with the level of
# each venue in attr(, "level")
# -----------------------------------------------------------------------------
assign_level_venues <- function(pop, p_member, system, totals) {
  ids <- select_members(pop, p_member, totals)
  ids <- ids[sample.int(length(ids))]
  age <- pop$age[ids]

  # level of each member from their single-year age (NA = no level fits)
  lvl <- rep(NA_integer_, length(ids))
  for (l in seq_len(nrow(system))) {
    lvl[age >= system$age_min[l] & age <= system$age_max[l]] <- l
  }
  # members older (or younger) than every level are staff: they are spread
  # over the levels in proportion to each level's number of students (all
  # levels equally if there are no students at all)
  staff <- which(is.na(lvl))
  if (length(staff)) {
    n_students <- tabulate(lvl[!is.na(lvl)], nbins = nrow(system))
    w <- if (sum(n_students) > 0) n_students else rep(1, nrow(system))
    lvl[staff] <- sample.int(nrow(system), length(staff), replace = TRUE,
                             prob = w)
  }

  # each level is split into venues of its own size; venue ids continue
  # across levels (level 1 gets 1..n1, level 2 gets n1+1.., ...), and the
  # level of every venue is remembered for reporting and plots
  venue <- rep(NA_integer_, pop$N)
  venue_level <- character(0)
  next_id <- 0L
  for (l in seq_len(nrow(system))) {
    who <- ids[lvl == l]
    if (!length(who)) next
    sz <- draw_venue_sizes(length(who), system$venue_size[l],
                           max_size = length(who))
    venue[who] <- next_id + rep(seq_along(sz), sz)
    venue_level <- c(venue_level, rep(system$level[l], length(sz)))
    next_id <- next_id + length(sz)
  }
  attr(venue, "level") <- venue_level
  venue
}

# -----------------------------------------------------------------------------
# venue_targets(): contact targets for the members of a setting
#
# C_set:    the setting's reciprocal target matrix (mean contacts per PERSON)
# p_member: membership share per age group
# returns   N x K target matrix; non-members get 0
#
# Only members make contacts in the setting, so each member must carry the
# contacts of the whole age group: per-member targets = C_set[g, h] / p_g.
# (Members are N_g p_g people, and N_g p_g * C_set[g, h] / p_g = N_g C_set
# [g, h], the setting's total.)
#
# per-member target matrix: rows divided by membership share.
# Targets are drawn once over ALL members (block draw, so slots g->h equal
# h->g exactly), not per venue: capping at a small venue's size would drop
# slots (a 3-person workplace cannot hold ~12 contacts each). The venue then
# restricts the first pass of the sampler; spillover places what is left.
venue_targets <- function(pop, venue, C_set, p_member, totals) {
  Cm <- C_set / p_member                         # row g / p_g
  target <- matrix(0L, pop$N, pop$K, dimnames = list(NULL, pop$lev))
  # block draw over all members together (00_people.R)
  mem <- which(!is.na(venue))
  target[mem, ] <- draw_targets_blocks(pop$group[mem], Cm, totals)
  target
}

# -----------------------------------------------------------------------------
# all settings on one household-based population
#   venue_spec: list(School = list(sizes = ..., max_size = ...), Work = ...)
#   spillover:  after the within-venue pass, fill leftover slots across venues
#
# pop:          households_population() output
# D_list:       survey matrices per setting (setting_matrices())
# rho_boost:    closure strength per setting, e.g.
#               list(Household = 0, School = 100, Work = 100, Other = 10)
# ep, cut_fun:  survey data and age grouping (for membership_probs())
# venue_spec:   one entry per setting that has venues (other than
#               Household), either
#                 list(system = SCHOOL_SYSTEM_US)     venues by school level
#                 list(sizes = 73, max_size = Inf)     venues of one size
#               a setting not in venue_spec (Other) has no venues
# order:        build order; earlier settings get first pick of each pair
# spillover:    after the within-venue pass, fill leftover slots across
#               venues of the same setting
# totals:       "expected" (used in the scripts) or "poisson": how block
#               totals and memberships are rounded
# membership_floor: minimum membership share per age group
#               (membership_probs())
# rho_baseline, person_order, block_order, freeze_nn: sampler settings,
#               passed to build_network()
# All of these come from 00_config.R; none has a default here.
# returns       a named list of layers (nets), one per setting. Each net also
#               carries: venue_id (venue per person), within_venue (contact
#               slots filled inside venues, before spillover), p_member, C
#               (its reciprocal target), setting and age.
# -----------------------------------------------------------------------------
build_venue_layers <- function(pop, D_list, rho_boost, ep, cut_fun,
                               venue_spec, order, spillover,
                               rho_baseline, totals, membership_floor,
                               person_order, block_order, freeze_nn,
                               verbose = FALSE) {
  totals <- match.arg(totals, c("poisson", "expected"))
  # excl[[i]]: everyone person i is already connected to in an earlier
  # layer; passed to the sampler so no pair gets a second setting
  excl   <- replicate(pop$N, integer(0), simplify = FALSE)
  layers <- list()

  for (L in order) {
    # target for this setting, made reciprocal for the population's
    # actual group sizes
    C_L <- symmetrize_C(D_list[[L]], pop$N_g)

    # targets and venues by kind of setting
    if (L == "Household") {
      target <- pop$hh_target
      venue  <- pop$hh
      p_mem  <- NULL
    } else if (L %in% names(venue_spec)) {
      p_mem  <- membership_probs(ep, cut_fun, pop$lev, L,
                                 floor_p = membership_floor)
      venue  <- if (!is.null(venue_spec[[L]]$system))
        assign_level_venues(pop, p_mem, venue_spec[[L]]$system, totals) else
        assign_venues(pop, p_mem, venue_spec[[L]]$sizes,
                      venue_spec[[L]]$max_size, totals)
      target <- venue_targets(pop, venue, C_L, p_mem, totals)
    } else {
      target <- draw_targets_blocks(pop$group, C_L, totals)
      venue  <- NULL
      p_mem  <- NULL
    }

    # first pass: contacts only inside each person's venue (households,
    # schools, workplaces), never with someone from an earlier layer
    net <- build_people(pop$group, target, K = pop$K)
    net$exclude <- excl
    net$venue   <- venue
    build_network(net, rho_baseline = rho_baseline,
                  rho_boost = rho_boost[[L]], person_order = person_order,
                  block_order = block_order, freeze_nn = freeze_nn,
                  verbose = verbose)

    # contacts placed inside the venue, before any spillover
    net$within_venue <- sum(realized_counts(net))
    # spillover pass (School / Work): run the sampler again on the same
    # layer without the venue restriction, so slots a venue could not hold
    # are filled with members of other venues. Households are complete
    # groups and never need it.
    if (!is.null(venue) && spillover && L != "Household") {
      net$venue <- NULL
      build_network(net, rho_baseline = rho_baseline,
                    rho_boost = rho_boost[[L]],
                    person_order = person_order,
                    block_order = block_order, freeze_nn = freeze_nn,
                    verbose = verbose)
    }

    # tidy up the working fields and keep what later steps need
    net$exclude   <- NULL
    net$venue     <- NULL
    net$venue_id  <- venue
    net$p_member  <- p_mem
    net$C         <- C_L
    net$setting   <- L
    net$age       <- pop$age
    layers[[L]]   <- net

    # add this layer's contacts to the exclusion lists for later layers
    for (p in net$people) {
      js <- unlist(p$contacts)
      if (length(js)) excl[[p$id]] <- c(excl[[p$id]], js)
    }
    if (verbose) cat("built layer", L, "\n")
  }
  layers
}
