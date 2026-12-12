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
household_templates <- function(ep, cut_fun, lev, max_size = 12) {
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
fit_households <- function(tmpl, props, C_hh, lambda = 1e-3, w_people = 5,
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
# -----------------------------------------------------------------------------
membership_probs <- function(ep, cut_fun, lev, setting, floor_p = 0.02) {
  resp <- as.data.table(ep$resp)
  cont <- as.data.table(ep$cont)[tolower(cont_setting) == tolower(setting)]
  any_c <- cont[, .N, by = resp_id]
  resp <- any_c[resp, on = "resp_id"]
  resp[is.na(N), N := 0]
  resp[, g := factor(cut_fun(resp_age), levels = lev)]
  p <- resp[, .(p = sum(weight * (N > 0)) / sum(weight)), by = g]
  out <- setNames(p$p[match(lev, as.character(p$g))], lev)
  out[is.na(out)] <- 0
  pmax(out, floor_p)        # floor so every row of the target can be met
}

# sizes: a single number (every venue that size, e.g. the mean from
#        venue_sizes.R), or data.frame(lower, upper, weight) with
#        weight = share of venues in each size class (upper capped at max_size)
draw_venue_sizes <- function(n_needed, sizes, max_size) {
  if (is.numeric(sizes) && length(sizes) == 1) {
    s   <- max(1L, min(as.integer(round(sizes)), max_size))
    out <- rep(s, ceiling(n_needed / s))
    out[length(out)] <- out[length(out)] - (sum(out) - n_needed)
    return(out[out > 0])
  }
  out <- integer(0)
  while (sum(out) < n_needed) {
    k  <- sample.int(nrow(sizes), 1, prob = sizes$weight)
    lo <- sizes$lower[k]; hi <- min(sizes$upper[k], max_size)
    s  <- if (hi <= lo) lo else sample(lo:hi, 1)
    out <- c(out, s)
  }
  out[length(out)] <- out[length(out)] - (sum(out) - n_needed)
  out[out > 0]
}

# totals = "poisson":  each person joins with probability p (Bernoulli)
#          "expected": exactly N_g * p_g members per age group (randomly
#                      rounded), so the number of members, and with it the
#                      number of contact slots, does not drift from target
select_members <- function(pop, p_member, totals = "poisson") {
  if (totals == "expected") {
    unlist(lapply(seq_len(pop$K), function(g) {
      who <- which(pop$group == g)
      x <- length(who) * p_member[g]
      n <- min(length(who), floor(x) + rbinom(1, 1, x - floor(x)))
      who[sample.int(length(who), n)]
    }))
  } else {
    which(rbinom(pop$N, 1, p_member[pop$group]) == 1)
  }
}

assign_venues <- function(pop, p_member, sizes, max_size = Inf,
                          totals = "poisson") {
  ids <- select_members(pop, p_member, totals)
  ids <- ids[sample.int(length(ids))]
  sz <- draw_venue_sizes(length(ids), sizes,
                         max_size = min(max_size, length(ids)))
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
assign_level_venues <- function(pop, p_member, system, totals = "poisson") {
  ids <- select_members(pop, p_member, totals)
  ids <- ids[sample.int(length(ids))]
  age <- pop$age[ids]

  lvl <- rep(NA_integer_, length(ids))
  for (l in seq_len(nrow(system))) {
    lvl[age >= system$age_min[l] & age <= system$age_max[l]] <- l
  }
  staff <- which(is.na(lvl))
  if (length(staff)) {
    n_students <- tabulate(lvl[!is.na(lvl)], nbins = nrow(system))
    w <- if (sum(n_students) > 0) n_students else rep(1, nrow(system))
    lvl[staff] <- sample.int(nrow(system), length(staff), replace = TRUE,
                             prob = w)
  }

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

# per-member target matrix: rows divided by membership share.
# Targets are drawn once over ALL members (block draw, so slots g->h equal
# h->g exactly), not per venue: capping at a small venue's size would drop
# slots (a 3-person workplace cannot hold ~12 contacts each). The venue then
# restricts the first pass of the sampler; spillover places what is left.
venue_targets <- function(pop, venue, C_set, p_member, totals = "poisson") {
  Cm <- C_set / p_member                         # row g / p_g
  target <- matrix(0L, pop$N, pop$K, dimnames = list(NULL, pop$lev))
  mem <- which(!is.na(venue))
  target[mem, ] <- draw_targets_blocks(pop$group[mem], Cm, totals)
  target
}

# -----------------------------------------------------------------------------
# all settings on one household-based population
#   venue_spec: list(School = list(sizes = ..., max_size = ...), Work = ...)
#   spillover:  after the within-venue pass, fill leftover slots across venues
# -----------------------------------------------------------------------------
build_venue_layers <- function(pop, D_list, rho_boost, ep, cut_fun,
                               venue_spec,
                               order = c("Household", "School", "Work",
                                         "Other"),
                               spillover = TRUE, rho_baseline = 1,
                               totals = c("poisson", "expected"),
                               verbose = FALSE) {
  totals <- match.arg(totals)
  excl   <- replicate(pop$N, integer(0), simplify = FALSE)
  layers <- list()

  for (L in order) {
    C_L <- symmetrize_C(D_list[[L]], pop$N_g)

    if (L == "Household") {
      target <- pop$hh_target
      venue  <- pop$hh
      p_mem  <- NULL
    } else if (L %in% names(venue_spec)) {
      p_mem  <- membership_probs(ep, cut_fun, pop$lev, L)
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

    net <- build_people(pop$group, target, K = pop$K)
    net$exclude <- excl
    net$venue   <- venue
    build_network(net, rho_baseline = rho_baseline,
                  rho_boost = rho_boost[[L]], verbose = verbose)

    # contacts placed inside the venue, before any spillover
    net$within_venue <- sum(realized_counts(net))
    if (!is.null(venue) && spillover && L != "Household") {
      net$venue <- NULL
      build_network(net, rho_baseline = rho_baseline,
                    rho_boost = rho_boost[[L]], verbose = verbose)
    }

    net$exclude   <- NULL
    net$venue     <- NULL
    net$venue_id  <- venue
    net$p_member  <- p_mem
    net$C         <- C_L
    net$setting   <- L
    net$age       <- pop$age
    layers[[L]]   <- net

    for (p in net$people) {
      js <- unlist(p$contacts)
      if (length(js)) excl[[p$id]] <- c(excl[[p$id]], js)
    }
    if (verbose) cat("built layer", L, "\n")
  }
  layers
}
