# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# K AGE GROUPS: CONTACT MATRIX, TARGETS AND THE NETWORK OBJECT
#
# Functions only (nothing runs when sourced). Paths are relative to the repo
# root, so run from there (the RSV_sim.Rproj working directory).
#
# The model works with K age groups. A contact matrix C (K x K) says how many
# contacts, on average, a person in group g has with people in group h. Each
# person then gets a "target": how many contacts they should end up with in
# each group. The sampler (01_sampler.R) fills those targets.
#
#   load_contact_matrix(age_breaks) -> K x K matrix C, C[g, h] = mean contacts a
#                                      person in group g has with people in h
#   census_props(age_breaks)        -> population share of each group
#   group_counts(N, props)          -> integer group sizes that sum to N
#   symmetrize_C(C, N_g)            -> reciprocity fix for the simulated sizes
#   draw_targets(group, C)          -> per-person Poisson targets (old method)
#   draw_targets_blocks(group, C)   -> targets drawn per PAIR of groups, so
#                                      both sides of every pair balance
#   build_people(group, target)     -> network object (people + bookkeeping)
#
# load_contact_matrix() and census_props() use the 5-year bins of
# Total-M-by5_80-df.csv (an earlier export of the Epistorm-Mix matrix). The
# final pipeline builds its matrices from the survey directly
# (06_epistorm.R) and uses the other functions here unchanged.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# the 5-year bins used in Total-M-by5_80-df.csv (lower bounds), last is 80+
BINS5_LOWER <- seq(0, 80, by = 5)

# -----------------------------------------------------------------------------
# age_labels(): readable labels for a set of group lower bounds, e.g.
# c(0, 5, 20, 65) -> "0-4" "5-19" "20-64" "65+"
# The upper bound of each group is the next lower bound minus 1; the last
# group is open-ended ("65+").
# -----------------------------------------------------------------------------
age_labels <- function(age_breaks) {
  upper <- c(age_breaks[-1] - 1, NA)
  ifelse(is.na(upper), paste0(age_breaks, "+"), paste0(age_breaks, "-", upper))
}

# -----------------------------------------------------------------------------
# check_breaks(): stop early if the requested age groups cannot be built from
# the 5-year bins (they must start at 0, increase, and fall on bin edges)
# -----------------------------------------------------------------------------
check_breaks <- function(age_breaks) {
  stopifnot(
    is.numeric(age_breaks),
    age_breaks[1] == 0,
    !is.unsorted(age_breaks, strictly = TRUE),
    all(age_breaks %in% BINS5_LOWER)   # must line up with the 5-year bins
  )
  invisible(TRUE)
}

# which of the K groups each 5-year bin falls into (length 17)
# e.g. with age_breaks c(0, 5, 20, 65): bins 0-4 -> 1, 5-9, 10-14, 15-19 -> 2,
# 20-24 ... 60-64 -> 3, 65+ -> 4
bin_to_group <- function(age_breaks) {
  findInterval(BINS5_LOWER, age_breaks)
}

# -----------------------------------------------------------------------------
# population per 5-year bin, from the 2024 Census file in the repo
# (SEX == 0 is both sexes; AGE 999 is the all-ages total row, so it is
#  dropped; ages 80 and over are pooled into the last bin)
# returns a numeric vector of length 17
# -----------------------------------------------------------------------------
# census_file: cfg$census_file (00_config.R)
census_bin_pop <- function(census_file) {
  dt <- read.csv(census_file)
  dt <- dt[dt$SEX == 0 & dt$AGE < 999, ]
  bin <- pmin(dt$AGE %/% 5, 16) + 1             # 1..17, 80+ pooled
  as.numeric(tapply(dt$POPESTIMATE2024, bin, sum))
}

# -----------------------------------------------------------------------------
# census_props(): share of the population in each of the K groups (sums to 1),
# named with age_labels()
# -----------------------------------------------------------------------------
census_props <- function(age_breaks, census_file) {
  check_breaks(age_breaks)
  pop5 <- census_bin_pop(census_file)
  popK <- as.numeric(tapply(pop5, bin_to_group(age_breaks), sum))
  setNames(popK / sum(popK), age_labels(age_breaks))
}

# -----------------------------------------------------------------------------
# collapse the 17 x 17 matrix to K x K
#   C_K[G, H] = sum_{g in G} pop_g * sum_{h in H} C[g, h]  /  sum_{g in G} pop_g
# i.e. contacts with H are summed, respondents in G are averaged (pop-weighted)
#
# Why summed vs averaged: a person's contacts with a wider group H are the
# sum of their contacts with each 5-year bin in H. A wider group G of
# respondents, though, is a mix of people from several bins, so their mean is
# the population-weighted average over those bins.
# returns a K x K matrix with age_labels() as row and column names
# -----------------------------------------------------------------------------
# cm_file, census_file: cfg$contact_matrix_file, cfg$census_file
load_contact_matrix <- function(age_breaks, cm_file, census_file) {
  check_breaks(age_breaks)

  # the long table (respondent bin, contact bin, mean contacts) -> 17 x 17
  x <- read.csv(cm_file)
  lev <- c(paste0(BINS5_LOWER[-17], "-", BINS5_LOWER[-17] + 4), "80+")
  M17 <- xtabs(ncont ~ factor(resp_age_by5_80, levels = lev) +
                 factor(cont_age_by5_80, levels = lev), data = x)
  M17 <- matrix(as.numeric(M17), 17, 17, dimnames = list(lev, lev))

  pop5 <- census_bin_pop(census_file)
  grp  <- bin_to_group(age_breaks)
  K    <- length(age_breaks)

  C <- matrix(0, K, K)
  for (G in 1:K) {
    rows <- which(grp == G)                    # 5-year bins in group G
    w <- pop5[rows] / sum(pop5[rows])          # their population weights
    for (H in 1:K) {
      cols <- which(grp == H)                  # 5-year bins in group H
      C[G, H] <- sum(w * rowSums(M17[rows, cols, drop = FALSE]))
    }
  }
  dimnames(C) <- list(age_labels(age_breaks), age_labels(age_breaks))
  C
}

# -----------------------------------------------------------------------------
# reciprocity: total g->h ties must equal total h->g ties
#   C'[g, h] = 0.5 * (C[g, h] + C[h, g] * N_h / N_g)  =>  N_g C'[g,h] symmetric
# use the SIMULATED group sizes
#
# Why: in a network every contact counts for both people, so the N_g people
# in group g must have exactly as many contacts with group h as the N_h
# people in h have with g. Survey matrices break this, because each age group
# reports separately. Averaging the two groups' accounts fixes it and keeps
# the total number of contacts the same. Diagonal cells (g == h) do not
# change.
# C:   K x K contact matrix;  N_g: group sizes (length K, all > 0)
# returns the reciprocal K x K matrix, same names as C
# -----------------------------------------------------------------------------
symmetrize_C <- function(C, N_g) {
  stopifnot(nrow(C) == ncol(C), length(N_g) == nrow(C), all(N_g > 0))
  # t(C)[g, h] = C[h, g];  outer(1 / N_g, N_g)[g, h] = N_h / N_g
  Cs <- 0.5 * (C + t(C) * outer(1 / N_g, N_g))
  dimnames(Cs) <- dimnames(C)
  Cs
}

# -----------------------------------------------------------------------------
# group_counts(): integer group sizes that sum exactly to N
# (largest remainder: round every N * props down, then give the people that
#  are still missing to the groups with the largest fractional parts)
# returns a named integer vector
# -----------------------------------------------------------------------------
group_counts <- function(N, props) {
  raw <- N * props
  n <- floor(raw)
  short <- N - sum(n)
  if (short > 0) {
    add <- order(raw - n, decreasing = TRUE)[1:short]
    n[add] <- n[add] + 1
  }
  setNames(as.integer(n), names(props))
}

# -----------------------------------------------------------------------------
# Poisson targets: target[i, h] ~ Pois(C[g_i, h])
# capped at the number of people available in h (excluding self)
#
# This was the first method. Each person's targets are drawn independently,
# so the slots g -> h and h -> g do not balance and some slots can never be
# filled (about 4-5%). draw_targets_blocks() below fixes this; this function
# is kept for comparison (targets = "person").
# group: age group (1..K) per person;  C: K x K matrix
# returns an N x K integer matrix of targets
# -----------------------------------------------------------------------------
draw_targets <- function(group, C) {
  K <- nrow(C)
  N_g <- tabulate(group, nbins = K)
  N <- length(group)
  # C[group, ] is an N x K matrix of each person's expected contacts;
  # rpois() fills it column by column, matching matrix(..., N, K)
  target <- matrix(rpois(N * K, lambda = C[group, , drop = FALSE]), N, K)
  # cap: nobody can have more contacts in h than there are people in h
  cap <- matrix(N_g, N, K, byrow = TRUE)
  cap[cbind(1:N, group)] <- cap[cbind(1:N, group)] - 1
  target <- pmin(target, cap)
  colnames(target) <- colnames(C)
  target
}

# -----------------------------------------------------------------------------
# Block targets: draw the number of EDGES per pair of groups, then hand out
# the stubs, so total g->h slots equal total h->g slots exactly.
#   g != h : E[g,h] ~ Pois(N_g * C[g,h])   (C should be reciprocal, so this
#            equals N_h * C[h,g]); E stubs go to group g, E stubs to group h
#   g == h : E[g,g] ~ Pois(N_g * C[g,g] / 2); 2E stubs go to group g
# Stubs are spread uniformly at random over the members (multinomial), so a
# person's count is ~Pois(C[g,h]) as in draw_targets(). Anyone above the cap
# (group size, minus self within group) has the excess moved to members with
# room.
#
# A "stub" is one open slot: half of a future contact. Each contact between
# g and h uses one stub of a g-person and one stub of an h-person, so giving
# both sides the same number of stubs is what makes it possible, in
# principle, to fill every slot.
# -----------------------------------------------------------------------------

# spread_stubs(): hand n_stubs stubs out at random over n_people people,
# nobody getting more than cap
# returns an integer vector of length n_people (stubs per person)
spread_stubs <- function(n_stubs, n_people, cap) {
  if (n_people == 0 || n_stubs == 0) return(integer(n_people))
  # never hand out more stubs than everyone can hold
  n_stubs <- min(n_stubs, n_people * cap)
  # each stub goes to a uniformly random person (multinomial counts)
  t <- tabulate(sample.int(n_people, n_stubs, replace = TRUE),
                nbins = n_people)
  # anyone over the cap gives back the excess ...
  excess <- sum(pmax(t - cap, 0))
  t <- pmin(t, cap)
  # ... which is handed, one stub each, to random people who still have room
  while (excess > 0) {
    room <- which(t < cap)
    # (sample() on a single number n would sample from 1:n, hence the check)
    k <- if (length(room) == 1) room else
      sample(room, min(excess, length(room)))
    t[k] <- t[k] + 1L
    excess <- excess - length(k)
  }
  t
}

# totals = "poisson":  E ~ Poisson(expected)      (default, as before)
#          "expected": E = expected, randomly rounded to an integer, so block
#                      totals (and the realized matrix) do not wander from
#                      the target by Poisson noise
# lam: the expected number of contacts in the block
# returns one integer
draw_block_total <- function(lam, totals) {
  if (totals == "poisson") return(rpois(1, lam))
  # random rounding: floor(lam), plus 1 with probability equal to the
  # fractional part, so the expected value is exactly lam
  floor(lam) + rbinom(1, 1, lam - floor(lam))
}

# -----------------------------------------------------------------------------
# draw_targets_blocks(): targets per person, drawn block by block
# group:  age group (1..K) per person
# C:      K x K (reciprocal) contact matrix for these people
# totals: "poisson" or "expected" (see draw_block_total())
# returns an N x K integer matrix: target[i, h] = contacts person i should
# have with group h
# -----------------------------------------------------------------------------
draw_targets_blocks <- function(group, C, totals) {
  totals <- match.arg(totals, c("poisson", "expected"))
  K <- nrow(C)
  N <- length(group)
  N_g <- tabulate(group, nbins = K)
  ids <- lapply(1:K, function(g) which(group == g))   # members of each group
  target <- matrix(0L, N, K, dimnames = list(NULL, colnames(C)))

  # each unordered pair of groups once (h >= g)
  for (g in 1:K) for (h in g:K) {
    if (N_g[g] == 0 || N_g[h] == 0) next
    if (g == h) {
      # contacts inside one group: E edges use 2E stubs of that group
      if (N_g[g] < 2) next
      E <- draw_block_total(N_g[g] * C[g, g] / 2, totals)
      E <- min(E, N_g[g] * (N_g[g] - 1) / 2)          # complete graph max
      target[ids[[g]], g] <- spread_stubs(2 * E, N_g[g], N_g[g] - 1)
    } else {
      # contacts between two groups: E stubs on each side
      # = N_g C[g,h] if C is reciprocal
      lam <- 0.5 * (N_g[g] * C[g, h] + N_g[h] * C[h, g])
      E <- min(draw_block_total(lam, totals), N_g[g] * N_g[h])
      target[ids[[g]], h] <- spread_stubs(E, N_g[g], N_g[h])
      target[ids[[h]], g] <- spread_stubs(E, N_g[h], N_g[g])
    }
  }
  target
}

# -----------------------------------------------------------------------------
# network object
#   net$people[[i]]  : environment with id, group, target (K), contacts (K list)
#   net$remaining    : N x K open slots of person i toward group h
#   net$ids_in_group : list of K id vectors (sorted)
# Ids equal positions in people and rows in remaining.
#
# How contacts are stored: person i's contacts are a list of K integer
# vectors, contacts[[h]] = ids of i's contacts in group h, in the order they
# were added (NULL = none yet). Every contact is stored on both sides.
#
# Why environments: an R environment is modified in place, so the sampler can
# add a contact to person j without copying the whole list of people. (A plain
# list would be copied on every change.) The network object itself is an
# environment for the same reason. Rebuild it from scratch before every run:
# re-running the sampler on the same object keeps the contacts already made.
#
# group:  age group (1..K) per person;  target: N x K targets
# returns the network environment `net`
# -----------------------------------------------------------------------------
build_people <- function(group, target, K = ncol(target)) {
  N <- length(group)
  stopifnot(nrow(target) == N, all(group %in% 1:K))

  people <- vector("list", N)
  for (i in 1:N) {
    p <- new.env()
    p$id       <- i
    p$group    <- group[i]
    p$target   <- target[i, ]
    p$contacts <- vector("list", K)            # K empty (NULL) slots
    class(p)   <- "Person"                     # so print() uses print.Person
    people[[i]] <- p
  }

  net <- new.env()
  net$K            <- K
  net$N            <- N
  net$group        <- group
  net$target       <- target
  net$people       <- people
  net$remaining    <- target                   # nothing filled yet
  net$ids_in_group <- lapply(1:K, function(h) which(group == h))
  net
}

# print one person: id, group, and per group "contacts made / target: ids"
print.Person <- function(x, ...) {
  cat(paste0("<Person ", x$id, ", group ", x$group, ">\n"))
  for (h in seq_along(x$contacts)) {
    cat(paste0("  group ", h, " (", length(x$contacts[[h]]), "/",
               x$target[h], "): ",
               paste(x$contacts[[h]], collapse = " "), "\n"))
  }
  invisible(x)
}
