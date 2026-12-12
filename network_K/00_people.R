# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# K AGE GROUPS: CONTACT MATRIX + POPULATION
#
# Functions only (nothing runs when sourced). Paths are relative to the repo
# root, so run from there (the RSV_sim.Rproj working directory).
#
#   load_contact_matrix(age_breaks) -> K x K matrix C, C[g, h] = mean contacts a
#                                      person in group g has with people in h
#   census_props(age_breaks)        -> population share of each group
#   group_counts(N, props)          -> integer group sizes that sum to N
#   symmetrize_C(C, N_g)            -> reciprocity fix for the simulated sizes
#   build_people(group, target)     -> network object (people + bookkeeping)
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# the 5-year bins used in Total-M-by5_80-df.csv (lower bounds), last is 80+
BINS5_LOWER <- seq(0, 80, by = 5)

# label a set of lower bounds, e.g.
# c(0, 5, 20, 65) -> "0-4" "5-19" "20-64" "65+"
age_labels <- function(age_breaks) {
  upper <- c(age_breaks[-1] - 1, NA)
  ifelse(is.na(upper), paste0(age_breaks, "+"), paste0(age_breaks, "-", upper))
}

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
bin_to_group <- function(age_breaks) {
  findInterval(BINS5_LOWER, age_breaks)
}

# -----------------------------------------------------------------------------
# population share per 5-year bin, from the 2024 Census file in the repo
# -----------------------------------------------------------------------------
census_bin_pop <- function(census_file = "nc-est2024-agesex-res.csv") {
  dt <- read.csv(census_file)
  dt <- dt[dt$SEX == 0 & dt$AGE < 999, ]
  bin <- pmin(dt$AGE %/% 5, 16) + 1             # 1..17, 80+ pooled
  as.numeric(tapply(dt$POPESTIMATE2024, bin, sum))
}

census_props <- function(age_breaks,
                         census_file = "nc-est2024-agesex-res.csv") {
  check_breaks(age_breaks)
  pop5 <- census_bin_pop(census_file)
  popK <- as.numeric(tapply(pop5, bin_to_group(age_breaks), sum))
  setNames(popK / sum(popK), age_labels(age_breaks))
}

# -----------------------------------------------------------------------------
# collapse the 17 x 17 matrix to K x K
#   C_K[G, H] = sum_{g in G} pop_g * sum_{h in H} C[g, h]  /  sum_{g in G} pop_g
# i.e. contacts with H are summed, respondents in G are averaged (pop-weighted)
# -----------------------------------------------------------------------------
load_contact_matrix <- function(age_breaks,
                                cm_file = "Total-M-by5_80-df.csv",
                                census_file = "nc-est2024-agesex-res.csv") {
  check_breaks(age_breaks)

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
    rows <- which(grp == G)
    w <- pop5[rows] / sum(pop5[rows])
    for (H in 1:K) {
      cols <- which(grp == H)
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
# -----------------------------------------------------------------------------
symmetrize_C <- function(C, N_g) {
  stopifnot(nrow(C) == ncol(C), length(N_g) == nrow(C), all(N_g > 0))
  Cs <- 0.5 * (C + t(C) * outer(1 / N_g, N_g))
  dimnames(Cs) <- dimnames(C)
  Cs
}

# integer group sizes that sum to N (largest remainder)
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
# -----------------------------------------------------------------------------
draw_targets <- function(group, C) {
  K <- nrow(C)
  N_g <- tabulate(group, nbins = K)
  N <- length(group)
  target <- matrix(rpois(N * K, lambda = C[group, , drop = FALSE]), N, K)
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
# -----------------------------------------------------------------------------
spread_stubs <- function(n_stubs, n_people, cap) {
  if (n_people == 0 || n_stubs == 0) return(integer(n_people))
  n_stubs <- min(n_stubs, n_people * cap)
  t <- tabulate(sample.int(n_people, n_stubs, replace = TRUE),
                nbins = n_people)
  excess <- sum(pmax(t - cap, 0))
  t <- pmin(t, cap)
  while (excess > 0) {
    room <- which(t < cap)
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
draw_block_total <- function(lam, totals) {
  if (totals == "poisson") return(rpois(1, lam))
  floor(lam) + rbinom(1, 1, lam - floor(lam))
}

draw_targets_blocks <- function(group, C, totals = c("poisson", "expected")) {
  totals <- match.arg(totals)
  K <- nrow(C)
  N <- length(group)
  N_g <- tabulate(group, nbins = K)
  ids <- lapply(1:K, function(g) which(group == g))
  target <- matrix(0L, N, K, dimnames = list(NULL, colnames(C)))

  for (g in 1:K) for (h in g:K) {
    if (N_g[g] == 0 || N_g[h] == 0) next
    if (g == h) {
      if (N_g[g] < 2) next
      E <- draw_block_total(N_g[g] * C[g, g] / 2, totals)
      E <- min(E, N_g[g] * (N_g[g] - 1) / 2)          # complete graph max
      target[ids[[g]], g] <- spread_stubs(2 * E, N_g[g], N_g[g] - 1)
    } else {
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
    p$contacts <- vector("list", K)
    class(p)   <- "Person"
    people[[i]] <- p
  }

  net <- new.env()
  net$K            <- K
  net$N            <- N
  net$group        <- group
  net$target       <- target
  net$people       <- people
  net$remaining    <- target
  net$ids_in_group <- lapply(1:K, function(h) which(group == h))
  net
}

print.Person <- function(x, ...) {
  cat(paste0("<Person ", x$id, ", group ", x$group, ">\n"))
  for (h in seq_along(x$contacts)) {
    cat(paste0("  group ", h, " (", length(x$contacts[[h]]), "/",
               x$target[h], "): ",
               paste(x$contacts[[h]], collapse = " "), "\n"))
  }
  invisible(x)
}
