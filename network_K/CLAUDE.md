# Clustered contact networks across K age groups (project notes)

This file is the handoff from a long design chat. Read it first. The sketch
code further down was the starting point; the implemented, tested version is in
this folder (see "Status").

## Status (2026-12-11)

Implemented in `network_K/` (the old scripts at the repo root are untouched).
Run everything from the repo root.

| File | What it is |
|---|---|
| `00_people.R` | contact matrix collapsed to K groups (`age_breaks`), Census group shares, `symmetrize_C`, Poisson `draw_targets`, `build_people` |
| `01_sampler.R` | `setContact`, `fill_person`, `set_contacts` (explicit stack, same order as recursion), `build_network`, `get_edges_K` |
| `02_validate.R` | integrity checks, realized vs target matrix, degrees per group, clustering, `plot_network_K` |
| `03_run.R` | driver: K = 4 build with no boost, global `rho_boost`, K x K `rho_boost`, and a sweep |
| `04_test_reproduce.R` | K = 2 (M empty) vs the Z-only code in `06_runIt.R`: 30 runs, edge sets `identical()`; side-by-side plots in `figures/reproduce_06_runIt.pdf` |
| `05_validate_vs_epistorm.R` | `age_matrix_s_fct` method from `02_EpistormMix.R` as a function (checked equal to 02), network built from that matrix, same method applied to the simulated people, compared cell by cell; `figures/validate_vs_epistorm.pdf` |
| `06_epistorm.R` | functions: `epistorm_fct_matrix` (02 method), `to_matrix`, Epistorm/Census loaders, `assign_ages`, `net_to_survey` (one net or a named list of layers) |
| `07_layers.R` | functions: `setting_matrices`, `make_population`, `build_layers` (one layer per setting, no overlap), `layer_edges`, `layer_overlap`, `union_igraph` |
| `08_run_layers.R` | builds Household/School/Work/Other layers on one population and validates each setting and Total against its reciprocal target; `figures/layers_*.pdf` |
| `09_venues.R` | functions: household templates + fit + fill, membership by age, venue assignment, per-member targets, `build_venue_layers` (venues + spillover) |
| `10_layer_report.R` | functions: `layer_matrices`, `layer_table`, `layer_long`, `layer_plots`, `plot_layers_network` (used by 08 and 11) |
| `11_run_venues.R` | households + school/work venues + Other on one population, validated per setting; `figures/venues_*.pdf` |
| `school_system_us.R` | US school levels (child care 0-4, elementary K-5 5-10, middle 6-8 11-13, high 9-12 14-17, college 18-22) with a venue size per level; copy and edit for another country |
| `12_plot_layers.R` | igraph of each setting (and combined) for a small population; `figures/venues_layers_igraph.pdf` |
| `venue_sizes.R` | NCES 2021-22 school enrollment classes, BLS QCEW Q1 2026 establishment classes (sources in file) |
| `methods_text.md` | SMDM abstract methods draft |

Decisions taken:
- K comes from `age_breaks` (lower bounds, multiples of 5, up to 80), e.g.
  `c(0, 5, 20, 65)`. Source matrix is `Total-M-by5_80-df.csv` (17 five-year
  groups), collapsed with 2024 Census weights from `nc-est2024-agesex-res.csv`.
- Z/M in the old code = two age groups (gen Z, millennials).
- Targets (default `"block"`, `draw_targets_blocks`): edges per pair of
  groups E[g,h] ~ Poisson(N_g C[g,h]) (within group: Poisson(N_g C[g,g]/2)),
  stubs spread uniformly over members, capped at group size. Slots g->h equal
  h->g exactly; ~99.8-99.9% of slots fill. The old per-person Poisson draw
  (`"person"`, `draw_targets`) left ~4-5% unfilled (0-4 -> 5-19 at ~0.7).
- Epistorm comparison (Total, K = 17, N = 5000): the validation is simulated
  vs TARGET (the reciprocal matrix from `symmetrize_C`), with PASS if
  cor >= 0.99 and >= 99% of slots filled. Result: cor 0.997, mean |diff|
  0.024 per cell, max 0.12, PASS at rho_boost 0/100/1000. Target vs raw survey
  (mean 0.062, max 0.39) is the reciprocity adjustment, shown as context; it
  does not shrink with N (checked at 2000 and 5000). Biggest case: 5-10s report
  1.14 contacts with 10-15s, 10-15s report 0.35 back; target ~0.74.
- `symmetrize_C` averages the two groups' accounts:
  C'[g,h] = 0.5 (C[g,h] + C[h,g] N_h / N_g). Other rules (weighted, max, min)
  are candidate structural-uncertainty scenarios.
- `02_EpistormMix.R` bins are right-closed ([0,5], (5,10], ..., (80,120]);
  `Total-M-by5_80-df.csv` is labelled 0-4, 5-9. `05_` uses the 02 cut.
  02 sets `xenv = "Total"` then overwrites it with `"household"`, and later
  overwrites `age_matrix_s_fct` with raw weighted sums (no `ncont`).
- Per-setting validation (household, work, school) needs a separate network
  per setting (multilayer); `setting` in `05_` only switches the input matrix.
- Neighbor-of-neighbor counts are frozen per call (`freeze_nn = TRUE`) and
  counted across all groups. `rho_boost` is a scalar or a K x K matrix
  (row = chooser's group, column = group being chosen from).
- Defaults: random person order and random block order. `person_order = "id"`
  and `block_order = "fixed"` reproduce `06_runIt.R` exactly.
- `setContact` skips a tie that already exists (no double decrement).

Verified: the reproduction test passes for regular degree 2 and 3, Pois(1.5),
{2,3,4}, Pois(3), N = 20-200, five seeds. Because `06_set_Contacts.R` contains
`stopifnot(all.equal(loop, vectorized))`, this also confirms the loop and
vectorized boosts are numerically identical; differing chains came from the
RNG stream (`zPois` is drawn before `set.seed` in `04_network2.R`, and the seed
is set once outside the 100-run loop). The sampler runs for K = 1, 2, 4, 8, 17 and
N up to 5000 (a few seconds each).

Setting layers (added 2026-12-11):
- Decisions: every setting uses the same sampler with its own Epistorm-Mix
  matrix and its own rho_boost (household high); no pair is connected in more
  than one setting. Layers are built in order Household, School, Work, Other;
  each excludes pairs from earlier layers via `net$exclude` in `fill_person`
  (NULL by default, so single-layer results are unchanged). Closure counts
  shared contacts within the layer only.
- Survey settings add up exactly to Total (checked), so the layer union is
  validated against the Total target.
- Results (N = 5000, K = 17, seed 12245, rho 1000/100/100/10): 99.8-99.9% of
  slots filled per layer, 0 overlapping pairs, cor(sim, target) Household 0.980,
  School 0.997, Work 0.992, Other 0.974, Total 0.994; mean |diff| 0.006-0.029.
  Household and Other show CHECK only because cor < 0.99: their cells are small
  and even, so Poisson noise lowers the correlation. A relative-error rule may
  suit sparse layers better.
- Largest cell gaps (e.g. School 15-20 x 15-20, -0.26) are noise in the
  Poisson draw of block totals: drawn target 1.65-2.05 around 1.88 across
  seeds; realized = drawn. Within-group cells are noisier (sd ~ sqrt(2C/N_g)).
- Limitation: households barely cluster. Household transitivity is 0.02 at
  rho 1000 and the same at 1e5 (0 at rho 0). Each person's household targets
  are independent draws per age block, so the slots needed to close
  parent-parent-child triangles rarely line up. Real households need the
  "household cliques" approach (build households as complete groups whose age
  mix fits the household matrix), which was deferred.

Venues (added 2026-12-11): SETTING -> VENUE -> CLIQUE
- The sampler takes `net$venue` (venue id per person, NA = none): candidates
  must share the venue. NULL by default; single-layer results unchanged.
- Validity = each setting's simulated matrix matches its target. Educators
  are not special-cased (generalizability).
- Households (special case, complete cliques): templates = each survey
  respondent + ages of their Household contacts (all are "Person I live
  with"); household frequency = weight / size. `fit_households` solves a
  non-negative least squares (quadprog) for households per person of each of
  771 compositions so that people per age group = Census and the clique
  contact matrix = target household matrix; tiny pull (lambda 1e-5) toward
  the survey mix. Exact fit possible (cor 1.000, 522 compositions used).
  Households are drawn (randomized rounding) and filled; the population is
  the household members (N ~ Npeople).
- School/Work: membership by age = survey share with any contact in the
  setting (floor 0.02); venues sized from NCES / BLS size classes; targets
  per member = target / membership share, drawn once over all members (block
  draw); sampler first within venue, then spillover across venues for what a
  venue cannot hold. Drawing per venue capped slots in small workplaces and
  lost ~1/3 of work contacts, hence the global draw.
- Results (N 5015, 2256 households, seed 12245): Household cor 0.998
  (transitivity 1.0), School 0.998, Work 0.983, Other 0.972, Total 0.996;
  mean contacts within 0.07 of target in every setting; fill >= 99.3%.
  Share within venue: School 97%, Work 75%. Household size distribution and
  share with any household/school/work contact by age match the survey.
- Open: Other has no membership step, so ~80% have an Other contact vs ~45%
  in the survey (matrix still matches). Venue sizes are not scaled to N: with
  ~1,450 workers one 1000+ workplace holds most of them (2 schools for 710
  pupils); fine for the matrix, but structure needs larger N or a size cap.

Block totals and venue sizes (2026-12-11, later):
- `draw_targets_blocks(..., totals = "expected")`: each block's edge count is
  its expected value, randomly rounded, instead of a Poisson draw. Removes
  the block-total noise behind single off cells (School 15-20 x 15-20 was
  1.61 vs 1.88; now 1.87). Function default stays "poisson" (03/05 outputs
  unchanged); 08 and 11 use "expected".
- 08 with expected totals: cor >= 0.9998 and max |diff| <= 0.019 in every
  setting; all PASS.
- Venue sizes: a single number gives every venue that size. 11 now uses the
  per-venue means SCHOOL_MEAN_SIZE ~512 and WORK_MEAN_SIZE ~11.1
  (venue_sizes.R). 11 results: all settings PASS, cor 0.998-1.000, max
  |diff| <= 0.069. Within-venue share: School 92%, Work 23% (with the full
  BLS distribution it was 75%: 11-person workplaces cannot hold each worker's
  contacts with the right age groups, so most go to spillover).
  The median worker is in a 50-99 establishment (BLS employment shares), an
  alternative single size if more within-workplace structure is wanted.

Median venue sizes and expected membership (2026-12-11, later):
- 11 uses one size per venue = the venue size of the median PERSON:
  SCHOOL_MEDIAN_SIZE 658 (median student, 600-699 class, NCES enrollment
  shares) and WORK_MEDIAN_SIZE 73 (median worker, 50-99 class, BLS employment
  shares), interpolated within the class (`median_person_size`).
- With totals = "expected", venue membership is exactly N_g * p_g per age
  group (randomly rounded) instead of a coin flip per person; the coin flip
  had drawn ~3% too few workers (work 1.47 vs 1.52).
- Results (N 5015, seed 12245): every setting PASS, cor 0.998-1.000, max
  |diff| <= 0.042 (Household 0.030); mean contacts within 0.02 of target.
  Within venue: School 96%, Work 60%.
- Spillover meaning: contacts a venue cannot hold go to members of other
  venues of the same setting. These can represent people outside the
  workplace (or school) interacting with someone there: customers, clients,
  deliveries, visitors. Noted in 09_venues.R and 11_run_venues.R.

School system levels (2026-12-11, later):
- `venue_spec$School$system` = a table (level, age_min, age_max, venue_size)
  -> `assign_level_venues()`: members by single-year age into levels, staff
  (ages outside every level) spread over levels by student counts, then
  venues of each level's size. Child care / daycare is its own level.
- US sizes (median student's school): elementary 508 and high 1402 from NCES
  216.40 elementary and secondary/high enrollment columns; child care 75,
  middle 658 (all-schools median) and college 5000 are PLACEHOLDERS.
- Results (11, N 5015): every setting still PASS (School cor 1.000, max
  |diff| 0.036). School contacts inside a venue fell to 71% (was 96% with one
  school venue): the survey matrix uses 5-year age groups that straddle
  level boundaries (e.g. (10,15] = ages 11-15 spans middle and high), so a share of
  each child's age-group targets can only be met in another level's venue,
  via spillover. Per level: 48-64% inside.

Not done yet: real sizes for child care, middle and college; membership for
Other; epidemic runs; multiple seeds for the reported numbers.

## What the project does

Builds a synthetic contact network in R (igraph for plotting). Each person has a
target degree (`nZ`). New ties are sampled with extra weight (`rho_boost`) on
friends-of-friends (triadic closure), so the network has cliques. Sampling is
recursive: after a person gets contacts, `set_contacts()` is called on each of
their contacts. Original version has two types, Z and M (only Z is built so far).

Header notes from the author's script:
- Observation: with degree 2 it works (triangles), with degree 3 it does not.
- Next steps: get M and Z in the picture, generalize to multiple age groups,
  structural uncertainty analysis, SMDM (Society for Medical Decision Making)
  abstract due around Jan 12.
- Results depend heavily on the seed (e.g. "good results for 12 people, degree 3,
  seed 12245"). Plotting also uses seeds (layout seed 123). Always reset
  `set.seed()` before each full build when comparing versions, and rebuild the
  population from scratch each time (people are environments, modified in place).

## Current (Z/M) algorithm: `set_contacts(zi)` and its safety checks

Steps, in order. Keep every one of these when generalizing.

1. CHECK 1: if `nZ - length(contactZ) == 0`, return NULL (already full).
2. STEP 1: remove self from candidate ids and probs.
3. STEP 2 (only if contactZ is not NULL): boost candidates by
   `rho_boost * (number of my contacts they are also connected to)`, then remove
   my current contacts.
4. STEP 3: remove anyone who is full (`length(contactZ) == nZ`); guarded by
   `length(to_remove) > 0`.
5. STEP 4: if no candidates, `return(NULL)` and do NOT recurse. If
   candidates <= slots needed, take all of them. Otherwise
   `sample(zIDs, size = slots, prob = probs)`. Then `setContact` for each.
6. Recurse: `set_contacts(yi)` for each contact.

Why the safety checks matter:
- The `[-remX]` trap: `x[-integer(0)]` returns an EMPTY vector, so every
  removal must be guarded or provably non-empty.
- The `sample()` trap: `sample(5, ...)` samples from 1:5. A single candidate id
  must not reach `sample()`. The "candidates <= slots" branch prevents this; use
  `sample.int` in new code.
- **Infinite recursion**: returning NULL when there are no candidates is what
  stops two non-full contacts calling each other forever. Every call that
  recurses must have added at least one edge. This was implicit in the original
  structure and was missed in the first K-group sketch.
- `setContact` uses `unique()` so duplicate contacts cannot occur, and it adds
  the reverse direction.

## Step 2 history (what was tried and what was learned)

- The original Step 2 used `current_z_wrap()`, which boosted **everyone in the
  connected component** (recursive closure), not just neighbors-of-neighbors, by
  a flat `rho_boost`. With degree 3 this drives disjoint K4 blocks and, when
  those dead-end, baseline-weight ties out of the component. This may explain
  "2 works, 3 doesn't".
- Replaced with a **differential 2-hop boost**: count shared contacts and add
  `rho_boost * count`. Current Step 2 code (loop version, known to work):

```r
nn <- unlist(lapply(this_obj$contactZ, function(j) zlist[[j]]$contactZ))
shared <- table(nn)
for(si in seq_along(shared)) {          # seq_along, not 1:length (empty-case trap)
  rr <- which(zIDs == names(shared)[si])
  probs[rr] <- probs[rr] + rho_boost * as.integer(shared[si])
}
```

- Vectorized equivalent (aligned to zIDs by construction, any id type):

```r
probs <- probs + rho_boost * as.integer(table(factor(nn, levels = zIDs)))
```

  A `tabulate(as.integer(nn), nbins = Npeople)[zIDs]` version also works but
  assumes ids are exactly 1..Npeople.
- The author saw longer chains with the vectorized version; the two should be
  numerically identical. The loop vs vectorized comparison was set up with
  `stopifnot(isTRUE(all.equal(probs, probs_vec)))`. Most likely cause of
  differences: a different random stream (seed not reset). Verify by resetting the
  seed, rebuilding the population, running each version, and comparing
  `get_edges()` with `identical()`.
- `rho_boost` is now **per shared contact**, so with degree 3 a candidate sharing 2
  contacts has twice the pull of one sharing 1. Consider tuning it down or using a
  multiplicative form, e.g. `rho_baseline * (1 + beta)^shared`.

## Known issues in the Z/M code (from review)

- `plot_graph(get_edges(zlist))` fails if the 2-argument
  `plot_graph(edges, graph_layout)` definition is the active one.
- `current_z_wrap(obj, "Z")` passes "Z" as `xlist`, and the function ignores
  `xlist` and reads global `zlist`. Works by accident. Called twice in a row in
  the old Step 2 (first result discarded).
- `mlist` is built with `zPois`/`mPois` like `zlist` and is unused so far.
- No check that final degrees equal targets (greedy stub matching can leave nodes
  under-filled). Check with `sapply(zlist, function(x) length(x$contactZ))`
  against `zPois`.
- Ids must equal list positions (`zlist[[id]]`); many places rely on this.
- Processing order is by id, so low ids fill first (order bias). Randomize the
  outer loop (`sample(seq_along(...))`).
- `structure(obj, class = "Person")` discards its result; it only works because
  environments are modified in place. Use `class(obj) <- "Person"`.
- Comment at CHECK 1 says "no current connections" but it tests "is full".
- `verbose` must be defined before use.

## Goal: generalize to K age groups

### 1. One population with a group label

Replace `zlist`/`mlist` and `type` "Z"/"M" with one `people` list; each person
has `group` (1..K), `target` (K-vector of desired contacts per group), and
`contacts` (a list of K id vectors).

```r
K <- 4
group <- sample(1:K, Npeople, replace = TRUE, prob = age_props)  # or fixed counts

people <- vector("list", Npeople)
for(i in 1:Npeople) {
  p <- new.env()
  p$id       <- i
  p$group    <- group[i]
  p$target   <- target[i, ]
  p$contacts <- vector("list", K)
  people[[i]] <- p
}

state <- new.env()
state$remaining <- target              # N x K: open slots of i toward group h
ids_in_group <- split(1:Npeople, group)
```

`remaining` replaces the repeated "who is full" loop in Step 3.

### 2. Targets from a contact matrix C

`C[g, h]` = mean contacts a person in group g has with people in group h.
- `target[i, h] <- rpois(1, C[g, h])` (or a fixed rounded value).
- **Reciprocity**: total g->h ties must equal total h->g ties. Symmetrize:
  `C[g,h] <- 0.5 * (C[g,h] + C[h,g] * N_h / N_g)`. POLYMOD matrices do not satisfy
  this exactly. Scale to the simulated population sizes, not the real ones.
- Independent random draws will not match exactly, so some people finish
  under-filled. Better: draw the number of edges per block,
  `E[g,h] ~ Poisson(N_g * C[g,h])`, then hand out stubs.

### 3. Sampler (all safety checks from the Z/M version preserved)

```r
setContact <- function(i, j) {
  gi <- people[[i]]$group
  gj <- people[[j]]$group

  pi_ <- people[[i]]; pj_ <- people[[j]]
  pi_$contacts[[gj]] <- unique(c(pi_$contacts[[gj]], j))
  pj_$contacts[[gi]] <- unique(c(pj_$contacts[[gi]], i))

  state$remaining[i, gj] <- state$remaining[i, gj] - 1
  state$remaining[j, gi] <- state$remaining[j, gi] - 1
  invisible(NULL)
}

set_contacts <- function(i) {

  p <- people[[i]]
  g <- p$group

  # CHECK 1 -- already full in every group
  if(all(state$remaining[i, ] <= 0)) {
    if(verbose) cat("already full -- next!\n")
    return(NULL)
  }

  n_added <- 0

  for(h in sample.int(K)) {                    # random block order

    need <- state$remaining[i, h]
    if(need <= 0) next

    ## STEPS 1-2: group-h candidates, not me, not already my contact
    cand <- setdiff(ids_in_group[[h]], c(i, p$contacts[[h]]))

    ## STEP 3: drop anyone with no room left toward my group
    cand <- cand[state$remaining[cand, g] > 0]

    if(length(cand) == 0) next

    ## weights: baseline + boost per shared contact (rho_boost is a K x K matrix)
    w <- rep(rho_baseline, length(cand))
    my_contacts <- unlist(p$contacts)
    if(!is.null(my_contacts)) {
      if(verbose) cat("updating neighbor-of-neighbor probabilities\n")
      nn <- unlist(lapply(my_contacts, function(j) unlist(people[[j]]$contacts)))
      w <- w + rho_boost[g, h] * as.integer(table(factor(nn, levels = cand)))
    }

    ## STEP 4: sample
    if(length(cand) <= need) {
      if(verbose) cat("one possible choice\n")
      to_add <- cand
    } else {
      if(verbose) cat("many choices\n")
      to_add <- cand[sample.int(length(cand), size = need, prob = w)]
    }

    for(j in to_add) setContact(i, j)
    n_added <- n_added + length(to_add)
  }

  # nothing added in any block -- stop here, do NOT recurse (prevents infinite loop)
  if(n_added == 0) return(NULL)

  for(yi in unlist(p$contacts)) set_contacts(yi)
}
```

Check-by-check mapping from the Z/M version:

| Z/M check | K-group equivalent |
|---|---|
| CHECK 1 full -> return | `all(remaining[i, ] <= 0)` -> return |
| remove self | `setdiff(..., c(i, ...))` |
| remove current contacts | `setdiff(..., p$contacts[[h]])` |
| remove full people | `remaining[cand, g] > 0` |
| `length(to_remove) > 0` guard before `[-remX]` | not needed (logical filtering) |
| no candidates -> return NULL, no recursion | `n_added == 0` -> return NULL |
| candidates <= slots -> take all | same branch kept |
| `sample()` | `sample.int()` (avoids the single-number trap) |
| `unique()` in setContact | kept |

Differences from the Z/M behavior to be aware of:
- Neighbor-of-neighbor counts are recomputed per block, so they include
  contacts added in earlier blocks of the same call. Compute `nn` once before the
  `for(h ...)` loop to freeze it.
- "Full" is per group (open slots toward each group), stricter and more correct
  than `length(contactZ) == nZ`.
- Ids must equal row positions in `remaining` and `people`.

### 4. Design decisions still open

- `rho_boost` as a K x K matrix (closure can differ by age pair, e.g. strong for
  school-age ties, weak for adult-adult).
- Count shared contacts across all groups (as above) or only within group h.
- One clustered network vs a **multilayer** network (household, school, workplace
  each with its own mixing matrix and clustering). The literature below does the
  latter; it matches available data but is more work.
- Randomize person order and block order (order bias gets worse with K groups).
- Performance: `remaining` matrix replaces any per-call loop over all people.

### 5. Validation (do this before trusting any epidemic results)

- Realized contact matrix: `table(from_group, to_group)` from the edge list, scaled
  by group sizes, compared to target `C`.
- Mean degree per group vs targets; fraction of people exactly at target.
- Clustering coefficient overall and per group (and count of triangles / clique
  sizes), compared across settings of `rho_boost`.
- Degrees 2 vs 3 behavior, since that was the original puzzle.

### 6. Suggested build order

1. Refactor to the `people` / `group` / `contacts[[h]]` structure with K = 2 and
   reproduce the current Z/M results with the same seed (rebuild the population
   each run).
2. Add the contact matrix `C`, per-group targets and the reciprocity fix, with no
   clustering boost.
3. Add the boost: first one global `rho_boost`, then the K x K matrix.
4. Add the validation checks. Then consider multiple layers.

## Literature (from a web search in the chat; verify exact citations)

Generating networks with given degree and clustering:
- Newman (2003), "Properties of highly clustered networks".
- Volz (2004), "Random networks with tunable degree distribution and clustering".
- Serrano & Boguna (2005), "Tuning clustering in random networks with arbitrary
  degree distributions" (close triangles first, then remaining stubs).
- Newman, Strogatz & Watts (2001), "Random graphs with arbitrary degree
  distributions and their applications".
- Ritchie, Berthouze, House & Kiss, "Higher-order structure and epidemic dynamics
  in clustered networks" (same degree and clustering can still differ in
  overlapping triangles; relevant to the structural-uncertainty step).

Epidemics on clustered networks:
- Volz, Miller, Galvani & Meyers (2011), PLoS Comput Biol, 7(6): e1002042
  (heterogeneous and clustered contacts; household clustering from survey data).
  Probably the most relevant paper.
- Volz, "Dynamics of infectious disease in clustered networks with arbitrary degree
  distributions" (arXiv 1006.0970).
- Triangle configuration model with vaccination, J Math Biol (2019),
  doi 10.1007/s00285-019-01347-2.
- Pellis et al., "Epidemic spread in networks: Existing methods and current
  challenges" (arXiv 1403.1957).
- Kiss, Miller & Simon, "Mathematics of Epidemics on Networks" (book; cited from
  memory, not retrieved in the search).

Contact matrices:
- Mossong et al. (2008), PLoS Med, "Social contacts and mixing patterns relevant to
  the spread of infectious diseases" (POLYMOD; data on Zenodo).
- Prem, Cook & Jit (2017), PLoS Comput Biol 13(9): e1005697 (matrices for 152
  countries).
- Aleta, Ferraz de Arruda & Moreno (2020), PLoS Comput Biol 16(7): e1008035.
- Mistry et al. (2021), Nat Commun, doi 10.1038/s41467-020-20544-y
  (setting-specific matrices).
- Rost et al., "The impact of spatial and social structure on an SIR epidemic on a
  weighted multilayer network" (multilayer with household, school, workplace).

Statistical alternatives:
- Snijders, Pattison, Robins & Handcock (2006), "New specifications for exponential
  random graph models" (ERGMs capture triadic closure; R packages statnet / ergm).

Suggested reading order: Volz et al. 2011, then Newman 2003 (or Serrano & Boguna),
then Mossong 2008 and Prem 2017, then Ritchie et al.
