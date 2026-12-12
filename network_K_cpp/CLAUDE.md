# network_K_cpp: Rcpp version of network_K (project notes)

Read `network_K/CLAUDE.md` first for the model, the design decisions and the
validation history. This folder is the same final pipeline (households,
school levels, work venues, Other; validated per setting) with the sampler
in C++. Run everything from the repo root.

## What is in C++ and what is not

- `sampler.cpp` (`build_network_cpp`): the person loop, `fill_person()`
  (candidates, shared-contact weights, weighted draw) and the depth-first
  `set_contacts()`. This was the slow part (many small R calls per person).
- Everything else is the R code from `network_K/`, copied with paths changed
  to `network_K_cpp/`: target drawing, the household fit (quadprog), venue
  assignment, the Epistorm-Mix method, validation and plots.
- `01_sampler.R` is a drop-in wrapper: `build_network()` has the same
  arguments and works on the same `net` object (people environments,
  `remaining`, optional `net$venue` and `net$exclude`).

## Same results as the R version

The C++ sampler uses R's random number stream exactly as the R code does:
- block order: R's `sample.int(K)` (`R_unif_index`, as in `do_sample`)
- weighted draw: R's `sample.int(n, k, prob = w)` without replacement
  (`FixupProb` + `ProbSampleNoReplace`, using R's own `revsort`)
- person order: drawn in R by the wrapper, as before

So, for a given seed, C++ and R build identical networks.
`13_test_cpp_vs_r.R` checks this with `identical()` edge lists in 12 cases:
06_runIt-style Z only, one layer (K 4 and 17, rho 0 / 100 / matrix, id or
random order, fixed or random blocks, freeze_nn TRUE/FALSE), setting layers
with no overlap, and the full venue build (N 2000 and 5000). All identical.
`11_run_venues.R` here writes a `venues_validation.csv` byte-identical to
`network_K/figures/venues_validation.csv`.

## Speed (full venue build: households + 4 settings + edge list)

| N | R (network_K) | C++ (network_K_cpp) | speed-up |
|---|---|---|---|
| 5,000 | 6.3 s | 0.35 s | 18x |
| 20,000 | 78 s | 1.8 s | 43x |

Besides the sampler, three R-side fixes in this folder matter for speed
(results unchanged):
- the wrapper writes contacts back through each person's environment;
  `net$people[[i]]$contacts <- x` copies the whole list every time
- `get_edges_K()` is vectorised (the R version grows vectors with `c()`)
- `households_population()` finds members with `split()` instead of a
  `which()` per household

These three could be copied back to `network_K/` too.

## Files

| File | What it is |
|---|---|
| `METHODS.md` | full write-up of the final method (data, targets, households, venues, sampler, spillover, validation, results at N 99,948, limitations, abstract paragraph) |
| `14_methods_figures.R` | rebuilds the 100k population (vignette settings) and saves the METHODS figures to `figures/methods/`; runs `12_plot_layers.R` for the network pictures |
| `15_render_methods.R` | renders `METHODS.md` to `METHODS.pdf` (xelatex, figures pinned in place by `methods_pdf_header.tex`) |
| `00_config.R` | **every file input and model decision** (list `cfg`); all scripts and the vignette source it and pass values to the functions, which have no built-in paths or model defaults |
| `sampler.cpp` | C++ sampler (`build_network_cpp`) |
| `01_sampler.R` | R wrapper: `build_network()`, `as_boost_matrix()`, `get_edges_K()` |
| `00_people.R`, `02_validate.R`, `06_epistorm.R`, `07_layers.R`, `09_venues.R`, `10_layer_report.R`, `venue_sizes.R`, `school_system_us.R` | copies of the `network_K/` files (paths changed; `09_venues.R` has the `split()` speed fix) |
| `11_run_venues.R` | venue pipeline + validation (as in `network_K/`) |
| `12_plot_layers.R` | igraph of each setting (PDF, plus `figures/methods/fig_networks.png` and `fig_network_combined.png`) |
| `13_test_cpp_vs_r.R` | identity tests C++ vs R, and timing |
| `vignette_100k.Rmd` / `.html` | builds the Epistorm-Mix matrices, then a ~100,000-person population (households, school levels, work, other) and validates every setting; saves `output/population_<N>.rds` (people table + contact list). Render from the repo root: `rmarkdown::render("network_K_cpp/vignette_100k.Rmd")`; `params = list(n_people = 20000)` for a quick run |

At N = 99,948 (seed 12245): 44,886 households, build 10 s, whole vignette
~30 s; every setting PASS with max |diff| <= 0.002 vs its reciprocal target;
314,133 contacts. `check_integrity()` and `net_to_survey()` are vectorised in
this folder (33 s and 18 s at 100k before; same checks and results).

Saved population (`output/population_<N>.rds`): `people` (id, age, age group,
household / school / workplace venue, school level, and contact counts
`n_household`, `n_school`, `n_work`, `n_other`) and `contacts` (from, to,
setting; each pair once, from < to). Other has no venues, so no venue column.
Who a person contacts is only in `contacts`; `contacts_of(id, contacts,
setting = NULL, people = NULL)` in `07_layers.R` looks it up (both columns),
optionally joining the contacts' attributes. Note: inside data.table `[...]`,
argument names that match columns (`setting`, `id`) mean the column, so the
function copies them first.

## Keeping the two folders in step

The R files here are copies. A change to the model in `network_K/` must be
made here too (or the other way around), then `13_test_cpp_vs_r.R` rerun:
it fails if the two versions build different networks.


## Spillover share (2026-12-11)

A container version (self-contained School/Work containers, no spillover)
was tried and reverted at the user's request; the patch is not in the repo.
The model is the committed spillover version (school levels, median work
size 73, spillover pass).

`spillover_summary(layers, by = "setting" | "age" | "level")` in
`10_layer_report.R`: contacts between two different venues of the same
setting. Per setting it counts edges; by age group or school level each
contact counts for both people. Reported in `11_run_venues.R` and the
vignette (table + bar chart by age). At N 5,015: School 29.2%, Work 37.8%;
by level 22-35%; by age, Work spillover is highest for children and 65+
(the rare members), School for adults (staff).

METHODS.md (2026-12-11, later): section 2 now explains the household fit in
full (linearity of complete-household contacts, conditions, matrix form,
objective with people-row weight 5 and ridge toward the survey mix, the
quadprog formulation D / d, lambda table). Spillover: definition, how
`spillover_summary()` counts it, results tables by setting and school level,
figure by age (`fig_spillover_age.png`, from `14_methods_figures.R`), and a
limitation. PDF is 16 pages.

`16_validate_households.R` (2026-12-11): validation of the household fit.
14 checks, all PASS: templates (frequencies, distinct, reproduce the
survey's people-by-household-size once households > 12 people are dropped:
one respondent with a 16-person household, 0.08% of weight); fit
(non-negative, KKT conditions of the quadprog solution, people = Census,
matrix = target, A y equals summed households, reciprocal); rounding error
shrinks with N (mean |diff| 0.024 at 1k -> 0.0005 at 100k); end to end
(complete groups, all slots filled, survey estimator on the network = matrix
of drawn households). Also a lambda table and the largest shifts from the
survey mix (more 80+ singles and couples, fewer 40-55 couples).
`fit_households(..., keep_qp = TRUE)` returns the QP; `households_population()`
now also returns `hh_type` (make-up of each household). The household
functions in `09_venues.R` are fully commented.

## Final state and how to rerun everything (2026-12-12)

network_K_cpp/ is the final folder. Every file is commented in detail; all
code lines are <= 80 characters and pass the repo's .lintr.R with 0 lints.
Run from the repo root, in this order:

| Step | Command | Time | What it checks / makes |
|---|---|---|---|
| 1 | `Rscript network_K_cpp/11_run_venues.R` | ~7 s | venue build, validation per setting (all PASS) |
| 2 | `Rscript network_K_cpp/12_plot_layers.R` | ~6 s | igraph pictures of each setting |
| 3 | `Rscript network_K_cpp/13_test_cpp_vs_r.R` | ~110 s | C++ = R sampler (12 cases) and timing |
| 4 | `Rscript network_K_cpp/16_validate_households.R` | ~10 s | household fit (14 checks) |
| 5 | `rmarkdown::render("network_K_cpp/vignette_100k.Rmd")` | ~40 s | 100k population, saved to output/ |
| 6 | `Rscript network_K_cpp/14_methods_figures.R` | ~25 s | figures/methods/*.png |
| 7 | `Rscript network_K_cpp/15_render_methods.R` | ~10 s | METHODS.pdf |

Last full run (2026-12-12, after the comment pass): every step exits 0;
validation CSVs and methods PNGs byte-identical to the previous commit;
vignette numbers unchanged (99,948 people, School 26.3% and Work 39.9%
spillover); METHODS.pdf 16 pages. `01_timeseries.R` (repo root) reads
`output/population_99948.rds` from step 5.


## Central configuration: 00_config.R (2026-12-12)

All file inputs and model decisions live in `network_K_cpp/00_config.R`,
which creates one list, `cfg`: survey files, Census file, venue-size and
school-system files, output folders, the population file read by
`01_timeseries.R`, settings and layer order, age-group breaks, population
sizes and seeds, household fit (lambda, w_people, max_size), membership
floor, venue spec, spillover, rho_boost / rho_baseline, block totals,
sampler order options, and validation thresholds.

- Functions no longer have default file paths or model defaults (e.g.
  `load_epistorm(survey_dir, resp_file, cont_file)`,
  `census_by_cut(cut_fun, census_file)`, `fit_households(..., lambda,
  w_people)`, `build_venue_layers(..., order, spillover, rho_baseline,
  totals, membership_floor, person_order, block_order, freeze_nn)`,
  `build_network(net, rho_baseline, rho_boost, person_order, block_order,
  freeze_nn)`). The constants EPISTORM_DIR, EPISTORM_SETTINGS and
  CUT_BREAKS_02 are gone; school_system_us.R no longer sources
  venue_sizes.R itself (00_config.R sources both, in order).
- To change something for one run: `source("network_K_cpp/00_config.R")`,
  then e.g. `cfg$n_people <- 20000`. 12_plot_layers.R keeps an existing
  `cfg` (so 14_methods_figures.R can change it); the vignette's YAML params
  (n_people, seed) default to null = use the config.
- 13_test_cpp_vs_r.R now loads the network_K_cpp model files in both
  environments and swaps only the sampler (network_K/01_sampler.R vs C++).
- Verified after the change: every script exits 0; all 12 C++-vs-R tests
  identical; 14 household checks PASS; validation CSVs and all methods
  PNGs byte-identical to the previous commit; vignette numbers and the
  timeseries results unchanged; 0 lines over 80 characters; 0 lints.
