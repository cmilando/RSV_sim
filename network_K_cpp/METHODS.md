# Methods: a synthetic contact network that reproduces setting-specific survey contact matrices

This document describes the final method implemented in `network_K_cpp/`
(C++ sampler) and `network_K/` (the same method in R). Numbers in the
Results section come from `vignette_100k.Rmd` (seed 12245). Items in
[brackets] need a citation or a decision before publication.

## Overview

The goal is a population of individuals and an undirected contact network
among them, split into four settings (Household, School, Work, Other), such
that applying the survey's own contact-matrix estimator to the simulated
people gives back each setting's contact matrix. Validity is defined this way:
for every setting, the simulated age-by-age contact matrix must match the
input matrix.

The method has four parts:

1. **Target matrices.** Age-group contact matrices per setting are estimated
   from the Epistorm-Mix survey and made reciprocal for the simulated
   population.
2. **Households.** Households are complete groups (everyone in contact with
   everyone). How many households of each age make-up to create is fitted so
   that the population's age distribution and the household contact matrix
   both match their targets.
3. **Venues.** Schools (by level of the school system) and workplaces are
   groups of fixed size. Contacts are sampled within each venue first, with
   extra weight on friends of friends (triadic closure). Contacts a venue
   cannot hold are then made with members of other venues of the same
   setting ("spillover").
4. **Other.** Contacts in the Other setting are sampled across the whole
   population, with no venues.

The structure is SETTING -> VENUE -> CLIQUE: a setting (e.g. School) is made
of venues (individual schools), and within a venue the sampler forms clusters
of contacts.

## Data

**Contact survey.** Epistorm-Mix [citation], imputed respondent and contact
files (`imputed_resp.csv`, `imputed_cont.csv`): 1,930 respondents with age and
survey weight, and 15,598 reported contacts with contact age and setting
(Household 3,693; School 1,941; Work 6,273; Other 3,566). The 125 contacts
with a missing setting, and contacts with a missing age, are excluded, as in
`02_EpistormMix.R`. All Household contacts are recorded with the relationship
"Person [My Child Lives/I Live] With".

**Population.** U.S. Census Bureau, Vintage 2024 national population
estimates by single year of age (`nc-est2024-agesex-res.csv`, both sexes,
ages 0-100).

**Venue sizes.**

- Schools: NCES Digest of Education Statistics 2022, Table 216.40, public
  schools by enrollment size, school year 2021-22 (elementary and
  secondary/high columns, percent of enrollment by size class).
- Workplaces: BLS Quarterly Census of Employment and Wages, private
  establishments by employment size class, first quarter 2026 (March
  employment).

**Age groups.** Seventeen groups, as in `02_EpistormMix.R`: [0,5], (5,10],
..., (75,80], (80,120] (right-closed). People also have a single-year age.

## 1. Target contact matrices

### Survey estimator

For setting $s$, the contact matrix entry $C_s[g,h]$ is the mean number of
contacts that a person in age group $g$ reports with people in age group $h$:

$$C_s[g,h] = \frac{\sum_{r \in g} w_r \, n_{r,s,h}}{\sum_{r \in g} w_r},$$

where $w_r$ is respondent $r$'s survey weight and $n_{r,s,h}$ is the number of
contacts $r$ reports in setting $s$ with people in age group $h$.

Respondents with no contacts in s count in the denominator. Total is the same
with all settings, and the four settings add up exactly to Total. This is the
`age_matrix_s_fct` estimator of `02_EpistormMix.R` (`epistorm_fct_matrix()`);
the code checks that it reproduces `02_EpistormMix.R`'s output exactly.

![Epistorm-Mix contact matrices by setting: mean contacts a respondent of each age (x) reports with each contact age (y), square-root colour scale.](figures/methods/fig_survey_matrices.png)

### Reciprocity

In a network every contact counts for both people, so for any two groups the
total contacts must agree from either side: $N_g C[g,h] = N_h C[h,g]$, where
$N_g$ is the number of simulated people in group $g$. Survey matrices do not satisfy
this, because each age group reports separately. Each setting's target is
therefore made reciprocal for the simulated group sizes by averaging the two
groups' accounts (`symmetrize_C()`):

$$C'_s[g,h] = \tfrac{1}{2} \left( C_s[g,h] + C_s[h,g] \, \frac{N_h}{N_g} \right).$$

Diagonal cells are unchanged, and the total number of contacts is preserved.
The simulated network is validated against $C'_s$. The difference between
$C'_s$ and $C_s$ is the reciprocity adjustment; it reflects the survey data and does
not shrink with population size. [Averaging is one choice; weighting one
side's reports more heavily is an alternative and a candidate scenario for
structural uncertainty analysis.]

## 2. Households

Households are complete groups: every member is in contact with every other
member.

**Household make-ups from the survey.** Each respondent, together with the
ages of their household contacts, gives one household make-up: a vector of
the number of members in each age group (`household_templates()`). Larger
households are more likely to include a respondent, so each make-up's
frequency is the sum of respondent weight divided by household size. This
gives 771 distinct make-ups of 1 to 10 people.

**Fitting how many of each make-up.** Let $y_t$ be the number of households
of make-up $t$ per person, $m_t[g]$ its number of members in age group $g$, and
$p_g$ the Census share of age group $g$. Two sets of conditions are imposed:

$$\sum_t y_t \, m_t[g] = p_g \quad \text{for every } g \qquad \text{(people per age group)}$$

$$\sum_t y_t \, m_t[g] \left( m_t[h] - \mathbb{1}\{g = h\} \right) = p_g \, C'_{hh}[g,h] \quad \text{for every } g, h \qquad \text{(household contacts)}$$

The left side of the second condition is the number of household contacts
per person that complete groups of make-up $t$ produce. Both are linear in
$y$. The non-negative least-squares solution is found with quadratic
programming (`quadprog`), with each row scaled by p_g, the people rows
weighted 5 times more than the contact rows, and a small ridge penalty
($\lambda = 10^{-5}$) pulling $y$ toward the survey's own make-up frequencies to
choose among equally good solutions (`fit_households()`).

With the Epistorm-Mix data an exact fit exists: 522 of the 771 make-ups are
used; people per age group match the Census to within 0.1%; the fitted
household matrix has a correlation of 1.000 with the target.

**Drawing households and people.** For a population of about N people, the
number of households of each make-up is $N y_t$, rounded at random (floor plus a
Bernoulli draw on the fraction). Households are filled with new people of the
required age groups, and each person receives a single-year age within their
group, drawn from the Census (`households_population()`). The population is
the set of household members, so its size is close to, not exactly, N.

## 3. Schools and workplaces

### Membership

A person in age group $g$ belongs to a school or workplace with probability
$q_g$: the survey-weighted share of respondents in that age group who report
any contact in that setting, with a minimum of 0.02 so that every row of the
target can be met. To avoid sampling noise, exactly $N_g q_g$ members are
drawn in each age group (rounded at random) (`select_members()`).

### Venues

**Schools** are organised by level of the school system, defined in a
separate, replaceable table (`school_system_us.R`):

| Level | Grades | Ages | Venue size |
|---|---|---|---|
| Child care / preschool | - | 0-4 | 75 [placeholder] |
| Elementary | K-5 | 5-10 | 508 |
| Middle | 6-8 | 11-13 | 658 [placeholder: all-schools value] |
| High | 9-12 | 14-17 | 1,402 |
| College | - | 18-22 | 5,000 [placeholder] |

A school member attends the level that covers their single-year age. Members
older than every level (staff, for example teachers) are assigned to levels
in proportion to each level's number of students. Each level's members are
then split at random into venues of that level's size
(`assign_level_venues()`).

**Workplaces** all have the same size, 73: the size of the workplace of the
median worker, interpolated within the 50-99 employee size class of the BLS
employment distribution (`median_person_size()`).

Venue sizes are those experienced by the median student or worker (the 50th
percentile of enrollment or employment across size classes), not the median
venue, which is much smaller (most establishments have fewer than 5
employees).

### Contact targets for members

Each member's targets are the reciprocal setting matrix divided by the
membership share of their age group, so that members carry all of the
setting's contacts: $C'_s[g,h] / q_g$, where $q_g$ is the membership share of
age group $g$. Targets are drawn once over all
members of the setting (see "Contact targets" below), not venue by venue:
drawing per venue would cap targets at the venue's composition and lose
contacts in small venues.

## 4. Other

Other has no venues and no membership step: targets are drawn for everyone
from $C'_{\text{Other}}$, and contacts are sampled across the whole population.

## 5. Contact targets

For each pair of age groups $(g, h)$ the total number of contacts is fixed
first, then shared out among people (`draw_targets_blocks()`):

- $g \neq h$: $E[g,h] = N_g C[g,h]$ contacts (for members, using member
  counts and member targets); $E$ slots go to people in $g$ and $E$ to people
  in $h$;
- $g = h$: $E[g,g] = N_g C[g,g] / 2$ contacts, so $2E$ slots go to people in
  $g$.

$E$ is the expected value rounded at random (option `totals = "expected"`,
used here; a Poisson draw is the alternative). Slots are spread uniformly at
random over the people in the group (multinomial), capped at the number of
possible partners. Fixing totals per pair of groups guarantees that the
slots $g \to h$ equal the slots $h \to g$, so all slots can in principle be filled;
drawing each person's targets independently left about 4-5% unfilled.

## 6. Sampling contacts

The sampler (`build_network()`; C++ in `sampler.cpp`) fills each person's
open slots, one age group at a time, preferring friends of friends.

For person $i$ in group $g$, in random order of the target groups $h$:

1. **Candidates**: people in group h, excluding i, i's current contacts in
   this setting, anyone already connected to i in an earlier setting, people
   outside i's venue (when the setting has venues), and anyone with no open
   slot toward group g.
2. **Weights**: $w_j = \rho_0 + \rho_s[g,h] \, k_{ij}$, where $k_{ij}$ is the
   number of $i$'s current contacts in this setting who are also connected to
   candidate $j$, and $\rho_0 = 1$. The shared-contact counts are taken once, before the
   loop over h. $\rho_s$ is per setting: Household 0 (households are already
   complete), School 100, Work 100, Other 10. It can also be a matrix by
   pair of age groups.
3. **Draw**: if there are no more candidates than open slots, all are taken;
   otherwise the slots are filled by weighted sampling without replacement.
4. Each new contact is recorded for both people, and both people's open
   slots are reduced.

**Order.** People are processed in random order. After filling person i,
the sampler moves depth first through i's contacts, filling each of them,
and so on, but only from a person to whom at least one contact was added.
This grows clusters outward and guarantees the process ends: every step that
continues has added at least one contact. (The original recursive version is
run with an explicit stack, in the same order.)

**Safety checks** kept from the original two-group code: a person who is
full is skipped; self-contacts and duplicate contacts cannot occur; a single
remaining candidate is taken directly rather than passed to a weighted draw.

### Spillover

For schools and workplaces, the sampler first runs with candidates
restricted to the person's venue. It then runs again over the same setting
without the venue restriction, filling the slots that could not be met
inside the venue with members of other venues of the same setting. Spillover
contacts can be interpreted as people from outside the workplace or school
who interact with someone there, such as customers, clients, delivery
workers or visitors. Within schools they also absorb contacts between
children of neighbouring ages in different levels, because the survey's
5-year age groups straddle level boundaries (for example, 10-15 spans
elementary, middle and high school).

### No overlap between settings

The settings are built in the order Household, School, Work, Other. A pair of
people already connected in an earlier setting cannot be connected again in a
later one, so each pair has at most one setting, as each reported contact
does in the survey. As a result the four settings add up to the Total
network, which is validated against the Total target.

## 7. Validation

Every simulated person is treated as a survey respondent with weight 1 who
reports all of their contacts, with the setting as the contact setting. The
survey estimator (`epistorm_fct_matrix()`) is applied to these simulated
reports, per setting and for Total, and the result is compared cell by cell
with the reciprocal target. Reported:

- mean contacts per person, target vs simulated;
- share of target slots filled;
- correlation between simulated and target cells, and mean and maximum
  absolute difference per cell;
- a PASS flag: correlation >= 0.99 and >= 99% of slots filled;
- clustering (global transitivity) of each setting's network;
- share of school and work contacts made inside a venue;
- household size distribution and age distribution vs survey and Census;
- share of each age group with any contact in each setting, vs the survey.

Bookkeeping checks: every contact is recorded for both people; no person
exceeds their targets; no pair appears in more than one setting; every
household is complete.

## 8. Implementation

R 4.5 with data.table, igraph, quadprog and ggplot2. The sampler is written
in C++ (Rcpp) and uses R's random number stream exactly as the R version
does (R's own `sample.int` algorithms for permutations and for weighted
sampling without replacement, including `revsort`). For a given seed the C++
and R versions build identical networks; this is tested with identical edge
lists in 12 configurations (`13_test_cpp_vs_r.R`). Building the full
population takes 0.35 s for 5,000 people and 1.8 s for 20,000 (18 and 43
times faster than R), and about 10 s for 100,000.

## 9. Results (N = 99,948)

The population has 99,948 people in 44,886 households, with 314,133 contacts
(Household 96,784; School 47,717; Work 76,270; Other 93,362). There are 44
schools (27 child care, 9 elementary, 4 middle, 3 high, 1 college) with
14,053 members, and 393 workplaces with 28,687 members.

| Setting | Contacts per person, target | Simulated | Max abs. difference per cell | Result | Clustering |
|---|---|---|---|---|---|
| Household | 1.94 | 1.94 | 0.002 | PASS | 1.000 |
| School | 0.96 | 0.95 | 0.001 | PASS | 0.134 |
| Work | 1.53 | 1.53 | 0.001 | PASS | 0.041 |
| Other | 1.87 | 1.87 | 0.001 | PASS | 0.000 |
| Total | 6.29 | 6.29 | 0.002 | PASS | 0.100 |

All four settings and Total reproduce their reciprocal targets (correlation
1.000, at least 99.8% of slots filled). 74% of school contacts and 60% of
work contacts are made inside a venue; the rest are spillover. Household
sizes and the share of each age group with any household, school or work
contact match the survey.

Figures are produced by `14_methods_figures.R` (same seed and settings as the
vignette). The network pictures use a small population (622 people) built
the same way, so that individual venues are visible.

### Population

![Age distribution of the simulated population vs the 2024 Census (left), and the share of people by household size, simulated vs survey (household contacts + 1) (right).](figures/methods/fig_population.png)

### Networks by setting

![Contact network of each setting for a 622-person population. Vertices are coloured by age band; people with no contact in the setting are left out. In School and Work, grey edges are inside a venue and red dashed edges are spillover to another venue of the same setting. Households are separate complete groups; child care, elementary, middle, high school and college form separate clusters.](figures/methods/fig_networks.png)

![All four settings combined for the same population; edge colour shows the setting.](figures/methods/fig_network_combined.png)

### Contact matrices: survey, target, simulated

![Contact matrices by setting (rows) for the survey, the reciprocal target, and the simulated population of 99,948 people (columns). Square-root colour scale.](figures/methods/fig_validation_heat.png)

![Left: validation, simulated minus reciprocal target, per cell. Right: the reciprocity adjustment, target minus survey. Both on the same colour scale; nearly all of the difference between simulation and survey is the reciprocity adjustment.](figures/methods/fig_validation_diff.png)

![Every cell of every setting's contact matrix: simulated vs reciprocal target. The dashed line is equality.](figures/methods/fig_validation_scatter.png)

![Mean contacts per person by respondent age group, per setting: survey, reciprocal target and simulated.](figures/methods/fig_validation_rows.png)

### Who has contacts

![Share of each age group with any contact in each setting, survey vs simulated. School and Work match by construction of membership; Other has no membership step, so more simulated people have an Other contact.](figures/methods/fig_any_contact.png)

## 10. Limitations

- **Reciprocity.** The survey matrices are not reciprocal; the network
  reproduces their averaged, reciprocal version, not the survey matrix
  itself.
- **Complete households.** Every household member is assumed to be a daily
  contact. The household fit compensates in the matrix, but individual
  household compositions may differ from reality.
- **Placeholder sizes.** Child care, middle school and college venue sizes
  are placeholders; venue sizes are single values, not distributions.
- **Other.** Other has no membership step, so more people have an Other
  contact (about 80%) than in the survey (about 45%), although the Other
  matrix matches.
- **Static, single-day network.** Contacts are one day's contacts, with no
  duration, frequency or change over time.
- **Single seed.** Reported numbers are from one seed; results should be
  summarised over several.
- **National data.** Census, NCES and BLS inputs are national; local
  populations may differ.

## Abstract version (about 200 words)

We developed an algorithm to generate synthetic contact networks that
reproduce setting-specific age-mixing patterns while allowing tunable
clustering. Age-specific contact matrices for household, school, work and
other settings were estimated from the Epistorm-Mix U.S. contact survey in 17
age groups and made reciprocal for the simulated population. Households were
built as complete groups whose age compositions, drawn from survey
respondents' households, were weighted by non-negative least squares so that
both the household contact matrix and the 2024 U.S. Census age distribution
were matched. Schools (organised by level of the U.S. school system) and
workplaces were venues of fixed size, set from NCES and BLS data to the size
experienced by the median student or worker; members were chosen by the
survey share of each age group reporting any contact in the setting.
Contacts were assigned sequentially within venues, with selection weights
increased for every shared contact (triadic closure), then across venues for
contacts a venue could not hold. Applying the survey's estimator to a
simulated population of 99,948 people reproduced each setting's target matrix
(correlation 1.000; maximum cell difference 0.002 contacts), while household
clustering was complete and school and work clustering were tunable.
