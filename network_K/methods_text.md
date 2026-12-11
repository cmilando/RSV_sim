# Methods text: SMDM abstract (draft)

Draft for the SMDM abstract (due ~Jan 12). Items in [brackets] need checking.

## Methods (~160 words)

We developed an algorithm to generate synthetic contact networks that
reproduce age-specific mixing while allowing tunable clustering. Age-specific
mean daily contacts from [the Epistorm-Mix U.S. contact survey] were aggregated
from 5-year bands to K age groups (here 0-4, 5-19, 20-64, 65+) using 2024 U.S.
Census population weights, and adjusted for reciprocity given the simulated
group sizes. For each pair of age groups, the number of contacts was drawn
from a Poisson distribution and the contact slots were allocated at random to
members of each group. Contacts were then assigned sequentially:
candidates were restricted to members of the target age group with remaining
capacity, and each candidate's selection weight was increased by a closure
parameter (rho) for every contact shared with the focal individual (triadic
closure); rho could differ by age pair. After each assignment, the algorithm
proceeded depth-first through the new contacts. We applied the survey's
contact-matrix estimator to the simulated population and compared the result
with the input matrix, along with degree distributions and clustering
(transitivity, triangle counts, maximum clique size), across values of rho.

## Optional results sentence (one build, N = 1,000, seed 12245)

Single-seed numbers; rerun over several seeds before reporting.

Across rho = 0 to 10,000 (4 age groups), the generator placed over 99% of
contacts while global transitivity rose from 0.01 to 0.29 and the largest
clique from 4 to 5 members.

Validation result (Epistorm-Mix Total, 17 age groups, N = 5,000, one seed):
the simulated contact matrix correlated 0.997 with the input matrix (mean
absolute difference 0.024 contacts per cell), with 99.9% of contacts placed,
at every value of rho tested.

## Before submitting, check

- Source of `Total-M-by5_80-df.csv`: `02_EpistormMix.R` reads Epistorm-Mix
  survey data but does not write this file, so confirm it is the same matrix.
- "Daily" contacts: confirm the survey's reference period.
- "Depth-first": in plain terms, after a person's contacts are added, each new
  contact is filled next, which grows clusters outward.
