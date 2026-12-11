# Methods text: SMDM abstract (draft)

The full method is written up in `network_K_cpp/METHODS.md`. This is the
abstract-length version, updated 2026-12-11 for the final method (households,
school levels, workplaces, setting-specific matrices). Items in [brackets]
need checking.

## Methods (~200 words)

We developed an algorithm to generate synthetic contact networks that
reproduce setting-specific age-mixing patterns while allowing tunable
clustering. Age-specific contact matrices for household, school, work and
other settings were estimated from the Epistorm-Mix U.S. contact survey
[citation] in 17 age groups and made reciprocal for the simulated population.
Households were built as complete groups whose age compositions, drawn from
survey respondents' households, were weighted by non-negative least squares
so that both the household contact matrix and the 2024 U.S. Census age
distribution were matched. Schools (organised by level of the U.S. school
system) and workplaces were venues of fixed size, set from NCES and BLS data
to the size experienced by the median student or worker; members were chosen
by the survey share of each age group reporting any contact in the setting.
Contacts were assigned sequentially within venues, with selection weights
increased for every shared contact (triadic closure), then across venues for
contacts a venue could not hold. Applying the survey's estimator to a
simulated population of 99,948 people reproduced each setting's target matrix
(correlation 1.000; maximum cell difference 0.002 contacts), while household
clustering was complete and school and work clustering were tunable.

## Before submitting, check

- Epistorm-Mix citation and the survey's reference period ("daily" contacts).
- Child care, middle school and college venue sizes are placeholders
  (`network_K_cpp/school_system_us.R`).
- Numbers are from one seed (12245); summarise over several seeds.

## Earlier draft (superseded)

The first draft described the early generator (4 age groups, per-person
Poisson targets, no households or venues). It is in this file's git history.
