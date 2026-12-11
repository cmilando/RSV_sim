# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# SCHOOL SYSTEM: UNITED STATES (data only)
#
# One row per level of the school system. School venues are built per level
# (assign_level_venues() in 09_venues.R):
#   - a school member attends the level whose age range covers their
#     single-year age
#   - members outside every age range (staff, e.g. teachers) are spread over
#     the levels in proportion to each level's number of students
#   - each level is split into venues of venue_size people
#
# To use another country's system, copy this file (e.g. school_system_uk.R),
# edit the rows, and point venue_spec$School$system at the new table.
#
# venue_size = size of the school attended by the MEDIAN student of that
# level (50th percentile of enrollment across size classes, interpolated
# within the class; median_person_size() in venue_sizes.R).
# PLACEHOLDER rows are assumptions to replace with data.
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

source("network_K_cpp/venue_sizes.R")   # median_person_size()

# -----------------------------------------------------------------------------
# NCES, Digest of Education Statistics 2022, Table 216.40, school year
# 2021-22, percent of enrollment by enrollment size class, by level.
# https://nces.ed.gov/programs/digest/d22/tables/dt22_216.40.asp
# Size classes as in SCHOOL_SIZES (venue_sizes.R).
# -----------------------------------------------------------------------------
NCES_ELEMENTARY_SIZES <- transform(SCHOOL_SIZES[, c("lower", "upper")],
  people = c(0.54, 2.89, 8.76, 16.43, 19.99, 17.63, 13.24, 8.33, 7.84,
             3.75, 0.32, 0.11, 0.18))
NCES_SECONDARY_SIZES <- transform(SCHOOL_SIZES[, c("lower", "upper")],
  people = c(1.13, 2.41, 3.33, 4.37, 4.27, 4.17, 4.01, 3.84, 6.96,
             19.27, 18.86, 21.38, 6.01))

SCHOOL_SYSTEM_US <- data.frame(
  level      = c("Child care / preschool", "Elementary", "Middle",
                 "High", "College"),
  grades     = c("-", "K-5", "6-8", "9-12", "-"),
  age_min    = c(0,  5, 11, 14, 18),
  age_max    = c(4, 10, 13, 17, 22),
  venue_size = c(
    75,                                         # PLACEHOLDER: child care center
    median_person_size(NCES_ELEMENTARY_SIZES),  # 508, NCES elementary
    median_person_size(SCHOOL_SIZES),           # 658, PLACEHOLDER: NCES all
                                                #   schools (middle column
                                                #   not yet entered)
    median_person_size(NCES_SECONDARY_SIZES),   # ~1400, NCES secondary/high
    5000                                        # PLACEHOLDER: college
  ),
  source     = c("placeholder",
                 "NCES Table 216.40, elementary, 2021-22",
                 "placeholder (NCES all-schools median)",
                 "NCES Table 216.40, secondary/high, 2021-22",
                 "placeholder"),
  stringsAsFactors = FALSE
)
