# /////////////////////////////////////////////////////////////////////////////
# =============================================================================
# VENUE SIZE DISTRIBUTIONS (data only)
#
# weight = share of VENUES in each size class (not share of people); sizes are
# drawn per venue, so the share of people by venue size follows automatically.
# The open top class is given an upper bound; build code also caps sizes at
# the number of members in the simulated population.
#
# Each table has one row per size class:
#   lower, upper  smallest and largest venue size in the class
#   weight        how many VENUES are in the class (count or percent; only
#                 the proportions matter)
#   people        how many PEOPLE (students or employees) are in the class
#
# Two different questions give very different answers:
#   "how big is a typical venue?"          -> weight   (most are small)
#   "how big is a typical person's venue?" -> people   (most people are in
#                                                       large venues)
# The pipeline uses the second, through median_person_size() at the end.
#
# Objects defined here:
#   SCHOOL_SIZES, WORK_SIZES             the size-class tables
#   SCHOOL_MEAN_SIZE, WORK_MEAN_SIZE     mean size per venue
#   median_person_size()                 venue size of the median person
#   SCHOOL_MEDIAN_SIZE, WORK_MEDIAN_SIZE that size for schools and work
# =============================================================================
# /////////////////////////////////////////////////////////////////////////////

# -----------------------------------------------------------------------------
# SCHOOLS: NCES, Digest of Education Statistics 2022, Table 216.40,
# "Number and percentage distribution of public elementary and secondary
# schools and enrollment, by level, type, and enrollment size of school",
# school year 2021-22, all schools (percent of schools with enrollment > 0).
# https://nces.ed.gov/programs/digest/d22/tables/dt22_216.40.asp
# (newest edition of this table; d23-d25 versions not published)
# -----------------------------------------------------------------------------
# Columns: lower / upper class bounds (enrollment); weight = percent of
# schools; people = percent of enrollment. The top class (3,000 or more) is
# given an upper bound of 4,000.
SCHOOL_SIZES <- data.frame(
  lower  = c(1,   100, 200, 300, 400, 500, 600, 700, 800,
             1000, 1500, 2000, 3000),
  upper  = c(99,  199, 299, 399, 499, 599, 699, 799, 999,
             1499, 1999, 2999, 4000),
  weight = c(9.96, 9.41, 12.62, 15.35, 14.15, 10.88, 7.71, 5.18, 5.73,
             5.11, 2.02, 1.53, 0.34),
  # percent of ENROLLMENT in each class (same table)
  people = c(0.87, 2.77, 6.20, 10.49, 12.38, 11.61, 9.73, 7.56, 9.91,
             11.96, 6.82, 7.03, 2.66)
)

# -----------------------------------------------------------------------------
# WORKPLACES: BLS Quarterly Census of Employment and Wages (QCEW), private
# ownership, all industries, United States, establishments by employment
# size class, first quarter 2026 (size class set by March employment).
# Open-data size slices:
#   https://data.bls.gov/cew/data/api/2026/1/size/{1..9}.csv
# Size codes: https://www.bls.gov/cew/classifications/size/size-titles.htm
# "Fewer than 5" may include establishments with zero employees; here 1-4.
# -----------------------------------------------------------------------------
# Columns: lower / upper class bounds (employees); weight = number of
# establishments; people = number of employees in March 2026. The top class
# (1,000 or more) is given an upper bound of 5,000.
WORK_SIZES <- data.frame(
  lower  = c(1, 5, 10, 20, 50, 100, 250, 500, 1000),
  upper  = c(4, 9, 19, 49, 99, 249, 499, 999, 5000),
  weight = c(8109151, 1541568, 1095868, 757419, 250939, 139292, 35009,
             12042, 6759),
  # March 2026 EMPLOYMENT in each class (same data)
  people = c(10179061, 10251666, 14865165, 22738514, 17248111, 20797541,
             11931503, 8204072, 15904706)
)

# -----------------------------------------------------------------------------
# MEAN SIZES (one size for every venue), from the same tables:
#   schools:    49,089,640 students / 95,839 schools with enrollment > 0
#   workplaces: 132,120,339 March 2026 employees / 11,948,047 establishments
# These are per-venue means. The size the average PERSON experiences is much
# larger (big venues hold more people).
# -----------------------------------------------------------------------------
SCHOOL_MEAN_SIZE <- 49089640 / 95839       # ~512
WORK_MEAN_SIZE   <- 132120339 / 11948047   # ~11.1

# -----------------------------------------------------------------------------
# MEDIAN SIZES PER PERSON (used by 11_run_venues.R): the size of the venue of
# the median student / worker, i.e. the 50th percentile of enrollment or
# employment across size classes, interpolated linearly within the class.
# This is what a typical person experiences; the per-venue median is tiny
# (most establishments have fewer than 5 employees).
# -----------------------------------------------------------------------------
#
# How it works, for a table with a `people` column:
#   1. cum = cumulative share of people, class by class (smallest first)
#   2. k   = the first class whose cumulative share reaches 50%
#   3. inside class k, assume people are spread evenly from lower to upper,
#      and find how far into the class the 50% point falls (frac, 0 to 1)
#   4. size = lower + frac * (upper - lower), rounded
# Example (WORK_SIZES): 43.9% of employees are in establishments below 50,
# and the 50-99 class holds 13.1%, so the median worker is
# (50 - 43.9) / 13.1 = 0.47 of the way through 50-99: about 73.
#
# tab:     a size-class table with lower, upper and people
# returns  one venue size (integer)
median_person_size <- function(tab) {
  cum <- cumsum(tab$people) / sum(tab$people)
  k   <- which(cum >= 0.5)[1]
  below <- if (k == 1) 0 else cum[k - 1]
  frac  <- (0.5 - below) / (cum[k] - below)
  round(tab$lower[k] + frac * (tab$upper[k] - tab$lower[k]))
}
SCHOOL_MEDIAN_SIZE <- median_person_size(SCHOOL_SIZES)   # 658 (600-699 class)
WORK_MEDIAN_SIZE   <- median_person_size(WORK_SIZES)     # 73  (50-99 class)
