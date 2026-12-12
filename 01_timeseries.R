library(data.table)
library(jsonlite)
library(ggplot2)
library(ggpubr)
library(patchwork)

get_rect_hours <- function(starttime, n_days) {
  xx <- rep(24, n_days)
  yy <- 0:(n_days - 1)
  zz <- xx * yy
  o <- rep(starttime, n_days)
  return(o + zz)
}

make_bars <- function(starttime, endtime, xfill, n_days) {
  return(annotate(geom = 'rect',
                  xmin = get_rect_hours(starttime, n_days),
                  xmax = get_rect_hours(endtime, n_days),
                  ymin = -Inf, ymax = Inf, fill = xfill))
}

get_melt <- function(x, xnames, xcol = 'hour', xoffset = 0) {
  x = data.table(x)
  names(x) = as.character(xnames)
  x$new_col_name_here = seq_len(nrow(x)) - xoffset
  names(x)[ncol(x)] = xcol
  return(melt(x, id.vars = xcol))
}

make_tracked_plots <- function(out, n_days = n_days,
                               xzoom = c(0, n_days * 24), ncol = 1) {

  ###
  person_seir_melt = get_melt(out$person_seir, track$person_IDs)
  person_seir_melt$value <- factor(
    person_seir_melt$value,
    levels = c(0, 1, 2, 3),
    labels = c('Susceptible', 'Exposed', 'Infected', 'Recovered'))

  p1 <- ggplot(person_seir_melt) + theme_classic2() +
    geom_tile(aes(x = hour, y = variable, fill = value),
              color = 'white', linewidth = 0.05) +
    scale_fill_viridis_d(name = NULL) + ylab("person_id") +
    coord_cartesian(xlim = xzoom) +
    theme(axis.text.y = element_blank()) +
    ggtitle("Person SEIR")

  ###
  person_location_melt = get_melt(out$person_location, track$person_IDs)
  person_location_melt$value <- factor(
    person_location_melt$value,
    levels = c(0, 1, 2, 3),
    labels = c('Household', 'Work', 'School', 'Community'))

  p1a <-  ggplot(person_location_melt) + theme_classic2() +
    geom_tile(aes(x = hour, y = variable, fill = value),
              color = 'white', linewidth = 0.05) +
    scale_fill_viridis_d(option = 'magma', name = NULL) +
    ylab("person_id") +
    coord_cartesian(xlim = xzoom) +
    theme(axis.text.y = element_blank()) +
    ggtitle("Person location")

  ### if track has household ID then plot this
  hh_conc_melt <- get_melt(out$household_conc, track$household_IDs)

  p2 <- ggplot(hh_conc_melt) + theme_classic2() +
    make_bars(-4, 8, 'grey95', n_days) +
    make_bars(8, 9, 'lightyellow', n_days) +
    make_bars(9, 17, 'lavender', n_days) +
    make_bars(17, 20, 'lightyellow', n_days) +
    geom_line(aes(x = hour, y = value, color = variable),
              show.legend = FALSE) +
    coord_cartesian(xlim = xzoom, ylim = c(0, 1)) +
    ylab("%") +
    ggtitle("Households: % of population infected")

  ###
  work_melt <- get_melt(out$work_conc, track$work_IDs)
  p3 <- ggplot(work_melt) + theme_classic2() +
    make_bars(-4, 8, 'grey95', n_days) +
    make_bars(8, 9, 'lightyellow', n_days) +
    make_bars(9, 17, 'lavender', n_days) +
    make_bars(17, 20, 'lightyellow', n_days) +
    coord_cartesian(xlim = xzoom, ylim = c(0, 1)) +
    geom_line(aes(x = hour, y = value, color = variable),
              show.legend = FALSE) +
    ylab("%") +
    ggtitle("Work places: % of population infected")

  ###
  school_melt <- get_melt(out$school_conc, track$school_IDs)
  p4 <- ggplot(school_melt) + theme_classic2() +
    make_bars(-4, 8, 'grey95', n_days) +
    make_bars(8, 9, 'lightyellow', n_days) +
    make_bars(9, 17, 'lavender', n_days) +
    make_bars(17, 20, 'lightyellow', n_days) +
    coord_cartesian(xlim = xzoom, ylim = c(0, 1)) +
    geom_line(aes(x = hour, y = value, color = variable),
              show.legend = FALSE) +
    ylab("%") +
    ggtitle("Schools: % of population infected")

  #
  community_melt <- get_melt(out$community_conc, track$comm_IDs)
  p5 <- ggplot(community_melt) + theme_classic2() +
    make_bars(-4, 8, 'grey95', n_days) +
    make_bars(8, 9, 'lightyellow', n_days) +
    make_bars(9, 17, 'lavender', n_days) +
    make_bars(17, 20, 'lightyellow', n_days) +
    coord_cartesian(xlim = xzoom, ylim = c(0, 1)) +
    geom_line(aes(x = hour, y = value, color = variable),
              show.legend = FALSE) +
    ylab("%") +
    ggtitle("Other contacts of tracked people: % infected")
  p4

  #
  p1 + p1a + p2 + p3 + p4 + p5 +
    plot_layout(ncol = ncol)
}

make_diagnostic_plots <- function(out, n_days = n_days,
                                  xzoom = c(0, n_days * 24)) {
  ## if track has household ID then plot this
  incidence_melt <- get_melt(out$incidence, 0:100)
  incidence_melt$age <- as.integer(as.character(incidence_melt$variable))

  p1 <- ggplot(incidence_melt) + theme_classic2() +
    geom_tile(aes(x = hour, y = age, fill = value)) +
    scale_fill_gradientn(colors = c('white', 'red', 'purple')) +
    coord_cartesian(xlim = xzoom) +
    ggtitle("Incidence (new cases each hour)")

  prevalence_melt <- get_melt(out$prevalence, 0:100)
  prevalence_melt$age <- as.integer(as.character(prevalence_melt$variable))

  p2 <- ggplot(prevalence_melt) + theme_classic2() +
    geom_tile(aes(x = hour, y = age, fill = value)) +
    scale_fill_gradientn(colors = c('white', 'red', 'purple')) +
    coord_cartesian(xlim = xzoom) +
    ggtitle("Prevalence (total cases each hour)")

  location_vec <- c('Household', 'Work', 'School', 'Community')
  incid_location_melt <- get_melt(out$incidence_location, location_vec,
                                  xcol = 'age', xoffset = 1)
  rr <- which(incid_location_melt$value == 0)
  incid_location_melt$value[rr] <- NA
  names(incid_location_melt)[2] = 'location'

  p3 <- ggplot(incid_location_melt) + theme_classic2() +
    geom_tile(aes(x = location, y = age, fill = value)) +
    ggtitle("Incidence location") +
    scale_fill_viridis_c(option = "magma")

  ##
  p_ever_infected = data.table(p = out$p_ever_infected)
  p_ever_infected$hour = seq_len(nrow(p_ever_infected))

  p4 <- ggplot(p_ever_infected) + theme_classic2() +
    geom_line(aes(x = hour, y = p * 100), col = 'red') +
    coord_cartesian(ylim = c(0, 100)) + ylab("%") +
    ggtitle("Percent ever infected")

  #
  p1 + p2 + p3 + p4 +
    plot_layout(ncol = 1)

}


#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' get timeseries
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

# -----------------------------------------------------------------------------
# population and contacts from network_K_cpp/vignette_100k.Rmd
#   people:   id (1-based), age, household, school, workplace (venue ids, NA =
#             none), ...
#   contacts: from, to (1-based ids), setting (Household / School / Work /
#             Other); each pair once
# They are converted to the same df columns the C++ code has always used
# (0-based ids, -1 = none), plus a contact matrix with setting codes that
# match the locations: 0 Household, 1 Work, 2 School, 3 Other (community).
# -----------------------------------------------------------------------------
# which saved population to use is set in network_K_cpp/00_config.R
source("network_K_cpp/00_config.R")
pop_file <- cfg$population_file
pop <- readRDS(pop_file)

na_to_m1 <- function(x) ifelse(is.na(x), -1L, as.integer(x) - 1L)
pop_df <- data.table(
  person_id    = pop$people$id - 1L,
  age          = pop$people$age,
  household_id = na_to_m1(pop$people$household),
  work_id      = na_to_m1(pop$people$workplace),
  school_id    = na_to_m1(pop$people$school),
  community_id = -1L          # no community venues: Other contacts are in
)                             # the contact table
head(pop_df)
dim(pop_df)

setting_code <- c(Household = 0L, Work = 1L, School = 2L, Other = 3L)
contacts_mat <- cbind(from    = pop$contacts$from - 1L,
                      to      = pop$contacts$to - 1L,
                      setting = setting_code[pop$contacts$setting])
mode(contacts_mat) <- "integer"
stopifnot(!anyNA(contacts_mat))
table(pop$contacts$setting)

## add asyptomatic
set.seed(1234)
pop_df$asymptomatic <- runif(nrow(pop_df)) < 0.1

## add stays home when infected
set.seed(1235)
pop_df$stays_home   <- runif(nrow(pop_df)) < 0.8
head(pop_df)

## and seed the initial infections
set.seed(1236)
pop_df$infected <- FALSE
infection_percent <- 0.1
rr <- sample(seq_len(nrow(pop_df)), infection_percent * nrow(pop_df),
             replace = FALSE)
pop_df$infected[rr] <- TRUE
head(pop_df)

time_activity = data.table(
  hour = 0:23,
  work_location =
    c(0, 0, 0, 0, 0, 0, 0, 0,
      3, 1, 1, 1, 1, 1, 1, 1,
      1, 3, 3, 3, 0, 0, 0, 0),
  school_location =
    c(0, 0, 0, 0, 0, 0, 0, 0,
      3, 2, 2, 2, 2, 2, 2, 2,
      2, 3, 3, 3, 0, 0, 0, 0),
  comm_location =
    c(0, 0, 0, 0, 0, 0, 0, 0,
      3, 3, 3, 0, 0, 0, 0, 0,
      0, 3, 3, 3, 0, 0, 0, 0))

df_mat <- as.matrix(pop_df)
mode(df_mat) <- 'integer'
head(df_mat)

ta_mat <- as.matrix(time_activity)
mode(ta_mat) <- 'integer'
head(ta_mat)
ta_mat


set.seed(123) # so certain random things always flip the same way

# set some person IDS to track
# one household with at least 3 people that includes a worker and a school
# member, so every tracked panel has something in it
hh_ok <- pop_df[, .(n = .N, any_work = any(work_id >= 0),
                    any_school = any(school_id >= 0)), by = household_id][
  n >= 3 & any_work & any_school, household_id]
xx <- subset(pop_df, household_id %in% hh_ok[1])
xx
person_IDs = xx$person_id
work_IDs = unique(subset(xx, work_id >= 0)$work_id)
school_IDs = unique(subset(xx, school_id >= 0)$school_id)
comm_IDs = xx$person_id     # no community venues: track these PEOPLE's
                            # Other contacts instead
hh_ids = unique(xx$household_id)

track = list(person_IDs = person_IDs,
                  household_IDs = hh_ids,
                  work_IDs = work_IDs,
                  school_IDs = school_IDs,
                  comm_IDs = comm_IDs)

# write_json(track_list, "track.json", pretty = T)
#
# track <- jsonlite::read_json("track.json", simplifyVector = T)
track

### *********
Rcpp::sourceCpp("get_timeseries.cpp")
set.seed(123)
set.seed(1234)
set.seed(12345)
out <- get_timeseries(
  df_mat,
  ta_mat,
  contacts = contacts_mat,   # NEW: who each person's contacts are
  n_days = 100,
  ## ** variables for calibration
  transmission_probability = 0.00125,
  ##
  virus_decay_days = as.integer(3),
  incubation_days = as.integer(3),
  recovery_days = as.integer(3),
  ##
  ## // yeah this is a problem because this changes things ....
  ## // obviously the more draws you have here the more likely it is to
  ## // succeed... .... ... ...
  ## // this is also a problem because it adds a ton of extra time to each
  ## // run ....
  ## // maybe it should just normalize without doing extra draws
  ## // in which case it can just be a scalar.
  ## scale_size = as.integer(20000),
  ## //
  ##
  personIDs_to_track = as.integer(track$person_IDs),
  hhIDs_to_track = as.integer(track$household_IDs),
  workIDs_to_track = as.integer(track$work_IDs),
  schoolIDs_to_track = as.integer(track$school_IDs),
  commIDs_to_track = as.integer(track$comm_IDs)
)

make_tracked_plots(out, n_days = 100, ncol = 2, xzoom = c(0, 100 * 25))
