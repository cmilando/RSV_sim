// ////////////////////////////////////////////////////////////////////////////
// HOURLY SEIR SIMULATION ON A CONTACT NETWORK
//
// Changed from the venue version (git history before this edit): a person's
// infection pressure now comes from their OWN CONTACTS in the setting they
// are in (from the contact table built in network_K_cpp/), not from everyone
// who shares their household / work / school / community id.
//
//   p = (contacts in this setting who are infected and at the same
//        location) / (contacts in this setting)
//
// Settings map onto the existing locations: Household -> 0 home,
// Work -> 1 work, School -> 2 school, Other -> 3 community.
// Each person has one MicroEnvironment per setting (their contact
// neighbourhood, ego_id = that person). Person::update_state() and the SEIR
// logic are unchanged. Household / work / school venue ids are still read
// from df, for the time-activity pattern and for the *_conc tracking outputs.
// ////////////////////////////////////////////////////////////////////////////

#include <Rcpp.h>
#include <array>
#include <vector>
#include <random>
#include <string>

using namespace Rcpp;


// [[Rcpp::export]]
double hourly_r(int decay_days) {

  // first, calculate the annual r
  // from y = a * (1- r) ^t
  // if you are looking for y/a = 0.01
  // then R = 1 - (0.01)^(1/t)
  double r = 1 - std::pow(0.01, 1 / (double) decay_days);

  // next convert to hourly
  // hourly = (1 + daily)^(1/24) - 1
  double r2 = std::pow(1 + r, 1.0/24.0) - 1.0;

  return(r2);

}


// ************************************************************************* //
struct Person {

  // ---------------------
  // ARGUMENTS PROVIDED DURING CONSTRUCTION
  // these need to be in order in the constructor below
  // ---------------------
  // Personal identifies
  int id;
  int age;

  // IDS
  int household_id;
  int work_id;
  int school_id;
  int community_id;

  // Related to infectiousness
  bool asymptomatic;
  bool stays_home;
  const std::vector<int> baseline_time_activity;

  // a function of age, assigned at initialization
  double transmission_probability;
  // TODO: Eventually you'll want this to be for multiple
  // diseases right ..

  // and then various timesteps
  int incubation_days;
  int recovery_days;
  int waning_recovery_days;

  // ---------------------
  // INTERNAL HELPERS
  // ---------------------
  int SEIR_status = 0;
  //     0 = Susceptible
  //     1 = Exposed
  //     2 = Infected
  //     3 = Recovered

  bool is_incubating          = false;
  bool is_incident            = false;
  int location                = 0;
  int incidence_location      = -1;

  int timesteps_for_incubation = 24 * incubation_days;
  int timesteps_for_recovery  = 24 * recovery_days;
  int timesteps_for_waning_recovery = 24 * waning_recovery_days;

  int incubation_counter      = timesteps_for_incubation;
  int recovery_counter        = timesteps_for_recovery;
  int waning_recovery_counter = timesteps_for_waning_recovery;

  bool ever_infected = false;

  // And a way to track the contact matrix
  std::vector<int> age_of_daily_contacts;

  // ---------------------
  // METHODS
  // ---------------------

  // *********************
  //  ** time-activity ***
  // *********************
  void set_location(int hour) {

    // Locations are:
    // 0 : Home
    // 1 : Work
    // 2 : School
    // 3 : Community

    // if infected and symptomatic,
    // theres an X% chance you stay at home
    if(SEIR_status == 2 & asymptomatic == false) {
      if(stays_home == true) {
        location = 0;
      } else {
        // otherwise youare infected but you still do your normal day
        location = baseline_time_activity[hour];
      }

    } else {
      // otherwise do your normal day
      location = baseline_time_activity[hour];
    }
  }

  // *************************************************
  // *** method to check if the person is infected ***
  // *************************************************
  void update_state(double p_people_infected) {

    // incident is only true if you turn incident this timestep
    is_incident = false;

    // -- SUSCEPTIBLE --
    if(SEIR_status == 0) {
      // if you are susceptible (SEIR = 0) and in an
      // infected zone, you are now exposed
      if(p_people_infected > 0.0) {
        SEIR_status = 1;
      }
    }

    // -- EXPOSED --
    if(SEIR_status == 1) {

      // if you are in an exposed zoned and
      // if you have't started to incubate yet
      // check if you start against your transmission probability
      // -- you are comparing your transmission probability
      //    against the percent of the population in the room that
      //    is infected. so its sort of like there are two things going on
      // (1) you have a 25% chance of contacting someone who is infected
      // (2) once you do contact someone, you have a 5% chance of getting it
      // multiply them together and compare that, 1x per hour.
      if(p_people_infected > 0.0) {
        if(is_incubating == false) {
          double xrand = runif(1, 0, 1)[0];
          if(xrand < (transmission_probability * p_people_infected)) {
            // infect();
            is_incubating = true;
            SEIR_status = 2;
            // TODO: need to change these to be .push()
            // because we will be running this over time
            is_incident = true;
            incidence_location = location;
            // and reset this so its ready for next time
            ever_infected = true;
          }
        }
      }

      // return to start the next timestep
      // maybe anytime after a timestep change you do a return?
      // that seems to make sense
      return;

    }

    // -- INFECTED --
    // Infected, now you are infected
    if(SEIR_status == 2) {

      // this is really the countdown to being symptomatic
      // but you can still infect people so these are just
      // components of being infected
      if(is_incubating) {
        incubation_counter--;
        if(incubation_counter == 0) {
          is_incubating = false;
          incubation_counter = timesteps_for_incubation;
          // *** TODO: insert something about symptom onset is now,
          // maybe this is where you get tested
        }
      } else {
        // once you are done incubating you can begin recovering
        // infected -> recovered
        recovery_counter--;
        if(recovery_counter == 0) {
          SEIR_status = 3;
          // and reset this so its ready for next time
          recovery_counter = timesteps_for_recovery;
        }
      }

      // you changed a counter, so return
      return;
    }

    // -- RECOVERED ---
    if(SEIR_status == 3) {
      waning_recovery_counter--;
      if(waning_recovery_counter == 0) {
        SEIR_status = 0; // you revert back to being susceptible
        // and reset this so its ready for next time
        waning_recovery_counter = timesteps_for_waning_recovery;
      }
      return;
    }

  }

  // *************
  // ** infect ***
  // *************
  void infect() {
    is_incubating = true;
    SEIR_status = 2;
    // TODO: need to change these to be .push()
    // because we will be running this over time
    is_incident = true;
    incidence_location = location;
    // and reset this so its ready for next time
    ever_infected = true;
  }

  // *************
  // ** print  ***
  // *************
  void print_self() {
    Rcpp::Rcout << "Person ID# "<< id << ", ";
    Rcpp::Rcout << "SEIR_status: " << SEIR_status << "\n";
  }

  // *********************************************
  // constructor -- this ensures that when you
  // create the object it has valid properties
  // *********************************************
  Person(int id_,
         int age_,
         int hh_,
         int work_,
         int school_,
         int community_,
         bool asymptomatic_,
         bool stays_home_,
         const std::vector<int> baseline_time_activity_,
         double transmission_probability_,
         int incubation_days_,
         int recovery_days_,
         int waning_recovery_days_)
    : id(id_),
      age(age_),
      household_id(hh_),
      work_id(work_),
      school_id(school_),
      community_id(community_),
      asymptomatic(asymptomatic_),
      stays_home(stays_home_),
      baseline_time_activity(baseline_time_activity_),
      transmission_probability(transmission_probability_),
      incubation_days(incubation_days_),
      recovery_days(recovery_days_),
      waning_recovery_days(waning_recovery_days_){}
};

// **************************************************************************//
struct MicroEnvironment {

  // ---------------------
  // ARGUMENTS
  // ---------------------
  int id;
  int location;   // 0: Home, 1: Work, 2: School, 3: Community
  int decay_days; // how long can the virus last in the air

  // ---------------------
  // INTERNAL
  // ---------------------
  // (was `int`, which truncated the rate to 0 so the lingering pressure
  //  never decayed)
  double hourly_decay_rate = hourly_r(decay_days);
  int timesteps_for_decay = 24 * decay_days;
  int decay_counter = timesteps_for_decay;
  //
  bool zone_is_infected = false;
  //
  // ego_id >= 0: this is person ego_id's contact neighbourhood in one setting
  // (member_ids = their contacts) and only the ego is updated.
  // ego_id == -1: a venue (household / work / school); used for tracking.
  int ego_id = -1;
  std::vector<int> member_ids;
  int n_members = 0;
  double total_p_members_infected = 0.0;
  int last_n_members_infected = 0;

  // ---------------------
  // METHODS
  // ---------------------
  // add a person and update the size
  void add_person_id(int person_id) {
    member_ids.push_back(person_id);
    n_members++;
  };

  void print() {
    std::string loc_str;
    if(location == 0) loc_str = "Household";
    if(location == 1) loc_str = "Workplace";
    if(location == 2) loc_str = "School";
    if(location == 3) loc_str = "Community";

    Rcpp::Rcout << loc_str << " " << id << ": " << zone_is_infected << "\n";
  }

  // ************
  // ** update **
  // ************
  void update_state(
      int hour_i,
      std::vector<Person>& people // pass by reference so you aren't copying it
  ) {
    (void) hour_i;   // not used; kept so the call signature stays the same

    // Simplifying this
    // if more than R0 math % of people are in this place, its infected
    // right now you can do this in this function, but it could
    // make sense to do this in a struct

    // you should also do this in a struct because otherwise you are doing
    // the same lookup each time

    int person_id;
    int n_members_infected = 0;
    int non_local_infected_members = 0;
    double p_members_infected = 0.0;

    // define if this zone is presently infected
    for(int pi = 0; pi < n_members; pi++) {
      person_id = member_ids[pi];
      // first check that they are here at this time
      if(people[person_id].location == location) {
        // then if they are incubating or infected,
        // this adds to the percent of the
        // environment that is infected
        if(people[person_id].SEIR_status == 2) {
          n_members_infected++;
        }
      } else {
        if(people[person_id].SEIR_status == 2) {
          non_local_infected_members++;
        }
      }
    }

    // the overall size regardless of location
    // (a person can have no contacts in a setting: then nothing is infected)
    total_p_members_infected = (n_members == 0) ? 0.0 :
      (double) (n_members_infected + non_local_infected_members) /
        (double) n_members;

    // Ok so there are two mechanisms for people to get infected
    // (1) from random chance of other people in the environment
    //     but this needs to be scaled so its a percentage of all
    //     people in the environment, so that houses have a similar
    //     number of draws as the community
    // (2) from virus in the air itself, this is only when the decay
    //     of the people from the last

    // So `n_people_infected` is handled above

    // --- Is the zone infected ---
    // If anyone is here is infected, consider it to be infected
    // this has minimal impacts because you are juse adding +1
    // to the draw against transmission probability
    // and it lingers
    if(n_members_infected > 0) {

      // update this
      zone_is_infected = true;
      last_n_members_infected = n_members_infected;

      // make a percentage
      // the reason you do this is so that households can compete
      // with larger networks in terms of potential for infection
      p_members_infected = (double) n_members_infected / (double) n_members;

    } else {

      // was it just infected and now its not? start the counter
      if(zone_is_infected) {
        //
        decay_counter--;

        // how many hours have gone by
        double hours_elapsed = (double) timesteps_for_decay -
          (double) decay_counter;

        // apply the exponential decay hourly to the last n members
        // the recent high water mark
        double proxy_n_infected = (last_n_members_infected) *
          std::pow(1 - hourly_decay_rate, hours_elapsed);

        // // make a percentage
        p_members_infected = (double) proxy_n_infected / (double) n_members;

        if(p_members_infected == 0.0) {
          Rcpp::Rcout << "n_members: " << n_members << "\n";
          Rcpp::Rcout << "n_members infected: " << n_members_infected << "\n";
          Rcpp::stop("P == 0\n");
        }

      }

      // if the room has been empty for long enough,
      // it becomes safe again
      if(decay_counter == 0) {
        zone_is_infected = false;
        decay_counter = timesteps_for_decay;
        p_members_infected = 0.0;
      }

    }

    // make some validity checks
    if(p_members_infected > 1.0) {
      Rcpp::Rcout << "n_members: " << n_members << "\n";
      Rcpp::Rcout << "n_members infected: " << n_members_infected << "\n";
      Rcpp::stop("P > 100\n");
    }

    // then update the status of each person
    if(ego_id >= 0) {
      // contact neighbourhood: only the ego, if they are in this setting now
      // (called even with no contacts, so their SEIR counters keep running)
      if(people[ego_id].location == location) {
        people[ego_id].update_state(p_members_infected);
      }
    } else {
      for(int pi = 0; pi < n_members; pi++) {
        person_id = member_ids[pi];
        if(people[person_id].location == location) {
          people[person_id].update_state(p_members_infected);
        }
      }
    }

  };

  // ********************************************************
  // ** fraction of members infected, without updating anyone
  // ** (venue tracking outputs)
  // ********************************************************
  void track_state(std::vector<Person>& people) {
    int n_inf = 0;
    for(int pi = 0; pi < n_members; pi++) {
      if(people[member_ids[pi]].SEIR_status == 2) n_inf++;
    }
    total_p_members_infected = (n_members == 0) ? 0.0 :
      (double) n_inf / (double) n_members;
  };

  // *********************************************
  // constructor -- this ensures that when you
  // create the object it has valid properties
  // *********************************************
  MicroEnvironment(
         int id_,
         int location_,
         int decay_days_)
    : id(id_),
      location(location_),
      decay_days(decay_days_) {}

};

// **************************************************************************//
// contacts (NEW): integer matrix, one row per contact: from, to (0-based
// person ids, as in df column 0) and setting (0 Household, 1 Work, 2 School,
// 3 Other). commIDs_to_track are PERSON ids (see the tracking outputs).
// [[Rcpp::export]]
List get_timeseries(
    IntegerMatrix df,
    IntegerMatrix time_activity,
    IntegerMatrix contacts,
    int n_days,
    double transmission_probability,
    int virus_decay_days,
    int incubation_days,
    int recovery_days,
    IntegerVector personIDs_to_track,
    IntegerVector hhIDs_to_track,
    IntegerVector workIDs_to_track,
    IntegerVector schoolIDs_to_track,
    IntegerVector commIDs_to_track
) {

  // ----------------------------------------------
  // **** INITIALIZE CONSTANTS *****
  // ----------------------------------------------
  Rcpp::Rcout << "Initializing\n";

  const int n_hours_per_day = 24;
  const int n_timesteps = n_hours_per_day * n_days;
  const int n_people = df.nrow();

  const int n_ages = 100 + 1; //0 to 100

  // these are zero indexed, so add 1 to get max
  // (community ids are all -1 with the contact network: Other contacts come
  //  from the contact table, so there are no community venues)
  const int n_hh          = Rcpp::max(df(_, 2)) + 1;
  const int n_work        = Rcpp::max(df(_, 3)) + 1;
  const int n_schools     = Rcpp::max(df(_, 4)) + 1;
  const int n_settings    = 4;   // 0 Household, 1 Work, 2 School, 3 Other

  const int ntrack_people = static_cast<int>(personIDs_to_track.size());
  const int ntrack_hh = static_cast<int>(hhIDs_to_track.size());
  const int ntrack_ww = static_cast<int>(workIDs_to_track.size());
  const int ntrack_ss = static_cast<int>(schoolIDs_to_track.size());
  const int ntrack_cc = static_cast<int>(commIDs_to_track.size());

  // ----------------------------------------------
  // **** TRACKING MATRICES *****
  // ----------------------------------------------
  Rcpp::Rcout << "Creating tracking matrices\n";

  // get matrices for yes/no is infect in each environment and time
  // rearranging this so the largest dimension is the rows
  Rcpp::IntegerMatrix seir_mat(n_timesteps, ntrack_people);
  Rcpp::IntegerMatrix person_location_mat(n_timesteps, ntrack_people);
  Rcpp::NumericMatrix hh_mat(n_timesteps, ntrack_hh);
  Rcpp::NumericMatrix ww_mat(n_timesteps, ntrack_ww);
  Rcpp::NumericMatrix ss_mat(n_timesteps, ntrack_ss);
  Rcpp::NumericMatrix cc_mat(n_timesteps, ntrack_cc);

  // Also want to track age-specific incidence and prevalence
  // Incidence is number of *new cases* this timestep
  // Prevalence is total number of cases at this time
  Rcpp::IntegerMatrix incidence_mat(n_timesteps, n_ages);
  Rcpp::IntegerMatrix prevalence_mat(n_timesteps, n_ages);

  // and i want to track the proportion of the population that
  // were ever infected
  Rcpp::DoubleVector p_ever_infected(n_timesteps);

  // ----------------------------------------------
  // **** AGENT OBJECTS *****
  // ----------------------------------------------
  Rcpp::Rcout << "Creating agents\n";
  std::vector<Person> people;
  people.reserve(n_people);

  for (int i = 0; i < n_people; ++i) {

    // when you are sick are you asymptomatic
    bool asymptomatic = (bool) df(i, 6) == 1;

    // when you are sick do you stay home
    bool stays_home = (bool) df(i, 7) == 1;

    // pick a time-activity pattern
    std::vector<int> ta(24);

    for(int hi = 0; hi < 24; hi++) {   // (was < 23: hour 23 never set)
      if(df(i, 3) > -1) { // has a work id
        ta[hi] = time_activity(hi, 1);
      } else if(df(i, 4) > -1) { // use the school location
        ta[hi] = time_activity(hi, 2);
      } else { // use the community location
        ta[hi] = time_activity(hi, 3);
      }
    }

    // create the person object
    people.emplace_back(
      df(i, 0),     // ID
      df(i, 1),     // age
      df(i, 2),     // household_id
      df(i, 3),     // work_id
      df(i, 4),     // school_id
      df(i, 5),     // community_id
      asymptomatic, // asymptomatic
      stays_home,   // stays_home
      ta,           // time-activity matrix
      transmission_probability,          // transmission probability
      incubation_days,         // timesteps for incubation
      recovery_days,         // timesteps for recovery
      365        // timesteps for waning recovery
    );
  }

  // ----------------------------------------------
  // **** NETWORK LOOKUP TABLES *****
  // ----------------------------------------------
  // build the lookup tables
  Rcpp::Rcout << "Environment objects\n";

  // lists of Environments
  // venues: only used for the *_conc tracking outputs
  std::vector<MicroEnvironment> households;
  std::vector<MicroEnvironment> workplaces;
  std::vector<MicroEnvironment> schools;

  // Make each blank one
  // location = 0: Home, 1: Work, 2: School, 3: Community
  for(int i = 0; i < n_hh; i++) {
    households.emplace_back(
      i,    // id
      0,    // location
      virus_decay_days // how long can the virus last in the air
    );
  }

  for(int i = 0; i < n_work; i++) {
    workplaces.emplace_back(
      i,    // id
      1,    // location
      virus_decay_days // how long can the virus last in the air
    );
  }

  for(int i = 0; i < n_schools; i++) {
    schools.emplace_back(
      i,    // id
      2,    // location
      virus_decay_days // how long can the virus last in the air
    );
  }

  // now add people to the venues
  // only add if the ID is greater than 0
  Rcpp::Rcout << "Add agents to environments\n";
  for (int i = 0; i < n_people; ++i) {
    if(df(i, 2) >= 0) households[df(i, 2)].add_person_id(i);
    if(df(i, 3) >= 0) workplaces[df(i, 3)].add_person_id(i);
    if(df(i, 4) >= 0) schools[df(i, 4)].add_person_id(i);
  }

  // contact neighbourhoods: one per person per setting,
  // index = person * n_settings + setting
  Rcpp::Rcout << "Contact neighbourhoods\n";
  std::vector<MicroEnvironment> neighbourhoods;
  neighbourhoods.reserve((size_t) n_people * n_settings);
  for (int i = 0; i < n_people; ++i) {
    for (int st = 0; st < n_settings; ++st) {
      neighbourhoods.emplace_back(i, st, virus_decay_days);
      neighbourhoods.back().ego_id = i;
    }
  }
  // each contact goes into both people's neighbourhood for its setting
  for (int ei = 0; ei < contacts.nrow(); ++ei) {
    int a = contacts(ei, 0), b = contacts(ei, 1), st = contacts(ei, 2);
    if(a < 0 || a >= n_people || b < 0 || b >= n_people ||
       st < 0 || st >= n_settings) {
      Rcpp::stop("contact table: id or setting out of range");
    }
    neighbourhoods[(size_t) a * n_settings + st].add_person_id(b);
    neighbourhoods[(size_t) b * n_settings + st].add_person_id(a);
  }

  // ----------------------------------------------
  // **** Seed the infections *****
  // ----------------------------------------------

  // seed the infectors
  Rcpp::Rcout << "Initial infectors\n";
  for(int pi = 0; pi < n_people; pi++) {
    if(df(pi, 8) == 1) {
      people[pi].SEIR_status = 2;
    }
  }

  // ----------------------------------------------
  // **** MAIN LOOP *****
  // ----------------------------------------------
  Rcpp::Rcout << "Main loop\n";

  // overall timestep counter
  int timestep = 0;

  // helpers
  int this_id;

  // incidence and prevalence
  Rcpp::IntegerVector incidence_sum(n_ages);
  Rcpp::IntegerVector prevalence_sum(n_ages);

  // incidence locations
  Rcpp::IntegerMatrix incidence_location(n_ages, 4);

  Rcpp::Rcout << "********************************"<< "\n";
  Rcpp::Rcout << "DAY: ";

  // loop
  for(int day_i = 0; day_i < n_days; day_i++) {

    if(day_i % 10 == 0) Rcpp::Rcout << day_i << "\t";

    for(int hour_i = 0; hour_i < n_hours_per_day; hour_i++) {

      // HOURS ARE defined by the time-activity matrix and you calculate
      // everything at all environments each timestep to account
      // for lingering concentrations

      // reset these each timestep
      for(int ni = 0; ni < n_ages; ni ++) {
        incidence_sum[ni] = 0;
        prevalence_sum[ni] = 0;
      }

      // update everyone's location
      for(int pi = 0; pi < n_people; pi ++) {
        people[pi].set_location(hour_i);
      }

      // ***********************
      // ALL CONTACT NEIGHBOURHOODS (every person, every setting): each one
      // updates its lingering state, and updates its ego if the ego is in
      // that setting now, so every person is updated exactly once per hour
      for(size_t ni = 0; ni < neighbourhoods.size(); ni++) {
        neighbourhoods[ni].update_state(hour_i, people);
      }

      // ***********************
      // now save the ones you are tracking
      // assumes you have one in each
      for(int ti = 0; ti < ntrack_people; ti ++) {
        this_id = personIDs_to_track[ti];
        seir_mat(timestep, ti) = people[this_id].SEIR_status;
        person_location_mat(timestep, ti) = people[this_id].location;
      }
      // venues: fraction of members infected
      for(int ti = 0; ti < ntrack_hh; ti ++) {
        this_id = hhIDs_to_track[ti];
        households[this_id].track_state(people);
        hh_mat(timestep, ti) = households[this_id].total_p_members_infected;
      }
      for(int ti = 0; ti < ntrack_ww; ti ++) {
        this_id = workIDs_to_track[ti];
        workplaces[this_id].track_state(people);
        ww_mat(timestep, ti) = workplaces[this_id].total_p_members_infected;
      }
      for(int ti = 0; ti < ntrack_ss; ti ++) {
        this_id = schoolIDs_to_track[ti];
        schools[this_id].track_state(people);
        ss_mat(timestep, ti) = schools[this_id].total_p_members_infected;
      }
      // "community": there are no community venues, so commIDs_to_track are
      // PERSON ids and this is the fraction of their Other contacts infected
      for(int ti = 0; ti < ntrack_cc; ti ++) {
        this_id = commIDs_to_track[ti];
        size_t nb = (size_t) this_id * n_settings + 3;   // Other setting
        cc_mat(timestep, ti) = neighbourhoods[nb].total_p_members_infected;
      }

      // ***********************
      // and the overall incidence and prevalence trackers
      for(int pi = 0; pi < n_people; pi ++) {
        if(people[pi].is_incident) {
          incidence_sum[people[pi].age]++;
        }
        if(people[pi].SEIR_status == 2) {
          prevalence_sum[people[pi].age]++;
        }
      }
      for(int ni = 0; ni < n_ages; ni ++) {
        incidence_mat(timestep, ni) = incidence_sum[ni];
        prevalence_mat(timestep, ni) = prevalence_sum[ni];
      }

      // ***********************
      // and the percent of people ever infected
      int total_ever_infected = 0;
      for(int pi = 0; pi < n_people; pi++) {
        total_ever_infected += (int) people[pi].ever_infected;
      }
      p_ever_infected[timestep] = (double) total_ever_infected /
        (double) n_people;

      // ***********************
      // ITERATE
      timestep++;

    }
  }

  // total the incidence locations
  for(int pi = 0; pi < n_people; pi ++) {
    if(people[pi].incidence_location >= 0) {
      incidence_location(people[pi].age, people[pi].incidence_location)++;
    }
  }

  Rcpp::Rcout << "\n********************************"<< "\n";
  Rcpp::Rcout << "COMPLETE.\n";

  return List::create(
    _["person_seir"]     = seir_mat,
    _["person_location"] = person_location_mat,
    _["household_conc"]  = hh_mat,
    _["school_conc"]     = ss_mat,
    _["work_conc"]       = ww_mat,
    _["community_conc"]  = cc_mat,
    _["incidence"]       = incidence_mat,
    _["prevalence"]      = prevalence_mat,
    _["incidence_location"]      = incidence_location,
    _["p_ever_infected"] = p_ever_infected
  );

}
