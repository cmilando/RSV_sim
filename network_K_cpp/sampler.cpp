// ////////////////////////////////////////////////////////////////////////////
// ============================================================================
// K-GROUP CLUSTERED CONTACT SAMPLER (C++ port of network_K/01_sampler.R)
//
// WHAT IT DOES
// Every person i belongs to one of K age groups and has a target number of
// contacts with each group ("remaining" open slots, an N x K matrix drawn in
// R before this code runs). The sampler fills those slots by adding
// undirected contacts (i, j). Each contact uses one of i's slots toward j's
// group and one of j's slots toward i's group. Candidates who share contacts
// with i get extra weight (triadic closure), which builds clusters.
//
// SAME RESULTS AS THE R VERSION
// Same algorithm, same safety checks and the SAME use of R's random number
// stream, so for a given seed it builds exactly the same network as the R
// version (checked by network_K_cpp/13_test_cpp_vs_r.R):
//   - block order: R's sample.int(K)          (do_sample, R_unif_index)
//   - weighted draw: sample.int(n, k, prob=w)  (ProbSampleNoReplace, revsort)
// Person order is drawn in R (01_sampler.R) before calling build_network_cpp,
// and candidates are always kept in ascending id order, as in R.
//
// ALGORITHM, per person i in group g (fill_person):
//   CHECK 1  full in every group -> 0 added (and the caller stops there)
//   nn       neighbour-of-neighbour counts: for every person, how many of
//            i's current contacts they are connected to (computed once,
//            before the block loop, when freeze_nn = TRUE)
//   for each target group h (random order):
//     candidates = group-h ids, ascending, not i, not already i's contact,
//                  not excluded (connected in an earlier setting layer),
//                  same venue as i (if venues are used), with room left
//                  toward i's group g
//     weight     = rho_baseline + rho_boost[g, h] * shared contacts
//     candidates <= slots -> take all; else weighted draw w/o replacement
//
// set_contacts(i): fill i, then visit i's contacts depth first and fill
// each of them, and so on, but only from a person to whom at least one
// contact was added. This grows clusters outward and guarantees the process
// ends. The original R code was recursive; an explicit stack is used here
// (same visiting order, no risk of running out of stack).
//
// ID CONVENTIONS
// Person ids are 1-based everywhere they are stored (as in R). Arrays are
// indexed with 0-based positions, so person id i lives at index i - 1.
// Groups are 0-based inside this file (R's group 1 is 0 here).
// ============================================================================
// ////////////////////////////////////////////////////////////////////////////

#include <Rcpp.h>
#include <R_ext/Random.h>   // R_unif_index: R's uniform integer draw
#include <R_ext/Utils.h>    // revsort: R's sort used by sample() with prob
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

// ----------------------------------------------------------------------------
// All of the sampler's state. Filled once by build_network_cpp(), then
// modified in place as contacts are added.
// ----------------------------------------------------------------------------
struct Sampler {
  int N, K;                                     // people, age groups

  // group[i0] = age group of the person at index i0 (0-based group)
  std::vector<int> group;

  // remaining[i0 + h * N] = open slots of person i0 toward group h.
  // Stored column-major, the same layout as an R matrix, so it can be
  // copied straight in and out.
  std::vector<int> remaining;

  // contacts[i0][h] = ids (1-based) of i0's contacts in group h, in the
  // order they were added. This order matters: it is the order in which
  // set_contacts() later visits them, as R's unlist(p$contacts) does.
  std::vector<std::vector<std::vector<int>>> contacts;

  // ids_in_group[h] = all person ids (1-based) in group h, ascending.
  // Candidates are drawn from this list, which keeps them in ascending order.
  std::vector<std::vector<int>> ids_in_group;

  double rho_baseline;                          // base weight of a candidate
  std::vector<double> rho;                      // K x K boost, column-major:
                                                //   rho[g + h * K] = rho_boost[g, h]
  bool block_random;                            // random order of groups h?
  bool freeze_nn;                               // nn counts once per person?

  // --- optional filters --------------------------------------------------
  // exclude[i0] = ids already connected to i0 in an EARLIER setting layer
  // (no pair may be connected in two settings)
  bool has_exclude = false;
  std::vector<std::vector<int>> exclude;

  // venue[i0] = venue id (household / school / workplace), NA_INTEGER = none.
  // With venues, candidates must share i0's venue.
  bool has_venue = false;
  std::vector<int> venue;
  // venue_members[v][h] = ids (1-based, ascending) of venue v's members in
  // group h, so candidates can be taken from the venue directly instead of
  // scanning the whole group
  std::unordered_map<int, std::vector<std::vector<int>>> venue_members;

  // --- scratch space, reused for every person ------------------------------
  // mark / stamp: a cheap "set" of people to skip. Incrementing stamp
  // clears the set in O(1); mark[x] == stamp means x is in the set.
  std::vector<int> mark;
  int stamp = 0;
  // nn_count[x] = number of i0's contacts that x is also connected to.
  // nn_touched lists the ids whose count is non-zero, so only those need
  // resetting before the next person.
  std::vector<int> nn_count;
  std::vector<int> nn_touched;

  // open slots of person i0 toward group h (a reference, so it can be
  // decremented in place)
  int& rem(int i0, int h) { return remaining[i0 + (size_t)h * N]; }

  // CHECK 1: no open slot toward any group
  bool all_full(int i0) {
    for (int h = 0; h < K; ++h) if (rem(i0, h) > 0) return false;
    return true;
  }

  // --------------------------------------------------------------------------
  // Neighbour-of-neighbour counts for person i0.
  // For each contact j of i0 (all groups) and each contact k of j, add 1 to
  // nn_count[k]. Afterwards nn_count[k] = number of i0's contacts that k is
  // connected to, i.e. the "shared contacts" in the weight. i0 itself is
  // counted too (every j is connected to i0), but i0 is never a candidate.
  // R equivalent: as.integer(table(factor(nn, levels = cand))).
  // --------------------------------------------------------------------------
  void compute_nn(int i0) {
    for (int id : nn_touched) nn_count[id - 1] = 0;   // reset previous person
    nn_touched.clear();
    for (int h = 0; h < K; ++h) {
      for (int j : contacts[i0][h]) {                 // my contacts
        for (int h2 = 0; h2 < K; ++h2) {
          for (int k : contacts[j - 1][h2]) {         // their contacts
            if (nn_count[k - 1] == 0) nn_touched.push_back(k);
            nn_count[k - 1] += 1;
          }
        }
      }
    }
  }

  // --------------------------------------------------------------------------
  // R's sample.int(n): a random permutation of 1..n.
  // Copy of R's do_sample() for the no-prob, no-replacement case: draw a
  // uniform index into the remaining pool, take it, and move the last pool
  // element into its place. R_unif_index() is the same draw R uses, so the
  // random number stream advances exactly as in R.
  // --------------------------------------------------------------------------
  std::vector<int> sample_perm(int n) {
    std::vector<int> x(n), y(n);
    for (int i = 0; i < n; ++i) x[i] = i;
    int m = n;                                        // pool size
    for (int i = 0; i < n; ++i) {
      int j = (int)(R_unif_index(m));
      y[i] = x[j] + 1;                                // 1-based, as R
      x[j] = x[--m];                                  // shrink the pool
    }
    return y;
  }

  // --------------------------------------------------------------------------
  // R's sample.int(n, k, prob = p) without replacement.
  // Copy of R's FixupProb() (checks, then normalise p to sum to 1) and
  // ProbSampleNoReplace():
  //   1. sort the probabilities in decreasing order with R's revsort(),
  //      carrying the original positions along in perm
  //   2. k times: draw u in (0, remaining mass), walk down the sorted list
  //      until the cumulative mass reaches u, take that element, and remove
  //      it from the list (its mass is subtracted from the total)
  // Returns 1-based indices into p, in the order they were drawn.
  // Using revsort() and unif_rand() exactly as R does keeps the draws
  // identical to R's.
  // --------------------------------------------------------------------------
  std::vector<int> sample_prob(std::vector<double> p, int k) {
    int n = (int)p.size();

    // FixupProb: finite, non-negative, enough positive weights; normalise
    double sum = 0.0;
    int npos = 0;
    for (int i = 0; i < n; ++i) {
      if (!R_FINITE(p[i]) || p[i] < 0) stop("invalid probability");
      if (p[i] > 0) { npos++; sum += p[i]; }
    }
    if (npos == 0 || k > npos) stop("too few positive probabilities");
    for (int i = 0; i < n; ++i) p[i] /= sum;

    // ProbSampleNoReplace
    std::vector<int> perm(n), ans(k);
    for (int i = 0; i < n; ++i) perm[i] = i + 1;
    revsort(p.data(), perm.data(), n);                // decreasing p
    double totalmass = 1;
    int n1 = n - 1;                                   // last index in list
    for (int i = 0; i < k; ++i, --n1) {
      double rT = totalmass * unif_rand();
      double mass = 0;
      int j;
      for (j = 0; j < n1; ++j) {                      // cumulative search
        mass += p[j];
        if (rT <= mass) break;
      }
      ans[i] = perm[j];
      totalmass -= p[j];
      for (int m = j; m < n1; ++m) {                  // remove element j
        p[m] = p[m + 1];
        perm[m] = perm[m + 1];
      }
    }
    return ans;
  }

  // --------------------------------------------------------------------------
  // Add the undirected contact i -- j (1-based ids) and use one slot on each
  // side: i's slot toward j's group, and j's slot toward i's group.
  // As in R's setContact(): if j is already i's contact nothing happens (no
  // double counting); the reverse direction is added with unique().
  // --------------------------------------------------------------------------
  void set_contact(int i, int j) {
    int gi = group[i - 1], gj = group[j - 1];
    std::vector<int>& ci = contacts[i - 1][gj];
    for (int x : ci) if (x == j) return;              // already a contact
    ci.push_back(j);
    std::vector<int>& cj = contacts[j - 1][gi];
    bool has = false;
    for (int x : cj) if (x == i) { has = true; break; }
    if (!has) cj.push_back(i);
    rem(i - 1, gj) -= 1;
    rem(j - 1, gi) -= 1;
  }

  // --------------------------------------------------------------------------
  // Fill person i's open slots, one target group h at a time.
  // Returns the number of contacts added. 0 means "do not continue from i"
  // in set_contacts(); this is what stops two people with open slots and no
  // possible partners from calling each other forever.
  // --------------------------------------------------------------------------
  int fill_person(int i) {                            // 1-based id
    int i0 = i - 1;
    int g = group[i0];

    // CHECK 1: already full toward every group
    if (all_full(i0)) return 0;

    // shared-contact counts, frozen for all blocks of this call
    if (freeze_nn) compute_nn(i0);

    // order of the target groups h: random (R's sample.int(K)) or 1..K
    std::vector<int> blocks;
    if (block_random) blocks = sample_perm(K);
    else { blocks.resize(K); for (int h = 0; h < K; ++h) blocks[h] = h + 1; }

    int n_added = 0;
    for (int b : blocks) {
      int h = b - 1;
      int need = rem(i0, h);                          // open slots toward h
      if (need <= 0) continue;

      // STEPS 1-2 (as in R): people who cannot be chosen are marked:
      // me, my current group-h contacts, and anyone connected to me in an
      // earlier setting layer
      ++stamp;
      mark[i0] = stamp;
      for (int x : contacts[i0][h]) mark[x - 1] = stamp;
      if (has_exclude) for (int x : exclude[i0]) mark[x - 1] = stamp;

      // pool of possible partners: all of group h, or only group h members
      // of my venue (a person with no venue has no candidates)
      const std::vector<int>* pool = &ids_in_group[h];
      if (has_venue) {
        int v = venue[i0];
        if (v == NA_INTEGER) continue;
        pool = &venue_members[v][h];
      }

      // STEP 3: candidates = pool minus marked people minus anyone with no
      // open slot toward MY group g (they are "full" toward me).
      // The pool is ascending, so candidates are ascending, as in R.
      std::vector<int> cand;
      cand.reserve(pool->size());
      for (int c : *pool) {
        if (mark[c - 1] == stamp) continue;
        if (rem(c - 1, g) <= 0) continue;
        cand.push_back(c);
      }
      if (cand.empty()) continue;                     // nobody available

      // shared-contact counts recomputed per block (freeze_nn = FALSE):
      // includes contacts added in earlier blocks of this call
      if (!freeze_nn) compute_nn(i0);

      // STEP 4: choose
      std::vector<int> to_add;
      if ((int)cand.size() <= need) {
        // no more candidates than slots: take them all (this also keeps a
        // single candidate away from the weighted draw)
        to_add = cand;
      } else {
        // weighted draw without replacement:
        //   w = rho_baseline + rho_boost[g, h] * shared contacts
        std::vector<double> w(cand.size());
        double rb = rho[g + (size_t)h * K];
        for (size_t c = 0; c < cand.size(); ++c)
          w[c] = rho_baseline + rb * nn_count[cand[c] - 1];
        std::vector<int> idx = sample_prob(w, need);  // positions in cand
        to_add.reserve(need);
        for (int k : idx) to_add.push_back(cand[k - 1]);
      }

      for (int j : to_add) set_contact(i, j);
      n_added += (int)to_add.size();
    }
    return n_added;
  }

  // all of i0's contacts, group by group, each in the order added
  // (R: unlist(p$contacts)); this is the order set_contacts() visits them
  std::vector<int> all_contacts(int i0) {
    std::vector<int> out;
    for (int h = 0; h < K; ++h)
      out.insert(out.end(), contacts[i0][h].begin(), contacts[i0][h].end());
    return out;
  }

  // --------------------------------------------------------------------------
  // set_contacts(i): fill i, then depth first through i's contacts.
  //
  // The R version was recursive:
  //   set_contacts(i): if fill_person(i) == 0 return
  //                    for (y in contacts of i) set_contacts(y)
  // Here each stack frame holds one person's contact list (a snapshot taken
  // right after that person was filled) and the position of the next contact
  // to visit. Visiting y = calling fill_person(y); if y gained contacts, y's
  // own list is pushed and visited first (depth first), exactly as the
  // recursion would.
  // --------------------------------------------------------------------------
  void set_contacts(int i) {
    if (fill_person(i) == 0) return;
    std::vector<std::vector<int>> stack_ids;          // contact lists
    std::vector<size_t> stack_pos;                    // next position in each
    stack_ids.push_back(all_contacts(i - 1));
    stack_pos.push_back(0);
    while (!stack_ids.empty()) {
      size_t top = stack_ids.size() - 1;
      if (stack_pos[top] >= stack_ids[top].size()) {  // list done: pop
        stack_ids.pop_back();
        stack_pos.pop_back();
        continue;
      }
      int yi = stack_ids[top][stack_pos[top]];
      stack_pos[top] += 1;
      if (fill_person(yi) > 0) {                      // recurse into yi
        stack_ids.push_back(all_contacts(yi - 1));
        stack_pos.push_back(0);
      }
    }
  }
};

} // namespace

// ----------------------------------------------------------------------------
// Entry point called from R (01_sampler.R, build_network()).
//
// Arguments
//   ids           person order (1-based), drawn in R: sample.int(N) or 1:N
//   group         age group per person (1-based, as in R)
//   remaining     N x K open slots (targets minus contacts already made)
//   contacts      list of N lists of K: existing contacts (NULL or ids);
//                 non-empty when building on an existing layer (e.g. the
//                 spillover pass after the within-venue pass)
//   rho_baseline  base weight of every candidate
//   rho_boost     K x K extra weight per shared contact
//   block_random  random order of target groups (TRUE) or 1..K
//   freeze_nn     shared-contact counts once per person (TRUE) or per block
//   venue         optional venue id per person (NA = none)
//   exclude       optional list: ids each person may not be connected to
//                 (already connected in an earlier setting)
//
// Returns list(contacts = updated contacts, remaining = updated slots),
// which 01_sampler.R writes back into the R `net` object.
// ----------------------------------------------------------------------------
// [[Rcpp::export]]
List build_network_cpp(IntegerVector ids, IntegerVector group,
                       IntegerMatrix remaining, List contacts,
                       double rho_baseline, NumericMatrix rho_boost,
                       bool block_random, bool freeze_nn,
                       Nullable<IntegerVector> venue = R_NilValue,
                       Nullable<List> exclude = R_NilValue) {
  Sampler s;
  s.N = group.size();
  s.K = remaining.ncol();
  if (remaining.nrow() != s.N) stop("remaining must have one row per person");
  if (rho_boost.nrow() != s.K || rho_boost.ncol() != s.K)
    stop("rho_boost must be K x K");

  // copy inputs into the sampler (groups to 0-based)
  s.group.resize(s.N);
  for (int i = 0; i < s.N; ++i) s.group[i] = group[i] - 1;
  s.remaining.assign(remaining.begin(), remaining.end());
  s.rho_baseline = rho_baseline;
  s.rho.assign(rho_boost.begin(), rho_boost.end());
  s.block_random = block_random;
  s.freeze_nn = freeze_nn;

  // existing contacts (R list of lists; NULL = none in that group)
  s.contacts.assign(s.N, std::vector<std::vector<int>>(s.K));
  for (int i = 0; i < s.N; ++i) {
    List ci = contacts[i];
    for (int h = 0; h < s.K; ++h) {
      SEXP x = ci[h];
      if (Rf_isNull(x)) continue;
      IntegerVector xv = as<IntegerVector>(x);        // also converts doubles
      s.contacts[i][h].assign(xv.begin(), xv.end());
    }
  }

  // members of each group, ascending (looping i upward keeps them sorted)
  s.ids_in_group.assign(s.K, std::vector<int>());
  for (int i = 0; i < s.N; ++i) s.ids_in_group[s.group[i]].push_back(i + 1);

  // optional: people each person may not be connected to
  if (exclude.isNotNull()) {
    List ex(exclude);
    s.has_exclude = true;
    s.exclude.assign(s.N, std::vector<int>());
    for (int i = 0; i < s.N; ++i) {
      SEXP x = ex[i];
      if (Rf_isNull(x)) continue;
      IntegerVector xv = as<IntegerVector>(x);
      s.exclude[i].assign(xv.begin(), xv.end());
    }
  }

  // optional: venues, and each venue's members by group (ascending)
  if (venue.isNotNull()) {
    IntegerVector v(venue);
    s.has_venue = true;
    s.venue.assign(v.begin(), v.end());
    for (int i = 0; i < s.N; ++i) {
      if (s.venue[i] == NA_INTEGER) continue;
      auto& vm = s.venue_members[s.venue[i]];
      if (vm.empty()) vm.assign(s.K, std::vector<int>());
      vm[s.group[i]].push_back(i + 1);           // ascending, as ids_in_group
    }
  }

  s.mark.assign(s.N, 0);
  s.nn_count.assign(s.N, 0);

  // the outer loop: start a depth-first fill from each person in turn
  // (people already full return immediately)
  for (int k = 0; k < ids.size(); ++k) s.set_contacts(ids[k]);

  // back to R: list of N lists of K (NULL or integer vector)
  List out_contacts(s.N);
  for (int i = 0; i < s.N; ++i) {
    List ci(s.K);
    for (int h = 0; h < s.K; ++h) {
      if (s.contacts[i][h].empty()) ci[h] = R_NilValue;
      else ci[h] = IntegerVector(s.contacts[i][h].begin(),
                                 s.contacts[i][h].end());
    }
    out_contacts[i] = ci;
  }
  IntegerMatrix out_rem(s.N, s.K);
  std::copy(s.remaining.begin(), s.remaining.end(), out_rem.begin());
  return List::create(_["contacts"] = out_contacts,
                      _["remaining"] = out_rem);
}
