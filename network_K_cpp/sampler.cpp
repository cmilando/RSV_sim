// ////////////////////////////////////////////////////////////////////////////
// ============================================================================
// K-GROUP CLUSTERED CONTACT SAMPLER (C++ port of network_K/01_sampler.R)
//
// Same algorithm, same safety checks and the SAME use of R's random number
// stream, so for a given seed it builds exactly the same network as the R
// version:
//   - block order: R's sample.int(K)          (do_sample, R_unif_index)
//   - weighted draw: sample.int(n, k, prob=w)  (ProbSampleNoReplace, revsort)
// Person order is drawn in R (01_sampler.R) before calling build_network_cpp.
//
// Per person i (fill_person):
//   CHECK 1  full in every group -> 0 added
//   nn       neighbour-of-neighbour counts (frozen before the block loop
//            when freeze_nn = TRUE)
//   for each block h:
//     candidates = group-h ids, ascending, not i, not already i's contact,
//                  not excluded (other setting layers), same venue (if
//                  venues), with room left toward i's group
//     weight     = rho_baseline + rho_boost[g, h] * shared contacts
//     candidates <= slots -> take all; else weighted draw w/o replacement
// set_contacts(i): fill i, then depth first over i's contacts, only if
// something was added (explicit stack, same order as the recursion).
// ============================================================================
// ////////////////////////////////////////////////////////////////////////////

#include <Rcpp.h>
#include <R_ext/Random.h>   // R_unif_index
#include <R_ext/Utils.h>    // revsort
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

struct Sampler {
  int N, K;
  std::vector<int> group;                       // 0-based group per person
  std::vector<int> remaining;                   // N x K, column-major like R
  std::vector<std::vector<std::vector<int>>> contacts;  // [i][h] -> ids (1-based)
  std::vector<std::vector<int>> ids_in_group;   // [h] -> ascending ids (1-based)
  double rho_baseline;
  std::vector<double> rho;                      // K x K, column-major
  bool block_random, freeze_nn;

  // optional filters
  bool has_exclude = false;
  std::vector<std::vector<int>> exclude;        // [i] -> ids
  bool has_venue = false;
  std::vector<int> venue;                       // NA_INTEGER = none
  // venue -> group -> ascending member ids
  std::unordered_map<int, std::vector<std::vector<int>>> venue_members;

  // scratch
  std::vector<int> mark;                        // stamp per id
  int stamp = 0;
  std::vector<int> nn_count;                    // shared-contact counts
  std::vector<int> nn_touched;

  int& rem(int i0, int h) { return remaining[i0 + (size_t)h * N]; }

  bool all_full(int i0) {
    for (int h = 0; h < K; ++h) if (rem(i0, h) > 0) return false;
    return true;
  }

  // R: as.integer(table(factor(nn, levels = cand))); counts kept in nn_count
  void compute_nn(int i0) {
    for (int id : nn_touched) nn_count[id - 1] = 0;
    nn_touched.clear();
    for (int h = 0; h < K; ++h) {
      for (int j : contacts[i0][h]) {
        for (int h2 = 0; h2 < K; ++h2) {
          for (int k : contacts[j - 1][h2]) {
            if (nn_count[k - 1] == 0) nn_touched.push_back(k);
            nn_count[k - 1] += 1;
          }
        }
      }
    }
  }

  // R's sample.int(n) (do_sample, no prob, no replace), 1-based result
  std::vector<int> sample_perm(int n) {
    std::vector<int> x(n), y(n);
    for (int i = 0; i < n; ++i) x[i] = i;
    int m = n;
    for (int i = 0; i < n; ++i) {
      int j = (int)(R_unif_index(m));
      y[i] = x[j] + 1;
      x[j] = x[--m];
    }
    return y;
  }

  // R's sample.int(n, k, prob = p) without replacement (FixupProb +
  // ProbSampleNoReplace); returns 1-based indices in draw order
  std::vector<int> sample_prob(std::vector<double> p, int k) {
    int n = (int)p.size();
    double sum = 0.0;
    int npos = 0;
    for (int i = 0; i < n; ++i) {
      if (!R_FINITE(p[i]) || p[i] < 0) stop("invalid probability");
      if (p[i] > 0) { npos++; sum += p[i]; }
    }
    if (npos == 0 || k > npos) stop("too few positive probabilities");
    for (int i = 0; i < n; ++i) p[i] /= sum;

    std::vector<int> perm(n), ans(k);
    for (int i = 0; i < n; ++i) perm[i] = i + 1;
    revsort(p.data(), perm.data(), n);
    double totalmass = 1;
    int n1 = n - 1;
    for (int i = 0; i < k; ++i, --n1) {
      double rT = totalmass * unif_rand();
      double mass = 0;
      int j;
      for (j = 0; j < n1; ++j) {
        mass += p[j];
        if (rT <= mass) break;
      }
      ans[i] = perm[j];
      totalmass -= p[j];
      for (int m = j; m < n1; ++m) {
        p[m] = p[m + 1];
        perm[m] = perm[m + 1];
      }
    }
    return ans;
  }

  void set_contact(int i, int j) {               // 1-based ids
    int gi = group[i - 1], gj = group[j - 1];
    std::vector<int>& ci = contacts[i - 1][gj];
    for (int x : ci) if (x == j) return;         // already a contact
    ci.push_back(j);
    std::vector<int>& cj = contacts[j - 1][gi];
    bool has = false;
    for (int x : cj) if (x == i) { has = true; break; }
    if (!has) cj.push_back(i);
    rem(i - 1, gj) -= 1;
    rem(j - 1, gi) -= 1;
  }

  int fill_person(int i) {                       // 1-based id
    int i0 = i - 1;
    int g = group[i0];
    if (all_full(i0)) return 0;

    if (freeze_nn) compute_nn(i0);

    std::vector<int> blocks;
    if (block_random) blocks = sample_perm(K);
    else { blocks.resize(K); for (int h = 0; h < K; ++h) blocks[h] = h + 1; }

    int n_added = 0;
    for (int b : blocks) {
      int h = b - 1;
      int need = rem(i0, h);
      if (need <= 0) continue;

      // marks: me, my group-h contacts, my excluded ids
      ++stamp;
      mark[i0] = stamp;
      for (int x : contacts[i0][h]) mark[x - 1] = stamp;
      if (has_exclude) for (int x : exclude[i0]) mark[x - 1] = stamp;

      const std::vector<int>* pool = &ids_in_group[h];
      if (has_venue) {
        int v = venue[i0];
        if (v == NA_INTEGER) continue;           // no venue: no candidates
        pool = &venue_members[v][h];
      }

      std::vector<int> cand;
      cand.reserve(pool->size());
      for (int c : *pool) {
        if (mark[c - 1] == stamp) continue;
        if (rem(c - 1, g) <= 0) continue;
        cand.push_back(c);
      }
      if (cand.empty()) continue;

      if (!freeze_nn) compute_nn(i0);

      std::vector<int> to_add;
      if ((int)cand.size() <= need) {
        to_add = cand;
      } else {
        std::vector<double> w(cand.size());
        double rb = rho[g + (size_t)h * K];
        for (size_t c = 0; c < cand.size(); ++c)
          w[c] = rho_baseline + rb * nn_count[cand[c] - 1];
        std::vector<int> idx = sample_prob(w, need);
        to_add.reserve(need);
        for (int k : idx) to_add.push_back(cand[k - 1]);
      }

      for (int j : to_add) set_contact(i, j);
      n_added += (int)to_add.size();
    }
    return n_added;
  }

  std::vector<int> all_contacts(int i0) {        // R: unlist(p$contacts)
    std::vector<int> out;
    for (int h = 0; h < K; ++h)
      out.insert(out.end(), contacts[i0][h].begin(), contacts[i0][h].end());
    return out;
  }

  void set_contacts(int i) {
    if (fill_person(i) == 0) return;
    std::vector<std::vector<int>> stack_ids;
    std::vector<size_t> stack_pos;
    stack_ids.push_back(all_contacts(i - 1));
    stack_pos.push_back(0);
    while (!stack_ids.empty()) {
      size_t top = stack_ids.size() - 1;
      if (stack_pos[top] >= stack_ids[top].size()) {
        stack_ids.pop_back();
        stack_pos.pop_back();
        continue;
      }
      int yi = stack_ids[top][stack_pos[top]];
      stack_pos[top] += 1;
      if (fill_person(yi) > 0) {
        stack_ids.push_back(all_contacts(yi - 1));
        stack_pos.push_back(0);
      }
    }
  }
};

} // namespace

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

  s.group.resize(s.N);
  for (int i = 0; i < s.N; ++i) s.group[i] = group[i] - 1;
  s.remaining.assign(remaining.begin(), remaining.end());
  s.rho_baseline = rho_baseline;
  s.rho.assign(rho_boost.begin(), rho_boost.end());
  s.block_random = block_random;
  s.freeze_nn = freeze_nn;

  s.contacts.assign(s.N, std::vector<std::vector<int>>(s.K));
  for (int i = 0; i < s.N; ++i) {
    List ci = contacts[i];
    for (int h = 0; h < s.K; ++h) {
      SEXP x = ci[h];
      if (Rf_isNull(x)) continue;
      IntegerVector xv = as<IntegerVector>(x);
      s.contacts[i][h].assign(xv.begin(), xv.end());
    }
  }

  s.ids_in_group.assign(s.K, std::vector<int>());
  for (int i = 0; i < s.N; ++i) s.ids_in_group[s.group[i]].push_back(i + 1);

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
