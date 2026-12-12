// Classification of respondents at fixed item parameters under the DINA model.
//
// For each respondent the attributes required by the answered items (the assessed attributes) form a graph:
// two attributes are joined when one answered item requires both, or when one is a prerequisite of the other.
// The connected parts of this graph are classified separately:
//   attribute elimination    : attributes are removed one at a time in a fixed order; exact; used when the width
//                              of the order on the part is at most `max_width` and its tables have at most
//                              `max_entries` entries;
//   structured local search  : single changes of an attribute, accepted as soon as they increase the
//                              log-likelihood; when none helps, the item move switches on all missing attributes
//                              of the answered item with the largest gain.
// Elimination has two forms that differ only in the operation that removes an attribute: the maximum form gives
// the best profile and the margin of every attribute, the sum form gives the probability of mastery of every
// attribute and the posterior probability of the reported profile (all admissible profiles equally likely).
// A hierarchy enters elimination as a table on each (prerequisite, attribute) pair that forbids the attribute
// without its prerequisite, and enters the search through the moves: an attribute is switched on together with
// its prerequisites and switched off together with the attributes that depend on it.
// Ties: when `tie_prob` is given, an attribute whose two values give the same maximum takes the value 1 with the
// probability in `tie_prob` (1 or 0: a fixed value, as for the majority rule of fit_cdm; 0.5: a random choice;
// the prevalence: a draw). The draws depend only on the seed and the respondent.
// In elimination this is applied where the best value is stored, so the reported profile is still a best one;
// in a searched part an attribute is changed to the preferred value when that change alone costs nothing.
// Without `tie_prob` a tie keeps the attribute off, as in version 0.2.0.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static const double FORBID = -1e9;   // log-scale value of a forbidden cell
static const double TOL = 1e-10;     // a move or a new profile must gain more than this
static const double TIE = 1e-9;      // with `tie_prob`: two values closer than this are a tie

struct Factor {
  std::vector<int> scope;      // variable ids, increasing; bit b of a table index is the value of scope[b]
  std::vector<double> val;     // 2^|scope| values on the log scale
};

static inline double lse2(double a, double b) {
  const double m = a > b ? a : b;
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// index of the assignment `m` over `big` restricted to `small` (pos[b] = place of small[b] in big)
static inline int sub_index(int m, const std::vector<int>& pos) {
  int idx = 0;
  for (size_t b = 0; b < pos.size(); ++b) idx |= ((m >> pos[b]) & 1) << b;
  return idx;
}
static std::vector<int> positions(const std::vector<int>& small, const std::vector<int>& big) {
  std::vector<int> pos(small.size());
  for (size_t b = 0; b < small.size(); ++b)
    pos[b] = (int)(std::lower_bound(big.begin(), big.end(), small[b]) - big.begin());
  return pos;
}

struct Pass {
  int n;                                         // number of variables
  bool use_max;
  std::vector<std::vector<int> > C;              // clique of each variable: itself first, then its neighbours
  std::vector<std::vector<double> > psi, beta;   // tables before and after the downward pass
  std::vector<std::vector<double> > mu;          // upward message of each variable (over its neighbours)
  std::vector<std::vector<char> > arg;           // maximum form: best value of the variable for each neighbour pattern
  std::vector<int> parent;
  std::vector<char> pref;                        // maximum form: value taken at a tie (empty: off)
  double total;                                  // maximum, or log of the sum, over all profiles
};

// Each factor sits in the bucket of its first variable. Variables are removed in increasing order (upward pass);
// the downward pass makes every table hold the max- or sum-marginal of its variables.
static void run_pass(Pass& P, std::vector<std::vector<Factor> >& bucket, bool downward) {
  const int n = P.n;
  P.C.assign(n, std::vector<int>()); P.psi.assign(n, std::vector<double>()); P.beta.assign(n, std::vector<double>());
  P.mu.assign(n, std::vector<double>()); P.arg.assign(n, std::vector<char>()); P.parent.assign(n, -1);
  P.total = 0.0;
  for (int v = 0; v < n; ++v) {
    std::vector<int> C;
    for (size_t f = 0; f < bucket[v].size(); ++f) C.insert(C.end(), bucket[v][f].scope.begin(), bucket[v][f].scope.end());
    C.push_back(v);
    std::sort(C.begin(), C.end()); C.erase(std::unique(C.begin(), C.end()), C.end());
    const int r = (int)C.size();
    const int size = 1 << r;
    std::vector<double> psi(size, 0.0);
    for (size_t f = 0; f < bucket[v].size(); ++f) {
      const std::vector<int> pos = positions(bucket[v][f].scope, C);
      const std::vector<double>& val = bucket[v][f].val;
      for (int m = 0; m < size; ++m) psi[m] += val[sub_index(m, pos)];
    }
    const int half = size >> 1;                      // v is C[0], so it is bit 0
    std::vector<double> mu(half); std::vector<char> arg(P.use_max ? half : 0);
    for (int mN = 0; mN < half; ++mN) {
      const double a0 = psi[mN << 1], a1 = psi[(mN << 1) | 1];
      if (P.use_max) {
        mu[mN] = a1 > a0 ? a1 : a0;
        if (P.pref.empty()) arg[mN] = a1 > a0 ? 1 : 0;                               // a tie keeps the attribute off
        else arg[mN] = a1 > a0 + TIE ? 1 : (a0 > a1 + TIE ? 0 : P.pref[v]);          // a tie takes the preferred value
      }
      else mu[mN] = lse2(a0, a1);
    }
    if (r == 1) P.total += mu[0];
    else {
      Factor msg; msg.scope.assign(C.begin() + 1, C.end()); msg.val = mu;
      P.parent[v] = C[1];
      bucket[C[1]].push_back(msg);
    }
    P.C[v].swap(C); P.psi[v].swap(psi); P.mu[v].swap(mu); P.arg[v].swap(arg);
  }
  if (!downward) return;
  for (int v = n - 1; v >= 0; --v) {
    const std::vector<int>& C = P.C[v];
    const int size = 1 << (int)C.size(), half = size >> 1;
    std::vector<double> delta(half, 0.0);
    if (P.parent[v] >= 0) {
      const int p = P.parent[v];
      const std::vector<int> Nb(C.begin() + 1, C.end());
      const std::vector<int> pos = positions(Nb, P.C[p]);
      const std::vector<double>& bp = P.beta[p];
      std::vector<char> seen(half, 0);
      for (int m = 0; m < (int)bp.size(); ++m) {
        const int idx = sub_index(m, pos);
        if (!seen[idx]) { delta[idx] = bp[m]; seen[idx] = 1; }
        else delta[idx] = P.use_max ? (bp[m] > delta[idx] ? bp[m] : delta[idx]) : lse2(delta[idx], bp[m]);
      }
      for (int mN = 0; mN < half; ++mN) delta[mN] -= P.mu[v][mN];
    }
    std::vector<double> beta(size);
    for (int m = 0; m < size; ++m) beta[m] = P.psi[v][m] + delta[m >> 1];
    P.beta[v].swap(beta);
  }
}

struct Model {
  int N, J, K;
  std::vector<std::vector<int> > S;            // attributes of each item
  std::vector<double> w1, w0, c1, c0;          // weight of the ideal response and constant, by response
  std::vector<int> rank;                       // place of each attribute in the order of elimination
  bool has_h;
  std::vector<std::vector<int> > anc, des;     // all prerequisites of an attribute, all attributes that depend on it
  std::vector<char> ancM;                      // ancM[a * K + c] = 1 when a is a prerequisite (direct or not) of c
  bool use_prefer;
  std::vector<double> tie_prob;                // probability that an attribute takes the value 1 at a tie
};

struct Out {
  int *alpha, *exact, *width, *parts, *parts_search;
  double *margin, *prob, *loglik, *logpost, *entries;
};

static inline unsigned mix_seed(unsigned seed, unsigned i) {
  unsigned h = seed ^ (i * 0x9E3779B9u + 0x7F4A7C15u);
  h ^= h >> 16; h *= 0x85EBCA6Bu; h ^= h >> 13; h *= 0xC2B2AE35u; h ^= h >> 16;
  return h;
}

// method: 0 = by the width of each part, 1 = elimination everywhere, 2 = search everywhere.
// Returns 1 when method = 1 and a part exceeds max_width or max_entries, 0 otherwise.
static int classify_one(const Model& M, int i, const int* Y, const int* start, int method, int max_width,
                        double max_entries, int n_starts, unsigned seed, bool downward, bool do_sum, bool item_move, Out& O) {
  const int J = M.J, K = M.K;
  const size_t N = (size_t)M.N;
  std::vector<char> prefer(K, 0);                         // value of each attribute at a tie, for this respondent
  if (M.use_prefer) {
    std::mt19937 tie_rng(mix_seed(seed ^ 0x5BD1E995u, (unsigned)i));
    for (int k = 0; k < K; ++k) {
      const double p = M.tie_prob[k];
      if (p >= 1.0) prefer[k] = 1;
      else if (p > 0.0) prefer[k] = (tie_rng() + 0.5) / 4294967296.0 < p;
    }
  }

  // ---- answered items and assessed attributes
  std::vector<char> assessed(K, 0), ypos;
  std::vector<int> items; std::vector<double> W;
  double cst = 0.0;
  for (int j = 0; j < J; ++j) {
    const int y = Y[i + N * j];
    if (y == NA_INTEGER) continue;
    cst += y == 1 ? M.c1[j] : M.c0[j];
    const double w = y == 1 ? M.w1[j] : M.w0[j];
    if (M.S[j].empty()) { cst += w; continue; }
    items.push_back(j); W.push_back(w); ypos.push_back(y == 1);
    for (size_t a = 0; a < M.S[j].size(); ++a) assessed[M.S[j][a]] = 1;
  }
  std::vector<std::pair<int, int> > by_rank;
  for (int k = 0; k < K; ++k) if (assessed[k]) by_rank.push_back(std::make_pair(M.rank[k], k));
  std::sort(by_rank.begin(), by_rank.end());
  const int n = (int)by_rank.size(), nt = (int)items.size();
  O.parts[i] = 0; O.parts_search[i] = 0;
  if (n == 0) { O.loglik[i] = cst; return 0; }
  std::vector<int> attr_of(n), local(K, -1);
  for (int v = 0; v < n; ++v) { attr_of[v] = by_rank[v].second; local[by_rank[v].second] = v; }

  std::vector<std::vector<int> > scope(nt), items_of(n);
  for (int t = 0; t < nt; ++t) {
    const std::vector<int>& Sj = M.S[items[t]];
    for (size_t a = 0; a < Sj.size(); ++a) scope[t].push_back(local[Sj[a]]);
    std::sort(scope[t].begin(), scope[t].end());
    for (size_t a = 0; a < scope[t].size(); ++a) items_of[scope[t][a]].push_back(t);
  }

  // ---- hierarchy among the assessed attributes
  std::vector<std::vector<int> > ancL(n), desL(n);
  std::vector<std::pair<int, int> > hp;                   // (prerequisite, attribute), nearest assessed ones only
  if (M.has_h) {
    for (int v = 0; v < n; ++v) {
      const int k = attr_of[v];
      for (size_t q = 0; q < M.anc[k].size(); ++q) if (assessed[M.anc[k][q]]) ancL[v].push_back(local[M.anc[k][q]]);
      for (size_t q = 0; q < M.des[k].size(); ++q) if (assessed[M.des[k][q]]) desL[v].push_back(local[M.des[k][q]]);
    }
    for (int v = 0; v < n; ++v) for (size_t q = 0; q < ancL[v].size(); ++q) {
      const int p = ancL[v][q]; bool implied = false;     // implied when another assessed prerequisite lies between
      for (size_t r = 0; r < ancL[v].size() && !implied; ++r) {
        const int b = ancL[v][r];
        if (b != p && M.ancM[(size_t)attr_of[p] * K + attr_of[b]]) implied = true;
      }
      if (!implied) hp.push_back(std::make_pair(p, v));
    }
  }

  // ---- connected parts
  std::vector<int> uf(n);
  for (int v = 0; v < n; ++v) uf[v] = v;
  auto find = [&uf](int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; };
  for (int t = 0; t < nt; ++t) for (size_t b = 1; b < scope[t].size(); ++b) uf[find(scope[t][b])] = find(scope[t][0]);
  for (size_t h = 0; h < hp.size(); ++h) uf[find(hp[h].first)] = find(hp[h].second);
  std::vector<int> comp_of(n), root_id(n, -1); int nc = 0;
  for (int v = 0; v < n; ++v) { const int r = find(v); if (root_id[r] < 0) root_id[r] = nc++; comp_of[v] = root_id[r]; }
  O.parts[i] = nc;

  // ---- width of the order on each part
  std::vector<int> cwidth(nc, 0); std::vector<char> cexact(nc, 0); std::vector<double> centries(nc, 0.0);
  if (method != 2) {
    std::vector<std::vector<std::vector<int> > > sb(n);
    for (int t = 0; t < nt; ++t) sb[scope[t][0]].push_back(scope[t]);
    for (size_t h = 0; h < hp.size(); ++h) {
      std::vector<int> sc(2); sc[0] = std::min(hp[h].first, hp[h].second); sc[1] = std::max(hp[h].first, hp[h].second);
      sb[sc[0]].push_back(sc);
    }
    for (int v = 0; v < n; ++v) {
      std::vector<int> C;
      for (size_t f = 0; f < sb[v].size(); ++f) C.insert(C.end(), sb[v][f].begin(), sb[v][f].end());
      C.push_back(v);
      std::sort(C.begin(), C.end()); C.erase(std::unique(C.begin(), C.end()), C.end());
      const int r = (int)C.size();
      if (r - 1 > cwidth[comp_of[v]]) cwidth[comp_of[v]] = r - 1;
      centries[comp_of[v]] += std::ldexp(1.0, r);
      if (r > 1) sb[C[1]].push_back(std::vector<int>(C.begin() + 1, C.end()));
      std::vector<std::vector<int> >().swap(sb[v]);
    }
    int wmax = 0; double etot = 0.0;
    for (int c = 0; c < nc; ++c) {
      if (cwidth[c] > wmax) wmax = cwidth[c];
      if (cwidth[c] <= max_width && centries[c] <= max_entries) { cexact[c] = 1; etot += centries[c]; }
      else if (method == 1) return 1;
    }
    O.width[i] = wmax; O.entries[i] = etot;
  }

  std::vector<int> a(n, 0);
  double value = 0.0;                                     // sum of the weights of the ideal responses equal to 1

  // ---- attribute elimination on the parts that are narrow enough
  std::vector<int> sub(n, -1); int m = 0;
  for (int v = 0; v < n; ++v) if (cexact[comp_of[v]]) sub[v] = m++;
  if (m > 0) {
    std::vector<Factor> F;
    for (int t = 0; t < nt; ++t) if (cexact[comp_of[scope[t][0]]]) {
      Factor f;
      for (size_t b = 0; b < scope[t].size(); ++b) f.scope.push_back(sub[scope[t][b]]);
      f.val.assign((size_t)1 << f.scope.size(), 0.0); f.val.back() = W[t];
      F.push_back(f);
    }
    for (size_t h = 0; h < hp.size(); ++h) if (cexact[comp_of[hp[h].first]]) {
      const int p = sub[hp[h].first], c = sub[hp[h].second];
      Factor f; f.scope.resize(2); f.scope[0] = std::min(p, c); f.scope[1] = std::max(p, c);
      f.val.assign(4, 0.0); f.val[p < c ? 2 : 1] = FORBID;                         // attribute on, prerequisite off
      F.push_back(f);
    }
    auto value_of = [&F](const std::vector<int>& as) {    // sum of the factors at an assignment of the sub-problem
      double x = 0.0;
      for (size_t f = 0; f < F.size(); ++f) {
        int idx = 0;
        for (size_t b = 0; b < F[f].scope.size(); ++b) idx |= as[F[f].scope[b]] << b;
        x += F[f].val[idx];
      }
      return x;
    };
    Pass P; P.n = m; P.use_max = true;
    if (M.use_prefer) { P.pref.assign(m, 0); for (int v = 0; v < n; ++v) if (sub[v] >= 0) P.pref[sub[v]] = prefer[attr_of[v]]; }
    {
      std::vector<std::vector<Factor> > bucket(m);
      for (size_t f = 0; f < F.size(); ++f) bucket[F[f].scope[0]].push_back(F[f]);
      run_pass(P, bucket, downward);
    }
    std::vector<int> as(m, 0);
    bool keep = false; double v_start = 0.0;
    if (start) {                                          // a given profile is replaced only when the new one gains
      for (int v = 0; v < n; ++v) if (sub[v] >= 0) { const int x = start[i + N * attr_of[v]]; as[sub[v]] = x == 1 ? 1 : 0; }
      v_start = value_of(as);
      keep = !M.use_prefer && v_start >= P.total - TOL;   // with `prefer` the stored best values are always read
    }
    if (!keep) {
      for (int v = m - 1; v >= 0; --v) {                  // read the stored best values in reverse order
        int mN = 0;
        for (size_t b = 1; b < P.C[v].size(); ++b) mN |= as[P.C[v][b]] << (b - 1);
        as[v] = P.arg[v][mN];
      }
    }
    value += keep ? v_start : P.total;
    for (int v = 0; v < n; ++v) if (sub[v] >= 0) a[v] = as[sub[v]];
    if (downward) for (int v = 0; v < n; ++v) if (sub[v] >= 0) {
      const std::vector<double>& be = P.beta[sub[v]];
      double b1 = R_NegInf, b0 = R_NegInf;
      for (size_t q = 0; q < be.size(); ++q) { if (q & 1) { if (be[q] > b1) b1 = be[q]; } else if (be[q] > b0) b0 = be[q]; }
      O.margin[i + N * attr_of[v]] = b1 - b0;
    }
    if (do_sum) {
      Pass Sm; Sm.n = m; Sm.use_max = false;
      std::vector<std::vector<Factor> > bucket(m);
      for (size_t f = 0; f < F.size(); ++f) bucket[F[f].scope[0]].push_back(F[f]);
      run_pass(Sm, bucket, true);
      for (int v = 0; v < n; ++v) if (sub[v] >= 0) {
        const std::vector<double>& be = Sm.beta[sub[v]];
        double mx = be[0];
        for (size_t q = 1; q < be.size(); ++q) if (be[q] > mx) mx = be[q];
        double sum = 0.0, on = 0.0;
        for (size_t q = 0; q < be.size(); ++q) { const double e = std::exp(be[q] - mx); sum += e; if (q & 1) on += e; }
        O.prob[i + N * attr_of[v]] = on / sum;
      }
      O.logpost[i] = value_of(as) - Sm.total;
    }
  }

  // ---- structured local search on the other parts
  if (m < n) {
    std::vector<int> by_attr;                             // variables in the order of the attributes
    for (int k = 0; k < K; ++k) if (assessed[k]) by_attr.push_back(local[k]);
    const int ns = start ? 1 : std::max(n_starts, 1);
    std::vector<std::vector<char> > st(ns, std::vector<char>(n, 0));
    if (start) {
      for (int v = 0; v < n; ++v) st[0][v] = start[i + N * attr_of[v]] == 1;
    } else {
      for (int v = 0; v < n; ++v) {                       // mastered when more than half of its items are correct
        int num = 0;
        for (size_t q = 0; q < items_of[v].size(); ++q) num += ypos[items_of[v][q]];
        st[0][v] = 2 * num > (int)items_of[v].size();
      }
      std::mt19937 rng(mix_seed(seed, (unsigned)i));
      for (int r = 1; r < ns; ++r) for (size_t q = 0; q < by_attr.size(); ++q) st[r][by_attr[q]] = (rng() >> 16) & 1u;
      if (M.has_h) for (int r = 0; r < ns; ++r) {         // an attribute needs all its prerequisites
        const std::vector<char> raw = st[r];
        for (int v = 0; v < n; ++v) if (raw[v]) for (size_t q = 0; q < ancL[v].size(); ++q) if (!raw[ancL[v][q]]) { st[r][v] = 0; break; }
      }
    }
    std::vector<std::vector<int> > cvars(nc), citems(nc);
    for (size_t q = 0; q < by_attr.size(); ++q) if (!cexact[comp_of[by_attr[q]]]) cvars[comp_of[by_attr[q]]].push_back(by_attr[q]);
    for (int t = 0; t < nt; ++t) if (!cexact[comp_of[scope[t][0]]]) citems[comp_of[scope[t][0]]].push_back(t);

    std::vector<int> cnt(nt, 0), nflip(nt, 0), touched, T;
    std::vector<char> inT(n, 0);
    auto delta = [&](int dir) {                           // gain of switching the attributes in T on (+1) or off (-1)
      touched.clear();
      for (size_t q = 0; q < T.size(); ++q) for (size_t u = 0; u < items_of[T[q]].size(); ++u) {
        const int t = items_of[T[q]][u];
        if (nflip[t]++ == 0) touched.push_back(t);
      }
      double d = 0.0;
      for (size_t q = 0; q < touched.size(); ++q) {
        const int t = touched[q], full = (int)scope[t].size();
        const bool e0 = cnt[t] == full, e1 = cnt[t] + dir * nflip[t] == full;
        if (e1 != e0) d += e1 ? W[t] : -W[t];
        nflip[t] = 0;
      }
      return d;
    };
    auto apply = [&](int dir) {
      for (size_t q = 0; q < T.size(); ++q) {
        a[T[q]] = dir > 0 ? 1 : 0;
        for (size_t u = 0; u < items_of[T[q]].size(); ++u) cnt[items_of[T[q]][u]] += dir;
      }
    };
    auto single = [&](int v) {                            // the attribute with what the hierarchy forces along
      T.clear(); T.push_back(v);
      if (a[v]) { for (size_t q = 0; q < desL[v].size(); ++q) if (a[desL[v][q]]) T.push_back(desL[v][q]); return -1; }
      for (size_t q = 0; q < ancL[v].size(); ++q) if (!a[ancL[v][q]]) T.push_back(ancL[v][q]);
      return 1;
    };
    auto item_set = [&](int t) {                          // the missing attributes of an item, with their prerequisites
      T.clear();
      for (size_t b = 0; b < scope[t].size(); ++b) {
        const int v = scope[t][b];
        if (!a[v] && !inT[v]) { inT[v] = 1; T.push_back(v); }
        if (!a[v]) for (size_t q = 0; q < ancL[v].size(); ++q) { const int p = ancL[v][q]; if (!a[p] && !inT[p]) { inT[p] = 1; T.push_back(p); } }
      }
      for (size_t q = 0; q < T.size(); ++q) inT[T[q]] = 0;
    };

    for (int c = 0; c < nc; ++c) if (!cexact[c]) {
      const std::vector<int>& cv = cvars[c]; const std::vector<int>& ct = citems[c];
      double best = R_NegInf; std::vector<char> best_a(cv.size(), 0);
      for (int r = 0; r < ns; ++r) {
        for (size_t q = 0; q < cv.size(); ++q) a[cv[q]] = st[r][cv[q]];
        for (size_t q = 0; q < ct.size(); ++q) { int x = 0; for (size_t b = 0; b < scope[ct[q]].size(); ++b) x += a[scope[ct[q]][b]]; cnt[ct[q]] = x; }
        for (;;) {
          bool any = true;
          while (any) {
            any = false;
            for (size_t q = 0; q < cv.size(); ++q) {
              const int dir = single(cv[q]);
              if (delta(dir) > TOL) { apply(dir); any = true; }
            }
          }
          if (!item_move) break;
          double gain = TOL; int bt = -1;
          for (size_t q = 0; q < ct.size(); ++q) if (cnt[ct[q]] < (int)scope[ct[q]].size()) {
            item_set(ct[q]);
            const double d = delta(1);
            if (d > gain) { gain = d; bt = ct[q]; }
          }
          if (bt < 0) break;
          item_set(bt); apply(1);
        }
        double obj = 0.0;
        for (size_t q = 0; q < ct.size(); ++q) if (cnt[ct[q]] == (int)scope[ct[q]].size()) obj += W[ct[q]];
        if (obj > best + TOL) { best = obj; for (size_t q = 0; q < cv.size(); ++q) best_a[q] = a[cv[q]]; }
      }
      for (size_t q = 0; q < cv.size(); ++q) a[cv[q]] = best_a[q];
      value += best;
      if (downward || M.use_prefer)
        for (size_t q = 0; q < ct.size(); ++q) { int x = 0; for (size_t b = 0; b < scope[ct[q]].size(); ++b) x += a[scope[ct[q]][b]]; cnt[ct[q]] = x; }
      if (M.use_prefer) {                                 // a change to the preferred value that costs nothing
        for (size_t q = 0; q < cv.size(); ++q) {
          const int v = cv[q];
          if (a[v] == (int)prefer[attr_of[v]]) continue;
          const int dir = single(v);
          if (T.size() == 1 && std::fabs(delta(dir)) <= TIE) apply(dir);
        }
      }
      if (downward) {                                     // loss when the attribute alone is changed
        for (size_t q = 0; q < cv.size(); ++q) {
          const int v = cv[q], dir = single(v);
          const double d = delta(dir);
          O.margin[i + N * attr_of[v]] = a[v] ? -d : d;
        }
      }
      O.parts_search[i] += 1;
    }
  }

  for (int v = 0; v < n; ++v) {
    O.alpha[i + N * attr_of[v]] = a[v];
    O.exact[i + N * attr_of[v]] = sub[v] >= 0 ? 1 : 0;
  }
  O.loglik[i] = cst + value;
  return 0;
}

// Y: N x J responses (0, 1, NA); Q: J x K; g, s: length J; H: pairs (prerequisite, attribute), 1-based;
// rank: place of each attribute in the order of elimination (0-based); start: N x K profiles or a matrix with no rows.
// item_move: false switches the item move of the search off (used only to measure what the move contributes).
// tie_prob: length K, the probability that an attribute takes the value 1 at a tie, or length 0 (a tie keeps the
// attribute off).
// [[Rcpp::export]]
List classify_cpp(IntegerMatrix Y, IntegerMatrix Q, NumericVector g, NumericVector s, IntegerMatrix H,
                  IntegerVector rank, IntegerMatrix start, int method, int max_width, double max_entries,
                  int n_starts, int seed,
                  bool downward, bool do_sum, bool item_move, int n_threads, NumericVector tie_prob) {
  Model M; M.N = Y.nrow(); M.J = Y.ncol(); M.K = Q.ncol();
  const int N = M.N, J = M.J, K = M.K;
  if (Q.nrow() != J || g.size() != J || s.size() != J || rank.size() != K) stop("dimensions do not agree");
  if (max_width < 0 || max_width > 25) stop("max_width must lie between 0 and 25");
  M.S.assign(J, std::vector<int>());
  for (int j = 0; j < J; ++j) for (int k = 0; k < K; ++k) if (Q(j, k) == 1) M.S[j].push_back(k);
  M.w1.resize(J); M.w0.resize(J); M.c1.resize(J); M.c0.resize(J);
  for (int j = 0; j < J; ++j) {
    if (!(g[j] > 0 && s[j] > 0 && g[j] < 1 - s[j])) stop("need 0 < g < 1 - s < 1 for every item");
    M.w1[j] = std::log((1 - s[j]) / g[j]); M.w0[j] = std::log(s[j] / (1 - g[j]));
    M.c1[j] = std::log(g[j]);              M.c0[j] = std::log(1 - g[j]);
  }
  M.rank.assign(rank.begin(), rank.end());
  if (tie_prob.size() != 0 && tie_prob.size() != K) stop("tie_prob must have one value for every attribute");
  M.use_prefer = tie_prob.size() == K && K > 0;
  M.tie_prob.assign(K, 0.0);
  if (M.use_prefer) for (int k = 0; k < K; ++k) {
    if (!(tie_prob[k] >= 0 && tie_prob[k] <= 1)) stop("tie_prob must lie between 0 and 1");
    M.tie_prob[k] = tie_prob[k];
  }
  M.has_h = H.nrow() > 0;
  M.anc.assign(K, std::vector<int>()); M.des.assign(K, std::vector<int>()); M.ancM.assign(M.has_h ? (size_t)K * K : 0, 0);
  if (M.has_h) {
    if (H.ncol() != 2) stop("the hierarchy must have two columns");
    std::vector<std::vector<int> > par(K);
    for (int h = 0; h < H.nrow(); ++h) {
      const int p = H(h, 0) - 1, c = H(h, 1) - 1;
      if (p < 0 || p >= K || c < 0 || c >= K || p == c) stop("the hierarchy names an attribute that does not exist");
      par[c].push_back(p);
    }
    for (int k = 0; k < K; ++k) {                         // all prerequisites of k, direct or not
      std::vector<char> seen(K, 0); std::vector<int> stack(par[k]);
      while (!stack.empty()) {
        const int p = stack.back(); stack.pop_back();
        if (seen[p]) continue;
        seen[p] = 1;
        for (size_t q = 0; q < par[p].size(); ++q) stack.push_back(par[p][q]);
      }
      if (seen[k]) stop("the hierarchy contains a cycle");
      for (int p = 0; p < K; ++p) if (seen[p]) { M.anc[k].push_back(p); M.des[p].push_back(k); M.ancM[(size_t)p * K + k] = 1; }
    }
  }
  const bool has_start = start.nrow() == N && start.ncol() == K && N > 0;

  IntegerMatrix alpha(N, K); LogicalMatrix exact(N, K); NumericMatrix margin(N, K), prob(N, K);
  std::fill(alpha.begin(), alpha.end(), NA_INTEGER); std::fill(exact.begin(), exact.end(), NA_LOGICAL);
  std::fill(margin.begin(), margin.end(), NA_REAL); std::fill(prob.begin(), prob.end(), NA_REAL);
  NumericVector loglik(N, NA_REAL), logpost(N, NA_REAL), entries(N, NA_REAL);
  IntegerVector width(N, NA_INTEGER), parts(N), parts_search(N);
  Out O;
  O.alpha = INTEGER(alpha); O.exact = LOGICAL(exact); O.width = INTEGER(width); O.parts = INTEGER(parts);
  O.parts_search = INTEGER(parts_search); O.margin = REAL(margin); O.prob = REAL(prob);
  O.loglik = REAL(loglik); O.logpost = REAL(logpost); O.entries = REAL(entries);
  const int* Yp = INTEGER(Y);
  const int* Sp = has_start ? INTEGER(start) : (const int*)0;
  if (n_threads < 1) n_threads = 1;

  int status = 0;
  const int chunk = 2048;
  for (int lo = 0; lo < N; lo += chunk) {
    const int hi = std::min(N, lo + chunk);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 8) num_threads(n_threads)
    #endif
    for (int i = lo; i < hi; ++i) {
      const int st = classify_one(M, i, Yp, Sp, method, max_width, max_entries, n_starts, (unsigned)seed, downward, do_sum, item_move, O);
      if (st != 0) {
        #ifdef _OPENMP
        #pragma omp atomic write
        #endif
        status = st;
      }
    }
    if (status != 0) break;
    checkUserInterrupt();
  }
  return List::create(_["alpha"] = alpha, _["loglik"] = loglik, _["margin"] = margin, _["prob"] = prob,
                      _["logpost"] = logpost, _["exact"] = exact, _["width"] = width, _["entries"] = entries, _["parts"] = parts,
                      _["parts_search"] = parts_search, _["status"] = status);
}
