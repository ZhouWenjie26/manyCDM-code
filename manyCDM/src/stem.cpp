// Stochastic EM (StEM) of Ma, Wang and Xu (2026) for the DINA and R-DINA models.
//
// Adapted from stEM() of the R package HighDimenCDM 0.1.0 (Mei, Ma, Wang and Xu; GPL-3) as in our
// re-implementation stem_ma2026 (src/stem_core.cpp). The DINA computation is that of stem_ma2026 with the package
// rules (mstep = "package", prior = "package"); the R-DINA M-step is new.
//
// One iteration = M-step (item parameters from the current profiles) followed by an S-step (one systematic
// sequential Gibbs sweep over the attributes k = 1..K; each alpha_ik is drawn from
// P(alpha_ik | Y_i, alpha_i,-k), proportional to P(Y_i | alpha_i) P(alpha_ik | alpha_i,-k)).
// Missing responses (NA) are skipped in both steps. The conditional prior P(alpha_k | alpha_-k) is found by hashing
// the profiles with attribute k removed.
//
// Latent group of respondent i on item j: bit m is set when the m-th required attribute is mastered, so the
// masters of the item are in group 2^Kj - 1. P holds the success probability of every group of every item.
#include <Rcpp.h>
#include <unordered_map>
#include <string>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

namespace {

struct StemCount { int n = 0; int n1 = 0; };

// key of a profile with attribute k removed (bit cleared), from its packed words
inline std::string stem_key_without(const std::vector<uint64_t>& codes, int i, int W, int k) {
  std::string key(reinterpret_cast<const char*>(&codes[(size_t)i * W]), (size_t)W * sizeof(uint64_t));
  uint64_t* w = reinterpret_cast<uint64_t*>(&key[0]);
  w[k / 64] &= ~(uint64_t(1) << (k % 64));
  return key;
}

}  // namespace

// Runs n_iter StEM iterations. alpha, G and P are updated in place.
// model: 1 = DINA, 2 = R-DINA.
// Returns ip (item parameters of every iteration: g_j and 1 - s_j for every item under DINA, phi under R-DINA)
// and alpha_sum (sum of the drawn profiles over the iterations).
// [[Rcpp::export]]
List stem_iterate_cpp(IntegerMatrix Y,        // N x J, 0/1 or NA
                      IntegerMatrix alpha,    // N x K, 0/1 (updated in place)
                      IntegerMatrix G,        // N x J latent group (updated in place)
                      List req,               // J list of 0-based required attributes
                      IntegerVector offset,   // J offsets into P
                      IntegerVector Kj,       // J numbers of required attributes
                      int model,
                      NumericVector P,        // group success probabilities (updated in place)
                      int n_iter) {
  const int N = Y.nrow(), J = Y.ncol(), K = alpha.ncol();
  const int W = (K + 63) / 64;
  const double lo = 1e-4, hi = 1 - 1e-4;
  const double phi_max = 0.5 - 1e-3;          // largest R-DINA error rate, as in fit_cdm
  // attribute -> (item, bit) lists
  std::vector<std::vector<int> > item_of(K), bit_of(K);
  for (int j = 0; j < J; ++j) {
    IntegerVector r = req[j];
    for (int m = 0; m < (int)r.size(); ++m) { item_of[r[m]].push_back(j); bit_of[r[m]].push_back(m); }
  }
  // packed profiles
  std::vector<uint64_t> codes((size_t)N * W, 0);
  for (int i = 0; i < N; ++i) for (int k = 0; k < K; ++k) if (alpha(i, k)) codes[(size_t)i * W + k / 64] |= (uint64_t(1) << (k % 64));
  // mean response of every item (package rules for items that nobody or everybody masters)
  std::vector<double> pbar(J, 0.5);
  for (int j = 0; j < J; ++j) {
    double s = 0; int n = 0;
    for (int i = 0; i < N; ++i) if (Y(i, j) != NA_INTEGER) { s += Y(i, j); ++n; }
    if (n > 0) pbar[j] = s / n;
  }
  const int npar = (model == 1) ? 2 * J : 1;
  NumericMatrix ip(npar, n_iter);
  NumericMatrix alpha_sum(N, K);
  std::vector<double> logP(P.size()), log1mP(P.size());
  std::vector<double> n0(J), r0(J), n1(J), r1(J);

  for (int b = 0; b < n_iter; ++b) {
    // ---------------- M-step: answered responses of non-masters (n0, correct r0) and masters (n1, correct r1)
    for (int j = 0; j < J; ++j) {
      const int top = (1 << Kj[j]) - 1;
      double a0 = 0, c0 = 0, a1 = 0, c1 = 0;
      for (int i = 0; i < N; ++i) {
        const int y = Y(i, j);
        if (y == NA_INTEGER) continue;
        if (G(i, j) == top) { a1 += 1; c1 += y; } else { a0 += 1; c0 += y; }
      }
      n0[j] = a0; r0[j] = c0; n1[j] = a1; r1[j] = c1;
    }
    if (model == 1) {
      // DINA: z0 = g_j, z1 = 1 - s_j, with the rules of HighDimenCDM 0.1.0
      int col = 0;
      for (int j = 0; j < J; ++j) {
        const int L = 1 << Kj[j], off = offset[j];
        double z0, z1;
        if (n1[j] == 0) {                        // nobody masters the item
          z0 = std::max(pbar[j], .3); z1 = std::min(pbar[j] + .4, .8);
        } else if (n0[j] == 0) {                 // everybody masters the item
          z0 = std::max(pbar[j] - .4, .1); z1 = std::max(pbar[j], .6);
        } else {
          z0 = std::min(std::max(r0[j] / n0[j], lo), hi);
          z1 = std::min(std::max(r1[j] / n1[j], lo), hi);
          if (z0 > z1) { z0 = .4; z1 = .6; }     // monotonicity fix
        }
        for (int l = 0; l < L - 1; ++l) P[off + l] = z0;
        P[off + L - 1] = z1;
        ip(col++, b) = z0; ip(col++, b) = z1;
      }
    } else {
      // R-DINA: phi = mismatches / answered responses, pooled over all items; kept in [1e-4, 0.5 - 1e-3]
      double mism = 0, tot = 0;
      for (int j = 0; j < J; ++j) { mism += r0[j] + (n1[j] - r1[j]); tot += n0[j] + n1[j]; }
      double phi = (tot > 0) ? mism / tot : phi_max;
      phi = std::min(std::max(phi, lo), phi_max);
      for (int j = 0; j < J; ++j) {
        const int L = 1 << Kj[j], off = offset[j];
        for (int l = 0; l < L - 1; ++l) P[off + l] = phi;
        P[off + L - 1] = 1 - phi;
      }
      ip(0, b) = phi;
    }
    for (int g = 0; g < P.size(); ++g) { logP[g] = std::log(P[g]); log1mP[g] = std::log1p(-P[g]); }

    // ---------------- S-step: one sequential Gibbs sweep
    for (int k = 0; k < K; ++k) {
      // conditional prior from the current profiles (state at the start of the sweep over attribute k)
      std::unordered_map<std::string, StemCount> cnt;
      cnt.reserve((size_t)N * 2);
      std::vector<std::string> keys(N);
      for (int i = 0; i < N; ++i) {
        keys[i] = stem_key_without(codes, i, W, k);
        StemCount& c = cnt[keys[i]];
        c.n += 1; c.n1 += alpha(i, k);
      }
      const std::vector<int>& items = item_of[k];
      const std::vector<int>& bits = bit_of[k];
      for (int i = 0; i < N; ++i) {
        const StemCount& c = cnt[keys[i]];
        double prior1 = (double)c.n1 / c.n;      // includes respondent i, as in HighDimenCDM
        if (prior1 == 1) prior1 = .95; else if (prior1 == 0) prior1 = .05;
        double lp0 = std::log1p(-prior1), lp1 = std::log(prior1);
        for (size_t t = 0; t < items.size(); ++t) {
          const int j = items[t];
          const int y = Y(i, j);
          if (y == NA_INTEGER) continue;
          const int l = G(i, j), m = 1 << bits[t];
          const int g0 = offset[j] + (l & ~m), g1 = offset[j] + (l | m);
          if (y == 1) { lp0 += logP[g0]; lp1 += logP[g1]; } else { lp0 += log1mP[g0]; lp1 += log1mP[g1]; }
        }
        const double p = 1.0 / (1.0 + std::exp(lp0 - lp1));
        const int a_new = (p > R::unif_rand()) ? 1 : 0;
        if (a_new != alpha(i, k)) {
          alpha(i, k) = a_new;
          codes[(size_t)i * W + k / 64] ^= (uint64_t(1) << (k % 64));
          for (size_t t = 0; t < items.size(); ++t) G(i, items[t]) ^= (1 << bits[t]);
        }
      }
    }
    for (int i = 0; i < N; ++i) for (int k = 0; k < K; ++k) alpha_sum(i, k) += alpha(i, k);
  }
  return List::create(_["ip"] = ip, _["alpha_sum"] = alpha_sum);
}

// Latent group of every respondent-item cell for the given profiles.
// [[Rcpp::export]]
IntegerMatrix stem_groups_cpp(IntegerMatrix alpha, List req) {
  const int N = alpha.nrow(), J = req.size();
  IntegerMatrix G(N, J);
  for (int j = 0; j < J; ++j) {
    IntegerVector r = req[j];
    for (int i = 0; i < N; ++i) {
      int l = 0;
      for (int m = 0; m < (int)r.size(); ++m) if (alpha(i, r[m])) l |= (1 << m);
      G(i, j) = l;
    }
  }
  return G;
}
