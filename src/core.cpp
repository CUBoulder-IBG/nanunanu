// Core compiled routines for ETFD.PGS
#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

// Draw haplotypes (0/1 alleles) for n people at M loci.
// freq: M x npop matrix of allele frequencies; pop: 1-based population of each person.
// [[Rcpp::export]]
RawMatrix draw_haps_cpp(int n, NumericMatrix freq, IntegerVector pop) {
  int M = freq.nrow();
  RawMatrix out(n, M);
  Rbyte* o = RAW(out);
  for (int j = 0; j < M; ++j) {
    for (int i = 0; i < n; ++i) {
      double p = freq(j, pop[i] - 1);
      o[i + (size_t)j * n] = (unif_rand() < p) ? 1 : 0;
    }
  }
  return out;
}

// Haplotype score: H (n x M raw 0/1) times W (M x k).
// [[Rcpp::export]]
NumericMatrix score_haps_cpp(RawMatrix H, NumericMatrix W) {
  int n = H.nrow(), M = H.ncol(), k = W.ncol();
  if (W.nrow() != M) stop("score_haps_cpp: dimension mismatch");
  NumericMatrix out(n, k);
  const Rbyte* h = RAW(H);
  double* o = REAL(out);
  for (int j = 0; j < M; ++j) {
    const Rbyte* col = h + (size_t)j * n;
    for (int t = 0; t < k; ++t) {
      double w = W(j, t);
      if (w == 0.0) continue;
      double* ot = o + (size_t)t * n;
      for (int i = 0; i < n; ++i) if (col[i]) ot[i] += w;
    }
  }
  return out;
}

// Free-recombination meiosis: each child receives, independently at each
// locus, the allele on parental haplotype 1 or 2 with probability 1/2.
// parent: 1-based row of the transmitting parent in H1/H2.
// [[Rcpp::export]]
RawMatrix meiosis_free_cpp(RawMatrix H1, RawMatrix H2, IntegerVector parent) {
  int nc = parent.size(), M = H1.ncol(), np = H1.nrow();
  RawMatrix out(nc, M);
  Rbyte* o = RAW(out);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  for (int j = 0; j < M; ++j) {
    size_t off = (size_t)j * np;
    for (int i = 0; i < nc; ++i) {
      int p = parent[i] - 1;
      o[i + (size_t)j * nc] = (unif_rand() < 0.5) ? a[p + off] : b[p + off];
    }
  }
  return out;
}

// Dosage (0/1/2) as a numeric matrix for selected rows and columns.
// [[Rcpp::export]]
NumericMatrix dosage_cpp(RawMatrix H1, RawMatrix H2, IntegerVector rows, IntegerVector cols) {
  int n = rows.size(), m = cols.size(), np = H1.nrow();
  NumericMatrix out(n, m);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  for (int j = 0; j < m; ++j) {
    size_t off = (size_t)(cols[j] - 1) * np;
    for (int i = 0; i < n; ++i) {
      int r = rows[i] - 1;
      out(i, j) = (double)a[r + off] + (double)b[r + off];
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Assortative mating: partner-swap search.
//
// Zm, Zf: n x m standardized mating phenotypes of males and females.
// perm:   0-based female row paired with male i (initial pairing).
// Rt:     m x m target cross-mate correlation (rows male, columns female).
// relM, relF: n x 5 integer matrices (father, FF, FM, MF, MM IDs; 0 = unknown),
// optionally with a 6th column of tags: two people with the same non-zero tag
// may not pair (used to keep sampled families from marrying into each other).
// The objective is || sum_i zm_i zf_perm(i)' - n Rt ||_F^2. Random pairs of
// couples swap partners when this lowers the objective and creates no
// sibling or first-cousin pair. Related couples in the initial pairing are
// repaired first by swaps that ignore the objective.
// ---------------------------------------------------------------------------

static inline bool related_pair(const IntegerMatrix& relM, int i, const IntegerMatrix& relF, int f) {
  int fa = relM(i, 0), fb = relF(f, 0);
  if (fa != 0 && fa == fb) return true;
  int nc = relM.ncol();  // columns 1..4: grandparents; any further columns: shared tags
  for (int a = 1; a < nc; ++a) {
    int ga = relM(i, a);
    if (ga == 0) continue;
    for (int b = 1; b < nc; ++b) if (ga == relF(f, b)) return true;
  }
  return false;
}

// [[Rcpp::export]]
List am_swap_cpp(NumericMatrix Zm, NumericMatrix Zf, NumericMatrix Rt, IntegerVector perm0,
                 IntegerMatrix relM, IntegerMatrix relF, bool avoid_inbreeding,
                 double tol, double maxit_mult) {
  int n = Zm.nrow(), m = Zm.ncol();
  IntegerVector perm = clone(perm0);
  std::vector<double> D(m * m, 0.0);  // D = S - n * Rt, column-major (a + b*m)
  for (int a = 0; a < m; ++a)
    for (int b = 0; b < m; ++b) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += Zm(i, a) * Zf(perm[i], b);
      D[a + b * m] = s - n * Rt(a, b);
    }

  // 1. repair related couples
  int repaired = 0, unresolved = 0;
  if (avoid_inbreeding) {
    for (int i = 0; i < n; ++i) {
      if (!related_pair(relM, i, relF, perm[i])) continue;
      bool ok = false;
      for (int tries = 0; tries < 1000 && !ok; ++tries) {
        int j = (int)std::floor(unif_rand() * n);
        if (j == i) continue;
        int fi = perm[i], fj = perm[j];
        if (!related_pair(relM, i, relF, fj) && !related_pair(relM, j, relF, fi)) {
          for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
              D[a + b * m] += (Zm(i, a) - Zm(j, a)) * (Zf(fj, b) - Zf(fi, b));
          perm[i] = fj; perm[j] = fi; ok = true; ++repaired;
        }
      }
      if (!ok) ++unresolved;
    }
  }

  // 2. polish toward the target
  double obj = 0.0;
  for (int q = 0; q < m * m; ++q) obj += D[q] * D[q];
  double tol_abs = tol * n;
  long maxit = (long)(maxit_mult * n);
  long it = 0, accepted = 0;
  std::vector<double> dm(m), df(m);
  for (it = 0; it < maxit; ++it) {
    if (it % 2000 == 0) {
      double mx = 0.0;
      for (int q = 0; q < m * m; ++q) mx = std::max(mx, std::fabs(D[q]));
      if (mx <= tol_abs) break;
    }
    int i = (int)std::floor(unif_rand() * n);
    int j = (int)std::floor(unif_rand() * n);
    if (i == j) continue;
    int fi = perm[i], fj = perm[j];
    for (int a = 0; a < m; ++a) { dm[a] = Zm(i, a) - Zm(j, a); df[a] = Zf(fj, a) - Zf(fi, a); }
    double newobj = 0.0;
    for (int a = 0; a < m; ++a)
      for (int b = 0; b < m; ++b) { double v = D[a + b * m] + dm[a] * df[b]; newobj += v * v; }
    if (newobj >= obj) continue;
    if (avoid_inbreeding && (related_pair(relM, i, relF, fj) || related_pair(relM, j, relF, fi))) continue;
    for (int a = 0; a < m; ++a)
      for (int b = 0; b < m; ++b) D[a + b * m] += dm[a] * df[b];
    perm[i] = fj; perm[j] = fi; obj = newobj; ++accepted;
  }
  double mx = 0.0;
  for (int q = 0; q < m * m; ++q) mx = std::max(mx, std::fabs(D[q]));
  int still_related = 0;
  if (avoid_inbreeding) for (int i = 0; i < n; ++i) if (related_pair(relM, i, relF, perm[i])) ++still_related;
  return List::create(_["perm"] = perm, _["max_dev"] = mx / n, _["iterations"] = (double)it,
                      _["accepted"] = (double)accepted, _["repaired"] = repaired, _["unresolved"] = unresolved,
                      _["related_remaining"] = still_related);
}
