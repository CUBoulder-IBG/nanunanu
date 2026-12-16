// Core compiled routines for nanunanu
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <cstdint>
using namespace Rcpp;

// Haplotypes are stored bit-packed: an n x ceiling(M / 8) raw matrix in which
// bit b (0 = least significant) of column w holds the allele (0/1) at locus
// 8 w + b. Rows (people) can be subset and bound in R as usual; alleles are
// read and written only by the routines below.
static inline int nbytes(int M) { return (M + 7) / 8; }
static inline int get_bit(const Rbyte* h, size_t n, int i, int j) {
  return (h[i + (size_t)(j >> 3) * n] >> (j & 7)) & 1;
}

// Pack an unpacked n x M matrix of 0/1 alleles (used for old files and tests).
// [[Rcpp::export]]
RawMatrix pack_haps_cpp(RawMatrix H) {
  int n = H.nrow(), M = H.ncol();
  RawMatrix out(n, nbytes(M));
  const Rbyte* h = RAW(H);
  Rbyte* o = RAW(out);
  for (int j = 0; j < M; ++j) {
    Rbyte bit = (Rbyte)(1u << (j & 7));
    Rbyte* oc = o + (size_t)(j >> 3) * n;
    const Rbyte* hc = h + (size_t)j * n;
    for (int i = 0; i < n; ++i) if (hc[i]) oc[i] |= bit;
  }
  return out;
}

// Unpack to an n x M matrix of 0/1 alleles.
// [[Rcpp::export]]
RawMatrix unpack_haps_cpp(RawMatrix H, int M) {
  int n = H.nrow();
  if (H.ncol() != nbytes(M)) stop("unpack_haps_cpp: dimension mismatch");
  RawMatrix out(n, M);
  const Rbyte* h = RAW(H);
  Rbyte* o = RAW(out);
  for (int j = 0; j < M; ++j) for (int i = 0; i < n; ++i) o[i + (size_t)j * n] = (Rbyte)get_bit(h, n, i, j);
  return out;
}

// Draw haplotypes for n people at M loci.
// freq: M x npop matrix of allele frequencies; pop: 1-based population of each person.
// [[Rcpp::export]]
RawMatrix draw_haps_cpp(int n, NumericMatrix freq, IntegerVector pop) {
  int M = freq.nrow();
  RawMatrix out(n, nbytes(M));
  Rbyte* o = RAW(out);
  for (int j = 0; j < M; ++j) {
    Rbyte bit = (Rbyte)(1u << (j & 7));
    Rbyte* oc = o + (size_t)(j >> 3) * n;
    for (int i = 0; i < n; ++i) {
      double p = freq(j, pop[i] - 1);
      if (unif_rand() < p) oc[i] |= bit;
    }
  }
  return out;
}

// Haplotype score: alleles (n x M, packed) times W (M x k).
// [[Rcpp::export]]
NumericMatrix score_haps_cpp(RawMatrix H, NumericMatrix W) {
  int n = H.nrow(), M = W.nrow(), k = W.ncol();
  if (H.ncol() != nbytes(M)) stop("score_haps_cpp: dimension mismatch");
  NumericMatrix out(n, k);
  const Rbyte* h = RAW(H);
  double* o = REAL(out);
  for (int j = 0; j < M; ++j) {
    const Rbyte* col = h + (size_t)(j >> 3) * n;
    int sh = j & 7;
    for (int t = 0; t < k; ++t) {
      double w = W(j, t);
      if (w == 0.0) continue;
      double* ot = o + (size_t)t * n;
      for (int i = 0; i < n; ++i) if ((col[i] >> sh) & 1) ot[i] += w;
    }
  }
  return out;
}

// Dominance deviations: sum over loci of the orthogonal dominance code of the
// genotype (g = number of '1' alleles, p = base frequency of '1', q = 1 - p):
// g = 2: -2 q^2; g = 1: 2 p q; g = 0: -2 p^2 (mean 0 and uncorrelated with the
// additive code under Hardy-Weinberg equilibrium), times the effects W (M x k).
// [[Rcpp::export]]
NumericMatrix dom_score_cpp(RawMatrix H1, RawMatrix H2, NumericMatrix W, NumericVector p) {
  int n = H1.nrow(), M = W.nrow(), k = W.ncol();
  if (H1.ncol() != nbytes(M)) stop("dom_score_cpp: dimension mismatch");
  NumericMatrix out(n, k);
  const Rbyte* a = RAW(H1); const Rbyte* b = RAW(H2);
  double* o = REAL(out);
  for (int j = 0; j < M; ++j) {
    double pj = p[j], qj = 1.0 - pj;
    double code[3] = {-2.0 * pj * pj, 2.0 * pj * qj, -2.0 * qj * qj};
    for (int t = 0; t < k; ++t) {
      double w = W(j, t);
      if (w == 0.0) continue;
      double* ot = o + (size_t)t * n;
      for (int i = 0; i < n; ++i) ot[i] += w * code[get_bit(a, n, i, j) + get_bit(b, n, i, j)];
    }
  }
  return out;
}

// Additive-by-additive epistasis: sum over pairs (i, j) of loci of the
// product of their centred allele counts, (g_i - 2 p_i)(g_j - 2 p_j), times
// the effects W (P x k). pairs: P x 2, 1-based loci.
// [[Rcpp::export]]
NumericMatrix aa_score_cpp(RawMatrix H1, RawMatrix H2, IntegerMatrix pairs, NumericMatrix W, NumericVector p) {
  int n = H1.nrow(), P = pairs.nrow(), k = W.ncol();
  NumericMatrix out(n, k);
  const Rbyte* a = RAW(H1); const Rbyte* b = RAW(H2);
  double* o = REAL(out);
  for (int r = 0; r < P; ++r) {
    int l1 = pairs(r, 0) - 1, l2 = pairs(r, 1) - 1;
    double c1 = 2.0 * p[l1], c2 = 2.0 * p[l2];
    for (int i = 0; i < n; ++i) {
      double x = (get_bit(a, n, i, l1) + get_bit(b, n, i, l1) - c1) * (get_bit(a, n, i, l2) + get_bit(b, n, i, l2) - c2);
      if (x == 0.0) continue;
      for (int t = 0; t < k; ++t) o[i + (size_t)t * n] += W(r, t) * x;
    }
  }
  return out;
}

// Free-recombination meiosis: each child receives, independently at each
// locus, the allele on parental haplotype 1 or 2 with probability 1/2.
// parent: 1-based row of the transmitting parent in H1/H2. Works on whole
// bytes: a random 8-bit mask picks haplotype 1 or 2 at each of 8 loci.
// [[Rcpp::export]]
RawMatrix meiosis_free_cpp(RawMatrix H1, RawMatrix H2, IntegerVector parent) {
  int nc = parent.size(), B = H1.ncol(), np = H1.nrow();
  RawMatrix out(nc, B);
  Rbyte* o = RAW(out);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  for (int w = 0; w < B; ++w) {
    size_t off = (size_t)w * np;
    Rbyte* oc = o + (size_t)w * nc;
    for (int i = 0; i < nc; i += 4) {
      uint32_t r = (uint32_t)(unif_rand() * 4294967296.0);
      for (int q = 0; q < 4 && i + q < nc; ++q) {
        Rbyte mask = (Rbyte)(r >> (8 * q));
        int p = parent[i + q] - 1;
        oc[i + q] = (Rbyte)((a[p + off] & mask) | (b[p + off] & (Rbyte)~mask));
      }
    }
  }
  return out;
}

// Dosage (0/1/2) as a numeric matrix for selected rows and loci (1-based).
// [[Rcpp::export]]
NumericMatrix dosage_cpp(RawMatrix H1, RawMatrix H2, IntegerVector rows, IntegerVector cols) {
  int n = rows.size(), m = cols.size(), np = H1.nrow();
  NumericMatrix out(n, m);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  for (int j = 0; j < m; ++j) {
    int l = cols[j] - 1;
    for (int i = 0; i < n; ++i) {
      int r = rows[i] - 1;
      out(i, j) = (double)(get_bit(a, np, r, l) + get_bit(b, np, r, l));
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
