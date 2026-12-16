// Map-based meiosis and identity-by-descent (IBD) for the pedigree generations.
//
// Crossovers follow the Housworth-Stahl model of crossover interference with
// sex- and chromosome-specific parameters (see chrom_crossovers()), or the
// Haldane model (no interference) when no parameters are given; each gamete
// starts on a random parental haplotype. The random numbers
// of each gamete come from a generator keyed by (seed, child ID, parent sex),
// so the same crossovers can be regenerated later for IBD tracking without
// storing them: gametes_cpp()/meiosis_apply_cpp() (alleles at causal variants) and
// ibd_pairs_cpp() (founder segments and pihat) see identical crossovers.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <thread>
using namespace Rcpp;

// Run f(begin, end) over [0, n) split into nthreads blocks. f must not call
// the R API.
template <class F>
static void parallel_for(int n, int nthreads, F f) {
  if (nthreads <= 1 || n < 2 * nthreads) { f(0, n); return; }
  std::vector<std::thread> th;
  int per = (n + nthreads - 1) / nthreads;
  for (int t = 0; t < nthreads; ++t) {
    int b = t * per, e = std::min(n, b + per);
    if (b >= e) break;
    th.emplace_back(f, b, e);
  }
  for (auto& x : th) x.join();
}

static inline uint64_t splitmix64(uint64_t& x) {
  uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

struct KeyedRng {
  uint64_t s;
  KeyedRng(double seed, double id, int male) {
    uint64_t a = (uint64_t)(int64_t)seed, b = (uint64_t)(int64_t)id;
    s = a * 0xD1B54A32D192ED03ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(male + 1) * 0xC2B2AE3D27D4EB4FULL;
    splitmix64(s); splitmix64(s);
  }
  double unif() { return (double)(splitmix64(s) >> 11) * (1.0 / 9007199254740992.0); }
  int poisson(double lam) {
    double L = std::exp(-lam), p = 1.0; int k = 0;
    do { ++k; p *= unif(); } while (p > L);
    return k - 1;
  }
  double normal() {   // Box-Muller
    double u1 = unif(), u2 = unif();
    if (u1 < 1e-300) u1 = 1e-300;
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  }
  double gamma(double shape, double rate) {   // Marsaglia & Tsang (2000)
    if (shape < 1.0) { double u = unif(); return gamma(shape + 1.0, rate) * std::pow(u < 1e-300 ? 1e-300 : u, 1.0 / shape); }
    double d = shape - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
      double x = normal(), v = 1.0 + c * x;
      if (v <= 0) continue;
      v = v * v * v;
      double u = unif();
      if (u < 1.0 - 0.0331 * x * x * x * x) return d * v / rate;
      if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v / rate;
    }
  }
};

// Crossover model of one sex: chromosome lengths (cM) and, for crossover
// interference, the Housworth-Stahl gamma model's shape nu and escape
// proportion p per chromosome (empty: no interference, Haldane).
struct XoModel {
  std::vector<double> len, nu, p;
  XoModel(NumericVector l, NumericVector n, NumericVector q)
    : len(l.begin(), l.end()), nu(n.begin(), n.end()), p(q.begin(), q.end()) {}
};

// Crossovers of one gamete: for each chromosome, the starting haplotype
// (0 = the parent's paternal copy, 1 = maternal) and sorted cM positions.
struct Gamete {
  std::vector<int> start;
  std::vector< std::vector<double> > xo;
};

// Crossovers on one chromosome of length L Morgans.
//  - No interference (Haldane): Poisson(L) crossovers, uniform positions.
//  - Interference (Housworth & Stahl 2003, as in Ped-sim; parameters from
//    Campbell et al. 2015): chiasmata of the interfering pathway form a
//    stationary gamma renewal process with shape nu and mean spacing
//    1 / (2 (1 - p)) Morgans; chiasmata escaping interference form a Poisson
//    process with rate 2 p; each chiasma becomes a crossover in this gamete
//    with probability 1/2. Stationarity is obtained with a burn-in of 3 Morgans
//    before the start of the chromosome.
static void chrom_crossovers(KeyedRng& r, double L, double nu, double p, std::vector<double>& out) {
  out.clear();
  if (nu <= 0) {
    int n = r.poisson(L);
    for (int i = 0; i < n; ++i) out.push_back(r.unif() * L);
  } else {
    double rate = 2.0 * nu * (1.0 - p);
    double x = -3.0;
    for (;;) {
      x += r.gamma(nu, rate);
      if (x >= L) break;
      if (x >= 0 && r.unif() < 0.5) out.push_back(x);
    }
    if (p > 0) {
      int n = r.poisson(p * L);
      for (int i = 0; i < n; ++i) out.push_back(r.unif() * L);
    }
  }
  if (out.size() > 1) std::sort(out.begin(), out.end());
}

static void fill_gamete(Gamete& g, double seed, double id, int male, const XoModel& m) {
  KeyedRng r(seed, id, male);
  int nc = m.len.size();
  bool intf = (int)m.nu.size() == nc;
  g.start.resize(nc); g.xo.resize(nc);
  for (int c = 0; c < nc; ++c) {
    g.start[c] = r.unif() < 0.5 ? 0 : 1;
    double L = m.len[c] / 100.0;
    chrom_crossovers(r, L, intf ? m.nu[c] : 0.0, intf ? m.p[c] : 0.0, g.xo[c]);
    for (double& x : g.xo[c]) x *= 100.0;    // back to cM
  }
}

static Gamete draw_gamete(double seed, double id, int male, const XoModel& m) {
  Gamete g; fill_gamete(g, seed, id, male, m); return g;
}

// Crossovers of the gametes that children with the given IDs receive from
// their fathers (male = 1) or mothers (male = 0), in flat form: positions
// (cM, sorted within chromosome), offsets per child x chromosome, and the
// starting haplotype per child x chromosome.
// [[Rcpp::export]]
List gametes_cpp(NumericVector ids, int male, double seed, NumericVector len, NumericVector nu, NumericVector p) {
  int nc = ids.size(), ncr = len.size();
  XoModel L(len, nu, p);
  std::vector<double> xo; xo.reserve((size_t)nc * 40);
  IntegerVector off((size_t)nc * ncr + 1), st((size_t)nc * ncr);
  Gamete g;
  for (int i = 0; i < nc; ++i) {
    fill_gamete(g, seed, ids[i], male, L);
    for (int c = 0; c < ncr; ++c) {
      off[(size_t)i * ncr + c] = xo.size();
      st[(size_t)i * ncr + c] = g.start[c];
      xo.insert(xo.end(), g.xo[c].begin(), g.xo[c].end());
    }
  }
  off[(size_t)nc * ncr] = xo.size();
  return List::create(_["xo"] = NumericVector(xo.begin(), xo.end()), _["off"] = off, _["st"] = st, _["nchrom"] = ncr);
}

// Alleles transmitted at the causal variants, given the gametes' crossovers
// (from gametes_cpp). H1, H2: parents' paternal and maternal haplotypes;
// parent: 1-based parent row per child; cv_chrom (0-based) and cv_cM (on the
// transmitting sex's map), sorted by chromosome and position.
// [[Rcpp::export]]
RawMatrix meiosis_apply_cpp(RawMatrix H1, RawMatrix H2, IntegerVector parent, List gam,
                            IntegerVector cv_chrom, NumericVector cv_cM, int nthreads = 1) {
  int nc = parent.size(), M = cv_chrom.size(), np = H1.nrow();
  if (H1.ncol() != (M + 7) / 8 || cv_cM.size() != M) stop("meiosis_apply_cpp: CV positions do not match haplotypes");
  NumericVector xo_ = gam["xo"]; IntegerVector off_ = gam["off"], st_ = gam["st"];
  int ncr = as<int>(gam["nchrom"]);
  RawMatrix out(nc, (M + 7) / 8);     // bit-packed, as in core.cpp
  Rbyte* o = RAW(out);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  const double* xo = REAL(xo_); const int* off = INTEGER(off_); const int* st = INTEGER(st_);
  const int* par = INTEGER(parent); const int* chr = INTEGER(cv_chrom); const double* cm = REAL(cv_cM);
  auto work = [&](int ib, int ie) {
    int m = ie - ib;
    std::vector<int> which(m, 0), cur(m, 0), end(m, 0);
    int cur_chrom = -1;
    for (int j = 0; j < M; ++j) {
      int c = chr[j];
      if (c != cur_chrom) {
        cur_chrom = c;
        for (int q = 0; q < m; ++q) {
          size_t k = (size_t)(ib + q) * ncr + c;
          which[q] = st[k]; cur[q] = off[k]; end[q] = off[k + 1];
        }
      }
      double pos = cm[j];
      size_t offj = (size_t)(j >> 3) * np;
      int sh = j & 7;
      Rbyte* oc = o + (size_t)(j >> 3) * nc;
      for (int q = 0; q < m; ++q) {
        while (cur[q] < end[q] && xo[cur[q]] < pos) { which[q] = 1 - which[q]; ++cur[q]; }
        int p = par[ib + q] - 1;
        Rbyte v = which[q] == 0 ? a[p + offj] : b[p + offj];
        oc[ib + q] |= (Rbyte)(v & (1u << sh));
      }
    }
  };
  parallel_for(nc, nthreads, work);
  return out;
}

// ---------------------------------------------------------------------------
// IBD segments within pedigrees, and pihat for pairs of relatives.
//
// A haplotype is stored per chromosome as segments (end Mb, founder label);
// each segment starts where the previous one ends (the first at 0).
// ---------------------------------------------------------------------------
typedef std::vector< std::vector< std::pair<double, int> > > Hap;  // [chrom] -> segments

// cM -> Mb on one chromosome by linear interpolation (map: increasing Mb,
// non-decreasing cM). Flat cM stretches map to their right end.
static double cM_to_Mb(double x, const double* mb, const double* cm, int n) {
  if (x <= cm[0]) return mb[0];
  if (x >= cm[n - 1]) return mb[n - 1];
  int lo = 0, hi = n - 1;
  while (hi - lo > 1) { int mid = (lo + hi) / 2; if (cm[mid] < x) lo = mid; else hi = mid; }
  double d = cm[hi] - cm[lo];
  if (d <= 0) return mb[hi];
  return mb[lo] + (x - cm[lo]) / d * (mb[hi] - mb[lo]);
}

static Hap transmit(const Hap& h0, const Hap& h1, const Gamete& g,
                    const std::vector<const double*>& mb, const std::vector<const double*>& cm,
                    const std::vector<int>& npt) {
  int nc = h0.size();
  Hap out(nc);
  for (int c = 0; c < nc; ++c) {
    // breakpoints in Mb
    std::vector<double> bp;
    for (double x : g.xo[c]) bp.push_back(cM_to_Mb(x, mb[c], cm[c], npt[c]));
    double chr_end = mb[c][npt[c] - 1];
    int which = g.start[c];
    double from = 0.0;
    std::vector< std::pair<double, int> >& seg = out[c];
    for (size_t k = 0; k <= bp.size(); ++k) {
      double to = k < bp.size() ? bp[k] : chr_end;
      if (to > from) {
        const std::vector< std::pair<double, int> >& src = which == 0 ? h0[c] : h1[c];
        double s = 0.0;
        for (size_t q = 0; q < src.size(); ++q) {
          double e = src[q].first;
          double a = std::max(s, from), b = std::min(e, to);
          if (b > a) {
            if (!seg.empty() && seg.back().second == src[q].second && std::fabs(seg.back().first - a) < 1e-12)
              seg.back().first = b;
            else seg.push_back(std::make_pair(b, src[q].second));
          }
          s = e;
          if (s >= to) break;
        }
      }
      from = std::max(from, to);
      which = 1 - which;
    }
  }
  return out;
}

static inline int label_at(const std::vector< std::pair<double, int> >& seg, size_t& k, double x) {
  while (k < seg.size() && seg[k].first <= x) ++k;
  return k < seg.size() ? seg[k].second : seg.back().second;
}

// Pedigree members must be ordered so parents come before children within a
// family. father/mother: 0-based row of the parent within the input (or -1
// for a founder of the pedigree); clone_of: row of the MZ co-twin whose
// genome is copied (or -1). ids are the keys used in meiosis_apply_cpp().
// Pairs (0-based rows) must belong to the same family.
// Returns, for each pair, the proportions of the genome (in Mb) sharing 0, 1
// and 2 haplotypes IBD, and pihat = P(IBD2) + P(IBD1) / 2.
// [[Rcpp::export]]
NumericMatrix ibd_pairs_cpp(IntegerVector family, NumericVector ids, IntegerVector father, IntegerVector mother,
                            IntegerVector clone_of, IntegerMatrix pairs, double seed,
                            List map_mb, List map_cm_male, List map_cm_female,
                            NumericVector len_male, NumericVector len_female,
                            NumericVector nu_male, NumericVector p_male, NumericVector nu_female, NumericVector p_female,
                            int nthreads, IntegerVector loci_chrom, NumericVector loci_mb, IntegerMatrix aa_pairs) {
  int n = ids.size(), nc = map_mb.size(), np = pairs.nrow();
  std::vector<const double*> mb(nc), cmm(nc), cmf(nc);
  std::vector<int> npt(nc);
  XoModel Lm(len_male, nu_male, p_male), Lf(len_female, nu_female, p_female);
  double genome = 0.0;
  for (int c = 0; c < nc; ++c) {
    NumericVector a = map_mb[c], b = map_cm_male[c], d = map_cm_female[c];
    mb[c] = REAL(a); cmm[c] = REAL(b); cmf[c] = REAL(d); npt[c] = a.size();
    genome += a[a.size() - 1];
  }
  int nl = loci_chrom.size(), naa = aa_pairs.nrow();
  bool do_aa = nl > 0 && naa > 0;
  NumericMatrix out(np, do_aa ? 5 : 4);
  double* po = REAL(out);
  const int* lchr = INTEGER(loci_chrom); const double* lmb = REAL(loci_mb); const int* aap = INTEGER(aa_pairs);
  const int* fam_v = INTEGER(family); const double* id_v = REAL(ids);
  const int* fa_v = INTEGER(father); const int* mo_v = INTEGER(mother); const int* cl_v = INTEGER(clone_of);
  const int* pr = INTEGER(pairs);
  // families: [fstart[f], fstart[f+1]) rows; pairs sorted by family
  std::vector<int> fstart;
  for (int i = 0; i < n; ++i) if (i == 0 || fam_v[i] != fam_v[i - 1]) fstart.push_back(i);
  fstart.push_back(n);
  int nf = fstart.size() - 1;
  std::vector<int> pair_order(np);
  for (int i = 0; i < np; ++i) pair_order[i] = i;
  std::sort(pair_order.begin(), pair_order.end(), [&](int x, int y) { return fam_v[pr[x]] < fam_v[pr[y]]; });
  // first pair of each family (pairs of a family are contiguous in pair_order)
  std::vector<int> pstart(nf + 1, np);
  {
    size_t q = 0;
    for (int f = 0; f < nf; ++f) {
      int fam = fam_v[fstart[f]];
      while (q < pair_order.size() && fam_v[pr[pair_order[q]]] < fam) ++q;
      pstart[f] = q;
    }
  }
  auto work = [&](int fb, int fe) {
    for (int f = fb; f < fe; ++f) {
      int i0 = fstart[f], i1 = fstart[f + 1], fam = fam_v[i0];
      std::vector<Hap> hp(i1 - i0), hm(i1 - i0);
      int founder_label = 0;
      for (int i = i0; i < i1; ++i) {
        int r = i - i0;
        if (cl_v[i] >= 0) { hp[r] = hp[cl_v[i] - i0]; hm[r] = hm[cl_v[i] - i0]; continue; }
        if (fa_v[i] < 0) {
          hp[r].resize(nc); for (int c = 0; c < nc; ++c) hp[r][c].push_back(std::make_pair(mb[c][npt[c] - 1], founder_label));
          ++founder_label;
        } else {
          Gamete g = draw_gamete(seed, id_v[i], 1, Lm);
          hp[r] = transmit(hp[fa_v[i] - i0], hm[fa_v[i] - i0], g, mb, cmm, npt);
        }
        if (mo_v[i] < 0) {
          hm[r].resize(nc); for (int c = 0; c < nc; ++c) hm[r][c].push_back(std::make_pair(mb[c][npt[c] - 1], founder_label));
          ++founder_label;
        } else {
          Gamete g = draw_gamete(seed, id_v[i], 0, Lf);
          hm[r] = transmit(hp[mo_v[i] - i0], hm[mo_v[i] - i0], g, mb, cmf, npt);
        }
      }
      for (int pp = pstart[f]; pp < np; ++pp) {
        int q = pair_order[pp];
        if (fam_v[pr[q]] != fam) break;
        int a = pr[q] - i0, b = pr[q + np] - i0;
        double z[3] = {0, 0, 0};
        for (int c = 0; c < nc; ++c) {
          // walk the four segment lists together (each is sorted by end)
          const std::vector< std::pair<double, int> >* H[4] = {&hp[a][c], &hm[a][c], &hp[b][c], &hm[b][c]};
          size_t k[4] = {0, 0, 0, 0};
          double from = 0.0;
          while (k[0] < H[0]->size() && k[1] < H[1]->size() && k[2] < H[2]->size() && k[3] < H[3]->size()) {
            double e = (*H[0])[k[0]].first;
            for (int h = 1; h < 4; ++h) e = std::min(e, (*H[h])[k[h]].first);
            int l[4];
            for (int h = 0; h < 4; ++h) l[h] = (*H[h])[k[h]].second;
            int st;
            if ((l[0] == l[2] && l[1] == l[3]) || (l[0] == l[3] && l[1] == l[2])) st = 2;
            else if (l[0] == l[2] || l[0] == l[3] || l[1] == l[2] || l[1] == l[3]) st = 1;
            else st = 0;
            if (e > from) z[st] += e - from;
            from = std::max(from, e);
            for (int h = 0; h < 4; ++h) if ((*H[h])[k[h]].first <= e) ++k[h];
          }
        }
        po[q] = z[0] / genome; po[q + np] = z[1] / genome; po[q + 2 * (size_t)np] = z[2] / genome;
        po[q + 3 * (size_t)np] = po[q + 2 * (size_t)np] + 0.5 * po[q + np];
        if (do_aa) {
          // additive IBD sharing (0, 1/2, 1) at each locus, then the mean
          // over epistatic pairs of loci of the product: the realized
          // additive-by-additive relationship
          std::vector<double> sh(nl);
          size_t k4[4] = {0, 0, 0, 0}; int cur = -1;
          for (int l = 0; l < nl; ++l) {
            int c = lchr[l];
            if (c != cur) { cur = c; k4[0] = k4[1] = k4[2] = k4[3] = 0; }
            const std::vector< std::pair<double, int> >* H[4] = {&hp[a][c], &hm[a][c], &hp[b][c], &hm[b][c]};
            int lb[4];
            for (int h = 0; h < 4; ++h) {
              while (k4[h] + 1 < H[h]->size() && (*H[h])[k4[h]].first < lmb[l]) ++k4[h];
              lb[h] = (*H[h])[k4[h]].second;
            }
            int st;
            if ((lb[0] == lb[2] && lb[1] == lb[3]) || (lb[0] == lb[3] && lb[1] == lb[2])) st = 2;
            else if (lb[0] == lb[2] || lb[0] == lb[3] || lb[1] == lb[2] || lb[1] == lb[3]) st = 1;
            else st = 0;
            sh[l] = 0.5 * st;
          }
          double acc = 0.0;
          for (int r = 0; r < naa; ++r) acc += sh[aap[r]] * sh[aap[r + naa]];
          po[q + 4 * (size_t)np] = acc / naa;
        }
      }
    }
  };
  parallel_for(nf, nthreads, work);
  return out;
}

// Pairs of genetic relatives within families, with their expected
// relatedness (twice the kinship coefficient), from the pedigree links.
// Rows must be sorted by family and, within family, parents before
// children. father/mother/clone: 0-based row in the input or -1. Returns
// 0-based rows of each pair, relatedness, and whether one is an ancestor of
// the other (lineal).
// [[Rcpp::export]]
List relative_pairs_cpp(IntegerVector family, IntegerVector father, IntegerVector mother, IntegerVector clone_of) {
  int n = family.size();
  std::vector<int> r1, r2; std::vector<double> rel; std::vector<int> lin;
  int i0 = 0;
  while (i0 < n) {
    int i1 = i0;
    while (i1 < n && family[i1] == family[i0]) ++i1;
    int m = i1 - i0;
    std::vector<double> K((size_t)m * m, 0.0);
    std::vector<char> anc((size_t)m * m, 0);   // anc[i*m + j]: j is an ancestor of i
    for (int i = 0; i < m; ++i) {
      int ci = clone_of[i0 + i] >= 0 ? clone_of[i0 + i] - i0 : -1;
      if (ci >= 0 && ci < i) {
        for (int j = 0; j < i; ++j) { K[(size_t)i * m + j] = K[(size_t)j * m + i] = K[(size_t)ci * m + j]; }
        K[(size_t)i * m + i] = K[(size_t)ci * m + ci];
        K[(size_t)i * m + ci] = K[(size_t)ci * m + i] = K[(size_t)ci * m + ci];
        for (int j = 0; j < m; ++j) anc[(size_t)i * m + j] = anc[(size_t)ci * m + j];
        continue;
      }
      int a = father[i0 + i] >= 0 ? father[i0 + i] - i0 : -1;
      int b = mother[i0 + i] >= 0 ? mother[i0 + i] - i0 : -1;
      for (int j = 0; j < i; ++j) {
        double v = 0.5 * ((a >= 0 ? K[(size_t)a * m + j] : 0.0) + (b >= 0 ? K[(size_t)b * m + j] : 0.0));
        K[(size_t)i * m + j] = K[(size_t)j * m + i] = v;
      }
      K[(size_t)i * m + i] = 0.5 * (1.0 + (a >= 0 && b >= 0 ? K[(size_t)a * m + b] : 0.0));
      for (int p : {a, b}) if (p >= 0) {
        anc[(size_t)i * m + p] = 1;
        for (int j = 0; j < m; ++j) if (anc[(size_t)p * m + j]) anc[(size_t)i * m + j] = 1;
      }
    }
    for (int i = 0; i < m; ++i) for (int j = i + 1; j < m; ++j) {
      double k = K[(size_t)i * m + j];
      if (k > 1e-9) {
        r1.push_back(i0 + i); r2.push_back(i0 + j); rel.push_back(2.0 * k);
        lin.push_back(anc[(size_t)i * m + j] || anc[(size_t)j * m + i]);
      }
    }
    i0 = i1;
  }
  return List::create(_["row1"] = IntegerVector(r1.begin(), r1.end()), _["row2"] = IntegerVector(r2.begin(), r2.end()),
                      _["expected"] = NumericVector(rel.begin(), rel.end()), _["lineal"] = LogicalVector(lin.begin(), lin.end()));
}
