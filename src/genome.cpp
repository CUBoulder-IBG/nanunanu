// Map-based meiosis and identity-by-descent (IBD) for the pedigree generations.
//
// Crossovers follow the Haldane model (no interference): on each chromosome a
// Poisson number of crossovers with mean L/100 (L = sex-specific length in cM)
// at uniform cM positions, and a random starting haplotype. The random numbers
// of each gamete come from a generator keyed by (seed, child ID, parent sex),
// so the same crossovers can be regenerated later for IBD tracking without
// storing them: gametes_cpp()/meiosis_apply_cpp() (alleles at causal variants) and
// ibd_pairs_cpp() (founder segments and pihat) see identical crossovers.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
using namespace Rcpp;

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
};

// Crossovers of one gamete: for each chromosome, the starting haplotype
// (0 = the parent's paternal copy, 1 = maternal) and sorted cM positions.
struct Gamete {
  std::vector<int> start;
  std::vector< std::vector<double> > xo;
};

static void fill_gamete(Gamete& g, double seed, double id, int male, const std::vector<double>& len) {
  KeyedRng r(seed, id, male);
  int nc = len.size();
  g.start.resize(nc); g.xo.resize(nc);
  for (int c = 0; c < nc; ++c) {
    g.start[c] = r.unif() < 0.5 ? 0 : 1;
    int n = r.poisson(len[c] / 100.0);
    g.xo[c].resize(n);
    for (int i = 0; i < n; ++i) g.xo[c][i] = r.unif() * len[c];
    if (n > 1) std::sort(g.xo[c].begin(), g.xo[c].end());
  }
}

static Gamete draw_gamete(double seed, double id, int male, const std::vector<double>& len) {
  Gamete g; fill_gamete(g, seed, id, male, len); return g;
}

// Crossovers of the gametes that children with the given IDs receive from
// their fathers (male = 1) or mothers (male = 0), in flat form: positions
// (cM, sorted within chromosome), offsets per child x chromosome, and the
// starting haplotype per child x chromosome.
// [[Rcpp::export]]
List gametes_cpp(NumericVector ids, int male, double seed, NumericVector len) {
  int nc = ids.size(), ncr = len.size();
  std::vector<double> L(len.begin(), len.end());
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
                            IntegerVector cv_chrom, NumericVector cv_cM) {
  int nc = parent.size(), M = H1.ncol(), np = H1.nrow();
  if (cv_chrom.size() != M || cv_cM.size() != M) stop("meiosis_apply_cpp: CV positions do not match haplotypes");
  NumericVector xo = gam["xo"]; IntegerVector off = gam["off"], st = gam["st"];
  int ncr = as<int>(gam["nchrom"]);
  RawMatrix out(nc, M);
  Rbyte* o = RAW(out);
  const Rbyte* a = RAW(H1);
  const Rbyte* b = RAW(H2);
  std::vector<int> which(nc, 0), cur(nc, 0), end(nc, 0);
  int cur_chrom = -1;
  for (int j = 0; j < M; ++j) {
    int c = cv_chrom[j];
    if (c != cur_chrom) {
      cur_chrom = c;
      for (int i = 0; i < nc; ++i) {
        size_t k = (size_t)i * ncr + c;
        which[i] = st[k]; cur[i] = off[k]; end[i] = off[k + 1];
      }
    }
    double pos = cv_cM[j];
    size_t offj = (size_t)j * np;
    Rbyte* oc = o + (size_t)j * nc;
    for (int i = 0; i < nc; ++i) {
      while (cur[i] < end[i] && xo[cur[i]] < pos) { which[i] = 1 - which[i]; ++cur[i]; }
      int p = parent[i] - 1;
      oc[i] = which[i] == 0 ? a[p + offj] : b[p + offj];
    }
  }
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
                            NumericVector len_male, NumericVector len_female) {
  int n = ids.size(), nc = map_mb.size();
  std::vector<const double*> mb(nc), cmm(nc), cmf(nc);
  std::vector<int> npt(nc);
  std::vector<double> Lm(len_male.begin(), len_male.end()), Lf(len_female.begin(), len_female.end());
  double genome = 0.0;
  for (int c = 0; c < nc; ++c) {
    NumericVector a = map_mb[c], b = map_cm_male[c], d = map_cm_female[c];
    mb[c] = REAL(a); cmm[c] = REAL(b); cmf[c] = REAL(d); npt[c] = a.size();
    genome += a[a.size() - 1];
  }
  NumericMatrix out(pairs.nrow(), 4);
  // process family by family; pairs sorted by family of their first member
  std::vector<int> pair_order(pairs.nrow());
  for (int i = 0; i < pairs.nrow(); ++i) pair_order[i] = i;
  std::sort(pair_order.begin(), pair_order.end(), [&](int x, int y) { return family[pairs(x, 0)] < family[pairs(y, 0)]; });
  size_t pp = 0;
  int i0 = 0;
  while (i0 < n) {
    int fam = family[i0], i1 = i0;
    while (i1 < n && family[i1] == fam) ++i1;
    std::vector<Hap> hp(i1 - i0), hm(i1 - i0);
    int founder_label = 0;
    for (int i = i0; i < i1; ++i) {
      int r = i - i0;
      if (clone_of[i] >= 0) { hp[r] = hp[clone_of[i] - i0]; hm[r] = hm[clone_of[i] - i0]; continue; }
      if (father[i] < 0) {
        hp[r].resize(nc); for (int c = 0; c < nc; ++c) hp[r][c].push_back(std::make_pair(mb[c][npt[c] - 1], founder_label));
        ++founder_label;
      } else {
        Gamete g = draw_gamete(seed, ids[i], 1, Lm);
        hp[r] = transmit(hp[father[i] - i0], hm[father[i] - i0], g, mb, cmm, npt);
      }
      if (mother[i] < 0) {
        hm[r].resize(nc); for (int c = 0; c < nc; ++c) hm[r][c].push_back(std::make_pair(mb[c][npt[c] - 1], founder_label));
        ++founder_label;
      } else {
        Gamete g = draw_gamete(seed, ids[i], 0, Lf);
        hm[r] = transmit(hp[mother[i] - i0], hm[mother[i] - i0], g, mb, cmf, npt);
      }
    }
    while (pp < pair_order.size() && family[pairs(pair_order[pp], 0)] == fam) {
      int q = pair_order[pp];
      int a = pairs(q, 0) - i0, b = pairs(q, 1) - i0;
      double z[3] = {0, 0, 0};
      for (int c = 0; c < nc; ++c) {
        const std::vector< std::pair<double, int> >* H[4] = {&hp[a][c], &hm[a][c], &hp[b][c], &hm[b][c]};
        std::vector<double> ends;
        for (int h = 0; h < 4; ++h) for (auto& s : *H[h]) ends.push_back(s.first);
        std::sort(ends.begin(), ends.end());
        ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
        size_t k[4] = {0, 0, 0, 0};
        double from = 0.0;
        for (double e : ends) {
          if (e <= from) continue;
          double mid = 0.5 * (from + e);
          int l[4];
          for (int h = 0; h < 4; ++h) l[h] = label_at(*H[h], k[h], mid);
          int st;
          if ((l[0] == l[2] && l[1] == l[3]) || (l[0] == l[3] && l[1] == l[2])) st = 2;
          else if (l[0] == l[2] || l[0] == l[3] || l[1] == l[2] || l[1] == l[3]) st = 1;
          else st = 0;
          z[st] += e - from;
          from = e;
        }
      }
      out(q, 0) = z[0] / genome; out(q, 1) = z[1] / genome; out(q, 2) = z[2] / genome;
      out(q, 3) = out(q, 2) + 0.5 * out(q, 1);
      ++pp;
    }
    i0 = i1;
  }
  return out;
}
