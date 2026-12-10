// Motif scan: max PWM log2-odds over positions and both strands of each sequence, accumulated in single
// precision position by position, or for de novo motifs in blocks of `block` positions whose sums are then added
// (the training recipe of the de novo features); bit-identical to the Python implementation. Sequences are split over
// OpenMP threads; each sequence is scored by one thread, so results do not depend on the thread count.
#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cstdint>
#include <limits>
#include <string>
#include <vector>
using namespace Rcpp;

namespace {
inline std::uint8_t base_code(char b) {
  switch (b) {
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': return 3;
  default: return 4;
  }
}

struct Pwm {
  int w;
  std::vector<float> fwd, rev;  // w x 5 (A, C, G, T, other)
};
}  // namespace

// seqs: region sequences; sets: list of matrix sets, each a list of positions x 4 log-odds matrices; blocks: per
// set, 1 = position by position sums, > 1 = sums of blocks of that many positions, then added.
// Returns regions x sets: max score over the set's matrices, both strands and all positions (-Inf when the
// region is shorter than every matrix of the set).
// [[Rcpp::export(rng = false)]]
NumericMatrix scan_many_cpp(CharacterVector seqs, List sets, IntegerVector blocks, int threads) {
  const R_xlen_t n = seqs.size();
  const int ns = sets.size();
  std::vector<std::vector<Pwm>> pw(ns);
  for (int j = 0; j < ns; ++j) {
    List mats = sets[j];
    for (R_xlen_t m = 0; m < mats.size(); ++m) {
      NumericMatrix lo = mats[m];
      Pwm p;
      p.w = lo.nrow();
      p.fwd.assign(p.w * 5, 0.0f);
      p.rev.assign(p.w * 5, 0.0f);
      for (int k = 0; k < p.w; ++k) {
        for (int c = 0; c < 4; ++c) {
          p.fwd[k * 5 + c] = static_cast<float>(lo(k, c));
          p.rev[k * 5 + c] = static_cast<float>(lo(p.w - 1 - k, 3 - c));
        }
        p.fwd[k * 5 + 4] = p.rev[k * 5 + 4] = -1000.0f;
      }
      pw[j].push_back(p);
    }
  }
  std::vector<std::size_t> off(n + 1, 0);
  for (R_xlen_t i = 0; i < n; ++i)
    off[i + 1] = off[i] + (CharacterVector::is_na(seqs[i]) ? 0 : std::char_traits<char>::length(CHAR(seqs[i])));
  std::vector<std::uint8_t> code(off[n]);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (CharacterVector::is_na(seqs[i])) continue;
    const char* s = CHAR(seqs[i]);
    for (std::size_t j = 0; j < off[i + 1] - off[i]; ++j) code[off[i] + j] = base_code(s[j]);
  }
  const float ninf = -std::numeric_limits<float>::infinity();
  std::vector<float> best(static_cast<std::size_t>(n) * ns, ninf);
  const long nn = static_cast<long>(n);
#ifdef _OPENMP
  const int nt = threads > 0 ? threads : 1;
#pragma omp parallel for schedule(dynamic, 256) num_threads(nt)
#endif
  for (long i = 0; i < nn; ++i) {
    const std::uint8_t* c = code.data() + off[i];
    const long len = static_cast<long>(off[i + 1] - off[i]);
    for (int j = 0; j < ns; ++j) {
      const int bs = blocks[j] > 1 ? blocks[j] : 1;
      float b = ninf;
      for (const Pwm& p : pw[j]) {
        const int w = p.w;
        for (long q = 0; q + w <= len; ++q) {
          float f = 0.0f, r = 0.0f;
          for (int k0 = 0; k0 < w; k0 += bs) {
            const int k1 = k0 + bs < w ? k0 + bs : w;
            float tf = 0.0f, tr = 0.0f;
            for (int k = k0; k < k1; ++k) {
              tf += p.fwd[k * 5 + c[q + k]];
              tr += p.rev[k * 5 + c[q + k]];
            }
            f += tf;
            r += tr;
          }
          if (f > b) b = f;
          if (r > b) b = r;
        }
      }
      best[static_cast<std::size_t>(j) * n + i] = b;
    }
  }
  (void)threads;
  NumericMatrix out(n, ns);
  for (std::size_t x = 0; x < best.size(); ++x) out[x] = static_cast<double>(best[x]);
  return out;
}
