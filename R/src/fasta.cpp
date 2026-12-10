// Region sequences from an uncompressed, .fai-indexed FASTA file (0-based half-open, clipped to the sequence).
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
CharacterVector fasta_fetch_cpp(std::string path, IntegerVector seq, NumericVector length, NumericVector offset,
                                NumericVector lbases, NumericVector lbytes, NumericVector start, NumericVector end) {
  std::ifstream fh(path.c_str(), std::ios::binary);
  if (!fh) stop("cannot open FASTA file: " + path);
  const R_xlen_t n = start.size();
  CharacterVector out(n);
  std::string buf, seqstr;
  for (R_xlen_t i = 0; i < n; ++i) {
    const int j = seq[i];
    if (j == NA_INTEGER) { out[i] = ""; continue; }
    const double s = std::max(start[i], 0.0), e = std::min(end[i], length[j]);
    if (e <= s) { out[i] = ""; continue; }
    const double lb = lbases[j], lby = lbytes[j];
    const double first = offset[j] + std::floor(s / lb) * lby + std::fmod(s, lb);
    const double last = offset[j] + std::floor((e - 1) / lb) * lby + std::fmod(e - 1, lb);
    const std::streamsize len = static_cast<std::streamsize>(last - first + 1);
    buf.resize(len);
    fh.seekg(static_cast<std::streamoff>(first));
    fh.read(&buf[0], len);
    seqstr.clear();
    for (char c : buf) if (c != '\n' && c != '\r') seqstr.push_back(c);
    out[i] = seqstr;
  }
  return out;
}
