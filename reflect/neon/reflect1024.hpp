#pragma once
// Apple arm64. One 1,024-point binary64 complex DFT with positive sign.
// Three non-overlapping arrays. Inputs and outputs contain 2,048 doubles.
// The split format stores all real values before the imaginary plane.
extern "C" void reflect1024(const double *, double *, double *);
extern "C" void reflect1024_split(const double *, double *, double *);
namespace reflect_fft {
struct alignas(128) Neon1024 {
  double scratch[4096];
  void interleaved(const double *in, double *out) {
    reflect1024(in, out, scratch);
  }
  void split(const double *in, double *out) {
    reflect1024_split(in, out, scratch);
  }
};
} // namespace reflect_fft
