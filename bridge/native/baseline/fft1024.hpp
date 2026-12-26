#pragma once
#include "tile.hpp"

// A 1024-point positive-exponent, unnormalized complex FFT.
// ARM64 NEON; natural order, split real/imag; separate buffers.
// Set up one object outside the timed loop and reuse it.
namespace fmafft {
class FFT1024 {
    tile::Three1024<8,8,16,0,0,1> engine_;
public:
    void transform(const double* real, const double* imag, double* out_real, double* out_imag) const {
        engine_.run(real,imag,out_real,out_imag);
    }
};
class FFT1024AllDiamond {
    tile::Three1024<16,8,8,1,1,1> engine_;
public:
    void transform(const double* real, const double* imag, double* out_real, double* out_imag) const {
        engine_.run(real,imag,out_real,out_imag);
    }
};
}
