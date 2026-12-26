# Three-stage mixed-radix experiment

The plan in `../smooth.cpp` transforms positive-exponent, unnormalized complex inputs in natural order. Select a shape R×Q×P with R and QP even. For input digit index j+P(u+Qv) and output s+R(t+Qm), the numerator of the phase modulo N=RQP equals

    PQ v s + P u (s+R t) + j (s+R(t+Q m)).

First transform along v. A two-lane transpose makes adjacent s share a vector. Next transform along u with the s-dependent twiddles, then along j with twiddles indexed by s+Rt. For coprime factors a,b of a short length, use Good–Thomas by taking input bj+ak modulo ab and reading output m at coordinates m mod a and m mod b.

The old and new plans share the same menu, scratch layout and first-stage transpose. The old plan uses Diamond at power-of-two lengths and ordinary twiddle products. The new plan uses Bridge, scaled8 for power-of-two preceding length and a partially scaled radix-10 codelet where its pole guard admits it. Some old/new entries coincide. The factorizations and cosine absorption follow known FFT techniques. This is an implementation experiment with no claim of asymptotic improvement or originality.

## Alternatives at N=1000

For the 10×10×10 shape the first length-10 transform costs 84 real arithmetic operations, including 40 FMAs. The following table counts all scalar lanes at the other two stages without pruning trivial twiddle values. An FMA counts as one operation and two FLOPs. Signs can be included in the operand or subtraction.

| Twiddled length-10 codelet | Add/sub | Mul | FMA | Operations | FLOPs | Operations at N=1000 | FLOPs at N=1000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ordinary | 44 | 18 | 58 | 120 | 178 | 32,400 | 48,000 |
| Four absorbed cosines, retained | 28 | 10 | 74 | 112 | 186 | 30,800 | 49,600 |
| Eight absorbed cosines, experimental | 4 | 2 | 98 | 104 | 202 | 29,200 | 52,800 |

Each pair has an even and odd input. For p=1,3,7,9 and twiddle c+i s, compute (1+i s/c)x with two FMAs. Then combine the missing factor c with the two pair outputs using FMAs. p=5 remains an ordinary rotation. For an even preceding length L at most 100, skip the optimization if 4pk modulo 20L equals 10L at any k in [0,L). All eligible denominators have magnitude at least sin(π/2000).

The eight-cosine version in `scaled10.txt` also propagates even scales into both five-point transforms. To reproduce, replace the entire Scaled10 definition in `../smooth.cpp` with this snippet in a separate build. Its table has 26 vectors per two frequencies instead of 18. Preliminary runtime checks did not justify that larger table, so it remains an experimental alternative outside the timed menu and outside the exact checker. No independently verified speed claim is made for it.

## Independent checks

Run in `bridge/native/any` with Apple Clang on Apple Silicon. The Python source checks require Python 3.10+ with assertions enabled. The optional count step uses the power-of-two verifier.

```sh
python3 -B verify_smooth.py
python3 -B verify_smooth.py --counts
clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off smooth.cpp smooth_dev/direct.cpp -o smooth_dev/direct
./smooth_dev/direct
```

The direct check uses an independent root table, compensated summation and deterministic random inputs. It evaluates all bins at sizes up to 256 and at 1000 and 1536. It evaluates 43 chosen bins including the endpoints at each other supported size. The initial run covered 80 lengths, 402 shapes and 1,608 executions across both layouts and variants. The largest relative L2 errors on those bins were 4.43×10⁻¹⁶ or less for new and 3.86×10⁻¹⁶ or less for old. These are observed errors for a fixed input set.
