# Tiled FFT codelets

The [plan](plan.hpp) composes 16-, 8-, and 8-point transforms using [generated SIMD kernels](kernels.hpp). A rotation is absorbed into the short FFT by propagating diagonal scales through each signed arithmetic gate; all output scales equal one.

| Implementation | Scalar operations | FLOPs |
|---|---:|---:|
| Fast1024 | 25,344 | 40,192 |
| AllBridge1024 | 24,256 | 43,328 |

The generated 8-point codelet and absorbed rotation use 63 scalar operations. See [the benchmark](../README.md) for the selected native configuration.

`verify.py` checks all codelet coefficients in the exact cyclotomic ring Q[w]/(w⁸+1), including rotation denominators and every output scale. It verifies the integer phase identity for all 1,024² input/output indices. `verify_stages.py` checks 64 rotation masks. `reject.py` rejects six intentionally corrupted cases. [Basis results](basis.csv): 2,048 real-coordinate columns, relative L2 error ≤ 2.40e-16.

```sh
python3 -B generate.py | cmp - kernels.hpp
python3 -B verify.py
python3 -B verify_stages.py
python3 -B reject.py
clang++ -std=c++20 -O3 -mcpu=native demo.cpp -o /tmp/fft-demo
/tmp/fft-demo
```
