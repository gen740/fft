# Tiled FFT codelets

The [plan](plan.hpp) composes 16-, 8- and 8-point transforms using [generated SIMD kernels](kernels.hpp). Each 8-point transform absorbs the preceding rotation by propagating diagonal scales through the signed arithmetic gates. Every output scale returns to one.

| Implementation | Scalar operations | FLOPs |
|---|---:|---:|
| Fast1024 and the public FFT1024 | 26,368 | 41,216 |
| AllBridge1024 and Bridge1024 | 24,256 | 43,328 |

The plain 16-point transform takes 136 adds or subtracts, 16 multiplies and eight FMAs. Its last four butterflies each take six complex additions or subtractions, including both the sum and difference of the rotated inputs. The previous count missed those two intermediates per butterfly, undercounting by 16 real operations per transform.

The 8-point codelet including its absorbed rotations uses 63 scalar operations. The fast plan uses 64 × 160 + 256 × 63 = 26,368 operations. The [public implementation](../engine.hpp) splits the plan into two functions and selects a rotation mask for each 8-point stage. See [measurement conditions](../README.md).

[verify.py](verify.py) reads the generated 8- and 16-point kernels and the scaled 8-point kernel. It checks coefficients in the cyclotomic ring Q[w]/(w⁸+1), rotation denominators and output scales. It separately reconstructs the ordinary 16-point stage and verifies the phase identity for all 1,024² input/output indices. [verify_stages.py](verify_stages.py) checks all 64 rotation masks for a stage. [reject.py](reject.py) tests six intentionally corrupted cases.

Run from `bridge/native/tiled`. The `CHECK_SELECTION` flag includes the [selected configurations](selected_basis.csv) in the [basis test](demo.cpp). Each was tested on 2,048 real-coordinate inputs, with relative L2 error at most 2.40×10⁻¹⁶.

```sh
python3 -B generate.py | cmp - kernels.hpp
python3 -B verify.py
python3 -B verify_stages.py
python3 -B reject.py
work=$(mktemp -d)
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off -DCHECK_SELECTION demo.cpp -o "$work/demo"
"$work/demo"
```
