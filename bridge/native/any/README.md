# 任意長の複素 FFT と比較実験

Apple M3 Max と Intel Core i9-9880H 向けに、1,024 点と 65,536 点の実装を調整しました。ほかの長さでも固定プランで新旧の実装と FFTW を比較できます。対象は倍精度、正指数、無正規化の 1 次元複素 DFT です。入力を保存し、全周波数を自然順に出力します。

[再測定の全コマンド（英語）](REPRODUCE.md) · [統合論文](../../../paper/main.pdf) · [AVX2 版の構成と演算数](x86_64/AVX_NOTES.md)

## 22,240 演算のままレジスタ配置を比較する場合

[最新の固定スケジュール](x86_64/exact/scheduled/README.md) は、リンクする機械語の全算術レーンを検査します。Core i9-9880H の1スレッドで測定した旧 AVX2 版に対する速度比の中央値は分離配置で 1.081 倍、交互配置で 1.054 倍でした。両配置とも FFTW 4 モードの最速値には届いていません。[5 回の集計](x86_64/exact/scheduled/strict/pooled.csv)

```sh
d=bridge/native/any/x86_64/exact/scheduled
python3 -B "$d/check_saved.py"
work=$(mktemp -d)
taskset -c 6 python3 -B "$d/strict.py" --runs 5 --out "$work/strict"
python3 -B "$d/report.py" "$work/strict"
```

## 初期の 22,240 演算版と AVX2 版を比較する場合

[1,024 点専用の AVX2 版](x86_64/exact/README.md) は、1 回の変換内で同じ回路をベクトル化します。旧版と新版の演算数はいずれも 22,240 演算、通常の数え方で 40,218 FLOP です。[専用の測定](x86_64/exact/results/summary.csv) は別回路の Flat と FFTW 4 モードも含みます。下の任意長ベンチマークの `--exact` は旧版用の対照として残しています。

```sh
d=bridge/native/any/x86_64/exact
work=$(mktemp -d)
python3 -B "$d/verify.py"
taskset -c 6 python3 -B "$d/run.py" --out "$work/compare"
cat "$work/compare/summary.csv"
```

## 実行

Apple Silicon の macOS または AVX2 と FMA3 を備えた x86-64 Linux を使います。Python 3.13 以降、C++23 コンパイラ（Clang 21 で検証）、倍精度 FFTW のヘッダとライブラリが必要です。macOS では Accelerate も使います。必要に応じて `CXX` にコンパイラ、`FFTW_INCLUDE` と `FFTW_LIBRARY` に各ディレクトリを指定します。

リポジトリのルートで実行します。`--out` には未作成のディレクトリを指定します。省略すると一時ディレクトリを作成します。

```sh
d=bridge/native/any
work=$(mktemp -d)
python3 -B "$d/run.py" 257 323 1000 1024 --planner measure --out "$work/quick"
python3 -B "$d/audit.py" "$work/quick"
cat "$work/quick/modes.csv"
python3 -B "$d/run.py" --check --sanitize 1 7 16 17 143 257 323 509 1024 65537
```

Intel 向けの 2 サイズを再測定する場合は Linux で次を実行します。CPU 6 は利用可能なコア番号に合わせて変更してください。

```sh
taskset -c 6 python3 -B "$d/run.py" --initial --avx --exact --control "$d/results/plans.csv" \
  --planner all --seed 4381051 1024 65536 --out "$work/tuned"
python3 -B "$d/audit.py" "$work/tuned"
cat "$work/tuned/modes.csv"
```

- 通常は新版と旧版の各プラン番号 0 を使います。`--avx` を付けると Linux の 1,024 点と 65,536 点は固定の `tuned_x86` を使い、それ以外では 4 レーン版を含む一覧の先頭を使います。
- `--planner estimate|measure|patient|exhaustive|all` は FFTW の指定です。既定は measure です。all は各モードの直前に wisdom を消去し、時間制限なしで計画を作ります。計画だけで数十分かかる場合があります。
- `--replay` は旧記録にある 3 プランを番号と名前で照合して再測定します。`--initial` は奇数積の追加前の構成を使います。今回の固定プランを再測定するときは上記の直接実行を使ってください。
- 長さは 1 以上、内部変換長を含めて上限は 2³⁰−1 です。Bluestein では 2N−1 以上の作業長が必要で、実用上の上限はメモリに依存します。

## 測定内容

| CSV の method | 処理 |
|---|---|
| selected | 今回の固定プラン、または旧記録から再生したプラン |
| diamond | Diamond の小回路と明示的な回転を使い、共通の外部分解で再構成した旧版の対照 |
| previous | 1,024 点と 65,536 点での従来の 2 レーン固定長実装 |
| narrow | `--control` に指定した旧記録の 2 レーンプラン |
| avx1024 | 従来の 16 × 8 × 8 分解を 4 レーンで実行する対照 |
| exact | `--exact` で追加する 1,024 点の 22,240 演算の全長回路 |
| pre_crt | 互いに素な奇数の積に対する改良前の既定経路 |
| dedicated | 旧記録とその再生に含まれる追加の比較対象 |
| fftw, fftw_* | 入力保存。分離配置は guru split、交互配置は FFTW_BACKWARD |
| vdsp_fft, vdsp_dft | macOS でセットアップに成功した場合の Apple Accelerate |

既定は 1 スレッド、両配置、3 入力 × 9 巡、各手法 1 回の測定は目標 3 ms です。各巡で実行順をシャッフルし、同じバッファを反復使用します。並べ替え、畳み込み、配置変換、出力補正を含め、初期化と検証は除外します。

- `modes.csv` は FFTW の各モードの実行時間と計画時間を記録します。長さ・配置ごとに全試行の実行時間の中央値が最小のモードを一つ選びます。`fftw_over_method` は同じ巡の FFTW 時間を当該手法の時間で割った比の中央値で、1 より大きいと当該手法が高速です。`fftw_wins` は当該手法が勝った巡数です。
- `summary.csv` は手法別の集計です。`median_us` は 1 変換の時間の中央値、`external_over_method` は vDSP も含めた最速の外部実装との比です。`plans.csv` はプランと初期化時間、`rows.csv` は各巡の時間と数値誤差、`build.json` と `versions.txt` は環境を記録します。

## 記録

| 条件 | 初回の 19 長 × 2 配置 | 追加の奇数積 12 長 × 2 配置 |
|---|---|---|
| 以前の PATIENT 単独測定 | [results](results/summary.csv) | [revision](revision/summary.csv) |
| Mac での 4 モード比較 | [four_modes](four_modes/modes.csv) | [four_odd](four_odd/modes.csv) |
| Mac で以前のプランを再生 | [fixed_modes](fixed_modes/modes.csv) | [fixed_odd](fixed_odd/modes.csv) |
| Intel で同じプランを再生 | [x86_modes](x86_modes/modes.csv) | [x86_odd](x86_odd/modes.csv) |

323 点の結果を見て追加した奇数積は、当初の 38 条件から分けています。Intel の [以前の AVX2 実験](avx_modes/modes.csv) と [今回の固定実装](tuned/modes.csv) も別集計です。負荷記録は [Mac](mac_load.csv)、[Intel の再生](x86_load.csv)、[以前の AVX2 実験](avx_load.csv)、[今回の固定実装](tuned_load.csv) にあります。

## C++ で固定プランを使う

```cpp
#include "bridge/native/any/plan.hpp"
#include <vector>
int main() {
    constexpr std::size_t n = 323;
    std::vector<double> x(2*n), y(2*n);
    x[0] = 1;
    auto plan = abfft::any::make_plan(n, true);
    plan->run(x.data(), y.data());
}
```

```sh
d=bridge/native/any
clang++ -std=c++23 -O3 -mcpu=native -ffp-contract=off -I. example.cpp \
  "$d/plan.cpp" "$d/generic.cpp" "$d/power.cpp" "$d/smooth.cpp" "$d/odd_dev/odd.cpp" -o example
```

macOS での例です。Linux では `-mcpu=native` を `-march=native -I"$d/x86_64"` に替えます。FFTW や Accelerate のリンクは不要です。入力と出力は重ならない 2N 個ずつの double で、第 2 引数が true なら実部・虚部を交互に、false なら実部 N 個のあとに虚部 N 個を並べます。作業領域を持つため、同時に使うスレッドごとに 1 個のプランを作ります。

Intel 向けに調整した 2 サイズには [専用 API](x86_64/AVX_NOTES.md) の `abfft::any::tuned_x86(n, packed)` を直接使います。旧記録の数値コードは、ビルド時の構成を合わせて `make_plan(n, packed, legacy, code)` に渡し、`plan->label()` も照合します。`legacy=true` は Diamond を指定します。

## 再現と検証

このディレクトリから実行します。

```sh
python3 -B audit.py
python3 -B audit.py tuned
python3 -B verify_plans.py | cmp - counts.csv
python3 -B verify_plans.py four_modes four_odd fixed_modes fixed_odd x86_modes x86_odd avx_modes | cmp - four_counts.csv
python3 -B verify_plans.py tuned | cmp - tuned_counts.csv
python3 -B verify_avx.py avx_modes tuned
python3 -B stability.py four_modes fixed_modes x86_modes avx_modes tuned
python3 -B ../tiled/verify_stages.py
```

- `audit.py` はプラン、各巡の対応、最速モードと時間比を再検査します。
- [演算数](counts.csv) と [Intel 向けの演算数](tuned_counts.csv) は加減算、乗算、FMA、合計、通常 FLOP 数を併記します。`verify_plans.py` は小回路の係数、段の合成、Rader の順列、Bluestein の係数と作業長を検査します。入力非依存の事前計算を除外し、実データの全レーンを数えます。空き SIMD レーン、メモリ移動、符号付きゲートの符号は算術に含みません。検証の対象は数学的な式とソース上の対応です。機械語やメモリ安全性の形式証明は行っていません。
- [数値検証](checks/current/checks.txt) と [Intel 向けの検証](checks/tuned/checks.txt) は全出力を FFTW と比較します。FFTW と補償和による直接 DFT との比較は、1,024 点まで全周波数、それを超えると 32 周波数で行います。未書き込み、非有限値、入力破壊、相対 L₂ 誤差 10⁻¹⁰ 以上を拒否します。
- 以前の 16 点部の加減算を 120 から 136 に訂正しました。従来の 1,024 点固定高速版は 26,368 演算・41,216 FLOP です。過去の測定時間は変わりません。
- 開発中の遅い例や代替案は [2 の冪](power_dev/README.md)、[混合基数](smooth_dev/NOTES.md)、[互いに素な奇数](odd_dev/NOTES.md) にあります。本計測と測定条件が異なります。
