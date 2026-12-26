# 近い先行例の確認（2026-12-26）

対象は 2 冪長、無正規化の複素 DFT。実数の加減、乗算、FMA を各 1 演算とし、入力に依存しない定数生成を除く。FFT と FMA、flaps、split radix、conjugate pair、Walsh、multiply-add、operation count、leading constant を組み合わせた公開ウェブと arXiv 本文の検索を行い、次の資料を照合した。

## 既知の部分

* [Linzer–Feig の実装論文](https://research.ibm.com/publications/implementation-of-efficient-fft-algorithms-on-fused-multiply-add-architectures) は radix-2、4、8、split radix の FMA 向け計算を扱う。[Caprioli 2025, p. 8](https://arith2025.org/proceedings/215900a045.pdf#page=8) は同じ単位費用で、2,8-split-radix の先頭係数 3.25 と Linzer–Feig の約 2.66 を区別し、sin または cos の因子を取り出す方法も記している。
* [Johnson–Frigo 2007, §§II–IV](https://math.mit.edu/~stevenj/papers/JohnsonFr07.pdf#page=3) は $4j+1$ と $4j-1$ の共役な回転因子を利用し、部分変換の倍率を次の乗数に織り込む。通常 FLOP の削減で実加算の数は維持する。[Bergach 2026](https://arxiv.org/abs/2604.00567) の tan、cot の小さい方を使う方法も既知。
* [Alman–Rao 2023, Algorithm 2](https://arxiv.org/pdf/2211.06459#page=7) に、二つの奇数枝の FFT **後**に和差を使って合流する共役対の形が既にある。線形性でその和差を FFT の前へ移すと同論文の Algorithm 3 になり、より大きな Walsh 変換にまとめられる。したがって Walsh の処理位置を戻すだけでは新規性を主張できない。
* [Voronenko–Püschel 2007](https://spiral.ece.cmu.edu/pub-spiral/pubfile/jfma_51.pdf) は線形演算 DAG と因数分解を FMA 向けに自動変形し、4 点 Walsh に対する既知の 7 加算・3 乗算の書き換えにも言及する。[Sussman 2026](https://github.com/jacobalansussman/wht-fewer-operations) は $3N\log_2N/4+N/4$ の Walsh 回路と 8 点 19 演算を与え、同資料は FFT の計数を主張していない。
* 既存のローカル構成と同じく Walsh を全て移し、合流に約 $3n$、Walsh に実虚合わせて $(2/3)(3/4)N\log_2N+O(N)$ を使えば、先頭係数は容易に $2+1/2=5/2$ になる。和差式、部分出力、倍率伝播、共役対、角度の選択の各要素は既知または既存の実験にもある。

## 優先性の限界

調べた範囲で、共役対の FFT において奇数枝の最終段、和差、一般角の回転を同時に重ね、各再帰段で所要演算を $7n/2+O(1)$ に抑え、係数 $7/3$ 以下を示す同じスカラー FMA 構成は見当たらなかった。新規性を検討すべき対象は、前後の中間値の同時省略条件、符号や倍率が矛盾しない全長の配線とその有限長の数式。既存の局所公式からどれだけ自然に導けるかには判断の余地がある。特許、未索引の実装、ハードウェア合成資料を網羅しておらず、優先性や最適性の証明は含まない。

一般の厳密演算モデルには [Yao–Liu 2026](https://arxiv.org/abs/2611.01257) など、$O(n (\log n)^{1-\delta})$ の結果が既にある。これは根を供給する厳密な複素算術 RAM を対象とする。前記の具体的な再帰回路の係数改善と、無制約の漸近計算量の記録、また CPU の実測時間はそれぞれ別の評価である。
