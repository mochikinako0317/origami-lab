# origami-lab — 折り紙の最短手順

正方形の紙に、ある位置の線や印、好きな点、√2 や正七角形の角を作るには、**最少で何回折ればよいか**。
すべての折り方を計算機で調べ尽くして最少回数を求め、最短の手順を図で示します。

*English summary.* Exhaustive search for the **minimum number of folds** needed to construct a crease or a mark on a
unit square, optionally also using pinch marks made while a fold is held (Haga-style points): rational positions p/q (exact rational arithmetic, all Huzita–Justin operations with rational results),
algebraic targets such as ∛2 and heptagon angles (all seven operations including the cubic O6), and arbitrary
reference points. Every reported sequence is replayed and certified (exact fractions / 60-digit arithmetic) by
independent code. Under ReferenceFinder's own rules, the search reaches a median error of 6.8×10⁻⁴ with 4 folds,
while ReferenceFinder needs rank 6 to reach 1.35×10⁻³ on the same 1000 random targets — because a crease, once made,
can be reused, and the search is exhaustive instead of capped. Details: `REPORT.md` (Japanese).

![ReferenceFinder との比較](paper/fig_rf_comparison.png)

## 主な結果
- **2進法は最少ではない**: 1/16 の線は 3 回、1/32・1/64 は 4 回で折れる。
- **O6（2つの点を2本の線に同時に乗せる）で有理数も短くなる**: 1/9 の線は 5 回 → 3 回。
- **折ったままつける印（芳賀の定理の点）を使うと、さらに短くなる**: 1/3 の印は 2 回、1/7・1/11 の印は 3 回。q ≤ 64 の分数の平均は線 5.20 → 4.79 回、印 4.65 → 4.19 回。
  折り返した縁が既存の折り線と交わる所の印も使うと、q ≤ 64 のすべての分数が線も印も 5 回以内になる（平均 線 4.63・印 3.91 回）。
- **∛2 は印 5 回・線 6 回**。正七角形の角 π/7 は 5 回、正九角形の角 π/9・2π/9・4π/9 は 4 回。
- **ReferenceFinder（R. J. Lang）との比較**: 同じ規則・同じ目標点で、4 回で誤差の中央値 6.8e-4（RF は rank 6 で 1.35e-3）。
  15 cm の紙で 0.075 mm の精度でも、正方形のどの点も 5 回以内で届く。

## モデル
- 折って開くたびに折り線が1本増える。使えるのは紙の縁と折り線、それらの交点だけ（v1・v2。v3 は折ったまま縁どうしが交わる所の印も使う）。
- 動かした点の行き先は紙の上になければならない。
- v1（`src/search.cpp`）: 答えが有理数になる公理 O1〜O5・O7 を、128bit 整数の分数で計算し、あふれたら GMP で正確にやり直す。
- v2（`src/alg.cpp`）: O6（3次式）を含む全公理を long double で。`RFRULES=1` で ReferenceFinder と同じ規則
  （見える点・縁だけを動かす、細いフラップ禁止、20°以上で交わる線の交点だけを印にする）。
- v3（`src/pinch.cpp`）: 折ったまま、折り返した縁が縁と交わる所をつまんでつけた印も点として使う。

## 使い方
```sh
conda create -p ~/.local/opt/gmp -c conda-forge gmp      # GMP（v1 のあふれ対策）
./build.sh                                               # src/search, src/alg, bench/nearest（ext/rf-orig があれば bench/rfbench も）
./src/search -4                                          # 自己検査（対称性）
./src/search 6 1024 0x7F last > results/d6.txt           # v1: 6回まで全部 + 辺に平行な線は7回目まで
python3 tools/verify.py results/d6.txt                   # 手順を分数で再生して確かめる
python3 tools/bfs_check.py results/d6.txt 4              # 別実装の全探索と照合
python3 tools/targets.py                                 # v2 の目標（mpmath 50 桁）
LAST=1 ./src/alg 5 0x7F results/targets.txt > results/alg5last.txt
python3 tools/certify.py results/targets.txt results/alg5last.txt          # 60 桁で再生して認証
RFRULES=1 PTS=bench/targets_random.txt PTSOUT=bench/random5rf.txt ./src/alg 5 0x7F
python3 tools/certify.py results/targets.txt bench/random5rf.txt points rf   # RF の規則も各手で確認
LAST=1 ./src/pinch 5 0x5F results/targets_q64.txt > results/pinch5last.txt   # v3: 折ったままの印あり
python3 tools/certify_pinch.py results/targets_q64.txt results/pinch5last.txt
python3 tools/pinch_check.py results/targets_q64.txt results/pinch5last.txt 4   # 別実装の全探索と照合
PINCHX=1 ./src/pinch 5 0x5F results/targets_q64.txt > results/pinchx5.txt     # 折り線との交点の印も（約2時間半）
```
Python の道具は `mpmath`（v2）、`numpy`・`scipy`（地図）を使います。

### ReferenceFinder との比較
```sh
git clone https://github.com/bugfolder/ReferenceFinder.git ext/rf-orig && ./build.sh
./bench/rfbench bench/targets_random.txt > bench/rf_random.txt
python3 bench/compare.py bench/rf_random.txt "全探索=bench/ours5rf_L1.txt"
```

### 結果のページ
```sh
python3 tools/describe.py results/d6.txt results/desc.json 40
python3 tools/describe_alg.py points bench/lattice5rf.txt bench/lattice5rf_desc.json
python3 tools/describe_alg.py targets results/targets.txt results/alg5last.txt bench/alg5_desc.json
python3 tools/build_web.py results/desc.json 6 40 bench/lattice5rf_desc.json 5 bench/vs_random.json bench/alg5_desc.json results/targets.txt
npm install && node tools/e2e.mjs                        # web/dist/index.html を確認
```

## ファイル
- `REPORT.md` — 目的、先行研究との違い、モデル、方法、検証、結果。
- `paper/paper.md` — 英語の論文草稿（図は `paper/figures.py`）。
- `PLAN.md` — 開発の記録。
- `results/` — 探索の出力（6 回の全結果は `results/d6.txt.gz`、大きな格子ファイルは含まない）。`bench/` — ReferenceFinder との比較。

## 作成について
この研究は、Claude Code（Anthropic の Claude）が自律的に設計・実装・検証しました。

## ライセンス
MIT（`LICENSE`）。ただし `bench/rfbench.cpp` は ReferenceFinder（GPL v2）と一緒にビルドするため GPL-2.0-or-later です。
ReferenceFinder 自体はこのリポジトリに含みません。
