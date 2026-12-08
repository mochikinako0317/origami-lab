# 折り紙 n 等分の最短手順 — 計画と進捗（再開用）

## 問い
正方形の紙に、辺に平行で位置 p/q の折り線を作るには、最少で何回折ればよいか。
- モデル: 折り線と、その交点だけを使う（ReferenceFinder と同じ「折り線モデル」）。紙の縁も線とみなす。
- 操作: Huzita–Justin の O1（2点を通る）、O2（2点を重ねる）、O3（2直線を重ねる）、O4（点を通り直線に垂直）、
  O5（点を通り、別の点を直線に重ねる）、O7（点を直線に重ね、別の直線に垂直）。いずれも結果が有理数になるものだけ使う。
- 物理的な制約: O5/O7 で動かした点の行き先は紙の上（閉じた正方形）になければならない（2026-12-07 に追加。最初は直線の延長上も許していた）。
- 目標: crease（辺に平行な折り線が位置 t）、mark（最後の折り線が辺と交わる点が位置 t）、split（k/n の折り線がすべてそろう）。t は min(t, 1-t) で記録。
  O6（三次方程式）は使わない。
- 最少性は、このモデルの中での全探索で示す。

## 段階
1. [x] Python 試作（tools/proto.py）: 4回まで 7,765 状態、5回で 23,492 分数。1/3・1/5 は 4 回、1/7 は 5 回。
2. [x] C++ 探索エンジン（src/search.cpp, src/big.hpp, build.sh）: 128bit の速い道 + あふれたら GMP 有理数でやり直す。D4 対称で重複除去、OpenMP。
   - 最後の段は保存せずに列挙。`last` を付けると、辺に平行な折り線だけ 1 手深く（7手目）求める（O4/O2/O3/O7 の場合分け、増えた点・線だけ調べる）。
   - 自己検査: `./src/search -4`（対称像で手の数が同じ）、`FORCE_EXACT=1`（全部 GMP）で速い道と同じ結果になること（5手+1で 101,574 件一致）。
   - GMP: `conda create -p ~/.local/opt/gmp -c conda-forge gmp`
3. [ ] 結果表（q ≤ 64 の全 p/q の最少回数）と最適手順。既知の方法（2進法、対角線交差法、芳賀の定理）と比較。
4. [x] 独立検証: tools/verify.py（手順を Fraction で再生し、各折りがどの公理で作れるかを示す）、tools/bfs_check.py（別実装の全探索、対称の除去なし。4手まで完全一致）。
5. [ ] 手順の文章化（点に名前をつけ、「A を B に合わせて折る」など）と図。
6. [ ] ページ: n を入れると最短手順を一歩ずつ図で見せる。E2E。
7. [ ] REPORT、AUTONOMOUS_PROJECTS.md、メモリ。

## 進捗 2026-12-08
- バグと修正: 平行線の中線の式が係数の倍率を無視していた／O5 の中間値があふれて手が黙って落ちていた（→ GMP）／直線の延長上に点を乗せていた（→ 紙の上だけ）。
- 発見: 2進法は最少ではない（1/16 は 3 回、1/64 は 4 回）。分母 64 以下の印は全部 5 回以内。
- 実行中: `./src/search 6 1024 0x7F last > results/d6.txt`（約 30〜60 分）。
- 次: analyze.py で要約 → describe.py → build_web.py → e2e → REPORT/README → artifact。折り方を制限した比較（OPS マスク）。

# v2 計画: 代数的な数の最短作図（O6 = Beloch の折りを含む）

## 問い
有理数の位置（v1）の次として、√2・√3・黄金比・∛2・角の三等分・正七角形・正九角形などを、最少で何回折れば作れるか。
- 調べた範囲では、O6 を含めて最短手順を全探索した研究は見つからなかった。
  - Messer の ∛2 は 3 等分（v1 で最少 5 回）に O6 を 1 回足したもの。
  - 正七角形には O6 が 1 回必要（Alperin、Geretschläger、arXiv 2608.13592 の braced heptagon など）。
- 新しさ: O6 を含む全折り方の数え上げで、目標ごとの**最少回数**を求める。
  - 点の行き先が紙の上にあるという物理的な制約を課す。
  - 見つけた手順は高精度で再計算し、目標の代数的な値と一致することを確かめる。

## 方法
- 数値: long double（64bit 仮数）で幾何を計算する。重複は 2^-36 の格子に丸めたハッシュで除く。
  - 近すぎる別々の点が同じとみなされる危険があるので、仮定として明記する。
  - 見つけた手順は mpmath の 100 桁で再生する（O6 の根は近いものを選ぶ）。
- 操作: O1〜O7 すべて。
  - O3 は二等分線を 2 本とも、O5 は 2 解とも使う。
  - O6 は 3 次式の実根で、p1 の像を l1 上で t とおくと、p2 の像と l2 の距離 × |n|² が t の 3 次式になる。
  - O5/O6/O7 の像はすべて紙の上にあること。
- 目標:
  - (a) 折り線の向き kπ/n（n = 3..18）。
  - (b) 辺に平行な線・辺の上の印の位置: √2−1, 1/√2, 2−√3, 1/√3, √3−1, φ−1, 2−φ, ∛2−1, 1/∛2, 1/(1+∛2), ∛3−1, 1/∛3 ...
  - (c) 正多角形: 紙の中に、正 n 角形の 1 辺と 1 つの角を表す 2 本の折り線がそろう。
- 規模: O6 は状態ごとに P²L² 通りある。深さ 4 までを全探索し、5 手目は目標に関係する手だけを調べる。

## 段階
1. [ ] src/alg.cpp: long double 探索（全操作、O6、紙の上の制約、対称での重複除去）。
2. [ ] 自己検査: 有理数だけに制限すると v1 と同じ結果になる（O3 の無理数の二等分線と O6 を切ったとき）。
3. [ ] 目標表（角度・長さ）と最短手順。既知の作図（Messer の ∛2、Abe の三等分、七角形）との比較。
4. [ ] 100 桁での再生と検証（tools/certify.py）。
5. [ ] 「折り目の地図」: 正方形の各点に ε 以内で届くまでの最少回数の熱地図（ReferenceFinder との比較）。
6. [ ] ページと REPORT v2。

## 進捗 2026-12-08（v2 と ReferenceFinder 比較）
- v2 エンジン src/alg.cpp（long double、O1〜O7、O6 は 3 次式）:
  - 自己検査: tools/alg_check.py（float64、O6 を角度走査で別に解く）で 3 手まで完全一致（42 目標）。
  - tools/certify.py（60 桁で再生、目標を 1e-35 で確認）: 3 手の 42 件すべて合格。
- 発見: O6 を使うと有理数でも短くなる（1/9 の線: 5 回 → 3 回）。
- ReferenceFinder 比較（ユーザー許可済み: ext/rf-orig のコンパイルとローカル実行）:
  - bench/rfbench.cpp で RF のデータベースを直接走査し、rank ≤ k の最良誤差を求める（同じ乱数 1000 点 bench/targets_random.txt）。
  - こちら: GRID=… で 16384² の格子に「その点に届く最少回数」を書き、bench/nearest で求める。
  - RFRULES=1: RF と同じ規則（見える点・線だけ動かす、細いフラップ禁止、交わる角 ≥ 20°）。
  - 4 回まで: 誤差の中央値 6.8e-4（RF は rank 4 で 1.46e-2、rank 6 で 1.35e-3）。ε = 0.005 に届く平均回数: RF 5.39、こちら 3.85。
  - 理由: RF の rank は線ごとに祖先を数え直す（木）。実際の紙では折り線を使い回せる（DAG）。加えて全数え上げ。
  - 点の手順は PTS=… PTSOUT=… で出し、`certify.py … points rf` で RF 規則も含めて 60 桁で確かめる（20 件合格）。
- 実行中: `RFRULES=1 GRID=results/grid5rf.bin ./src/alg 5 …`、`./src/search 6 1024 0x7F last`。

## 進捗 2026-12-08 午後
- 点の目標: PTS/PTSOUT（4 回目以降は近くのバケットだけ調べる。半径を超えたら警告）。乱数 1000 点・格子 1,326 点の 5 回までの手順 11,630 件を `certify.py … points rf` で認証。
- O6 の重解（接する場合）は long double で 1e-10 しか合わない → certify はその手と以降を 1e-8 で照合し、60 桁の正確な線で再生。
- ReferenceFinder 比較の最終値（乱数 1000 点、全点手順つき）: bench/vs_random.json、REPORT の表。
- 代数的な目標: results/alg5last.txt（LAST=1 で辺に平行な線を 6 回まで）。立方根・七角形の線は 6 回。
- ページ: 好きな点（格子 5 回、RF 規則）、分数にならない長さと角度、RF との比較グラフを追加。build:
  `python3 tools/build_web.py DESC.json MAXD 40 bench/lattice5rf_desc.json 5 bench/vs_random.json bench/alg5_desc.json results/targets.txt`
- 折り方の制限（5 回＋1、分母 ≤ 64）: results/d5_ops*.txt。印が 5 回で届く数: 全部 630、O1–O4 602、O1–O5 626、O1–O4+O7 621、O2 のみ 212。
- 残り: d6 の完了 → verify/analyze/describe(MAXD 6) → ページ再構築 → e2e → 公開 → REPORT の v1 結果。

## 進捗 2026-12-08 夕方
- d6（6 回全探索＋線・等分は 7 回）完了: 5 時間 26 分。verify.py で 314,190 件すべて合格（40 分）、bfs_check 4 回まで一致。results/d6.txt.gz。
- 等分の最少: 3→5、4→3、5・6・8→7、7 と 9 以上は ≥ 8。
- 線の比較（ReferenceFinder の線の参照）: bench/lines5rf.txt、bench/lines_stats.py。4,998/5,000 認証。
- 接する O5/O6 の重解で既存の線と 1e-10 ずれた折り線を新しい線と数えていた → 1e-8 以内は同じ線として捨てる（結果は不変を確認）。
- 重複除去の格子の頑健性（ALG_GRIDBITS/ALG_TOL）: 最少回数は不変。
- 論文草稿 paper/paper.md と図（paper/figures.py）。GitHub: https://github.com/mochikinako0317/origami-lab
- ページ再公開（version 1796702578-4e0e）。
- 次の候補: 7 回の全探索は状態数（6 回の格納で約 2〜3 億）とメモリの点で現状の 15 GB では難しい。v2 の 6 回も同様。

## 進捗 2026-12-08 夜（v3: 折ったままの印）
- src/pinch.cpp、tools/certify_pinch.py、tools/pinch_check.py、tools/describe_pinch.py。結果 results/pinch5*.txt、desc_pinch.json。ページに「折ったまま印をつけてもよい」（PINCH=results/desc_pinch.json で build_web）。
- 等分（SPLIT=1 LAST=1、5+1 回）: 3→4、4→3、6→6。results/pinch_split6.txt（3 件認証済み）。ページにも等分を追加。
- pinch_check（許容誤差 1e-10、630 個、4 回）: 不一致 0 件。ページ再公開済み（2026-12-08）。
- 2026-12-08 PINCHX（折り返した縁 × 既存の折り線の印）: pinch.cpp に子のその場重複除去（スレッドごと）と印の再計算（marks_of）を入れてメモリ 1.4 GB に。5 回の全探索 2h22m（results/pinchx5.txt）。q ≤ 64 の線・印がすべて 5 回以内、平均 線 4.63・印 3.91。60 桁認証 1,260/1,260。describe_pinch に「折り返した縁が折り線kと交わる所」。次: q ≤ 20 の 4 回照合の結果、SPLIT+PINCHX（results/pinchx_split6*）、ページのデータを desc_pinchx.json に切り替え。
- 2026-12-09 PINCHX: q ≤ 20 の 4 回照合 0 件不一致。SPLIT+PINCHX は等分の回数が変わらない（8h06m）。ページの印モードを desc_pinchx.json に切り替え（build_web の引数は desc6.json 6 40 bench/lattice5rf_desc.json 5 bench/vs_all.json bench/alg5_desc.json results/targets.txt）。
