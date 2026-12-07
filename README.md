# origami-lab — 紙を等分する最短の折り方

正方形の紙の辺の p/q の位置に、何回折れば線（または印）をつけられるか。
その最少回数を、すべての折り方を正確な分数で調べて求めます。
最短の折り方は、図つきの手順として見られます。

- **モデル**: 折って開くたびに折り線が1本増えます。使えるのは、紙の縁と折り線、およびそれらの交点だけです。
  - 折り方は、藤田（Huzita）・Justin の公理のうち答えが有理数になるもの（O1〜O5、O7）です。
  - 動かした点の行き先は、紙の上になければなりません。
- **目標**:
  - 線: 辺に平行な折り線が位置 p/q にある。
  - 印: 最後の折り線が辺と p/q で交わる。
  - n等分: k/n の折り線がすべてそろう。
- **最少性**: 6回まではすべての状態を調べます。辺に平行な線と n等分は、7回目まで調べます。

## 使い方
```sh
conda create -p ~/.local/opt/gmp -c conda-forge gmp   # GMP（あふれたときの正確な計算）
./build.sh
./src/search -4                                         # 自己検査（対称性）
./src/search 6 1024 0x7F last > results/d6.txt          # 6回まで全部 + 辺に平行な線は7回目まで
python3 tools/verify.py results/d6.txt                  # 手順を分数で再生して確かめる
python3 tools/bfs_check.py results/d6.txt 4             # 別実装の全探索と照合（4回まで）
python3 tools/analyze.py results/d6.txt 6               # 要約
python3 tools/describe.py results/d6.txt results/desc.json 40 && python3 tools/build_web.py results/desc.json 6 40
node tools/e2e.mjs
```

詳しくは REPORT.md、再開用のメモは PLAN.md にあります。
