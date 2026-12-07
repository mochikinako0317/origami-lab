"""Compare ReferenceFinder (rank <= k) with exhaustive search (<= k folds) on the same random target points.
Usage: python bench/compare.py rf_random.txt LABEL=ours.txt [LABEL=ours.txt ...] > table.md
Each file: "x y e1 e2 e3 e4 e5 e6" (best error with <= k folds / rank <= k; 9 or >1 = none)."""
import sys, statistics as st


def load(p):
    return [[min(float(v), 9) for v in ln.split()[2:8]] for ln in open(p)]


runs = [('ReferenceFinder', load(sys.argv[1]))] + [(a.split('=')[0], load(a.split('=')[1])) for a in sys.argv[2:]]
n = len(runs[0][1])
print(f'目標: 単位正方形内の一様乱数 {n} 点（同じ点を両方で使う）\n')
print('## k 回（RF は rank ≤ k）で届く最も近い点までの距離\n')
print('| 方法 | ' + ' | '.join(f'k={k} 中央値' for k in range(2, 7)) + ' |')
print('|---|' + '---|' * 5)
for name, R in runs:
    cells = []
    for k in range(1, 6):
        v = [r[k] for r in R]
        cells.append('—' if st.median(v) > 8 else f'{st.median(v):.2e}')
    print(f'| {name} | ' + ' | '.join(cells) + ' |')
print('\n| 方法 | ' + ' | '.join(f'k={k} 90%点' for k in range(2, 7)) + ' |')
print('|---|' + '---|' * 5)
for name, R in runs:
    cells = []
    for k in range(1, 6):
        v = sorted(r[k] for r in R)
        x = v[int(0.9 * len(v))]
        cells.append('—' if x > 8 else f'{x:.2e}')
    print(f'| {name} | ' + ' | '.join(cells) + ' |')
print('\n## 誤差 ε 以内に届くのに必要な回数（全点の平均。6 回で届かない点は 7 として数え、その割合も示す）\n')
eps_list = [0.01, 0.005, 0.002, 0.001]
print('| 方法 | ' + ' | '.join(f'ε={e}' for e in eps_list) + ' |')
print('|---|' + '---|' * len(eps_list))
for name, R in runs:
    cells = []
    for e in eps_list:
        need = [next((k + 1 for k in range(6) if r[k] <= e), 7) for r in R]
        miss = sum(1 for x in need if x == 7) / len(need)
        avail = max(k + 1 for k in range(6) if R[0][k] < 9) if R else 6
        cells.append(f'{st.mean(need):.2f}（未達 {miss:.0%}）')
    print(f'| {name} | ' + ' | '.join(cells) + ' |')
