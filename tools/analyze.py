"""Summaries of a result file -> markdown on stdout.
Usage: python tools/analyze.py results/d6.txt MAXD [ablation files as LABEL=path ...]"""
import sys, collections, math, itertools
from fractions import Fraction as Q
sys.path.insert(0, 'tools')
from verify import parse, explain, EDGES, meet

path, MAXD = sys.argv[1], int(sys.argv[2])
R = collections.defaultdict(dict)
SEQ = collections.defaultdict(dict)
for tag, t, f, seq in parse(path):
    R[tag][t] = f
    SEQ[tag][t] = seq

print(f'# 結果の要約（{MAXD}回まで）\n')
print('## 1/n\n')
print('| n | 線を1本 (1/n) | 印だけ (1/n) | n等分の線を全部 |')
print('|---|---|---|---|')
for n in range(2, 25):
    t = Q(1, n)
    g = lambda tag: str(R[tag][t]) if t in R[tag] else f'≥{MAXD + 1}'
    sp = '—' if n < 3 else g('split')
    print(f'| {n} | {g("crease")} | {g("mark")} | {sp} |')

print('\n## 届く分数の数（分母 ≤ 64、0 < p/q ≤ 1/2、既約）\n')
allf = [Q(p, q) for q in range(2, 65) for p in range(1, q // 2 + 1) if math.gcd(p, q) == 1]
print('| 回数 | 線 | 印 |')
print('|---|---|---|')
for d in range(1, MAXD + 1):
    c = sum(1 for t in allf if R['crease'].get(t, 99) <= d)
    m = sum(1 for t in allf if R['mark'].get(t, 99) <= d)
    print(f'| ≤{d} | {c} | {m} |')
print(f'| 全体 | {len(allf)} | {len(allf)} |')
for tag in ('crease', 'mark'):
    miss = [t for t in sorted(allf, key=lambda t: (t.denominator, t.numerator)) if t not in R[tag]]
    print(f'\n{tag}: {MAXD}回では届かない最小の分母: ' + ', '.join(str(t) for t in miss[:12]))

print('\n## 2進の分数（m/2^k）: 2進法の k 回より少なく折れるか\n')
better = []
for k in range(1, 7):
    for m in range(1, 2 ** (k - 1) + 1, 2):
        t = Q(m, 2 ** k)
        if t in R['crease'] and R['crease'][t] < k:
            better.append((t, R['crease'][t], k))
print('2進法より少ない線: ' + (', '.join(f'{t}（{a}回 < {k}回）' for t, a, k in better) if better else 'なし（すべて k 回が最少）'))

print('\n## 最短手順で使われる折り方\n')
RANK = {'O2': 0, 'O1': 1, 'O4': 2, 'O3': 3, 'O7': 4, 'O5': 5}
for tag in ('crease', 'mark', 'split'):
    need = collections.Counter()
    n = 0
    for t, seq in SEQ[tag].items():
        if t.denominator > 64:
            continue
        n += 1
        lines = list(EDGES)
        hard = set()
        for cr in seq:
            pts = {p for l, m in itertools.combinations(lines, 2) if (p := meet(l, m)) is not None}
            w = min((x[0] for x in explain(cr, lines, pts)), key=RANK.get)
            if w in ('O5', 'O7'):
                hard.add(w)
            lines.append(cr)
        need['O5/O7 を使う' if hard else '基本の折り方だけ'] += 1
    print(f'- {tag}: {n} 題のうち ' + '、'.join(f'{k} {v}' for k, v in need.items()))

if len(sys.argv) > 3:
    print('\n## 折り方を制限したとき（分母 ≤ 64 の分数のうち届く数）\n')
    print('| 使う折り方 | 線 | 印 | 1/3 線 | 1/5 線 | 1/7 線 |')
    print('|---|---|---|---|---|---|')
    for arg in sys.argv[3:]:
        label, p = arg.split('=')
        A = collections.defaultdict(dict)
        for tag, t, f, seq in parse(p):
            A[tag][t] = f
        c = sum(1 for t in allf if t in A['crease'])
        m = sum(1 for t in allf if t in A['mark'])
        g = lambda t: str(A['crease'][t]) if t in A['crease'] else '—'
        print(f'| {label} | {c} | {m} | {g(Q(1, 3))} | {g(Q(1, 5))} | {g(Q(1, 7))} |')
