"""Line comparison: ReferenceFinder (rank <= k) vs exhaustive search (<= k folds), with RF's worst-case endpoint error.
The four edges count as 0-fold lines on both sides (ReferenceFinder lists them as rank 0).
Usage: python bench/lines_stats.py bench/rf_lines.txt ours_lines.txt [N]"""
import sys, math, statistics as st


def clip(x1, y1, x2, y2):
    a, b = y2 - y1, x1 - x2
    c = a * x1 + b * y1
    P = []
    for (ea, eb, ec) in [(0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1)]:
        det = a * eb - b * ea
        if abs(det) < 1e-15:
            continue
        x, y = (c * eb - b * ec) / det, (a * ec - c * ea) / det
        if -1e-9 <= x <= 1 + 1e-9 and -1e-9 <= y <= 1 + 1e-9 and all(math.hypot(x - p[0], y - p[1]) > 1e-9 for p in P):
            P.append((x, y))
    return max(((p, q) for p in P for q in P), key=lambda t: math.hypot(t[0][0] - t[1][0], t[0][1] - t[1][1]))


def lerr(u, t):
    (u1, u2), (a, b) = u, t
    d = lambda p, q: math.hypot(p[0] - q[0], p[1] - q[1])
    return min(max(d(u1, a), d(u2, b)), max(d(u1, b), d(u2, a)))


EDGES = [((0, 0), (1, 0)), ((0, 1), (1, 1)), ((0, 0), (0, 1)), ((1, 0), (1, 1))]
rf = [list(map(float, l.split())) for l in open(sys.argv[1])]
N = int(sys.argv[3]) if len(sys.argv) > 3 else len(rf)
rf = rf[:N]
ours, order = {}, []  # same target order as the RF file
for l in open(sys.argv[2]):
    f = l.split()
    key = tuple(f[:4])
    if key not in ours:
        order.append(key)
    ours.setdefault(key, {})[int(f[4])] = float(f[5]) if f[5] != '-' else 9
K = max(max(v) for v in ours.values())
E_rf, E_us = [], []
for i, r in enumerate(rf):
    t = clip(*r[:4])
    e0 = min(lerr(e, t) for e in EDGES)
    o = ours[order[i]]
    assert all(abs(float(a) - b) < 1e-5 for a, b in zip(order[i], r[:4]))
    best, cur = [], e0
    for k in range(1, K + 1):
        cur = min(cur, o.get(k, 9))
        best.append(cur)
    E_us.append(best)
    E_rf.append(r[4:10])
print(f'{N} random target lines (two uniform points on different edges)')
print('| k | ' + ' | '.join(str(k) for k in range(1, 7)) + ' |')
print('|---|' + '---|' * 6)
print('| ReferenceFinder | ' + ' | '.join(f'{st.median(r[k] for r in E_rf):.3g}' for k in range(6)) + ' |')
print('| exhaustive | ' + ' | '.join(f'{st.median(r[k] for r in E_us):.3g}' if k < K else '—' for k in range(6)) + ' |')
for eps in (0.01, 0.005, 0.002, 0.001):
    a = [next((k + 1 for k in range(6) if r[k] <= eps), 7) for r in E_rf]
    b = [next((k + 1 for k in range(K) if r[k] <= eps), K + 1) for r in E_us]
    print(f'eps {eps}: RF mean {st.mean(a):.2f} (not reached {a.count(7)}), exhaustive mean {st.mean(b):.2f} (not reached {b.count(K + 1)})')
