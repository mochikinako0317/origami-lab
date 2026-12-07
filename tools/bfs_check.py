"""Independent exhaustiveness check: a separate breadth-first search in exact Fractions (own move generator, no
state deduplication by symmetry) must give the same minimal fold counts as src/search up to depth D.
Usage: python tools/bfs_check.py results/d5.txt 4"""
import sys, itertools
from fractions import Fraction as Q
sys.path.insert(0, 'tools')
from verify import norm, EDGES, meet, fold_onto, reflect, sqrt_q, crosses, parse


def moves(lines):
    pts = sorted({p for l, m in itertools.combinations(lines, 2) if (p := meet(l, m)) is not None})
    out = set()
    for p, q in itertools.combinations(pts, 2):
        out.add(norm(q[1] - p[1], p[0] - q[0], (q[1] - p[1]) * p[0] + (p[0] - q[0]) * p[1]))  # O1
        out.add(fold_onto(p, q))  # O2
    for l in lines:
        for p in pts:
            out.add(norm(-l[1], l[0], -l[1] * p[0] + l[0] * p[1]))  # O4
    for l, m in itertools.combinations(lines, 2):  # O3
        (a1, b1, c1), (a2, b2, c2) = l, m
        if a1 * b2 - a2 * b1 == 0:
            k = (a2 / a1) if a1 != 0 else (b2 / b1)
            out.add(norm(2 * a1, 2 * b1, c1 + c2 / k))
        else:
            n1, n2 = sqrt_q(a1 * a1 + b1 * b1), sqrt_q(a2 * a2 + b2 * b2)
            r = sqrt_q((a1 * a1 + b1 * b1) * (a2 * a2 + b2 * b2))
            if r is not None:
                N1 = a1 * a1 + b1 * b1
                for s in (1, -1):  # (l.x - c1)/|n1| = s (m.x - c2)/|n2|  ->  multiply by |n1||n2| = r
                    out.add(norm(a1 * r - s * a2 * N1, b1 * r - s * b2 * N1, c1 * r - s * c2 * N1))
    for p in pts:  # O5: through q, p onto l  (solve by brute force over the rational circle-line intersection)
        for q in pts:
            if p == q:
                continue
            R2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
            for l in lines:
                a, b, c = l
                # points X on l with |X - q|^2 = R2: param X = X0 + t (-b, a)
                X0 = (a * c / (a * a + b * b), b * c / (a * a + b * b))
                A = a * a + b * b
                B = 2 * (-b * (X0[0] - q[0]) + a * (X0[1] - q[1]))
                C = (X0[0] - q[0]) ** 2 + (X0[1] - q[1]) ** 2 - R2
                sd = sqrt_q(B * B - 4 * A * C)
                if sd is None:
                    continue
                for t in {(-B + sd) / (2 * A), (-B - sd) / (2 * A)}:
                    X = (X0[0] - b * t, X0[1] + a * t)
                    if X != p and 0 <= X[0] <= 1 and 0 <= X[1] <= 1:
                        out.add(fold_onto(p, X))
    for p in pts:  # O7
        for l1 in lines:
            for l2 in lines:
                nx, ny = -l2[1], l2[0]
                den = l1[0] * nx + l1[1] * ny
                if den == 0:
                    continue
                t = (l1[2] - l1[0] * p[0] - l1[1] * p[1]) / den
                X = (p[0] + t * nx, p[1] + t * ny)
                if t != 0 and 0 <= X[0] <= 1 and 0 <= X[1] <= 1:
                    out.add(fold_onto(p, X))
    out.discard(None)
    return {m for m in out if m not in lines and crosses(m)}


def targets(m, lines):
    cr, mk = set(), set()
    a, b, c = m
    if b == 0 or a == 0:
        t = c / (a if b == 0 else b)
        if 0 < t < 1:
            cr.add(min(t, 1 - t))
    for l in lines:
        p = meet(m, l)
        if p is not None and (p[0] in (0, 1) or p[1] in (0, 1)):
            mk |= {min(v, 1 - v) for v in p if 0 < v < 1}
    return cr, mk


D = int(sys.argv[2])
best = {'crease': {}, 'mark': {}, 'split': {}}
level = [tuple()]
for d in range(1, D + 1):
    nxt = set()
    for st in level:
        lines = list(EDGES) + list(st)
        for m in moves(lines):
            cr, mk = targets(m, lines)
            for t in cr:
                best['crease'].setdefault(t, d)
            for t in mk:
                best['mark'].setdefault(t, d)
            if m[0] == 0 or m[1] == 0:
                allp = st + (m,)
                for vert in (True, False):
                    pos = {l[2] / (l[0] if vert else l[1]) for l in allp if (l[1] == 0 if vert else l[0] == 0)}
                    for N in range(3, 13):
                        if all(Q(k, N) in pos for k in range(1, N)):
                            best['split'].setdefault(Q(1, N), d)
            if d < D:
                nxt.add(tuple(sorted(st + (m,))))
    level = list(nxt)
    print(f'depth {d}: {len(level)} states', flush=True)
eng = {'crease': {}, 'mark': {}, 'split': {}}
for tag, t, f, seq in parse(sys.argv[1]):
    if f <= D and t.denominator <= 1024:
        eng[tag][t] = f
bad = 0
for tag in best:
    mine = {t: f for t, f in best[tag].items() if t.denominator <= 1024}
    if mine != eng[tag]:
        diff = [(t, mine.get(t), eng[tag].get(t)) for t in set(mine) | set(eng[tag]) if mine.get(t) != eng[tag].get(t)]
        bad += len(diff)
        print(tag, 'MISMATCH', len(diff), sorted(diff)[:8])
    else:
        print(tag, f'{len(mine)} targets with <= {D} folds: identical minimal counts')
sys.exit(1 if bad else 0)
