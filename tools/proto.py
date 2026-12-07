"""Prototype: BFS over sets of creases in the unit square, exact rationals, rational Huzita-Justin folds."""
from fractions import Fraction as Q
import itertools, sys, time

# line: a x + b y = c, normalised (gcd-free integers via fractions, first nonzero of (a,b) positive, scaled so that it is 1)
def L(a, b, c):
    a, b, c = Q(a), Q(b), Q(c)
    s = a if a != 0 else b
    return (a / s, b / s, c / s)

EDGES = [L(0, 1, 0), L(0, 1, 1), L(1, 0, 0), L(1, 0, 1)]

def inter(l1, l2):
    a1, b1, c1 = l1; a2, b2, c2 = l2
    d = a1 * b2 - a2 * b1
    if d == 0: return None
    x, y = (c1 * b2 - c2 * b1) / d, (a1 * c2 - a2 * c1) / d
    if 0 <= x <= 1 and 0 <= y <= 1: return (x, y)
    return None

def line_through(p, q):
    if p == q: return None
    (x1, y1), (x2, y2) = p, q
    return L(y2 - y1, x1 - x2, (y2 - y1) * x1 + (x1 - x2) * y1)

def bisector(p, q):  # fold p onto q
    if p == q: return None
    (x1, y1), (x2, y2) = p, q
    return L(x2 - x1, y2 - y1, (x2 * x2 + y2 * y2 - x1 * x1 - y1 * y1) / 2)

def perp_through(l, p):  # O4
    a, b, _ = l
    return L(-b, a, -b * p[0] + a * p[1])

def reflect_pt(p, l):
    a, b, c = l
    t = (a * p[0] + b * p[1] - c) / (a * a + b * b)
    return (p[0] - 2 * a * t, p[1] - 2 * b * t)

def crosses(l):  # line passes through the interior of the square
    pts = {inter(l, e) for e in EDGES} - {None}
    return len(pts) >= 2

def moves(lines, pts):
    out = set()
    P = list(pts)
    for p, q in itertools.combinations(P, 2):
        out.add(line_through(p, q)); out.add(bisector(p, q))
    for l in lines:
        for p in P:
            out.add(perp_through(l, p))
    # O3 between two lines: bisectors, keep only rational ones (parallel / perpendicular / 45-degree)
    for l1, l2 in itertools.combinations(lines, 2):
        a1, b1, _ = l1; a2, b2, _ = l2
        if a1 * b2 - a2 * b1 == 0:  # parallel: midline
            c1 = l1[2]; c2 = l2[2] * (a1 / a2 if a2 != 0 else b1 / b2)
            out.add(L(a1, b1, (c1 + c2) / 2))
    # O7: fold p onto line l1, crease perpendicular to l2 -> crease perpendicular to l2 through midpoint of p and its image
    for l1 in lines:
        for l2 in lines:
            a2, b2, _ = l2
            for p in P:
                # crease direction perpendicular to l2 means crease normal parallel to l2's direction (−b2, a2)
                na, nb = -b2, a2
                # p moves along normal (na, nb): p + t*(na,nb) on l1
                a1, b1, c1 = l1
                den = a1 * na + b1 * nb
                if den == 0: continue
                t = (c1 - a1 * p[0] - b1 * p[1]) / den
                if t == 0: continue
                m = (p[0] + t * na / 2, p[1] + t * nb / 2)
                out.add(L(na, nb, na * m[0] + nb * m[1]))
    out.discard(None)
    return {l for l in out if l not in lines and crosses(l)}

def points(lines):
    ps = set()
    for l1, l2 in itertools.combinations(lines, 2):
        p = inter(l1, l2)
        if p is not None: ps.add(p)
    return ps

SYM = [lambda x, y: (x, y), lambda x, y: (1 - x, y), lambda x, y: (x, 1 - y), lambda x, y: (1 - x, 1 - y),
       lambda x, y: (y, x), lambda x, y: (1 - y, x), lambda x, y: (y, 1 - x), lambda x, y: (1 - y, 1 - x)]

def canon(creases):
    best = None
    for g in SYM:
        im = []
        for l in creases:
            # image of a line: map two points on it
            a, b, c = l
            if b != 0: p1, p2 = (Q(0), c / b), (Q(1), (c - a) / b)
            else: p1, p2 = (c / a, Q(0)), (c / a, Q(1))
            im.append(line_through(g(*p1), g(*p2)))
        k = tuple(sorted(im))
        if best is None or k < best: best = k
    return best

def target(l):
    """If the crease is parallel to an edge, its position (min(t, 1−t))."""
    a, b, c = l
    if b == 0: t = c / a
    elif a == 0: t = c / b
    else: return None
    return min(t, 1 - t) if 0 < t < 1 else None

maxd = int(sys.argv[1]) if len(sys.argv) > 1 else 3
level = {canon(()): ()}
best = {}
viap = {}
t0 = time.time()
for d in range(1, maxd + 1):
    nxt = {}
    for creases in level.values():
        lines = list(EDGES) + list(creases)
        pts = points(lines)
        for (px, py) in pts:  # one more fold (perpendicular to an edge through the point) makes the crease
            for t in (px, py):
                t = min(t, 1 - t)
                if 0 < t and (t not in viap or viap[t] > d):
                    viap[t] = d
        for m in moves(lines, pts):
            t = target(m)
            if t is not None and t not in best:
                best[t] = (d, creases + (m,))
            if d < maxd:
                c = creases + (m,)
                k = canon(c)
                if k not in nxt: nxt[k] = c
    level = nxt
    print(f'depth {d}: states {len(level)}, fractions so far {len(best)}, {time.time() - t0:.1f}s', flush=True)
import json
for n in range(2, 41):
    t = Q(1, n)
    print(n, best.get(t, (None,))[0], 'via point:', viap.get(t, 99) + 1 if t in viap else None)
cov = {q: sum(1 for p in range(1, q) if __import__('math').gcd(p, q) == 1 and min(Q(p, q), 1 - Q(p, q)) in best) for q in range(2, 33)}
print('coverage of p/q by <= maxd folds:', cov)
