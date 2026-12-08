"""Independent check of src/pinch (pinch marks; operations O1-O5, O7) in float64, depth <= D, no symmetry reduction.
Pinch marks are found by polygon clipping: the square is cut by the crease into the moving and the stationary polygon;
the moving polygon's boundary pieces that lie on the paper's edge are reflected and crossed with the stationary
polygon's pieces on the paper's edge.
Targets match within 1e-10 (1e-8 let a near miss through: an irrational 4-fold mark 4.7e-9 from 2/59).
Usage: python tools/pinch_check.py targets.txt pinch_output.txt D   (run src/pinch with ops 0x5F)"""
import sys, math, itertools
TOL = 1e-9


def mk(a, b, c):
    n = math.hypot(a, b)
    if n < 1e-12:
        return None
    a, b, c = a / n, b / n, c / n
    if abs(b) < 1e-13:
        b = 0.0
        if a < 0:
            a, c = -a, -c
    elif b < 0:
        a, b, c = -a, -b, -c
    return (a, b, c)


def key(l):
    return tuple(round(v * 1e7) for v in l)


EDGES = [mk(0, 1, 0), mk(0, 1, 1), mk(1, 0, 0), mk(1, 0, 1)]
on = lambda p: -TOL < p[0] < 1 + TOL and -TOL < p[1] < 1 + TOL


def meet(l, m):
    d = l[0] * m[1] - m[0] * l[1]
    if abs(d) < 1e-11:
        return None
    p = ((l[2] * m[1] - m[2] * l[1]) / d, (l[0] * m[2] - m[0] * l[2]) / d)
    return p if on(p) else None


def bis(p, q):
    if math.dist(p, q) < TOL:
        return None
    return mk(q[0] - p[0], q[1] - p[1], (q[0] ** 2 + q[1] ** 2 - p[0] ** 2 - p[1] ** 2) / 2)


def refl(p, l):
    t = l[0] * p[0] + l[1] * p[1] - l[2]
    return (p[0] - 2 * l[0] * t, p[1] - 2 * l[1] * t)


dist = lambda p, l: l[0] * p[0] + l[1] * p[1] - l[2]


def crosses(l):
    v = [-l[2], l[0] - l[2], l[1] - l[2], l[0] + l[1] - l[2]]
    return min(v) < -TOL and max(v) > TOL


def o6(p1, l1, p2, l2):
    """creases putting p1 on l1 and p2 on l2 (images on the paper)"""
    out = []

    def crease(th):
        nx, ny = math.cos(th), math.sin(th)
        # reflection of p1 across n.x = s lands on l1: p1 - 2 (n.p1 - s) n on l1 -> linear in s
        den = 2 * (l1[0] * nx + l1[1] * ny)
        if abs(den) < 1e-12:
            return None
        s = (l1[2] - l1[0] * p1[0] - l1[1] * p1[1] + 2 * (nx * p1[0] + ny * p1[1]) * (l1[0] * nx + l1[1] * ny)) / den
        return (nx, ny, s)

    def F(th):
        c = crease(th)
        if c is None:
            return None
        return dist(refl(p2, c), l2)
    N = 2000
    ths = [math.pi * k / N for k in range(N + 1)]
    vals = [F(t) for t in ths]
    for i in range(N):
        a, b, fa, fb = ths[i], ths[i + 1], vals[i], vals[i + 1]
        if fa is None or fb is None or abs(fa) > 1e3 or abs(fb) > 1e3:
            continue
        if fa == 0 or fa * fb < 0:
            for _ in range(80):
                m = (a + b) / 2
                fm = F(m)
                if fm is None:
                    break
                if fa * fm <= 0:
                    b, fb = m, fm
                else:
                    a, fa = m, fm
            c = crease((a + b) / 2)
            if c is None:
                continue
            l = mk(*c)
            if l and abs(dist(refl(p2, l), l2)) < 1e-9 and on(refl(p1, l)) and on(refl(p2, l)) and math.dist(refl(p1, l), p1) > TOL:
                out.append(l)
    return out


def moves(L, M=()):
    P = []
    for l, m in itertools.combinations(L, 2):
        p = meet(l, m)
        if p and all(math.dist(p, q) > TOL for q in P):
            P.append(p)
    for p in M:
        if all(math.dist(p, q) > TOL for q in P):
            P.append(p)
    out = []
    for p, q in itertools.combinations(P, 2):
        out += [mk(q[1] - p[1], p[0] - q[0], (q[1] - p[1]) * p[0] + (p[0] - q[0]) * p[1]), bis(p, q)]
    for l in L:
        out += [mk(-l[1], l[0], -l[1] * p[0] + l[0] * p[1]) for p in P]
    for l, m in itertools.combinations(L, 2):
        if abs(l[0] * m[1] - m[0] * l[1]) < 1e-11:
            if abs(l[2] - m[2]) > TOL:
                out.append(mk(l[0], l[1], (l[2] + m[2]) / 2))
        else:
            out += [mk(l[0] - m[0], l[1] - m[1], l[2] - m[2]), mk(l[0] + m[0], l[1] + m[1], l[2] + m[2])]
    for p in P:
        for q in P:
            if p == q:
                continue
            for l in L:  # O5 via the circle around q
                d = dist(q, l)
                h2 = math.dist(p, q) ** 2 - d * d
                if h2 < -1e-12:
                    continue
                h = math.sqrt(max(h2, 0))
                f = (q[0] - l[0] * d, q[1] - l[1] * d)
                for s in (-1, 1):
                    X = (f[0] - s * l[1] * h, f[1] + s * l[0] * h)
                    if on(X) and math.dist(X, p) > TOL:
                        out.append(bis(p, X))
    for p in P:
        for l1 in L:
            for l2 in L:  # O7
                nx, ny = -l2[1], l2[0]
                den = l1[0] * nx + l1[1] * ny
                if abs(den) < 1e-12:
                    continue
                t = (l1[2] - l1[0] * p[0] - l1[1] * p[1]) / den
                X = (p[0] + t * nx, p[1] + t * ny)
                if abs(t) > 1e-12 and on(X):
                    out.append(bis(p, X))
    keys = {key(l) for l in L}
    res = {}
    for m in out:
        if m and crosses(m) and key(m) not in keys:
            res.setdefault(key(m), m)
    return list(res.values())



SQ = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]


def clip_poly(poly, l, s):  # keep s * (a x + b y - c) >= 0
    out = []
    f = lambda p: s * (l[0] * p[0] + l[1] * p[1] - l[2])
    for i in range(len(poly)):
        p, q = poly[i], poly[(i + 1) % len(poly)]
        fp, fq = f(p), f(q)
        if fp >= 0:
            out.append(p)
        if (fp >= 0) != (fq >= 0):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def on_boundary(p, q):  # the piece p-q lies on an edge of the paper
    return any(abs(p[i] - v) < 1e-9 and abs(q[i] - v) < 1e-9 for i in (0, 1) for v in (0.0, 1.0))


def cross(p1, p2, q1, q2):
    rx, ry, sx, sy = p2[0] - p1[0], p2[1] - p1[1], q2[0] - q1[0], q2[1] - q1[1]
    den = rx * sy - ry * sx
    if abs(den) < 1e-14:
        return None
    t = ((q1[0] - p1[0]) * sy - (q1[1] - p1[1]) * sx) / den
    u = ((q1[0] - p1[0]) * ry - (q1[1] - p1[1]) * rx) / den
    if -1e-9 <= t <= 1 + 1e-9 and -1e-9 <= u <= 1 + 1e-9:
        return (p1[0] + t * rx, p1[1] + t * ry)
    return None


import os
PINCHX = os.environ.get('PINCHX') is not None


def pinch(m, side, creases=()):
    s = 1 if side == 1 else -1
    mov, sta = clip_poly(SQ, m, s), clip_poly(SQ, m, -s)
    pieces = lambda poly: [(poly[i], poly[(i + 1) % len(poly)]) for i in range(len(poly)) if on_boundary(poly[i], poly[(i + 1) % len(poly)]) and math.dist(poly[i], poly[(i + 1) % len(poly)]) > 1e-12]
    out = []
    for p, q in pieces(mov):
        rp, rq = refl(p, m), refl(q, m)
        for a, b in pieces(sta):
            x = cross(rp, rq, a, b)
            if x and abs(dist(x, m)) > 1e-9:
                out += [x, refl(x, m)]
    if PINCHX:  # a crease's piece inside the stationary polygon, crossed with the reflected moving edge pieces
        for l in creases:
            ends = []
            for i in range(len(sta)):
                p, q = sta[i], sta[(i + 1) % len(sta)]
                fp, fq = dist(p, l), dist(q, l)
                if abs(fp) < 1e-12:
                    ends.append(p)
                elif fp * fq < 0:
                    t = fp / (fp - fq); ends.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
            if len(ends) < 2:
                continue
            a, b = ends[0], ends[-1]
            for p, q in pieces(mov):
                x = cross(refl(p, m), refl(q, m), a, b)
                if x and abs(dist(x, m)) > 1e-9:
                    out += [x, refl(x, m)]
    return out


T = [ln.split() for ln in open(sys.argv[1])]
T = [(n, k, float(v)) for n, k, v in T if k == 'pos']
D = int(sys.argv[3])
best = {}
fpos = lambda t: min(t, 1 - t)
level = [((), ())]
for d in range(1, D + 1):
    nxt = {}
    for st, mks in level:
        L = EDGES + list(st)
        for m in moves(L, mks):
            axis = abs(m[0]) < 1e-12 or abs(m[1]) < 1e-12
            pos = fpos(m[2] / m[1] if abs(m[0]) < 1e-12 else m[2] / m[0]) if axis else None
            base = [fpos(v) for e in EDGES if (p := meet(m, e)) for v in p]
            for side in (1, 2):
                pm = pinch(m, side, st)
                marks = base + [fpos(p[1] if abs(p[0]) < 1e-9 or abs(p[0] - 1) < 1e-9 else p[0]) for p in pm
                                if min(abs(p[0]), abs(p[0] - 1), abs(p[1]), abs(p[1] - 1)) < 1e-9]
                for n, k, v in T:
                    if axis and abs(pos - v) < 1e-10:
                        best.setdefault((n, 'crease'), d)
                    if any(x > 1e-9 and abs(x - v) < 1e-10 for x in marks):
                        best.setdefault((n, 'mark'), d)
                if d < D:
                    nmk = mks + tuple(pm)
                    k2 = (tuple(sorted(key(l) for l in st + (m,))), tuple(sorted({(round(p[0], 7), round(p[1], 7)) for p in nmk})))
                    nxt.setdefault(k2, (st + (m,), nmk))
    level = list(nxt.values())
    print(f'depth {d}: {len(level)} states', flush=True)
names = {n for n, _, _ in T}
eng = {}
for ln in open(sys.argv[2]):
    f = ln.split()
    if f[0] in names and int(f[3]) != -1 and int(f[3]) <= D:
        eng[(f[0], f[2])] = int(f[3])
bad = [(k, best.get(k), eng.get(k)) for k in set(best) | set(eng) if best.get(k) != eng.get(k)]
print(f'{len(best)} targets reached within {D} folds; mismatches: {len(bad)}', sorted(bad)[:10])
sys.exit(1 if bad else 0)
