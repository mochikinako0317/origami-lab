"""Independent check of src/alg (all operations incl. O6) in float64, depth <= D, no symmetry reduction.
O6 is found differently: scan the crease angle, the offset is fixed by putting p1 on l1, and roots of
"distance of p2's image to l2" are bracketed and bisected.
Usage: python tools/alg_check.py results/targets.txt alg_output.txt D"""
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


def moves(L):
    P = []
    for l, m in itertools.combinations(L, 2):
        p = meet(l, m)
        if p and all(math.dist(p, q) > TOL for q in P):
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
    for p1 in P:
        for l1 in L:
            if abs(dist(p1, l1)) < TOL:
                continue
            for p2 in P:
                if p2 == p1:
                    continue
                for l2 in L:
                    if abs(dist(p2, l2)) < TOL:
                        continue
                    out += o6(p1, l1, p2, l2)
    keys = {key(l) for l in L}
    res = {}
    for m in out:
        if m and crosses(m) and key(m) not in keys:
            res.setdefault(key(m), m)
    return list(res.values())


T = [ln.split() for ln in open(sys.argv[1])]
T = [(n, k, float(v)) for n, k, v in T]
D = int(sys.argv[3])
best = {}
fpos = lambda t: min(t, 1 - t)


def fdir(phi):
    phi %= 1
    phi = min(phi, 1 - phi)
    return min(phi, 0.5 - phi)


level = [()]
for d in range(1, D + 1):
    nxt = {}
    for st in level:
        L = EDGES + list(st)
        for m in moves(L):
            axis = abs(m[0]) < 1e-12 or abs(m[1]) < 1e-12
            pos = fpos(m[2] / m[1] if abs(m[0]) < 1e-12 else m[2] / m[0]) if axis else None
            dr = fdir(math.atan2(-m[0], m[1]) / math.pi)
            marks = [fpos(v) for e in EDGES if (p := meet(m, e)) for v in p]
            for n, k, v in T:
                if k == 'dir':
                    if abs(dr - v) < 1e-8:
                        best.setdefault((n, 'line'), d)
                    continue
                if axis and abs(pos - v) < 1e-8:
                    best.setdefault((n, 'crease'), d)
                if any(x > 1e-9 and abs(x - v) < 1e-8 for x in marks):
                    best.setdefault((n, 'mark'), d)
            if d < D:
                nxt.setdefault(tuple(sorted(key(l) for l in st + (m,))), st + (m,))
    level = list(nxt.values())
    print(f'depth {d}: {len(level)} states', flush=True)
eng = {}
for ln in open(sys.argv[2]):
    f = ln.split()
    if int(f[3]) != -1 and int(f[3]) <= D:
        eng[(f[0], f[2])] = int(f[3])
bad = [(k, best.get(k), eng.get(k)) for k in set(best) | set(eng) if best.get(k) != eng.get(k)]
print(f'{len(best)} targets reached within {D} folds; mismatches: {len(bad)}', sorted(bad)[:10])
sys.exit(1 if bad else 0)
