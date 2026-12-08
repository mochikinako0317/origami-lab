"""Replay src/alg output at 60 digits from the recorded ingredients (op, point/line indices, root) and check
(1) every replayed crease agrees with the search's long double crease, (2) images stay on the paper,
(3) the target value is hit to 1e-35. Usage: python tools/certify.py results/targets.txt alg_output.txt"""
import sys, re
from mpmath import mp, mpf, sqrt, atan2, pi, polyroots, fabs
mp.dps = 60
TOL = mpf('1e-25')


def mk(a, b, c):
    n = sqrt(a * a + b * b)
    a, b, c = a / n, b / n, c / n
    if fabs(b) < mpf('1e-40'):
        b = mpf(0)
        if a < 0:
            a, c = -a, -c
    elif b < 0:
        a, b, c = -a, -b, -c
    return (a, b, c)


EDGES = [mk(mpf(0), mpf(1), mpf(0)), mk(mpf(0), mpf(1), mpf(1)), mk(mpf(1), mpf(0), mpf(0)), mk(mpf(1), mpf(0), mpf(1))]
on = lambda p: -TOL < p[0] < 1 + TOL and -TOL < p[1] < 1 + TOL
dist = lambda p, l: l[0] * p[0] + l[1] * p[1] - l[2]


def meet(l, m):
    d = l[0] * m[1] - m[0] * l[1]
    if fabs(d) < mpf('1e-30'):
        return None
    p = ((l[2] * m[1] - m[2] * l[1]) / d, (l[0] * m[2] - m[0] * l[2]) / d)
    return (min(max(p[0], mpf(0)), mpf(1)), min(max(p[1], mpf(0)), mpf(1))) if on(p) else None


def points(L):
    P = []
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            p = meet(L[i], L[j])
            if p and all(fabs(p[0] - q[0]) > mpf('1e-20') or fabs(p[1] - q[1]) > mpf('1e-20') for q in P):
                P.append(p)
    return P


def bis(p, q):
    return mk(q[0] - p[0], q[1] - p[1], (q[0] ** 2 + q[1] ** 2 - p[0] ** 2 - p[1] ** 2) / 2)


def refl(p, l):
    t = dist(p, l)
    return (p[0] - 2 * l[0] * t, p[1] - 2 * l[1] * t)


def fold(op, ix, root, L, P, approx):
    i, j, k, l = ix
    if op == 1:
        p, q = P[i], P[j]
        return mk(q[1] - p[1], p[0] - q[0], (q[1] - p[1]) * p[0] + (p[0] - q[0]) * p[1]), []
    if op == 2:
        return bis(P[i], P[j]), []
    if op == 4:
        p, m = P[i], L[j]
        return mk(-m[1], m[0], -m[1] * p[0] + m[0] * p[1]), []
    if op == 3:
        a, b = L[i], L[j]
        if root == 0:
            return mk(a[0], a[1], (a[2] + b[2]) / 2), []
        s = -1 if root == 1 else 1
        return mk(a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]), []
    if op == 5:
        p, r, m = P[i], P[j], L[k]
        d = dist(r, m)
        h = sqrt(max((p[0] - r[0]) ** 2 + (p[1] - r[1]) ** 2 - d * d, mpf(0)))
        f = (r[0] - m[0] * d, r[1] - m[1] * d)
        X = (f[0] - root * m[1] * h, f[1] + root * m[0] * h)
        return bis(p, X), [X]
    if op == 7:
        p, l1, l2 = P[i], L[j], L[k]
        nx, ny = -l2[1], l2[0]
        t = (l1[2] - l1[0] * p[0] - l1[1] * p[1]) / (l1[0] * nx + l1[1] * ny)
        X = (p[0] + t * nx, p[1] + t * ny)
        return bis(p, X), [X]
    if op == 6:
        p1, l1, p2, l2 = P[i], L[j], P[k], L[l]
        f1 = (l1[0] * l1[2], l1[1] * l1[2]); d1 = (-l1[1], l1[0])
        A = (f1[0] - p1[0], f1[1] - p1[1])
        AA, AB = A[0] ** 2 + A[1] ** 2, A[0] * d1[0] + A[1] * d1[1]
        h0 = A[0] * p2[0] + A[1] * p2[1] - (f1[0] ** 2 + f1[1] ** 2 - p1[0] ** 2 - p1[1] ** 2) / 2
        h1 = d1[0] * p2[0] + d1[1] * p2[1]
        k0 = dist(p2, l2); nA = l2[0] * A[0] + l2[1] * A[1]; nB = l2[0] * d1[0] + l2[1] * d1[1]
        cs = [nB, k0 + nA - 2 * nB * h1, 2 * k0 * AB - 2 * (nA * h1 + nB * h0), k0 * AA - 2 * nA * h0]
        while fabs(cs[0]) < mpf('1e-40'):
            cs = cs[1:]
        best = None
        for t in polyroots(cs, maxsteps=200, extraprec=200):
            if fabs(t.imag) > mpf('1e-30'):
                continue
            t = t.real
            X = (f1[0] + t * d1[0], f1[1] + t * d1[1])
            c = bis(p1, X)
            e = sum(fabs(c[m] - approx[m]) for m in range(3))
            if best is None or e < best[0]:
                best = (e, c, [X, refl(p2, c)])
        assert fabs(dist(best[2][1], l2)) < mpf('1e-40'), 'O6 image not on l2'
        return best[1], best[2]
    raise ValueError(op)


fpos = lambda t: min(t, 1 - t)


def fdir(phi):
    phi %= 1
    phi = min(phi, 1 - phi)
    return min(phi, mpf(1) / 2 - phi)



SYMS = [(0, 1, 0, 1, 0), (0, -1, 1, 1, 0), (0, 1, 0, -1, 1), (0, -1, 1, -1, 1), (1, 1, 0, 1, 0), (1, -1, 1, 1, 0), (1, 1, 0, -1, 1), (1, -1, 1, -1, 1)]


def mapp(p, g):
    sw, sx, tx, sy, ty = g
    u, v = (p[1], p[0]) if sw else (p[0], p[1])
    return (sx * u + tx, sy * v + ty)


def edgept(p):
    return any(fabs(v) < TOL or fabs(v - 1) < TOL for v in p)


def clip(l):
    c = []
    for e in EDGES:
        p = meet(l, e)
        if p and all(fabs(p[0] - q[0]) + fabs(p[1] - q[1]) > TOL for q in c):
            c.append(p)
    best = None
    for a in c:
        for b in c:
            d = (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
            if best is None or d > best[0]:
                best = (d, a, b)
    return best[1], best[2]


def aspect(*ps):
    w = max(p[0] for p in ps) - min(p[0] for p in ps)
    h = max(p[1] for p in ps) - min(p[1] for p in ps)
    if w == 0 and h == 0:
        return 0
    return w / h if fabs(w) <= fabs(h) else h / w


def skinny(l):
    p1, p2 = clip(l)
    m = ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2)
    b = mk(-l[1], l[0], -l[1] * m[0] + l[0] * m[1])
    b1, b2 = clip(b)
    return aspect(p1, p2, b1) < mpf('0.1') - mpf('1e-12') or aspect(p1, p2, b2) < mpf('0.1') - mpf('1e-12')


def rf_ok(op, ix, L, P, c):
    i, j, k, l = ix
    ep = lambda n: edgept(P[n])
    el = lambda n: 0 <= n < 4
    vis = True
    if op == 2:
        vis = ep(i) or ep(j)
    elif op == 3:
        if not (el(i) or el(j)):
            def lands(m):
                a, b = clip(m)
                return on(refl(a, c)) and on(refl(b, c))
            vis = lands(L[i]) or lands(L[j])
    elif op == 5:
        vis = ep(i) or el(k)
    elif op == 7:
        vis = ep(i) or el(j)
    elif op == 6:
        same = (dist(P[i], c) > 0) == (dist(P[k], c) > 0)
        vis = ((ep(i) and ep(k)) or (el(j) and el(l))) if same else ((ep(i) and el(l)) or (ep(k) and el(j)))
    return vis and not skinny(c)


def replay(steps, rules):
    L = list(EDGES)
    loose = False
    for step in steps:
        m = re.match(r'O(\d)\[(-?\d+),(-?\d+),(-?\d+),(-?\d+),(-?\d+)\]:(.+)', step)
        op, ix, root = int(m[1]), [int(m[i]) for i in range(2, 6)], int(m[6])
        approx = [mpf(x) for x in m[7].split(',')]
        P = points(L)
        c, imgs = fold(op, ix, root, L, P, approx)
        # O6 with a double root (a tangent case) is only good to ~sqrt(eps) = 1e-10 in long double; the exact root is used from here on
        d = sum(fabs(c[i] - approx[i]) for i in range(3))
        if d > (mpf('1e-8') if op == 6 or loose else mpf('1e-12')):
            return None, f'{step[:12]} replays to a different crease'
        loose = loose or d > mpf('1e-12')  # later folds inherit the long double error of a tangent O6
        if not all(on(X) for X in imgs):
            return None, 'a moved point leaves the paper'
        if rules and not rf_ok(op, ix, L, P, c):
            return None, f'{step[:12]} breaks a ReferenceFinder rule'
        L.append(c)
    return L, None


if len(sys.argv) > 3 and sys.argv[3] == 'lines':
    # "x1 y1 x2 y2 k err symG steps...": the last crease, against image G of the target line, with ReferenceFinder's
    # worst-case endpoint error
    rules = len(sys.argv) > 4 and sys.argv[4] == 'rf'
    ok = bad = 0
    for ln in open(sys.argv[2]):
        f = ln.split()
        if f[5] == '-':
            continue
        k, err, g = int(f[4]), float(f[5]), SYMS[int(f[6][3:])]
        p1, p2 = mapp((mpf(f[0]), mpf(f[1])), g), mapp((mpf(f[2]), mpf(f[3])), g)
        t = mk(p2[1] - p1[1], p1[0] - p2[0], (p2[1] - p1[1]) * p1[0] + (p1[0] - p2[0]) * p1[1])
        L, e = replay(f[7:], rules)
        if e is None:
            if len(f[7:]) > k:
                e = 'too many folds'
            else:
                (u1, u2), (a, b) = clip(L[-1]), clip(t)
                d = lambda p, q: sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2)
                got = min(max(d(u1, a), d(u2, b)), max(d(u1, b), d(u2, a)))
                if fabs(got - err) > 1e-3 * err + mpf('1e-9'):
                    e = f'error {float(got):.3e} != claimed {err:.3e}'
        if e:
            bad += 1
            print('BAD', ' '.join(f[:5]), e)
        else:
            ok += 1
    print(f'certified {ok}, failed {bad}')
    sys.exit(1 if bad else 0)

if len(sys.argv) > 3 and sys.argv[3] == 'points':
    rules = len(sys.argv) > 4 and sys.argv[4] == 'rf'
    ok = bad = 0
    for ln in open(sys.argv[2]):
        f = ln.split()
        if f[3] == '-':
            continue
        tx, ty, k, err = mpf(f[0]), mpf(f[1]), int(f[2]), float(f[3])
        g = SYMS[int(f[6][3:])]
        ax, ay = (mpf(v) for v in f[7][3:].split(','))
        L, e = replay(f[8:], rules)
        if e is None:
            # the claimed point: an intersection of two lines crossing at >= 20 degrees
            cand = []
            for a in range(len(L)):
                for b in range(a + 1, len(L)):
                    p = meet(L[a], L[b])
                    if p and fabs(p[0] - ax) < mpf('1e-8') and fabs(p[1] - ay) < mpf('1e-8'):
                        cand.append(fabs(L[a][0] * L[b][1] - L[b][0] * L[a][1]))
            if not cand or max(cand) < mpf('0.342'):
                e = 'claimed point missing or crossing angle < 20 degrees'
            elif len(f[8:]) > k:
                e = 'too many folds'
            else:
                q = mapp((ax, ay), g)
                got = sqrt((q[0] - tx) ** 2 + (q[1] - ty) ** 2)
                if fabs(got - err) > 1e-3 * err + mpf('1e-9'):
                    e = f'error {float(got):.3e} != claimed {err:.3e}'
        if e:
            bad += 1
            print('BAD', f[0], f[1], k, e)
        else:
            ok += 1
    print(f'certified {ok}, failed {bad}')
    sys.exit(1 if bad else 0)

TG = {}
for ln in open(sys.argv[1]):
    n, k, v = ln.split()
    TG[n] = (k, mpf(v))
ok = bad = 0
for ln in open(sys.argv[2]):
    f = ln.split()
    if f[3] == '-1':
        continue
    name, kind, slot = f[0], f[1], f[2]
    L, err = replay(f[4:], len(sys.argv) > 3 and sys.argv[3] == 'rf')
    if err is None:
        c = L[-1]
        want = TG[name][1]
        if kind == 'dir':
            got = fdir(atan2(-c[0], c[1]) / pi)
            hit = fabs(got - want) < mpf('1e-35')
        elif slot == 'crease':
            hit = (fabs(c[0]) < mpf('1e-40') and fabs(fpos(c[2] / c[1]) - want) < mpf('1e-35')) or (fabs(c[1]) < mpf('1e-40') and fabs(fpos(c[2] / c[0]) - want) < mpf('1e-35'))
        else:
            hit = any(fabs(fpos(v) - want) < mpf('1e-35') for e in EDGES if (p := meet(c, e)) for v in p)
        if not hit:
            err = 'target not hit at 60 digits'
    if err:
        bad += 1
        print('BAD', name, slot, err)
    else:
        ok += 1
print(f'certified {ok}, failed {bad}')
sys.exit(1 if bad else 0)
