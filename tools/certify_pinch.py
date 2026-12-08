"""Certify src/pinch sequences at 60 digits: replay every fold with its pinch marks (side s1/s2) and check the target.
Usage: python tools/certify_pinch.py targets.txt pinch_out.txt
Pinch marks are recomputed here independently of the C++ code: while folded, the moving part of each paper edge is
reflected over the crease; where it crosses the stationary part of an edge, the point and its preimage are marked."""
import sys, re
from fractions import Fraction
_argv = list(sys.argv)
sys.argv = ['certify', '/dev/null', '/dev/null']
exec(open(__file__.replace('certify_pinch.py', 'certify.py')).read().split("if len(sys.argv) > 3 and sys.argv[3] == 'lines':")[0])
sys.argv = _argv

EPS_T = mpf('1e-30')


def sdist(p, l):
    return l[0] * p[0] + l[1] * p[1] - l[2]


def half_seg(a, b, m, s):
    da, db = s * sdist(a, m), s * sdist(b, m)
    if da <= EPS_T and db <= EPS_T:
        return None
    if da >= -EPS_T and db >= -EPS_T:
        return a, b
    t = da / (da - db)
    c = (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))
    seg = (a, c) if da > 0 else (c, b)
    return seg if sqrt((seg[0][0] - seg[1][0]) ** 2 + (seg[0][1] - seg[1][1]) ** 2) > EPS_T else None


def seg_cross(p1, p2, q1, q2):
    rx, ry, sx, sy = p2[0] - p1[0], p2[1] - p1[1], q2[0] - q1[0], q2[1] - q1[1]
    den = rx * sy - ry * sx
    if fabs(den) < mpf('1e-40'):
        return None
    t = ((q1[0] - p1[0]) * sy - (q1[1] - p1[1]) * sx) / den
    u = ((q1[0] - p1[0]) * ry - (q1[1] - p1[1]) * rx) / den
    if t < -EPS_T or t > 1 + EPS_T or u < -EPS_T or u > 1 + EPS_T:
        return None
    return (p1[0] + t * rx, p1[1] + t * ry)


import os
PINCHX = os.environ.get('PINCHX') is not None  # also folded edges crossing existing creases


def pinch(m, side, creases=()):
    s = 1 if side == 1 else -1
    out = []
    for e in EDGES:
        mv = half_seg(*clip(e), m, s)
        if not mv:
            continue
        r1, r2 = refl(mv[0], m), refl(mv[1], m)
        for g in EDGES:
            st = half_seg(*clip(g), m, -s)
            if not st:
                continue
            x = seg_cross(r1, r2, st[0], st[1])
            if x is None or fabs(sdist(x, m)) < mpf('1e-20'):
                continue
            out += [x, refl(x, m)]
    if PINCHX:
        for e in EDGES:
            mv = half_seg(*clip(e), m, s)
            if not mv:
                continue
            r1, r2 = refl(mv[0], m), refl(mv[1], m)
            for l in creases:
                st = half_seg(*clip(l), m, -s)
                if not st:
                    continue
                x = seg_cross(r1, r2, st[0], st[1])
                if x is None or fabs(sdist(x, m)) < mpf('1e-20'):
                    continue
                out += [x, refl(x, m)]
    return out


def with_marks(L, M):
    P = points(L)
    for p in M:
        if all(fabs(p[0] - q[0]) > mpf('1e-20') or fabs(p[1] - q[1]) > mpf('1e-20') for q in P):
            P.append(p)
    return P


def replay_pinch(steps):
    L, M, last_marks, loose = list(EDGES), [], [], False
    for step in steps:
        m = re.match(r'O(\d)\[(-?\d+),(-?\d+),(-?\d+),(-?\d+),(-?\d+)\]s(\d):(.+)', step)
        op, ix, root, side = int(m[1]), [int(m[i]) for i in range(2, 6)], int(m[6]), int(m[7])
        approx = [mpf(x) for x in m[8].split(',')]
        P = with_marks(L, M)
        c, imgs = fold(op, ix, root, L, P, approx)
        d = sum(fabs(c[i] - approx[i]) for i in range(3))
        if d > (mpf('1e-8') if op in (5, 6) or loose else mpf('1e-12')):
            return None, None, f'{step[:14]} replays to a different crease'
        loose = loose or d > mpf('1e-12')
        if not all(on(X) for X in imgs):
            return None, None, 'a moved point leaves the paper'
        last_marks = pinch(c, side, L[4:]) if side else []
        M += last_marks
        L.append(c)
    return L, last_marks, None


if __name__ == '__main__':
    def exact(name, v):  # rational targets are named p/q: use the exact value
        m = re.fullmatch(r'(\d+)/(\d+)', name)
        return mpf(int(m[1])) / int(m[2]) if m else mpf(v)
    TG = {ln.split()[0]: exact(ln.split()[0], ln.split()[2]) for ln in open(sys.argv[1])}
    ok = bad = 0
    for ln in open(sys.argv[2]):
        f = ln.split()
        if f[3] == '-1':
            continue
        name, slot = f[0], f[2]
        L, marks, err = replay_pinch(f[4:])
        if err is None:
            c, want = L[-1], TG.get(name)
            if slot == 'split':  # every k/n crease in one direction
                n = Fraction(name).denominator
                pos = [[c[2] / c[0] for c in L[4:] if fabs(c[1]) < mpf('1e-40')], [c[2] / c[1] for c in L[4:] if fabs(c[0]) < mpf('1e-40')]]
                hit = any(all(any(fabs(x - mpf(k) / n) < mpf('1e-35') for x in pos[d]) for k in range(1, n)) for d in (0, 1))
            elif slot == 'crease':
                hit = (fabs(c[0]) < mpf('1e-40') and fabs(fpos(c[2] / c[1]) - want) < mpf('1e-35')) or \
                      (fabs(c[1]) < mpf('1e-40') and fabs(fpos(c[2] / c[0]) - want) < mpf('1e-35'))
            else:
                cand = [v for e in EDGES if (p := meet(c, e)) for v in p]
                for p in marks:
                    if fabs(p[0]) < mpf('1e-30') or fabs(p[0] - 1) < mpf('1e-30'):
                        cand.append(p[1])
                    elif fabs(p[1]) < mpf('1e-30') or fabs(p[1] - 1) < mpf('1e-30'):
                        cand.append(p[0])
                hit = any(fabs(fpos(v) - want) < mpf('1e-35') for v in cand)
            if not hit:
                err = 'target not hit at 60 digits'
        if err:
            bad += 1
            print('BAD', name, slot, err)
        else:
            ok += 1
    print(f'certified {ok}, failed {bad}')
    sys.exit(1 if bad else 0)
