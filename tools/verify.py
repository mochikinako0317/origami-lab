"""Independent checker: replays fold sequences with exact Fractions and names the operation that makes each crease.
Implements the rational Huzita-Justin operations from scratch (no code shared with src/search.cpp).
Usage: python tools/verify.py results/d4.txt [limit]"""
from fractions import Fraction as Q
import itertools, math, sys


def norm(a, b, c):
    a, b, c = Q(a), Q(b), Q(c)
    if a == 0 and b == 0:
        return None
    s = a if a != 0 else b
    return (a / s, b / s, c / s)


EDGES = [norm(0, 1, 0), norm(0, 1, 1), norm(1, 0, 0), norm(1, 0, 1)]


def meet(l, m):
    a1, b1, c1 = l
    a2, b2, c2 = m
    d = a1 * b2 - a2 * b1
    if d == 0:
        return None
    p = ((c1 * b2 - c2 * b1) / d, (a1 * c2 - a2 * c1) / d)
    return p if 0 <= p[0] <= 1 and 0 <= p[1] <= 1 else None


def on(p, l):
    return l[0] * p[0] + l[1] * p[1] == l[2]


def fold_onto(p, q):  # crease that puts p on q
    if p == q:
        return None
    return norm(q[0] - p[0], q[1] - p[1], (q[0] ** 2 + q[1] ** 2 - p[0] ** 2 - p[1] ** 2) / 2)


def reflect(p, l):
    a, b, c = l
    t = (a * p[0] + b * p[1] - c) / (a * a + b * b)
    return (p[0] - 2 * a * t, p[1] - 2 * b * t)


def sqrt_q(v):
    if v < 0:
        return None
    n, d = v.numerator, v.denominator
    rn, rd = math.isqrt(n), math.isqrt(d)
    return Q(rn, rd) if rn * rn == n and rd * rd == d else None


def explain(crease, lines, pts):
    """All ways the crease arises from the current lines and points; empty list = illegal fold."""
    why = []
    P = sorted(pts)
    on_pts = [p for p in P if on(p, crease)]
    if len(on_pts) >= 2:
        why.append(('O1', on_pts[0], on_pts[1]))
    for p in P:  # O2: reflection of a point is another point
        q = reflect(p, crease)
        if q != p and q in pts:
            why.append(('O2', p, q))
    for l in lines:  # O3: reflection of a line is another line
        a, b, c = l
        if b != 0:
            u, v = (Q(0), c / b), (Q(1), (c - a) / b)
        else:
            u, v = (c / a, Q(0)), (c / a, Q(1))
        u2, v2 = reflect(u, crease), reflect(v, crease)
        im = norm(v2[1] - u2[1], u2[0] - v2[0], (v2[1] - u2[1]) * u2[0] + (u2[0] - v2[0]) * u2[1])
        if im != l and im in lines:
            why.append(('O3', l, im))
    for l in lines:  # O4: perpendicular to a line through a point
        if crease[0] * l[1] - crease[1] * l[0] != 0 and crease[0] * l[0] + crease[1] * l[1] == 0:
            for p in on_pts:
                why.append(('O4', l, p))
    for p in P:  # O5: through q, image of p lies on l ; O7: image of p on l1, crease perpendicular to l2
        q = reflect(p, crease)
        if q == p:
            continue
        if not (0 <= q[0] <= 1 and 0 <= q[1] <= 1):
            continue  # the image must land on the paper
        for l in lines:
            if on(q, l):
                for r in on_pts:
                    why.append(('O5', p, l, r))
                for l2 in lines:
                    if crease[0] * l2[0] + crease[1] * l2[1] == 0:
                        why.append(('O7', p, l, l2))
    return why


def crosses(l):
    return len({meet(l, e) for e in EDGES} - {None}) >= 2


def check(seq):
    lines = list(EDGES)
    for i, cr in enumerate(seq):
        pts = {p for l, m in itertools.combinations(lines, 2) if (p := meet(l, m)) is not None}
        if cr in lines or not crosses(cr):
            return f'fold {i + 1}: not a new crease through the paper'
        w = explain(cr, lines, pts)
        if not w:
            return f'fold {i + 1}: no rational Huzita-Justin operation makes {cr}'
        lines.append(cr)
    return None


def parse(path):
    for row in open(path):
        tag, frac, folds, *ls = row.split()
        seq = [norm(*map(int, s.split(','))) for s in ls]
        yield tag, Q(frac), int(folds), seq


if __name__ == '__main__':
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    bad = n = 0
    for tag, t, folds, seq in parse(sys.argv[1]):
        if n >= lim:
            break
        n += 1
        err = check(seq)
        if err is None:
            last = seq[-1]
            if tag == 'split':
                N = t.denominator
                pos = {(l[1] == 0, l[2] / (l[0] if l[1] == 0 else l[1])) for l in seq if l[0] == 0 or l[1] == 0}
                ok = any(all((v, Q(k, N)) in pos for k in range(1, N)) for v in (True, False))
                if not ok:
                    err = 'not every k/n crease is present'
            elif tag == 'crease':
                ok = (last[1] == 0 and min(last[2] / last[0], 1 - last[2] / last[0]) == t) or (
                        last[0] == 0 and min(last[2] / last[1], 1 - last[2] / last[1]) == t)
                if not ok:
                    err = 'last crease is not at the claimed position'
            else:
                lines = list(EDGES) + seq[:-1]
                hits = set()
                for l in lines:
                    p = meet(last, l)
                    if p is not None and (p[0] in (0, 1) or p[1] in (0, 1)):
                        hits |= {min(v, 1 - v) for v in p if 0 < v < 1}
                if t not in hits:
                    err = 'no new edge mark at the claimed position'
        if len(seq) != folds:
            err = 'fold count mismatch'
        if err:
            bad += 1
            if bad <= 10:
                print('BAD', tag, t, err, seq)
    print(f'checked {n}, bad {bad}')
    sys.exit(1 if bad else 0)
