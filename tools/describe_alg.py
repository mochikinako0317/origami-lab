"""Step-by-step instructions and drawing data for src/alg sequences (all operations, numbers as floats).
Replays each sequence at 60 digits (tools/certify.py) so that point indices mean the same as in the search.
Usage:
  python tools/describe_alg.py targets results/targets.txt results/alg5.txt OUT.json
  python tools/describe_alg.py points  bench/points_out.txt OUT.json"""
import sys, re, json
sys.argv_saved = list(sys.argv)
sys.argv = ['certify', '/dev/null', '/dev/null']
src = open(__file__.replace('describe_alg.py', 'certify.py')).read()
exec(src.split("if len(sys.argv) > 3 and sys.argv[3] == 'points':")[0])
sys.argv = sys.argv_saved

CORNERS = {(0, 0): '左下の角', (1, 0): '右下の角', (0, 1): '左上の角', (1, 1): '右上の角'}
MIDS = {(0.5, 0): '下の辺のまん中', (0.5, 1): '上の辺のまん中', (0, 0.5): '左の辺のまん中', (1, 0.5): '右の辺のまん中'}
EDGE_NAMES = ['下の辺', '上の辺', '左の辺', '右の辺']
LETTERS = 'ABCDEFGHJKLMNPQRSTUVWXYZ'


def describe(steps, g=(0, 1, 0, 1, 0)):
    # g: the symmetry of the square that takes the search's frame to the reader's (names and drawings use the mapped frame)
    G = lambda p: mapp(p, g)

    def Gl(l):
        a, b = clip(l)
        q1, q2 = G(a), G(b)
        A, B = q2[1] - q1[1], q1[0] - q2[0]
        n = sqrt(A * A + B * B)
        return (A / n, B / n, (A * q1[0] + B * q1[1]) / n)

    L = list(EDGES)
    lname = [None] * 4
    for j, e in enumerate(EDGES):
        a, b = clip(e)
        q = G(((a[0] + b[0]) / 2, (a[1] + b[1]) / 2))
        lname[j] = '下の辺' if fabs(q[1]) < TOL else '上の辺' if fabs(q[1] - 1) < TOL else '左の辺' if fabs(q[0]) < TOL else '右の辺'
    names, born, out = {}, {}, []
    letters = iter(LETTERS)

    def key(p):
        return (round(float(p[0]), 9), round(float(p[1]), 9))

    def pname(p, cur_lines, i):
        k = key(G(p))
        for d in (CORNERS, MIDS):
            if k in d:
                return d[k]
        if k not in names:
            names[k] = next(letters)
            born[k] = i
            on_ = [lname[j] for j, l in enumerate(cur_lines) if fabs(dist(p, l)) < mpf('1e-20')]
            if len(on_) >= 2:
                return f'点{names[k]}（{on_[-1]}と{on_[-2]}が交わる点）'
        return '点' + names[k]

    for i, step in enumerate(steps):
        m = re.match(r'O(\d)\[(-?\d+),(-?\d+),(-?\d+),(-?\d+),(-?\d+)\]:(.+)', step)
        op, ix, root = int(m[1]), [int(m[j]) for j in range(2, 6)], int(m[6])
        approx = [mpf(x) for x in m[7].split(',')]
        P = points(L)
        c, imgs = fold(op, ix, root, L, P, approx)
        a, b, k, l = ix
        mv = []
        if op == 1:
            text = f'{pname(P[a], L, i)}と{pname(P[b], L, i)}を通る線で折る'
        elif op == 2:
            # move the point on the edge (visible), as ReferenceFinder does
            p, q = (P[a], P[b]) if edgept(P[a]) or not edgept(P[b]) else (P[b], P[a])
            text = f'{pname(p, L, i)}を{pname(q, L, i)}に重ねて折る'
            mv = [(p, q)]
        elif op == 3:
            text = f'{lname[a]}を{lname[b]}に重ねて折る'
        elif op == 4:
            text = f'{pname(P[a], L, i)}を通る、{lname[b]}に垂直な線で折る'
        elif op == 5:
            text = f'{pname(P[b], L, i)}を通る線で、{pname(P[a], L, i)}を{lname[k]}の上に乗せて折る'
            mv = [(P[a], imgs[0])]
        elif op == 7:
            text = f'{lname[k]}に垂直な線で、{pname(P[a], L, i)}を{lname[b]}の上に乗せて折る'
            mv = [(P[a], imgs[0])]
        else:  # O6
            text = f'{pname(P[a], L, i)}を{lname[b]}の上に、{pname(P[k], L, i)}を{lname[l]}の上に、同時に乗せて折る'
            mv = [(P[a], imgs[0]), (P[k], imgs[1])]
        lname.append(f'折り線{i + 1}')
        F = lambda v: float(v)
        cg = Gl(c)
        out.append({'op': op, 'text': text, 'l': [F(cg[0]), F(cg[1]), F(cg[2])],
                    'mv': [[[F(G(p)[0]), F(G(p)[1])], [F(G(q)[0]), F(G(q)[1])]] for p, q in mv]})
        L.append(c)
    labels = [[k[0], k[1], n, born[k]] for k, n in names.items()]
    return out, labels, L


if __name__ == '__main__':
    mode = sys.argv[1]
    res = {}
    if mode == 'targets':
        TV = {ln.split()[0]: mpf(ln.split()[2]) for ln in open(sys.argv[2])}
        for ln in open(sys.argv[3]):
            f = ln.split()
            if f[3] == '-1':
                continue
            steps, labels, L = describe(f[4:])
            e = {'n': int(f[3]), 'steps': steps, 'labels': labels}
            if f[2] == 'mark':  # where the last crease meets an edge at t (or 1 - t)
                t, c = TV[f[0]], L[-1]
                for ed in EDGES:
                    q = meet(c, ed)
                    if q and on(q) and any(fabs(v - w) < mpf('1e-20') for v in (q[0], q[1]) for w in (t, 1 - t)) and any(fabs(v) < TOL or fabs(v - 1) < TOL for v in q):
                        e['mark'] = [float(q[0]), float(q[1])]
                        break
            res.setdefault(f[0], {})[f[2]] = e
        json.dump(res, open(sys.argv[4], 'w'), ensure_ascii=False)
    else:
        for ln in open(sys.argv[2]):
            f = ln.split()
            if f[3] == '-':
                continue
            g = SYMS[int(f[6][3:])]
            steps, labels, L = describe(f[8:], g)
            at = mapp((mpf(f[7][3:].split(',')[0]), mpf(f[7][3:].split(',')[1])), g)
            res.setdefault(f'{float(f[0]):.2f},{float(f[1]):.2f}', {})[f[2]] = {
                'n': len(steps), 'err': float(f[3]), 'mark': [float(at[0]), float(at[1])], 'steps': steps, 'labels': labels}
        json.dump(res, open(sys.argv[3], 'w'), ensure_ascii=False)
    print(len(res), 'entries')
