"""Turn fold sequences into step-by-step instructions (Japanese) and drawing data for the web page.
Each fold is re-derived with tools/verify.explain (exact), and the easiest way to describe it is chosen:
  O2 bring a point onto a point  >  O1 fold through two points  >  O4 / O3  >  O7  >  O5.
Usage: python tools/describe.py results/d6.txt OUT.json [maxden]"""
import sys, json, itertools
from fractions import Fraction as Q
sys.path.insert(0, 'tools')
from verify import EDGES, meet, reflect, explain, parse, norm

CORNERS = {(Q(0), Q(0)): '左下の角', (Q(1), Q(0)): '右下の角', (Q(0), Q(1)): '左上の角', (Q(1), Q(1)): '右上の角'}
EDGE_NAMES = {EDGES[0]: '下の辺', EDGES[1]: '上の辺', EDGES[2]: '左の辺', EDGES[3]: '右の辺'}
RANK = {'O2': 0, 'O1': 1, 'O4': 2, 'O3': 3, 'O7': 4, 'O5': 5}
LETTERS = 'ABCDEFGHJKLMNPQRSTUVWXYZ'


def edge_mid(p):
    for (x, y), name in (((Q(1, 2), Q(0)), '下の辺'), ((Q(1, 2), Q(1)), '上の辺'), ((Q(0), Q(1, 2)), '左の辺'), ((Q(1), Q(1, 2)), '右の辺')):
        if p == (x, y):
            return name + 'のまん中'
    return None


def frac(t):
    return str(t.numerator) if t.denominator == 1 else f'{t.numerator}/{t.denominator}'


def describe(tag, t, seq):
    lines = list(EDGES)
    names = {}       # point -> name
    born = {}        # point -> step index where it is first named
    lname = dict(EDGE_NAMES)
    letters = iter(LETTERS)
    steps = []

    def pname(p):
        if p in CORNERS:
            return CORNERS[p]
        if edge_mid(p):
            return edge_mid(p)
        if p not in names:
            names[p] = next(letters)
            born[p] = len(steps)
            on = [lname[l] for l in lines if l[0] * p[0] + l[1] * p[1] == l[2]]
            return f'点{names[p]}（{on[-1]}と{on[-2]}が交わる点）' if len(on) >= 2 else '点' + names[p]
        return '点' + names[p]

    for i, cr in enumerate(seq):
        pts = {p for l, m in itertools.combinations(lines, 2) if (p := meet(l, m)) is not None}
        ways = explain(cr, lines, pts)
        # prefer easy operations; among equals prefer corners / midpoints (no new letters)
        def cost(w):
            named = sum(1 for o in w[1:] if isinstance(o[0], Q) and (o in CORNERS or edge_mid(o)))
            return (RANK[w[0]], -named)
        w = min(ways, key=cost)
        k = w[0]
        mv = None  # (from point, to point) for the arrow
        if k == 'O2':
            text = f'{pname(w[1])}を{pname(w[2])}に重ねて折る'
            mv = (w[1], w[2])
        elif k == 'O1':
            text = f'{pname(w[1])}と{pname(w[2])}を通る線で折る'
        elif k == 'O4':
            text = f'{pname(w[2])}を通る、{lname[w[1]]}に垂直な線で折る'
        elif k == 'O3':
            text = f'{lname[w[1]]}を{lname[w[2]]}に重ねて折る'
        elif k == 'O7':
            text = f'{lname[w[3]]}に垂直な線で、{pname(w[1])}を{lname[w[2]]}の上に乗せて折る'
            mv = (w[1], reflect(w[1], cr))
        else:  # O5
            text = f'{pname(w[3])}を通る線で、{pname(w[1])}を{lname[w[2]]}の上に乗せて折る'
            mv = (w[1], reflect(w[1], cr))
        lname[cr] = f'折り線{i + 1}'
        steps.append({'op': k, 'text': text, 'crease': cr, 'move': mv})
        lines.append(cr)
    # the result
    last = seq[-1]
    if tag == 'split':
        result = f'これで {t.denominator} 等分の折り線がそろった'
        mark = None
    elif tag == 'crease':
        a, b, c = last
        v = c / a if b == 0 else c / b
        side = ('左の辺' if b == 0 else '下の辺')
        result = f'折り線{len(seq)}は、{side}から {frac(v)} のところにある'
        mark = None
    else:
        mark = None
        for l in lines[:-1]:
            p = meet(last, l)
            if p is not None and (p[0] in (0, 1) or p[1] in (0, 1)):
                for v, (ename, coord) in ((p[0], ('下の辺' if p[1] == 0 else '上の辺', 'x')), (p[1], ('左の辺' if p[0] == 0 else '右の辺', 'y'))):
                    if 0 < v < 1 and min(v, 1 - v) == t and (p[0] in (0, 1)) == (coord == 'y'):
                        mark = (p, ename, coord, v)
                        break
            if mark:
                break
        p, ename, coord, v = mark
        frm = '左' if coord == 'x' else '下'
        result = f'折り線{len(seq)}が{ename}と交わる点が、{frm}から {frac(v)} のところ'
    # named points to draw
    labels = [[float(p[0]), float(p[1]), n, born[p]] for p, n in names.items()]
    J = lambda l: [float(l[0]), float(l[1]), float(l[2])]
    P = lambda p: [float(p[0]), float(p[1])]
    return {'steps': [{'op': s['op'], 'text': s['text'], 'l': J(s['crease']),
                       'mv': [P(s['move'][0]), P(s['move'][1])] if s['move'] else None} for s in steps],
            'result': result, 'labels': labels, 'mark': P(mark[0]) if mark else None}


if __name__ == '__main__':
    maxden = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    out = {}
    for tag, t, folds, seq in parse(sys.argv[1]):
        if t.denominator <= maxden:
            out.setdefault(tag, {})[frac(t)] = {'n': folds, **describe(tag, t, seq)}
    json.dump(out, open(sys.argv[2], 'w'), ensure_ascii=False)
    for tag in out:
        print(tag, len(out[tag]))
    for k in ('1/3', '1/5', '1/7'):
        for tag in ('crease', 'mark'):
            d = out[tag].get(k)
            if d:
                print(f'--- {tag} {k}: {d["n"]} folds')
                for s in d['steps']:
                    print('  ', s['text'])
                print('  →', d['result'])
