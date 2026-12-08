"""Describe src/pinch sequences in Japanese (fold text, plus where to pinch while the fold is held).
Usage: python tools/describe_pinch.py targets.txt pinch_out.txt out.json [maxden] [name ...]   (names: print those)"""
import sys, re, json
from fractions import Fraction
_argv_dp = list(sys.argv)
sys.argv = ['x', '/dev/null', '/dev/null']
_me = __file__
_MAIN = "if __name__ == " + "'__main__':"
__file__ = _me.replace('describe_pinch.py', 'describe_alg.py')
exec(open(__file__).read().split(_MAIN)[0])
__file__ = _me.replace('describe_pinch.py', 'certify_pinch.py')
exec(open(__file__).read().split(_MAIN)[0])
__file__ = _me
sys.argv = _argv_dp
_points = points


def frac(v):
    from mpmath import nstr
    f = Fraction(str(nstr(v, 40))).limit_denominator(10 ** 6)
    return f if fabs(mpf(f.numerator) / f.denominator - v) < mpf('1e-30') else None


def edge_name(p):
    if fabs(p[1]) < mpf('1e-30'): return '下の辺', p[0]
    if fabs(p[1] - 1) < mpf('1e-30'): return '上の辺', p[0]
    if fabs(p[0]) < mpf('1e-30'): return '左の辺', p[1]
    if fabs(p[0] - 1) < mpf('1e-30'): return '右の辺', p[1]
    return None, None


def mark_name(p):
    en, v = edge_name(p)
    f = frac(v)
    return f'{en}の{f}' if f is not None else f'{en}の{float(v):.4f}'


def edge_pinch(m, side):
    """marks where a folded edge crosses an edge (without the crease marks)"""
    global PINCHX
    keep, PINCHX = PINCHX, False
    try:
        return pinch(m, side)
    finally:
        PINCHX = keep


def crease_pinch(m, side, creases):
    """(k, x, r(x)): the reflected moving part of an edge crosses the stationary part of crease k at x"""
    if not PINCHX:
        return []
    s, out = (1 if side == 1 else -1), []
    for e in EDGES:
        mv = half_seg(*clip(e), m, s)
        if not mv:
            continue
        r1, r2 = refl(mv[0], m), refl(mv[1], m)
        for k, l in enumerate(creases):
            st = half_seg(*clip(l), m, -s)
            x = st and seg_cross(r1, r2, st[0], st[1])
            if x and fabs(sdist(x, m)) >= mpf('1e-20'):
                out.append((k, x, refl(x, m)))
    return out


def describe_pinch(steps, final_mark=None):
    # replay to know the marks before each fold, then let describe() see them as points
    marks_before, M, sides = [], [], []
    for st in steps:
        marks_before.append(list(M))
        _, last, err = replay_pinch(steps[:len(marks_before)])
        assert err is None, err
        M = M + last
        sides.append(int(re.search(r'\]s(\d):', st)[1]))
    global points

    def points(LL):  # the original intersection points, then this stage's pinch marks (same order as the engine)
        P = _points(LL)
        for p in marks_before[len(LL) - 4]:
            if all(fabs(p[0] - q[0]) > mpf('1e-20') or fabs(p[1] - q[1]) > mpf('1e-20') for q in P):
                P.append(p)
        return P
    try:
        out, labels, Lf = describe([re.sub(r'\]s\d:', ']:', s) for s in steps])
    finally:
        points = _points
    # only the pinch marks that a later step uses (named points) or the target mark are worth mentioning
    used = [(x, y) for x, y, nm, born in labels] + ([tuple(final_mark)] if final_mark else [])
    isused = lambda p: any(abs(float(p[0]) - x) < 1e-9 and abs(float(p[1]) - y) < 1e-9 for x, y in used)
    for i, (o, s) in enumerate(zip(out, sides)):
        if not s:
            continue
        c = Lf[4 + i]
        texts, seen, keep = [], set(), []
        before = marks_before[i] + _points(Lf[:4 + i])
        isnew = lambda p: not any(fabs(p[0] - q[0]) < mpf('1e-20') and fabs(p[1] - q[1]) < mpf('1e-20') for q in before)
        for p in edge_pinch(c, s):  # both layers are pinched together: list every new mark on an edge
            en, v = edge_name(p)
            if not en or fabs(v) < mpf('1e-30') or fabs(v - 1) < mpf('1e-30') or fabs(sdist(p, c)) < mpf('1e-15'):
                continue
            if not isused(p) or not isnew(p):
                continue  # unused, or already there before this fold
            keep.append([float(p[0]), float(p[1])])
            t = mark_name(p)
            if t not in seen:
                seen.add(t); texts.append(t)
        if texts:
            o['text'] += '。折ったまま、重なった縁どうしが交わる所（' + '、'.join(texts) + '）をつまんで印をつける'
        for k, x, rx in crease_pinch(c, s, Lf[4:4 + i]):  # the folded edge lies across crease k+1
            if not (isused(x) or isused(rx)) or not (isnew(x) or isnew(rx)):
                continue
            keep += [[float(x[0]), float(x[1])], [float(rx[0]), float(rx[1])]]
            t = f'折り返した縁が折り線{k + 1}と交わる所'
            if t in seen:
                continue
            seen.add(t)
            o['text'] += f'。折ったまま、{t}をつまんで印をつける'
            if edge_name(rx)[0] and isused(rx):
                o['text'] += f'（開くと{mark_name(rx)}にも印がつく）'
        o['pinch'] = keep
    # a named point that is a pinch mark on an edge reads better as "the mark at 5/6 of the bottom edge"
    allm = [p for i in range(len(out)) for p in (pinch(Lf[4 + i], sides[i], Lf[4:4 + i]) if sides[i] else [])]
    for x, y, nm, born in labels:
        if any(abs(float(q[0]) - x) < 1e-9 and abs(float(q[1]) - y) < 1e-9 for q in _points(Lf[:4 + born])):
            continue  # already where lines cross when first used: keep its letter
        for p in allm:
            if abs(float(p[0]) - x) < 1e-9 and abs(float(p[1]) - y) < 1e-9:
                en, v = edge_name(p)
                if en:
                    f = frac(v)
                    for o in out:
                        o['text'] = re.sub('点' + nm + '(?!（)', f'{en}の{f if f is not None else round(float(v), 4)}の印', o['text'])
                break
    return out, labels


def finish(name, slot, f):
    """result text and the mark to circle, in the same form as tools/describe.py"""
    t = Fraction(name)
    L, marks, err = replay_pinch(f[4:])
    c, n = L[-1], int(f[3])
    if slot == 'split':
        return f'これで {t.denominator} 等分の折り線がそろった', None
    if slot == 'crease':
        v = c[2] / c[0] if fabs(c[1]) < mpf('1e-30') else c[2] / c[1]
        side = '左の辺' if fabs(c[1]) < mpf('1e-30') else '下の辺'
        return f'折り線{n}は、{side}から {frac(v)} のところにある', None
    cands = [(p, '線') for e in EDGES if (p := meet(c, e)) and on(p)] + [(p, '印') for p in marks]
    for p, kind in cands:
        en, v = edge_name(p)
        fv = frac(v) if en else None
        if fv is not None and 0 < fv < 1 and min(fv, 1 - fv) == t:
            frm = '左' if en in ('下の辺', '上の辺') else '下'
            res = (f'折り線{n}が{en}と交わる点が、{frm}から {fv} のところ' if kind == '線'
                   else f'{en}につけた印が、{frm}から {fv} のところ')
            return res, [float(p[0]), float(p[1])]
    raise ValueError(f'mark not found for {name}')


if __name__ == '__main__':
    res = {'crease': {}, 'mark': {}, 'split': {}}
    maxden = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4].isdigit() else 10 ** 9
    want = set(a for a in sys.argv[4:] if not a.isdigit())
    for ln in open(sys.argv[2]):
        f = ln.split()
        if f[3] == '-1' or Fraction(f[0]).denominator > maxden:
            continue
        result, mark = finish(f[0], f[2], f)
        steps, labels = describe_pinch(f[4:], mark)
        res[f[2]][f[0]] = {'n': int(f[3]), 'steps': steps, 'labels': labels, 'result': result, 'mark': mark}
        if f[0] in want:
            print(f'{f[0]} {f[2]} {f[3]} 回')
            for i, s in enumerate(steps):
                print(f'  {i + 1}. {s["text"]}')
            print('  →', result)
    json.dump(res, open(sys.argv[3], 'w'), ensure_ascii=False)
    print(len(res['crease']), 'creases,', len(res['mark']), 'marks')
