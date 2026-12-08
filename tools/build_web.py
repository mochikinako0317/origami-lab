"""Build web/dist/index.html.
Usage: python tools/build_web.py results/desc6.json MAXD GRIDMAX [points.json FMAX vs.json [alg.json targets.txt]]
points.json: tools/describe_alg.py points output for the 0.01 lattice; vs.json: {"rf": [...], "ours": [...]} median errors."""
import json, sys, os

desc, maxd, gridmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
D = json.load(open(desc))
foot = (f'紙を折って開くたびに新しい線ができる、と考えて数えています。使う折り方は、点と点を重ねる、二つの点を通る線で折る、'
        f'線と線を重ねる、点を通り線に垂直に折る、点を線に乗せる、の5種類（藤田・Justin の折り紙の公理のうち、答えが分数になるもの）です。'
        f'点を線に乗せるときは、紙の上に乗るものだけを数えます。{maxd}回までのすべての折り方を正確な分数の計算で調べ、'
        f'それぞれの位置に届く最少の回数を求めました（辺と平行な線と等分は{maxd + 1}回まで）。結果は別に書いたプログラムでも確かめています。')


def rnd(o):
    if isinstance(o, float):
        return round(o, 5)
    if isinstance(o, list):
        return [rnd(v) for v in o]
    if isinstance(o, dict):
        return {k: rnd(v) for k, v in o.items()}
    return o


extra = ''
if len(sys.argv) > 4:
    P, fmax = json.load(open(sys.argv[4])), int(sys.argv[5])
    free = {}
    for key, by in P.items():
        ks = sorted(int(k) for k in by)
        err = [by[str(k)]['err'] for k in range(1, max(ks) + 1)]
        free[key] = {'e': [float(f'{e:.3g}') for e in err],
                     's': {k: rnd({x: by[k][x] for x in ('n', 'mark', 'steps', 'labels')}) for k in by if int(k) >= 3}}
    vs = json.load(open(sys.argv[6]))
    foot_alg = ''
    foot += ('　好きな点の折り方は、O6（2つの点を2本の線に同時に乗せる）を含む7種類すべての折り方を使い、'
             f'ReferenceFinder と同じ規則（見えている点や縁だけを動かす、細いフラップを作らない、20°以上で交わる線の交点だけを印にする）で{fmax}回まで調べ尽くした結果です。'
             '0.01 刻みの点ごとに最も近い印を求め、手順はすべて 60 桁の計算で再生して確かめています。'
             '　ReferenceFinder との線の比較では、2本の線が紙から出る点のずれの大きいほうを誤差とし（ReferenceFinder と同じ）、紙の縁は0回の線として数えています。')
    if len(sys.argv) > 8:  # algebraic targets: describe_alg targets output + target values
        A = json.load(open(sys.argv[7]))
        vals = {ln.split()[0]: float(ln.split()[2]) for ln in open(sys.argv[8])}
        foot_alg = ('　分数にならない長さと角度も、同じ7種類の折り方で、紙の上に乗る動きだけを使って5回まで（辺と平行な線は6回まで）調べ尽くした結果です'
                    '（見えない点を動かすことも許しています）。手順は 60 桁の計算で再生して確かめています。')
        extra += 'const ALG = ' + json.dumps(rnd(A), ensure_ascii=False, separators=(',', ':')) + ';\nconst ALGV = ' + json.dumps({k: vals[k] for k in A}) + ';\n'
    foot += foot_alg if len(sys.argv) > 8 else ''
    extra += ('const FREE = ' + json.dumps(free, ensure_ascii=False, separators=(',', ':')) + f';\nconst FMAX = {fmax};\n'
             + 'const VS = ' + json.dumps(vs) + ';\n')
if os.environ.get('PINCH'):  # v3 sequences (tools/describe_pinch.py output) and their search depth
    extra += 'const PDATA = ' + json.dumps(rnd(json.load(open(os.environ['PINCH']))), ensure_ascii=False, separators=(',', ':')) + f";\nconst PMAXD = {int(os.environ.get('PMAXD', '5'))};\n"
    foot += ('　「折ったまま印をつけてもよい」では、折ったまま、折り返した縁が紙の縁と交わる所をつまんでつけた印（芳賀の定理の点）も使えるものとして、'
             '同じ5種類の折り方で5回まで（辺と平行な線と等分は6回まで）調べ尽くしました。手順は 60 桁の計算で再生し、別に書いたプログラムでも確かめています。')
html = open('web/template.html').read().replace(
    '/*DATA*/', 'const DATA = ' + json.dumps(D, ensure_ascii=False, separators=(',', ':')) + f';\nconst MAXD = {maxd};\nconst DEEPER = 1;\nconst GRIDMAX = {gridmax};\n'
    + 'const FOOT = ' + json.dumps(foot, ensure_ascii=False) + ';\n' + extra)
os.makedirs('web/dist', exist_ok=True)
open('web/dist/index.html', 'w').write(html)
print('wrote web/dist/index.html', len(html) // 1024, 'KB')
