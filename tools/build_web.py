"""Build web/dist/index.html from a described result file.
Usage: python tools/build_web.py results/desc6.json MAXD GRIDMAX"""
import json, sys, os

desc, maxd, gridmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
D = json.load(open(desc))
foot = (f'紙を折って開くたびに新しい線ができる、と考えて数えています。使う折り方は、点と点を重ねる、二つの点を通る線で折る、'
        f'線と線を重ねる、点を通り線に垂直に折る、点を線に乗せる、の5種類（藤田・Justin の折り紙の公理のうち、答えが分数になるもの）です。'
        f'点を線に乗せるときは、紙の上に乗るものだけを数えます。{maxd}回までのすべての折り方を正確な分数の計算で調べ、'
        f'それぞれの位置に届く最少の回数を求めました。結果は別に書いたプログラムでも確かめています。')
html = open('web/template.html').read().replace(
    '/*DATA*/', 'const DATA = ' + json.dumps(D, ensure_ascii=False, separators=(',', ':')) + f';\nconst MAXD = {maxd};\nconst GRIDMAX = {gridmax};\n'
    + 'const FOOT = ' + json.dumps(foot, ensure_ascii=False) + ';')
os.makedirs('web/dist', exist_ok=True)
open('web/dist/index.html', 'w').write(html)
print('wrote web/dist/index.html', len(html) // 1024, 'KB')
