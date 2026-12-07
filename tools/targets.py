"""Write the v2 target list: name kind value (value: position on an edge, or direction in units of pi)."""
import sys
from math import gcd
from mpmath import mp, mpf, sqrt, cbrt, cos, tan, pi
mp.dps = 70
out, seen = [], set()

def add(name, kind, v):
    v = mpf(v)
    if kind == 'pos':
        v = min(v, 1 - v)
        if not (0 < v < 1):
            return
    else:
        v = v % 1
        v = min(v, 1 - v)
        v = min(v, mpf(1) / 2 - v)
    k = (kind, mp.nstr(v, 25))
    if k in seen:
        return
    seen.add(k)
    out.append(f'{name} {kind} {mp.nstr(v, 50)}')

for n in range(3, 19):
    for k in range(1, n):
        if gcd(k, n) == 1:
            add(f'angle_{k}pi/{n}', 'dir', mpf(k) / n)
phi = (1 + sqrt(5)) / 2
c2, c3 = cbrt(2), cbrt(3)
P = [('sqrt2-1', sqrt(2) - 1), ('1/sqrt2', 1 / sqrt(2)), ('sqrt2/4', sqrt(2) / 4),
     ('2-sqrt3', 2 - sqrt(3)), ('1/sqrt3', 1 / sqrt(3)), ('sqrt3/2', sqrt(3) / 2), ('sqrt3/4', sqrt(3) / 4),
     ('phi-1', phi - 1), ('1/phi^3', 1 / phi ** 3), ('1/sqrt5', 1 / sqrt(5)), ('sqrt5-2', sqrt(5) - 2),
     ('cbrt2-1', c2 - 1), ('1/cbrt2', 1 / c2), ('1/(1+cbrt2)', 1 / (1 + c2)), ('cbrt2/2', c2 / 2), ('cbrt4-1', c2 * c2 - 1),
     ('cbrt3-1', c3 - 1), ('1/cbrt3', 1 / c3),
     ('cos(2pi/7)', cos(2 * pi / 7)), ('cos(pi/7)', cos(pi / 7)), ('cos(3pi/7)', cos(3 * pi / 7)), ('tan(pi/7)', tan(pi / 7)),
     ('cos(2pi/9)', cos(2 * pi / 9)), ('cos(pi/9)', cos(pi / 9)), ('cos(4pi/9)', cos(4 * pi / 9)), ('tan(pi/9)', tan(pi / 9)),
     ('tan(2pi/9)', tan(2 * pi / 9))]
for name, v in P:
    add(name, 'pos', v)
for qd in range(3, 14):
    for p in range(1, qd // 2 + 1):
        if gcd(p, qd) == 1:
            add(f'{p}/{qd}', 'pos', mpf(p) / qd)
open(sys.argv[1], 'w').write('\n'.join(out) + '\n')
print(len(out), 'targets')
