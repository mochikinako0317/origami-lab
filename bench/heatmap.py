"""Fold-count map: for each pixel, the fewest folds that put a reference point within eps of it.
Usage: python bench/heatmap.py grid.bin LAYER EPS SIZE out.json
Writes per-pixel counts (SIZE x SIZE, row 0 = top) as a compact string, plus the share of the square per count."""
import sys, json
import numpy as np
from scipy import ndimage

path, layer, eps, size, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
N = 16384
g = np.fromfile(path, dtype=np.uint8, count=N * N, offset=layer * N * N).reshape(N, N)  # row = y
B = 2048  # work resolution
blk = N // B
r = int(np.ceil(eps * B))
yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
disk = (xx ** 2 + yy ** 2) <= (eps * B) ** 2
res = np.full((B, B), 99, dtype=np.uint8)
for k in range(0, 7):
    m = (g <= k).reshape(B, blk, B, blk).any(axis=(1, 3))
    if not m.any():
        continue
    reach = ndimage.binary_dilation(m, structure=disk)
    res[(res == 99) & reach] = k
small = res.reshape(size, B // size, size, B // size).max(axis=(1, 3))  # worst case inside each display pixel
small = small[::-1]  # row 0 = top (y = 1)
share = {int(k): float((res == k).mean()) for k in np.unique(res)}
s = ''.join('x' if v == 99 else str(int(v)) for v in small.flatten())
json.dump({'size': size, 'eps': eps, 'cells': s, 'share': share}, open(out, 'w'))
print('share of the square by folds needed:', {k: f'{v:.1%}' for k, v in share.items()})
