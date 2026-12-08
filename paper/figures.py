"""Figures for paper/paper.md (English labels).
Usage: python paper/figures.py   (run from the repository root; writes paper/fig_*.png)"""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

RF, OURS = '#c0841a', '#3563a8'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})

# 1) median error vs folds, points and lines
vs = json.load(open('bench/vs_all.json'))
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for ax, (key, title) in zip(axes, [('points', 'Marks (1000 random points)'), ('lines', 'Lines (1000 random lines)')]):
    d = vs[key]
    ax.semilogy(range(1, 7), d['rf'], 'o-', color=RF, lw=2, label='ReferenceFinder (rank ≤ k)')
    ax.semilogy(range(1, len(d['ours']) + 1), d['ours'], 'o-', color=OURS, lw=2, label='Exhaustive search (≤ k folds)')
    ax.set_title(title)
    ax.set_xlabel('k')
    ax.grid(axis='y', color='#dddddd', lw=0.8)
    ax.set_xticks(range(1, 7))
axes[0].set_ylabel('median error (unit square)')
axes[0].legend(frameon=False, loc='lower left')
fig.tight_layout()
fig.savefig('paper/fig_rf_comparison.png', dpi=160)

# 2) folds needed to get within eps, over the square (ReferenceFinder rules)
fig, axes = plt.subplots(1, 3, figsize=(10, 3.6))
cmap = ListedColormap(['#cddcf0', '#7f9fd0', '#23406e', '#f0d9a0'])  # <=3, 4, 5, more
norm = BoundaryNorm([0.5, 3.5, 4.5, 5.5, 99.5], cmap.N)
for ax, eps in zip(axes, ['0.002', '0.001', '0.0005']):
    h = json.load(open(f'bench/heat_rf_{eps}.json'))
    n = h['size']
    a = np.array([99 if c == 'x' else int(c) for c in h['cells']]).reshape(n, n)
    a = np.where(a <= 3, 1, a)
    ax.imshow(a, cmap=cmap, norm=norm, extent=(0, 1, 0, 1), interpolation='nearest')
    share = {int(k): v for k, v in h['share'].items()}
    ax.set_title(f'ε = {eps}: ≤4 folds {sum(v for k, v in share.items() if k <= 4):.0%}, 5 folds {share.get(5, 0):.0%}', fontsize=9)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in ['#cddcf0', '#7f9fd0', '#23406e']],
           labels=['≤ 3 folds', '4 folds', '5 folds'], loc='lower center', ncol=3, frameon=False)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig('paper/fig_coverage.png', dpi=160)
print('wrote paper/fig_rf_comparison.png, paper/fig_coverage.png')
