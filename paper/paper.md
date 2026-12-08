# How few folds? Exhaustive, certified search for minimal origami constructions

*Draft, 2026-12-08. Code and data: this repository.*

## Abstract

We ask how many folds are needed to construct a given crease or point on a square sheet of paper, and answer it by
exhaustive search rather than by clever constructions. A fold is one of the Huzita–Justin operations applied to
the creases and edges already present; the paper is unfolded after every fold, so each fold adds one crease, and
points are the intersections of creases and edges. We enumerate every reachable crease pattern up to symmetry, with
exact rational arithmetic for the operations that keep coordinates rational (O1–O5, O7) and with all seven
operations, including the cubic O6, in extended precision. Every reported sequence is replayed by independent code,
in exact fractions or 60-digit arithmetic.

Results. The binary method is not minimal: a crease at 1/16 takes 3 folds, and 1/32 or 1/64 take 4. Allowing O6
shortens some rational targets (a crease at 1/9: 5 folds → 3). A mark at ∛2 − 1 takes 5 folds, which is fewer than
the classical construction that first divides the square into thirds; heptagon angles take 5 folds, nonagon angles
4. Compared with ReferenceFinder under its own rules and on the same 1000 random target points, 4 folds give a median
error of 6.8 × 10⁻⁴ (ReferenceFinder: 1.35 × 10⁻³ at rank 6), and every point of the square is within 5 × 10⁻⁴ of a
point constructible in at most 5 folds. The gap comes from counting: ReferenceFinder's rank counts a reused crease
once per use, while a physical crease, once made, is free to reuse.

## 1. Introduction

Origami constructions are usually presented as methods: the binary method for dyadic fractions, Haga's theorems,
Fujimoto's iterative approximation, diagonal crossings [Lang]. They show how to reach a target but not that no
shorter sequence exists. ReferenceFinder [Lang, RF] searches a database of fold sequences for good approximations
of an arbitrary point or line, but its database is capped, its rank is a tree size, and it does not claim minimality.

We treat the question as a shortest-path problem over crease patterns. The state space grows quickly (about
1.4 million distinct states after 5 rational folds, 286,000 after 4 folds with all operations), but with
canonicalisation under the symmetry group of the square, careful arithmetic and a last-level extension it can be
enumerated far enough to answer practical questions completely, and to certify each answer.

Contributions:

1. An exact enumeration of rational constructions (O1–O5, O7) with symmetry reduction and overflow-safe rational
   arithmetic, giving minimal fold counts for every fraction with denominator ≤ 64 within the search depth.
2. A one-fold-deeper extension for edge-parallel creases and equal divisions that is exact by construction, and
   validated against full enumeration.
3. An extended-precision engine with all seven operations, including O6, targeting algebraic lengths, angles and
   arbitrary points, with a mode that reproduces ReferenceFinder's visibility and flap rules.
4. Independent certification of every reported sequence, and a benchmark against ReferenceFinder.

## 2. Model

- The paper is the unit square. Lines are its four edges and the creases made so far. Points are intersections of
  two lines that lie on the paper.
- One fold creates one new crease by one of the operations below, applied to existing points and lines. The paper
  is unfolded afterwards. Points that exist only in a folded state (as in Haga's theorems) are not used; this
  matches ReferenceFinder, and makes Haga's 2-fold mark at 1/3 cost 3 folds here.
- Operations (Huzita–Justin): O1 line through two points; O2 point onto point; O3 line onto line (both
  bisectors); O4 through a point, perpendicular to a line; O5 through a point, bringing another point onto a line;
  O6 bringing two points onto two lines at once (a cubic); O7 bringing a point onto a line, perpendicular to another
  line.
- Physical constraint: a moved point must land on the paper (O5, O6, O7). The crease must cross the paper.
- Targets:
  - crease at t: an edge-parallel crease at distance t from an edge;
  - mark at t: the last crease meets an edge at distance t;
  - equal division into n: all creases k/n, k = 1..n−1, present;
  - direction kπ/n: a crease at that angle to the edges;
  - point (x, y): the nearest point of the pattern, where the two lines meet at ≥ 20°.
  Positions are counted up to symmetry (t ~ 1 − t).
- ReferenceFinder rules (optional, `RFRULES=1`), read from its source: only visible points and edges are moved
  (per operation, e.g. O2 needs one of the two points on an edge), no flap with aspect ratio below 0.1, and marks
  only where lines cross at ≥ 20°.

## 3. Algorithms

**State and symmetry.** A state is the set of creases. Each state is mapped to a canonical form under the 8
symmetries of the square and hashed (128-bit). Breadth-first search stores the states of each depth; the last depth
is generated but not stored.

**Exact arithmetic (v1).** Lines are kept as reduced integer triples. Arithmetic runs in 128-bit integers; every
operation counts overflow, and a state whose children overflowed is redone entirely in GMP rationals. O3 produces
rational bisectors only when the norms are rational; O5 is solved with reduced rational roots. Forcing GMP for all
states reproduced the fast path exactly (101,574 targets at depth 5 + 1).

**One fold deeper.** A new edge-parallel crease can only arise from a few patterns: through a point (O1, O4, O5
degenerate cases), the midpoint of two points in the same row or column (O2), a bisector of two lines (O3), or the
midpoint of a point and its image moved along an axis onto a line (O7). The extension enumerates only the
combinations that involve the last crease or its new points. It matches full enumeration one level deeper: depth
4 + 1 equals depth 5 (6,490 crease targets), and depth 5 + 1 is consistent with depth 6 (79,390). The algebraic
engine uses the same idea (`LAST=1`), validated as 3 + 1 against 4 (54 crease targets).

**All operations (v2).** Lines are normalised in long double and deduplicated on a 2⁻³⁶ grid. O6 is solved as a
cubic in the parameter of the first point's image along its target line, with Newton polishing. Every move records
its ingredients (operation, indices, root number) so that it can be replayed exactly.

**Reachability maps.** For point targets the engine writes, for every cell of a 16384² grid, the fewest folds that
reach it (all 8 symmetric images), in two layers (any crossing; crossing ≥ 20°). Exact errors for given targets
come from a bucketed nearest-point scan that keeps the actual sequence.

## 4. Verification

- **Independent search.** A separate breadth-first search without symmetry reduction and with its own move
  generation (Python fractions) matches all minimal counts up to 4 folds (207 crease, 1,032 mark, 1 division
  targets). For v2, a float64 search that solves O6 by angle scanning and bisection matches all 42 targets
  reached within 3 folds.
- **Replay.** `tools/verify.py` replays v1 sequences in exact fractions and states, for each fold, every operation
  that can produce it. `tools/certify.py` replays v2 sequences at 60 digits, checks that each fold arises from the
  recorded ingredients, that moved points land on the paper, optionally that ReferenceFinder's rules hold, and
  that the target is hit within 10⁻³⁵ (point targets: that the claimed error is reproduced).
- **Certified so far:** 123 algebraic sequences (free model), 103 under ReferenceFinder's rules, 11,630 point
  sequences (1000 random and 1,326 lattice points, 1–5 folds) and 4,998 of 5,000 line sequences under
  ReferenceFinder's rules. The two exceptions contained a tangent O5 fold that reproduced an existing crease 1.7e-10
  off; their errors are right but one fold was wasted. The engine now treats a crease within 10⁻⁸ of an existing
  line as that line.
- **Errors found by these checks and fixed:** a midline formula that ignored coefficient scale; silent overflow in
  O5; points placed on a line's extension off the paper; target matching too loose for angles (10⁻¹⁰ → 10⁻¹³); a
  flap exactly at the 0.1 limit judged differently in two precisions. In tangent O6 cases (a double root) the
  long-double crease is only good to about 10⁻¹⁰; the certifier accepts such a fold within 10⁻⁸ and continues with
  the exact crease (4 of 11,630 sequences).

## 5. Results: rational targets

Depth 6 (all states) plus one fold deeper for edge-parallel creases and divisions: 727.7 million moves from 1.45
million states at the last level; 448 million 128-bit overflows, handled by redoing 15,053 parent states in GMP;
5 h 26 min on 20 threads, 1.8 GB. Reached: 79,390 crease positions (80,092 with 7 folds) and 154,703 mark positions
with denominator ≤ 1024.

Minimal folds for 1/n (O1–O5, O7, physical constraint):

| n | crease 1/n | mark 1/n | all creases k/n |
|---|---|---|---|
| 3 | 4 | 3 | 5 |
| 4 | 2 | 2 | 3 |
| 5 | 4 | 3 | 7 |
| 6 | 4 | 3 | 7 |
| 7 | 5 | 4 | ≥ 8 |
| 8 | 3 | 2 | 7 |
| 9 | 5 | 4 | ≥ 8 |
| 16 | 3 | 3 | ≥ 8 |

- Every fraction p/q with q ≤ 64 (630 in lowest terms, up to symmetry) has a mark within 5 folds and a crease
  within 6.
- The binary method is not minimal: crease 1/16 in 3 folds (binary: 4), 1/32 in 4 (5), 1/64 in 4 (6); 28 dyadic
  fractions with denominator ≤ 64 beat the binary count.
- Most minimal sequences use a point-to-line fold: O5 or O7 appears in 509 of 630 minimal creases and 426 of 630
  minimal marks.
- Restricting operations (marks, q ≤ 64, within 5 folds): all operations 630; O1–O5 626; O1–O4 with O7 621;
  O1–O4 602; O2 only 212.
- All 314,190 reported sequences are replayed in exact fractions by `tools/verify.py`.

## 6. Results: algebraic targets (all operations, ≤ 5 folds; edge-parallel creases ≤ 6)

| target | mark | crease |
|---|---|---|
| √2 − 1, 2 − √3, 1/√3 | 2 | 3 |
| golden ratio φ − 1 | 3 | 4 |
| ∛2 − 1 and related (5 forms), 1/∛3 | 5 | 6 |
| ∛3 − 1 | > 5 | 6 |
| cos(kπ/7), k = 1, 2, 3 | 5 | 6 |
| cos(π/9) | 4 | 5 |
| angle π/5, 2π/5 | — | 4 |
| angle π/7, 2π/7, 3π/7 | — | 5 |
| angle π/9, 2π/9, 4π/9 | — | 4 |
| angle π/11, π/13 | — | > 5 |

- With O6, a crease at 1/9 takes 3 folds instead of 5.
- Messer's construction of ∛2 needs the trisection creases (5 folds at least in this model) and one O6 fold, so 6 or
  more; the shortest found here uses 5 and no trisection.
- Under ReferenceFinder's rules, the crease 1/12 (3 folds otherwise), 1/11 and 1/13, the heptagon angles and the
  cos(π/9) crease are no longer reachable within 5 folds; all other counts are unchanged.

## 7. Comparison with ReferenceFinder

ReferenceFinder 4 (R. J. Lang) was built locally with default settings (rank ≤ 6, up to 500,000 lines and marks,
5000 × 5000 duplicate grid, 20° minimum crossing, aspect ratio 0.1, visibility on). A driver walks its database
and reports, for each target, the best mark of rank ≤ k. Our side uses `RFRULES=1` and exact sequences.

Median error over 1000 uniform random targets:

| k (folds / rank) | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| ReferenceFinder | 0.227 | 0.130 | 5.25e-2 | 1.46e-2 | 4.75e-3 | 1.35e-3 |
| exhaustive, RF rules | 0.227 | 0.092 | 1.22e-2 | 6.8e-4 | 1.96e-5 | — |

![Median error against folds](fig_rf_comparison.png)

*Figure 1. Median error of the best reference with at most k folds (ReferenceFinder: rank ≤ k), for marks and for
lines, on the same targets. Both searches follow ReferenceFinder's rules.*

![Folds needed over the square](fig_coverage.png)

*Figure 2. Fewest folds that bring a mark within ε of each point, under ReferenceFinder's rules (each pixel shows
the worst case inside it; the shares in the titles are by area).*

Average number of folds to get within ε (targets not reached are counted as 7 for RF and 6 for ours):

| ε | 0.01 | 0.005 | 0.002 | 0.001 | 0.0005 |
|---|---|---|---|---|---|
| ReferenceFinder | 4.86 | 5.39 | 6.07 (30% not reached) | 6.53 (62%) | 6.81 (85%) |
| exhaustive, RF rules | 3.59 | 3.85 | 4.03 | 4.27 | 4.66 (all ≤ 5) |

- On the 0.01 lattice (1,326 points up to symmetry), 884 points are hit exactly within 5 folds.
- Lines. For 1000 random lines (two uniform boundary points on different edges), with ReferenceFinder's own line
  error (worst-case separation of the points where the lines leave the paper; edges count as 0-fold lines on both
  sides), the median error is: ReferenceFinder 1.45e-2 (rank 4), 4.18e-3 (rank 5), 2.36e-3 (rank 6); exhaustive
  search 1.82e-3 (4 folds), 5.9e-5 (5 folds). Lines that cut a corner closely remain hard for both (73 targets stay
  above 10⁻³ at 5 folds; their median chord is 0.71 against 0.99 overall).
- Why: (1) ReferenceFinder's rank is the size of a construction tree; a mark's rank is the sum of its two lines'
  ranks, so shared ancestors are counted twice. On paper, a crease is made once and reused. (2) The database is
  capped at 500,000 entries; the search is exhaustive (ReferenceFinder holds 16,325 marks of rank ≤ 4; our
  4-fold grid has about 1.3 million cells).
- Caveats: we compare marks only (ReferenceFinder also finds line references); rank ≤ 6 against ≤ 5 folds;
  ReferenceFinder is far faster for a single query, and was designed for a different trade-off.

## 8. Pinch marks made in the folded state

Practical folders also mark points while a fold is held: Haga's 1/3 comes from folding a corner to the midpoint of
the opposite edge and pinching where the folded edge crosses a side. We extend the model (`src/pinch.cpp`): each
fold still adds its crease, and in addition, wherever the reflected moving part of a paper edge crosses the
stationary part of an edge at x, both x and its preimage r(x) are marked (both layers are pinched together). These
marks become usable points. Folding the other side yields exactly the same pair {x, r(x)}, so no side choice is
needed. An extension also marks where the reflected edge crosses the stationary part of an existing crease (below).

With pinch marks disabled the engine reproduces the exact v1 counts (≤ 4 folds, all 630 fractions). Every sequence
is replayed at 60 digits with independently recomputed pinch marks (1,260 sequences, none failing), and an
independent float64 search that finds pinch marks by polygon clipping agrees up to 4 folds for all 630 fractions
(571 targets reached, no disagreement at a 1e-10 matching tolerance; at 1e-8 one checker-side near miss, 4.7e-9 from
2/59, had slipped through).

| O1–O5, O7; 630 fractions p/q, q ≤ 64 | mean folds, crease | mean folds, mark | creases needing 6 folds |
|---|---|---|---|
| unfolded state only (v1) | 5.20 | 4.65 | 204 |
| with pinch marks | 4.79 | 4.19 | 19 |

No count increases; 259 creases and 290 marks become shorter. The 1/3 mark takes 2 folds (Haga's first theorem)
and 1/7, 1/11, 1/15 marks take 3 (v1: 4). Marks for 5/21, 1/42, 5/42, 13/42 and 11/60 drop from 5 folds to 3.
Every fraction with q ≤ 64 has a crease within 6 folds and a mark within 5.

*Pinching against creases.* A folder can equally pinch where the folded edge lies across a crease that is visible on
the stationary layer. Adding these marks (here the side folded matters, so both are tried) and searching all
sequences of up to 5 folds (2 h 22 min, 1.4 GB peak after deduplicating children on the fly per thread and
recomputing marks from the creases instead of storing them) gives mean counts of 4.63 (crease) and 3.91 (mark);
98 creases and 172 marks become shorter and none longer. Every fraction with q ≤ 64 now has both a crease and a
mark within 5 folds without O6; the 14/29 and 12/41 marks drop from 5 folds to 3. All 1,260 sequences are certified at
60 digits, and the search agrees with the independent checker up to 4 folds for q ≤ 20
(115 targets reached, no disagreement).

## 9. Related work

Huzita's and Justin's operations and Hatori's seventh; Alperin and Lang's analysis of one-fold axioms; Lang's
essay *Origami and Geometric Constructions* and ReferenceFinder; Messer's cube root of 2; heptagon constructions by
Geretschläger and others; a recent search for heptagon fold sequences (arXiv:2608.13592) without minimality claims.
We are not aware of an exhaustive, certified computation of minimal fold counts.

## 10. Limitations

- Minimality holds within the model: one crease per fold, no multi-fold or layered operations; folded-state
  points only as the edge-edge pinch marks of Section 8.
- v2 uses long double with a 2⁻³⁶ deduplication grid; distinct states closer than that would merge. Every reported
  sequence is certified, but a missed shorter sequence is not excluded by certification alone; the independent
  float64 search agrees up to 3 folds. Rerunning with a coarser (2⁻³⁰, tolerance 10⁻⁹) and a finer (2⁻⁴², 10⁻¹³)
  grid changes the number of 4-fold states by about 0.3% (285,720 / 286,568 / 286,650) but leaves every
  minimal count of the 91 targets unchanged at 5 folds.
- The search depth is 5–6 folds (one more for edge-parallel creases); counts above that are lower bounds.
