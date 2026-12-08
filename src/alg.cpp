// v2: exhaustive search of origami fold sequences with ALL Huzita-Justin operations (O1-O7, including the cubic O6),
// numerically (long double, 64-bit mantissa). Targets: crease directions k*pi/n, creases parallel to an edge and
// marks on an edge at given algebraic positions.
// Model as in v1: each fold adds one crease (fold and unfold); points are intersections of creases and edges;
// a moved point must land on the paper (O5, O6, O7); a crease must cross the paper.
// Equality is decided on a 2^-36 grid (assumption: distinct points/lines of the search are farther apart than ~1e-10).
// usage: alg D [ops mask 0x7F = O1..O7] [targets file] > out
//   targets file lines: "name kind value" with kind in {pos, dir}; pos = position on an edge (we use min(t, 1-t)),
//   dir = crease direction in units of pi (we fold it to [0, 1/4] by the symmetries of the square).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef long double R;
static R TOL = 1e-11L;         // geometric tolerance (env ALG_TOL)
static R GRID = 68719476736.0L;  // 2^36 for hashing (env ALG_GRIDBITS)
static int OPS = 0x7F;

struct Ln { R a, b, c; };  // a x + b y = c, a^2 + b^2 = 1, direction normalised (b > 0 or b == 0, a > 0)
struct Pt { R x, y; R s = 1; };  // s: largest sine of the crossing angle among the line pairs that make the point
static inline long long q(R v) { return llroundl(v * GRID); }
static bool mk(R a, R b, R c, Ln& o) {
    R n = sqrtl(a * a + b * b);
    if (n < 1e-14L) return false;
    a /= n; b /= n; c /= n;
    if (fabsl(b) < 1e-15L) { b = 0; if (a < 0) { a = -a; c = -c; } }
    else if (b < 0) { a = -a; b = -b; c = -c; }
    if (fabsl(a) < 1e-15L) a = 0;
    o = {a, b, c};
    return true;
}
static inline bool same(const Ln& p, const Ln& r) { return fabsl(p.a - r.a) < TOL && fabsl(p.b - r.b) < TOL && fabsl(p.c - r.c) < TOL; }
static inline bool samep(const Pt& p, const Pt& r) { return fabsl(p.x - r.x) < TOL && fabsl(p.y - r.y) < TOL; }
static inline bool onpaper(const Pt& p) { return p.x > -TOL && p.x < 1 + TOL && p.y > -TOL && p.y < 1 + TOL; }
static inline bool crosses(const Ln& l) {  // through the open square
    R v[4] = {-l.c, l.a - l.c, l.b - l.c, l.a + l.b - l.c};
    R mn = *min_element(v, v + 4), mx = *max_element(v, v + 4);
    return mn < -TOL && mx > TOL;
}
static bool meet(const Ln& p, const Ln& r, Pt& o) {
    R det = p.a * r.b - r.a * p.b;
    if (fabsl(det) < 1e-13L) return false;
    o = {(p.c * r.b - r.c * p.b) / det, (p.a * r.c - r.a * p.c) / det};
    if (!onpaper(o)) return false;
    o.x = min(max(o.x, (R)0), (R)1); o.y = min(max(o.y, (R)0), (R)1);
    return true;
}
static bool through(const Pt& p, const Pt& r, Ln& o) {
    if (samep(p, r)) return false;
    R a = r.y - p.y, b = p.x - r.x;
    return mk(a, b, a * p.x + b * p.y, o);
}
static bool bisect(const Pt& p, const Pt& r, Ln& o) {
    if (samep(p, r)) return false;
    return mk(r.x - p.x, r.y - p.y, (r.x * r.x + r.y * r.y - p.x * p.x - p.y * p.y) / 2, o);
}
static inline Pt reflect(const Pt& p, const Ln& l) {
    R t = l.a * p.x + l.b * p.y - l.c;
    return {p.x - 2 * l.a * t, p.y - 2 * l.b * t};
}
static inline R dist(const Pt& p, const Ln& l) { return l.a * p.x + l.b * p.y - l.c; }

// real roots of c3 t^3 + c2 t^2 + c1 t + c0, polished by Newton
static int cubic_roots(R c3, R c2, R c1, R c0, R* out) {
    R scale = max(max(fabsl(c3), fabsl(c2)), max(fabsl(c1), fabsl(c0)));
    if (scale == 0) return 0;
    c3 /= scale; c2 /= scale; c1 /= scale; c0 /= scale;
    int n = 0;
    if (fabsl(c3) < 1e-12L) {  // quadratic (or linear)
        if (fabsl(c2) < 1e-12L) { if (fabsl(c1) > 1e-12L) out[n++] = -c0 / c1; return n; }
        R d = c1 * c1 - 4 * c2 * c0;
        if (d < -1e-18L) return 0;
        d = sqrtl(max(d, (R)0));
        R qq = -0.5L * (c1 + (c1 >= 0 ? d : -d));
        if (fabsl(qq) > 1e-18L) { out[n++] = qq / c2; out[n++] = c0 / qq; } else out[n++] = -c1 / (2 * c2);
    } else {
        R A = c2 / c3, B = c1 / c3, C = c0 / c3;
        R Q = (A * A - 3 * B) / 9, Rr = (2 * A * A * A - 9 * A * B + 27 * C) / 54;
        R Q3 = Q * Q * Q;
        if (Rr * Rr < Q3) {
            R th = acosl(Rr / sqrtl(Q3)), s = -2 * sqrtl(Q);
            out[n++] = s * cosl(th / 3) - A / 3;
            out[n++] = s * cosl((th + 2 * M_PI) / 3) - A / 3;
            out[n++] = s * cosl((th - 2 * M_PI) / 3) - A / 3;
        } else {
            R AA = -cbrtl(fabsl(Rr) + sqrtl(Rr * Rr - Q3));
            if (Rr < 0) AA = -AA;
            R BB = AA != 0 ? Q / AA : 0;
            out[n++] = AA + BB - A / 3;
            // a double root shows up as Rr^2 == Q3 (within rounding): add it
            if (fabsl(Rr * Rr - Q3) < 1e-16L * max((R)1, fabsl(Q3))) out[n++] = -(AA + BB) / 2 - A / 3;
        }
    }
    for (int i = 0; i < n; i++) {  // Newton polish on the original polynomial
        R t = out[i];
        for (int it = 0; it < 3; it++) {
            R f = ((c3 * t + c2) * t + c1) * t + c0, df = (3 * c3 * t + 2 * c2) * t + c1;
            if (fabsl(df) < 1e-30L) break;
            t -= f / df;
        }
        out[i] = t;
    }
    return n;
}

// ---------------------------------------------------------------- moves
struct LH { size_t operator()(const array<long long, 3>& k) const { return k[0] * 1000003ull ^ k[1] * 998244353ull ^ k[2] * 1000000007ull; } };
static inline array<long long, 3> lkey(const Ln& l) { return {q(l.a), q(l.b), q(l.c)}; }
static const Ln EDGES[4] = {{0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}};
static void points_of(const vector<Ln>& L, vector<Pt>& P) {
    P.clear();
    for (size_t i = 0; i < L.size(); i++)
        for (size_t j = i + 1; j < L.size(); j++) {
            Pt p;
            if (!meet(L[i], L[j], p)) continue;
            p.s = fabsl(L[i].a * L[j].b - L[j].a * L[i].b);
            bool dup = false;
            for (auto& r : P) if (samep(p, r)) { dup = true; r.s = max(r.s, p.s); break; }
            if (!dup) P.push_back(p);
        }
}
struct Mv { int op, i, j, k, l, root; };  // operation and its ingredients (indices into P and L)
template <class F> static void moves_of(const vector<Ln>& L, const vector<Pt>& P, F&& emit) {
    // emit(line, move); duplicates are removed by the caller
    Ln t;
    for (size_t i = 0; i < P.size(); i++)
        for (size_t j = i + 1; j < P.size(); j++) {
            if ((OPS & 1) && through(P[i], P[j], t)) emit(t, Mv{1, (int)i, (int)j, -1, -1, 0});
            if ((OPS & 2) && bisect(P[i], P[j], t)) emit(t, Mv{2, (int)i, (int)j, -1, -1, 0});
        }
    for (size_t i = 0; i < L.size(); i++) {
        const Ln& l = L[i];
        if (OPS & 8) for (size_t pi = 0; pi < P.size(); pi++) { auto& p = P[pi]; if (mk(-l.b, l.a, -l.b * p.x + l.a * p.y, t)) emit(t, Mv{4, (int)pi, (int)i, -1, -1, 0}); }
        if (OPS & 4)
            for (size_t j = i + 1; j < L.size(); j++) {
                const Ln& m = L[j];
                if (fabsl(l.a * m.b - m.a * l.b) < 1e-13L) {  // parallel (same normal after normalisation)
                    if (fabsl(l.c - m.c) > TOL && mk(l.a, l.b, (l.c + m.c) / 2, t)) emit(t, Mv{3, (int)i, (int)j, -1, -1, 0});
                } else {
                    if (mk(l.a - m.a, l.b - m.b, l.c - m.c, t)) emit(t, Mv{3, (int)i, (int)j, -1, -1, 1});
                    if (mk(l.a + m.a, l.b + m.b, l.c + m.c, t)) emit(t, Mv{3, (int)i, (int)j, -1, -1, 2});
                }
            }
    }
    if (OPS & 16)  // O5: through r, bring p onto l
        for (size_t pi = 0; pi < P.size(); pi++)
            for (size_t ri = 0; ri < P.size(); ri++) {
                auto& p = P[pi]; auto& r = P[ri];
                if (samep(p, r)) continue;
                R R2 = (p.x - r.x) * (p.x - r.x) + (p.y - r.y) * (p.y - r.y);
                for (size_t li = 0; li < L.size(); li++) {
                    auto& l = L[li];
                    R d = dist(r, l), h2 = R2 - d * d;
                    if (h2 < -1e-18L) continue;
                    R h = sqrtl(max(h2, (R)0));
                    Pt f = {r.x - l.a * d, r.y - l.b * d};
                    for (int s = -1; s <= 1; s += 2) {
                        if (h < 1e-15L && s == 1) break;
                        Pt X = {f.x - s * l.b * h, f.y + s * l.a * h};
                        if (samep(X, p) || !onpaper(X)) continue;
                        if (bisect(p, X, t)) emit(t, Mv{5, (int)pi, (int)ri, (int)li, -1, s});
                    }
                }
            }
    if (OPS & 64)  // O7: p onto l1, crease perpendicular to l2
        for (size_t pi = 0; pi < P.size(); pi++)
            for (size_t a1 = 0; a1 < L.size(); a1++)
                for (size_t a2 = 0; a2 < L.size(); a2++) {
                    auto& p = P[pi]; auto& l1 = L[a1]; auto& l2 = L[a2];
                    R nx = -l2.b, ny = l2.a, den = l1.a * nx + l1.b * ny;
                    if (fabsl(den) < 1e-13L) continue;
                    R tt = (l1.c - l1.a * p.x - l1.b * p.y) / den;
                    if (fabsl(tt) < 1e-14L) continue;
                    Pt X = {p.x + tt * nx, p.y + tt * ny};
                    if (onpaper(X) && bisect(p, X, t)) emit(t, Mv{7, (int)pi, (int)a1, (int)a2, -1, 0});
                }
    if (OPS & 32)  // O6: p1 onto l1 and p2 onto l2 at once (cubic)
        for (size_t i1 = 0; i1 < P.size(); i1++)
            for (size_t a1 = 0; a1 < L.size(); a1++) {
                const Ln& l1 = L[a1];
                const Pt& p1 = P[i1];
                if (fabsl(dist(p1, l1)) < TOL) continue;
                Pt f1 = {l1.a * l1.c, l1.b * l1.c};  // foot of the origin
                Pt d1 = {-l1.b, l1.a};
                Pt A = {f1.x - p1.x, f1.y - p1.y};
                R AA = A.x * A.x + A.y * A.y, AB = A.x * d1.x + A.y * d1.y;
                R f1sq = f1.x * f1.x + f1.y * f1.y, p1sq = p1.x * p1.x + p1.y * p1.y;
                for (size_t i2 = 0; i2 < P.size(); i2++) {
                    if (i2 == i1) continue;
                    const Pt& p2 = P[i2];
                    R h0 = A.x * p2.x + A.y * p2.y - (f1sq - p1sq) / 2, h1 = d1.x * p2.x + d1.y * p2.y;
                    for (size_t a2 = 0; a2 < L.size(); a2++) {
                        const Ln& l2 = L[a2];
                        R k0 = dist(p2, l2);
                        if (fabsl(k0) < TOL) continue;
                        R nA = l2.a * A.x + l2.b * A.y, nB = l2.a * d1.x + l2.b * d1.y;
                        // g(t) = k0 |n|^2 - 2 (n2.n) (n.p2 - c),  n = A + t d1
                        R c3 = nB, c2 = k0 + nA - 2 * nB * h1, c1 = 2 * k0 * AB - 2 * (nA * h1 + nB * h0), c0 = k0 * AA - 2 * nA * h0;
                        R roots[3];
                        int nr = cubic_roots(c3, c2, c1, c0, roots);
                        for (int k = 0; k < nr; k++) {
                            Pt X = {f1.x + roots[k] * d1.x, f1.y + roots[k] * d1.y};
                            if (!onpaper(X) || samep(X, p1)) continue;
                            if (!bisect(p1, X, t)) continue;
                            Pt Y = reflect(p2, t);
                            if (!onpaper(Y) || fabsl(dist(Y, l2)) > 1e-9L) continue;  // root check
                            emit(t, Mv{6, (int)i1, (int)a1, (int)i2, (int)a2, k});
                        }
                    }
                }
            }
}

// ---------------------------------------------------------------- ReferenceFinder's practical rules (option RFRULES=1)
// visibility: a moved point / line must be on the edge of the paper (per operation, as in ReferenceFinder 4),
// and no fold may leave a flap with aspect ratio < 0.1 (Paper::MakesSkinnyFlap).
static bool RFRULES = false;
static inline bool edgept(const Pt& p) { return fabsl(p.x) < TOL || fabsl(p.x - 1) < TOL || fabsl(p.y) < TOL || fabsl(p.y - 1) < TOL; }
static void clip(const Ln& l, Pt& a, Pt& b) {
    Pt c[4]; int n = 0;
    for (auto& e : EDGES) { Pt p; if (meet(l, e, p)) { bool dup = false; for (int i = 0; i < n; i++) if (samep(c[i], p)) dup = true; if (!dup && n < 4) c[n++] = p; } }
    a = c[0]; b = n > 1 ? c[1] : c[0];
    // the two farthest apart
    R best = -1;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { R d = hypotl(c[i].x - c[j].x, c[i].y - c[j].y); if (d > best) { best = d; a = c[i]; b = c[j]; } }
}
static inline R aspect(const Pt& a, const Pt& b, const Pt& c) {
    R w = max(max(a.x, b.x), c.x) - min(min(a.x, b.x), c.x), h = max(max(a.y, b.y), c.y) - min(min(a.y, b.y), c.y);
    if (fabsl(w) < 1e-12L && fabsl(h) < 1e-12L) return 0;
    return fabsl(w) <= fabsl(h) ? w / h : h / w;
}
static bool skinny(const Ln& l) {
    Pt p1, p2; clip(l, p1, p2);
    Pt m = {(p1.x + p2.x) / 2, (p1.y + p2.y) / 2};
    Ln b; if (!mk(-l.b, l.a, -l.b * m.x + l.a * m.y, b)) return true;
    Pt b1, b2; clip(b, b1, b2);
    return aspect(p1, p2, b1) < 0.1L - 1e-12L || aspect(p1, p2, b2) < 0.1L - 1e-12L;  // exactly 0.1 is allowed, as in RF
}
static bool rf_ok(const vector<Ln>& L, const vector<Pt>& P, const Ln& m, const struct Mv& o);

// ---------------------------------------------------------------- symmetry
struct Sym { int swap, sx, tx, sy, ty; };
static const Sym SYMS[8] = {{0, 1, 0, 1, 0}, {0, -1, 1, 1, 0}, {0, 1, 0, -1, 1}, {0, -1, 1, -1, 1},
                            {1, 1, 0, 1, 0}, {1, -1, 1, 1, 0}, {1, 1, 0, -1, 1}, {1, -1, 1, -1, 1}};
static inline Pt mapp(const Pt& p, const Sym& s) {
    R u = s.swap ? p.y : p.x, v = s.swap ? p.x : p.y;
    return {s.sx * u + s.tx, s.sy * v + s.ty};
}
static Ln mapl(const Ln& l, const Sym& s) {
    Pt f = {l.a * l.c, l.b * l.c}, g = {f.x - l.b, f.y + l.a};
    Ln o; through(mapp(f, s), mapp(g, s), o);
    return o;
}
// line targets (env LINES=file "x1 y1 x2 y2", LINESOUT=file): ReferenceFinder's line error = worst-case separation of
// the points where the two lines leave the paper (best matching); best line within exactly k folds, with the sequence
static inline R perim(const Pt& p) {  // position along the boundary, 0..4
    if (fabsl(p.y) < 1e-9L) return p.x;
    if (fabsl(p.x - 1) < 1e-9L) return 1 + p.y;
    if (fabsl(p.y - 1) < 1e-9L) return 2 + (1 - p.x);
    return 3 + (1 - p.y);
}
struct LImg { Pt a, b; int id, g; };
struct LBest { R err = 9; vector<Ln> seq; vector<struct Mv> ops; int g = 0; };
static vector<array<R, 4>> LT;  // targets
static vector<LImg> LIM;         // their 8 images
static const int LB_N = 400, LB_K = 10;                      // boundary cells of 0.01, neighbours within 10 cells
static const R LB_R = (R)LB_K / 100 / 1.41421356237309505L;  // every line within this error is found
static vector<vector<int>> LBK;
static inline R lerr(const Pt& u1, const Pt& u2, const Pt& a, const Pt& b) {
    R e1 = max(hypotl(u1.x - a.x, u1.y - a.y), hypotl(u2.x - b.x, u2.y - b.y));
    R e2 = max(hypotl(u1.x - b.x, u1.y - b.y), hypotl(u2.x - a.x, u2.y - a.y));
    return min(e1, e2);
}
struct Key { unsigned long long h1, h2; bool operator==(const Key& o) const { return h1 == o.h1 && h2 == o.h2; } };
struct KH { size_t operator()(const Key& k) const { return k.h1 ^ (k.h2 * 0x9E3779B97F4A7C15ULL); } };
static inline unsigned long long mix(unsigned long long h, unsigned long long v) { h ^= v + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2); h *= 0xff51afd7ed558ccdULL; return h ^ (h >> 33); }
static Key canon(const vector<Ln>& cr) {
    Key best{~0ULL, ~0ULL};
    vector<array<long long, 3>> im(cr.size());
    for (auto& s : SYMS) {
        for (size_t i = 0; i < cr.size(); i++) im[i] = lkey(mapl(cr[i], s));
        sort(im.begin(), im.end());
        unsigned long long h1 = 1469598103934665603ULL, h2 = 0x84222325cbf29ce4ULL;
        for (auto& k : im) for (int j = 0; j < 3; j++) { h1 = mix(h1, k[j] + j); h2 = mix(h2 ^ 0x5bd1e995, k[2 - j] * 31 + j); }
        if (h1 < best.h1 || (h1 == best.h1 && h2 < best.h2)) best = {h1, h2};
    }
    return best;
}

// ---------------------------------------------------------------- targets
struct Tgt { string name; int kind; R v; };  // kind 0 = pos (crease or mark), 1 = dir
// point targets (env PTS=file "x y" per line, PTSOUT=file): best point reached with exactly <= k folds, with the sequence
static inline Pt fund(Pt p) {  // fold into 0 <= x <= y <= 1/2
    p.x = min(p.x, 1 - p.x); p.y = min(p.y, 1 - p.y);
    if (p.x > p.y) swap(p.x, p.y);
    return p;
}
struct PBest { R err = 9; vector<Ln> seq; vector<struct Mv> ops; Pt at; };
static vector<Pt> PT, PTF;
// buckets over the fundamental triangle (x, y in [0, 1/2]): cell 1/(2 PB_N); neighbours within PB_K cells cover radius PB_R
static const int PB_N = 100, PB_K = 4;
static const R PB_R = (R)PB_K / (2 * PB_N);
static vector<vector<int>> PBK;
static vector<Tgt> TG;
static inline R foldpos(R t) { return min(t, 1 - t); }
static inline R folddir(R phi) {  // direction in units of pi, folded by the 8 symmetries to [0, 1/4]
    phi = fmodl(phi, 1.0L); if (phi < 0) phi += 1;
    if (phi > 0.5L) phi = 1 - phi;
    if (phi > 0.25L) phi = 0.5L - phi;
    return phi;
}
static bool rf_ok(const vector<Ln>& L, const vector<Pt>& P, const Ln& m, const Mv& o) {
    auto el = [&](int i) { return i >= 0 && i < 4; };  // the first four lines are the edges
    auto ep = [&](int i) { return edgept(P[i]); };
    bool vis = true;
    switch (o.op) {
        case 2: vis = ep(o.i) || ep(o.j); break;
        case 3: {
            if (el(o.i) || el(o.j)) break;
            auto lands = [&](const Ln& l) { Pt a, b; clip(l, a, b); return onpaper(reflect(a, m)) && onpaper(reflect(b, m)); };
            vis = lands(L[o.i]) || lands(L[o.j]);
            break;
        }
        case 5: vis = ep(o.i) || el(o.k); break;
        case 7: vis = ep(o.i) || el(o.j); break;
        case 6: {
            bool same = (dist(P[o.i], m) > 0) == (dist(P[o.k], m) > 0);
            vis = same ? ((ep(o.i) && ep(o.k)) || (el(o.j) && el(o.l))) : ((ep(o.i) && el(o.l)) || (ep(o.k) && el(o.j)));
            break;
        }
        default: break;
    }
    return vis && !skinny(m);
}
struct Best { int folds; vector<Ln> seq; vector<Mv> ops; };
// grid of the fewest folds that reach each cell with a point (all points / points whose lines cross at >= 20 degrees)
static const int GN = 16384;
static vector<uint8_t> GALL, GANG;
static const R MINSINE = 0.342L;  // ReferenceFinder's sMinAngleSine
static inline void gmark1(const Pt& p, int d);
static inline void gmark(const Pt& p, int d) {  // states are kept up to symmetry: mark all 8 images
    R xs[2] = {p.x, 1 - p.x}, ys[2] = {p.y, 1 - p.y};
    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) {
        Pt q = p; q.x = xs[a]; q.y = ys[b]; gmark1(q, d);
        q.x = ys[b]; q.y = xs[a]; gmark1(q, d);
    }
}
static inline void gmark1(const Pt& p, int d) {
    int ix = min(GN - 1, max(0, (int)(p.x * GN))), iy = min(GN - 1, max(0, (int)(p.y * GN)));
    size_t c = (size_t)iy * GN + ix;
    if (GALL[c] > d) GALL[c] = d;
    if (p.s >= MINSINE && GANG[c] > d) GANG[c] = d;
}

int main(int argc, char** argv) {
    int D = argc > 1 ? atoi(argv[1]) : 3;
    if (argc > 2) OPS = (int)strtol(argv[2], nullptr, 0);
    if (argc > 3) {
        ifstream f(argv[3]); string name, kind; long double v;
        while (f >> name >> kind >> v) TG.push_back({name, kind == "dir" ? 1 : 0, kind == "dir" ? folddir(v) : foldpos(v)});
    }
    int NT = TG.size();
    if (getenv("PTS")) { ifstream f(getenv("PTS")); R x, y; while (f >> x >> y) { PT.push_back({x, y}); PTF.push_back(fund({x, y})); } }
    int NP = PT.size();
    PBK.assign(PB_N * PB_N, {});
    for (int i = 0; i < NP; i++) PBK[min(PB_N - 1, (int)(PTF[i].y * 2 * PB_N)) * PB_N + min(PB_N - 1, (int)(PTF[i].x * 2 * PB_N))].push_back(i);
    vector<vector<PBest>> pbest(NP, vector<PBest>(D + 1));
    if (getenv("LINES")) { ifstream f(getenv("LINES")); R a, b, c, e; while (f >> a >> b >> c >> e) LT.push_back({a, b, c, e}); }
    int NL = LT.size();
    LBK.assign(LB_N * LB_N, {});
    for (int i = 0; i < NL; i++) {
        Ln t; through({LT[i][0], LT[i][1]}, {LT[i][2], LT[i][3]}, t);
        for (int g = 0; g < 8; g++) {
            Pt a, b; clip(mapl(t, SYMS[g]), a, b);
            LIM.push_back({a, b, i, g});
            int ia = min(LB_N - 1, (int)(perim(a) * 100)), ib = min(LB_N - 1, (int)(perim(b) * 100));
            LBK[ia * LB_N + ib].push_back((int)LIM.size() - 1);
            if (ia != ib) LBK[ib * LB_N + ia].push_back((int)LIM.size() - 1);
        }
    }
    vector<vector<LBest>> lbest(NL, vector<LBest>(D + 1));
    if (getenv("ALG_TOL")) TOL = strtold(getenv("ALG_TOL"), nullptr);
    if (getenv("ALG_GRIDBITS")) GRID = ldexpl(1.0L, atoi(getenv("ALG_GRIDBITS")));
    const char* gridout = getenv("GRID");
    RFRULES = getenv("RFRULES") != nullptr;
    if (gridout) { GALL.assign((size_t)GN * GN, 255); GANG.assign((size_t)GN * GN, 255); }
    // best[target][0 = crease, 1 = mark] for pos; best[target][0] for dir
    vector<array<Best, 2>> best(NT);
    const bool LASTX = getenv("LAST") != nullptr;  // also edge-parallel creases with one more fold (free model)
    vector<Best> best7(NT);
    for (auto& b : best7) b.folds = 99;
    for (auto& b : best) b[0].folds = b[1].folds = 99;
    vector<pair<vector<Ln>, vector<Mv>>> level = {{{}, {}}};
    unordered_set<Key, KH> seen;
    seen.insert(canon({}));
    auto t0 = chrono::steady_clock::now();
    for (int d = 1; d <= D; d++) {
        int T = omp_get_max_threads();
        vector<vector<pair<vector<Ln>, vector<Mv>>>> next(T);
        vector<vector<array<Best, 2>>> lb(T, best);
        vector<vector<Best>> lb7(LASTX ? T : 0, best7);
        vector<vector<vector<PBest>>> lp(NP ? T : 0, pbest);
        vector<vector<vector<LBest>>> ll(NL ? T : 0, lbest);
        long long nmoves = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : nmoves)
        for (size_t si = 0; si < level.size(); si++) {
            int tid = omp_get_thread_num();
            auto& cr = level[si].first;
            auto& ops = level[si].second;
            vector<Ln> L(EDGES, EDGES + 4);
            L.insert(L.end(), cr.begin(), cr.end());
            vector<Pt> P;
            points_of(L, P);
            if (gridout) for (auto& p : P) gmark(p, (int)cr.size());
            auto ptcheck = [&](const Pt& p, int k, const vector<Ln>& seq, const vector<Mv>& o) {
                if (p.s < MINSINE) return;  // marks need lines crossing at >= 20 degrees
                Pt f = fund(p);
                auto upd = [&](int i) {
                    R e = hypotl(f.x - PTF[i].x, f.y - PTF[i].y);
                    if (e < lp[tid][i][k].err) { lp[tid][i][k].err = e; lp[tid][i][k].seq = seq; lp[tid][i][k].ops = o; lp[tid][i][k].at = p; }
                };
                if (k <= 3) { for (int i = 0; i < NP; i++) upd(i); return; }
                // from 4 folds on, every target has a reference point within PB_R, so only nearby targets can improve
                int bx = min(PB_N - 1, (int)(f.x * 2 * PB_N)), by = min(PB_N - 1, (int)(f.y * 2 * PB_N));
                for (int y = max(0, by - PB_K); y <= min(PB_N - 1, by + PB_K); y++)
                    for (int x = max(0, bx - PB_K); x <= min(PB_N - 1, bx + PB_K); x++)
                        for (int i : PBK[y * PB_N + x]) upd(i);
            };
            if (NP) for (auto& p : P) ptcheck(p, (int)cr.size(), cr, ops);
            auto lncheck = [&](const Ln& m, int k, const vector<Ln>& seq, const vector<Mv>& o, bool extend) {
                Pt u1, u2; clip(m, u1, u2);
                auto upd = [&](int j) {
                    auto& im = LIM[j]; R e = lerr(u1, u2, im.a, im.b);
                    auto& b = ll[tid][im.id][k];
                    if (e < b.err) { b.err = e; b.seq = seq; b.ops = o; b.g = im.g; if (extend) { b.seq.push_back(m); } }
                };
                if (k <= 3) { for (int j = 0; j < (int)LIM.size(); j++) upd(j); return; }
                int a = min(LB_N - 1, (int)(perim(u1) * 100)), b = min(LB_N - 1, (int)(perim(u2) * 100));
                for (int x = -LB_K; x <= LB_K; x++)
                    for (int y = -LB_K; y <= LB_K; y++)
                        for (int j : LBK[((a + x + LB_N) % LB_N) * LB_N + (b + y + LB_N) % LB_N]) upd(j);
            };
            if (NL && !cr.empty()) lncheck(cr.back(), (int)cr.size(), cr, ops, false);
            unordered_set<array<long long, 3>, LH> got;
            for (auto& l : L) got.insert(lkey(l));
            auto& B = lb[tid];
            moves_of(L, P, [&](const Ln& m, const Mv& op) {
                if (!crosses(m)) return;
                if (RFRULES && !rf_ok(L, P, m, op)) return;
                // a tangent O5/O6 (double root) is only good to ~1e-10 in long double: treat a crease that close to an
                // existing line as that line, so that no spurious near-parallel pair (and no fake intersection) appears
                for (auto& l : L)
                    if ((fabsl(l.a - m.a) < 1e-8L && fabsl(l.b - m.b) < 1e-8L && fabsl(l.c - m.c) < 1e-8L) ||
                        (fabsl(l.a + m.a) < 1e-8L && fabsl(l.b + m.b) < 1e-8L && fabsl(l.c + m.c) < 1e-8L)) return;
                if (!got.insert(lkey(m)).second) return;
                nmoves++;
                auto record = [&](int ti, int slot) {
                    if (B[ti][slot].folds <= d) return;
                    B[ti][slot].folds = d;
                    B[ti][slot].seq = cr; B[ti][slot].seq.push_back(m);
                    B[ti][slot].ops = ops; B[ti][slot].ops.push_back(op);
                };
                if (NT) {
                    bool axis = fabsl(m.a) < 1e-14L || fabsl(m.b) < 1e-14L;
                    R pos = axis ? foldpos(fabsl(m.a) < 1e-14L ? m.c / m.b : m.c / m.a) : -1;
                    R dir = folddir(atan2l(-m.a, m.b) / M_PI);  // direction of the line
                    // marks: where m meets an edge
                    R mk_[8]; int nm = 0;
                    for (auto& e : EDGES) { Pt p; if (meet(m, e, p)) { mk_[nm++] = foldpos(p.x); mk_[nm++] = foldpos(p.y); } }
                    for (int ti = 0; ti < NT; ti++) {
                        const Tgt& g = TG[ti];
                        if (g.kind == 1) { if (fabsl(dir - g.v) < 1e-13L) record(ti, 0); continue; }
                        if (axis && fabsl(pos - g.v) < 1e-13L) record(ti, 0);
                        for (int k = 0; k < nm; k++) if (mk_[k] > 1e-10L && fabsl(mk_[k] - g.v) < 1e-13L) { record(ti, 1); break; }
                    }
                }
                if (LASTX && d == D && NT) {
                    vector<Pt> NPt;
                    for (auto& l : L) { Pt p; if (meet(m, l, p)) NPt.push_back(p); }
                    auto& B7 = lb7[tid];
                    auto cand = [&](int vert, R v) {
                        if (v < TOL || v > 1 - TOL) return;
                        R u = foldpos(v);
                        for (int ti = 0; ti < NT; ti++) {
                            if (TG[ti].kind != 0 || fabsl(u - TG[ti].v) > 1e-13L) continue;
                            if (best[ti][0].folds <= d || B7[ti].folds <= d + 1) continue;
                            // confirm with a real move of the child state, and keep its ingredients
                            vector<Ln> Lc = L; Lc.push_back(m);
                            vector<Pt> Pc; points_of(Lc, Pc);
                            Ln want; vert ? mk(1, 0, v, want) : mk(0, 1, v, want);
                            bool found = false; Mv got_mv{};
                            moves_of(Lc, Pc, [&](const Ln& c, const Mv& o) { if (!found && same(c, want) && crosses(c)) { found = true; got_mv = o; } });
                            if (!found) continue;
                            B7[ti].folds = d + 1;
                            B7[ti].seq = cr; B7[ti].seq.push_back(m); B7[ti].seq.push_back(want);
                            B7[ti].ops = ops; B7[ti].ops.push_back(op); B7[ti].ops.push_back(got_mv);
                        }
                    };
                    vector<Pt> all = P; all.insert(all.end(), NPt.begin(), NPt.end());
                    for (auto& p : NPt) {
                        cand(1, p.x); cand(0, p.y);                       // O4 through the point
                        for (auto& q : all) {                             // O2 with a point in the same row / column
                            if (fabsl(p.y - q.y) < TOL && fabsl(p.x - q.x) > TOL) cand(1, (p.x + q.x) / 2);
                            if (fabsl(p.x - q.x) < TOL && fabsl(p.y - q.y) > TOL) cand(0, (p.y + q.y) / 2);
                        }
                    }
                    for (auto& l : L) {                                   // O3 of m with another line
                        Ln t1, t2;
                        if (fabsl(l.a * m.b - m.a * l.b) < 1e-13L) { if (mk(l.a, l.b, (l.c + m.c) / 2, t1) && (fabsl(t1.a) < 1e-14L || fabsl(t1.b) < 1e-14L)) cand(fabsl(t1.b) < 1e-14L, t1.c / (fabsl(t1.b) < 1e-14L ? t1.a : t1.b)); continue; }
                        if (mk(l.a - m.a, l.b - m.b, l.c - m.c, t1) && (fabsl(t1.a) < 1e-14L || fabsl(t1.b) < 1e-14L)) cand(fabsl(t1.b) < 1e-14L, t1.c / (fabsl(t1.b) < 1e-14L ? t1.a : t1.b));
                        if (mk(l.a + m.a, l.b + m.b, l.c + m.c, t2) && (fabsl(t2.a) < 1e-14L || fabsl(t2.b) < 1e-14L)) cand(fabsl(t2.b) < 1e-14L, t2.c / (fabsl(t2.b) < 1e-14L ? t2.a : t2.b));
                    }
                    auto o7axis = [&](const Pt& p, const Ln& l1) {        // move p straight across onto l1
                        if (fabsl(l1.a) > 1e-14L) { R X = (l1.c - l1.b * p.y) / l1.a; if (X > -TOL && X < 1 + TOL && fabsl(X - p.x) > TOL) cand(1, (p.x + X) / 2); }
                        if (fabsl(l1.b) > 1e-14L) { R Y = (l1.c - l1.a * p.x) / l1.b; if (Y > -TOL && Y < 1 + TOL && fabsl(Y - p.y) > TOL) cand(0, (p.y + Y) / 2); }
                    };
                    for (auto& p : NPt) { for (auto& l : L) o7axis(p, l); o7axis(p, m); }
                    for (auto& p : P) o7axis(p, m);
                }
                if (NL && d == D) {
                    auto o = ops; o.push_back(op);
                    lncheck(m, d, cr, o, true);
                }
                if (NP && d == D)
                    for (auto& l : L) { Pt p; if (meet(m, l, p)) { p.s = fabsl(m.a * l.b - l.a * m.b); if (p.s >= MINSINE) { auto c = cr; c.push_back(m); auto o = ops; o.push_back(op); ptcheck(p, d, c, o); } } }
                if (gridout && d == D)
                    for (auto& l : L) { Pt p; if (meet(m, l, p)) { p.s = fabsl(m.a * l.b - l.a * m.b); gmark(p, d); } }
                if (d < D) {
                    auto c = cr; c.push_back(m);
                    auto o = ops; o.push_back(op);
                    next[tid].push_back({move(c), move(o)});
                }
            });
        }
        for (int t = 0; t < (int)lb7.size(); t++)
            for (int ti = 0; ti < NT; ti++) if (lb7[t][ti].folds < best7[ti].folds) best7[ti] = lb7[t][ti];
        for (int t = 0; t < (int)ll.size(); t++)
            for (int i = 0; i < NL; i++)
                for (int k = 0; k <= D; k++) if (ll[t][i][k].err < lbest[i][k].err) lbest[i][k] = ll[t][i][k];
        for (int t = 0; t < (int)lp.size(); t++)
            for (int i = 0; i < NP; i++)
                for (int k = 0; k <= D; k++) if (lp[t][i][k].err < pbest[i][k].err) pbest[i][k] = lp[t][i][k];
        for (int t = 0; t < T; t++)
            for (int ti = 0; ti < NT; ti++)
                for (int s = 0; s < 2; s++)
                    if (lb[t][ti][s].folds < best[ti][s].folds) best[ti][s] = lb[t][ti][s];
        vector<pair<vector<Ln>, vector<Mv>>> nl;
        if (d < D)
            for (int t = 0; t < T; t++) {
                for (auto& s : next[t]) if (seen.insert(canon(s.first)).second) nl.push_back(move(s));
                vector<pair<vector<Ln>, vector<Mv>>>().swap(next[t]);
            }
        double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        fprintf(stderr, "depth %d: from %zu states, %lld moves, new states %zu, %.1fs\n", d, level.size(), nmoves, nl.size(), secs);
        level.swap(nl);
    }
    if (NP) {  // map each best sequence by the symmetry that takes its point to the target
        FILE* f = fopen(getenv("PTSOUT") ? getenv("PTSOUT") : "/dev/stdout", "w");
        for (int i = 0; i < NP; i++)
            for (int k = 1; k <= D; k++) {
                auto& b = pbest[i][k];
                fprintf(f, "%.12Lf %.12Lf %d", PT[i].x, PT[i].y, k);
                if (b.err > 8) { fprintf(f, " -\n"); continue; }
                if (k >= 4 && b.err > PB_R) fprintf(stderr, "warning: target %d at %d folds has error %Lg > bucket radius\n", i, k, b.err);
                int gs = 0; R be = 9;
                for (int g = 0; g < 8; g++) { Pt q = mapp(b.at, SYMS[g]); R e = hypotl(q.x - PT[i].x, q.y - PT[i].y); if (e < be) { be = e; gs = g; } }
                Pt q = mapp(b.at, SYMS[gs]);
                fprintf(f, " %.3Le %.15Lf %.15Lf sym%d at:%.18Lg,%.18Lg", be, q.x, q.y, gs, b.at.x, b.at.y);
                for (size_t j = 0; j < b.seq.size(); j++) { auto& o = b.ops[j]; auto& l = b.seq[j]; fprintf(f, " O%d[%d,%d,%d,%d,%d]:%.21Lg,%.21Lg,%.21Lg", o.op, o.i, o.j, o.k, o.l, o.root, l.a, l.b, l.c); }
                fprintf(f, "\n");
            }
        if (f != stdout) fclose(f);
    }
    if (NL) {
        FILE* f = fopen(getenv("LINESOUT") ? getenv("LINESOUT") : "/dev/stdout", "w");
        for (int i = 0; i < NL; i++)
            for (int k = 1; k <= D; k++) {
                auto& b = lbest[i][k];
                fprintf(f, "%.12Lf %.12Lf %.12Lf %.12Lf %d", LT[i][0], LT[i][1], LT[i][2], LT[i][3], k);
                if (b.err > 8) { fprintf(f, " -\n"); continue; }
                if (k >= 4 && b.err > LB_R) fprintf(stderr, "warning: line target %d at %d folds has error %Lg > bucket radius\n", i, k, b.err);
                fprintf(f, " %.3Le sym%d", b.err, b.g);
                for (size_t j = 0; j < b.seq.size(); j++) { auto& o = b.ops[j]; auto& l = b.seq[j]; fprintf(f, " O%d[%d,%d,%d,%d,%d]:%.21Lg,%.21Lg,%.21Lg", o.op, o.i, o.j, o.k, o.l, o.root, l.a, l.b, l.c); }
                fprintf(f, "\n");
            }
        if (f != stdout) fclose(f);
    }
    if (gridout) {
        FILE* f = fopen(gridout, "wb");
        fwrite(GALL.data(), 1, GALL.size(), f); fwrite(GANG.data(), 1, GANG.size(), f); fclose(f);
        fprintf(stderr, "grid written to %s (%d x %d, two layers)\n", gridout, GN, GN);
    }
    for (int ti = 0; ti < NT; ti++)  // one fold deeper: only creases not reached within D folds
        if (TG[ti].kind == 0 && best[ti][0].folds == 99 && best7[ti].folds != 99) best[ti][0] = best7[ti];
    for (int ti = 0; ti < NT; ti++)
        for (int s = 0; s < (TG[ti].kind == 1 ? 1 : 2); s++) {
            auto& b = best[ti][s];
            printf("%s %s %s %d", TG[ti].name.c_str(), TG[ti].kind == 1 ? "dir" : "pos", TG[ti].kind == 1 ? "line" : (s ? "mark" : "crease"), b.folds == 99 ? -1 : b.folds);
            if (b.folds != 99) for (size_t i = 0; i < b.seq.size(); i++) { auto& o = b.ops[i]; printf(" O%d[%d,%d,%d,%d,%d]:%.21Lg,%.21Lg,%.21Lg", o.op, o.i, o.j, o.k, o.l, o.root, b.seq[i].a, b.seq[i].b, b.seq[i].c); }
            printf("\n");
        }
}
