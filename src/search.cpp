// Exhaustive search of origami fold sequences on the unit square, exact rational arithmetic.
// Crease model: the paper's edges and creases are lines; points are their intersections inside the square.
// A fold adds one crease made by a rational Huzita-Justin operation:
//   O1 line through two points          O2 fold point onto point (perpendicular bisector)
//   O3 fold line onto line (bisectors; only when rational)          O4 through a point, perpendicular to a line
//   O5 through point q, bringing point p onto line l (only rational solutions)
//   O7 bring point p onto line l1, crease perpendicular to line l2
// Goal: a crease parallel to an edge at distance t (we record min(t, 1-t)), and marks (points) on an edge.
// States are deduplicated up to the 8 symmetries of the square (128-bit hash of the canonical crease set).
// Levels 1..D-1 are stored; level D is enumerated on the fly (only targets are recorded).
// usage: search D [maxden] [ops mask: 0x01 O1, 0x02 O2, 0x04 O3, 0x08 O4, 0x10 O5, 0x40 O7]   -> prints "crease t num/den folds seq..." and "mark ..." lines
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef long long ll;
typedef __int128 LL;

static atomic<long long> overflow_count{0};
static thread_local long long tl_over = 0;  // overflows in the current thread (triggers the exact fallback)

static inline LL ab(LL a) { return a < 0 ? -a : a; }
static inline LL g128(LL a, LL b) { a = ab(a); b = ab(b); while (b) { LL t = a % b; a = b; b = t; } return a; }
static const LL LIM = ((LL)1) << 61;

struct Line { ll a, b, c; };  // a x + b y = c, gcd 1, (a > 0) or (a == 0 and b > 0)
static inline bool operator==(const Line& p, const Line& q) { return p.a == q.a && p.b == q.b && p.c == q.c; }
static inline bool operator<(const Line& p, const Line& q) { return tie(p.a, p.b, p.c) < tie(q.a, q.b, q.c); }
struct Pt { ll x, y, d; };    // (x/d, y/d), d > 0, gcd 1
static inline bool operator==(const Pt& p, const Pt& q) { return p.x == q.x && p.y == q.y && p.d == q.d; }

static inline bool mul(LL a, LL b, LL& r) {
    if (__builtin_mul_overflow(a, b, &r) || ab(r) >= (((LL)1) << 120)) { (overflow_count++, tl_over++); return false; }
    return true;
}

static bool mkline(LL a, LL b, LL c, Line& o) {
    if (a == 0 && b == 0) return false;
    LL g = g128(g128(a, b), c);
    a /= g; b /= g; c /= g;
    if (a < 0 || (a == 0 && b < 0)) { a = -a; b = -b; c = -c; }
    if (ab(a) > LIM || ab(b) > LIM || ab(c) > LIM) { (overflow_count++, tl_over++); return false; }
    o = {(ll)a, (ll)b, (ll)c};
    return true;
}
static bool mkpt(LL x, LL y, LL d, Pt& o) {
    if (d == 0) return false;
    if (d < 0) { x = -x; y = -y; d = -d; }
    LL g = g128(g128(x, y), d);
    x /= g; y /= g; d /= g;
    if (ab(x) > LIM || ab(y) > LIM || d > LIM) { (overflow_count++, tl_over++); return false; }
    o = {(ll)x, (ll)y, (ll)d};
    return true;
}
static inline bool inside_closed(const Pt& p) { return p.x >= 0 && p.x <= p.d && p.y >= 0 && p.y <= p.d; }
// the line passes through the open square
static inline bool crosses(const Line& l) {
    LL v[4] = {-(LL)l.c, (LL)l.a - l.c, (LL)l.b - l.c, (LL)l.a + l.b - l.c};
    LL mn = *min_element(v, v + 4), mx = *max_element(v, v + 4);
    return mn < 0 && mx > 0;
}
static bool meet(const Line& p, const Line& q, Pt& o) {
    LL det = (LL)p.a * q.b - (LL)q.a * p.b;
    if (det == 0) return false;
    LL x = (LL)p.c * q.b - (LL)q.c * p.b, y = (LL)p.a * q.c - (LL)q.a * p.c;
    return mkpt(x, y, det, o) && inside_closed(o);
}
// O1
static bool through(const Pt& p, const Pt& q, Line& o) {
    LL dx = (LL)q.x * p.d - (LL)p.x * q.d, dy = (LL)q.y * p.d - (LL)p.y * q.d;
    if (dx == 0 && dy == 0) return false;
    LL a = dy, b = -dx, A, B, c1, c2;
    if (!mul(a, p.d, A) || !mul(b, p.d, B) || !mul(a, p.x, c1) || !mul(b, p.y, c2)) return false;
    return mkline(A, B, c1 + c2, o);
}
// O2: fold p onto q
static bool bisect(const Pt& p, const Pt& q, Line& o) {
    if (p == q) return false;
    // (q - p) . X = (|q|^2 - |p|^2) / 2 ; multiply by 2 p.d^2 q.d^2
    LL pd = p.d, qd = q.d, t1, t2, A, B, C1, C2, s1, s2;
    LL dx = (LL)q.x * pd - (LL)p.x * qd, dy = (LL)q.y * pd - (LL)p.y * qd;  // times 1/(pd qd)
    LL pq, pd2, qd2; if (!mul(pd, qd, pq) || !mul(pd, pd, pd2) || !mul(qd, qd, qd2)) return false;
    if (!mul(2 * dx, pq, A) || !mul(2 * dy, pq, B)) return false;
    if (!mul((LL)q.x * q.x + (LL)q.y * q.y, pd2, s1) || !mul((LL)p.x * p.x + (LL)p.y * p.y, qd2, s2)) return false;
    (void)t1; (void)t2; (void)C1; (void)C2;
    return mkline(A, B, s1 - s2, o);
}
// O4: through p, perpendicular to l
static bool perp(const Line& l, const Pt& p, Line& o) {
    // direction of l is (-b, a); the new line has normal (-b, a): -b x + a y = -b px + a py
    return mkline(-(LL)l.b * p.d, (LL)l.a * p.d, -(LL)l.b * p.x + (LL)l.a * p.y, o);
}
static inline bool isqrt_exact(LL v, LL& r) {
    if (v < 0) return false;
    if (v == 0) { r = 0; return true; }
    LL s = (LL)sqrtl((long double)v);
    for (LL t = max((LL)0, s - 2); t <= s + 2; t++) if (t * t == v) { r = t; return true; }
    return false;
}
// O3: fold l1 onto l2
static int bisectors(const Line& p, const Line& q, Line* o) {
    int n = 0;
    LL det = (LL)p.a * q.b - (LL)q.a * p.b;
    if (det == 0) {  // parallel: same normal after normalisation
        // scale both to a common normal: p * k2, q * k1 where (q.a, q.b) = (k2 / k1) (p.a, p.b)
        LL k1 = p.a != 0 ? p.a : p.b, k2 = p.a != 0 ? q.a : q.b, A, B, C1, C2;
        if (!mul(p.a, k2, A) || !mul(p.b, k2, B) || !mul(p.c, k2, C1) || !mul(q.c, k1, C2)) return 0;
        if (C1 == C2) return 0;
        if (mkline(2 * A, 2 * B, C1 + C2, o[n])) n++;
        return n;
    }
    LL N1 = (LL)p.a * p.a + (LL)p.b * p.b, N2 = (LL)q.a * q.a + (LL)q.b * q.b, prod, m;
    if (!mul(N1, N2, prod) || !isqrt_exact(prod, m)) return 0;
    LL t[6];
    if (!mul(p.a, m, t[0]) || !mul(q.a, N1, t[1]) || !mul(p.b, m, t[2]) || !mul(q.b, N1, t[3]) || !mul(p.c, m, t[4]) || !mul(q.c, N1, t[5])) return 0;
    // (p.x - p.c) m = +-(q.x - q.c) N1
    for (int s = -1; s <= 1; s += 2) {
        LL A = (LL)p.a * m - s * (LL)q.a * N1, B = (LL)p.b * m - s * (LL)q.b * N1, C = (LL)p.c * m - s * (LL)q.c * N1;
        if (mkline(A, B, C, o[n])) n++;
    }
    return n;
}
// reduced rationals on __int128 with counted overflow
struct Rat { LL n, d; };
static inline void rmk(LL n, LL d, Rat& o) { if (d < 0) { n = -n; d = -d; } LL g = g128(n, d); if (g == 0) g = 1; o = {n / g, d / g}; }
static inline bool radd(const Rat& x, const Rat& y, Rat& o) {
    LL g = g128(x.d, y.d), a, b, d;
    if (!mul(x.n, y.d / g, a) || !mul(y.n, x.d / g, b) || !mul(x.d / g, y.d, d)) return false;
    rmk(a + b, d, o); return true;
}
static inline bool rmul(const Rat& x, const Rat& y, Rat& o) {
    LL g1 = g128(x.n, y.d), g2 = g128(y.n, x.d); if (g1 == 0) g1 = 1; if (g2 == 0) g2 = 1;
    LL n, d;
    if (!mul(x.n / g1, y.n / g2, n) || !mul(x.d / g2, y.d / g1, d)) return false;
    rmk(n, d, o); return true;
}
static inline Rat rneg(const Rat& x) { return {-x.n, x.d}; }
// O5: crease through q bringing p onto l. With q at the origin, P = p - q, line a X + b Y = c' (c' = c - a qx - b qy):
// the image X = (a c' -+ b s, b c' +- a s) / N, N = a^2 + b^2, s = sqrt(|P|^2 N - c'^2) (rational only);
// crease: (X - P) . (x - q) = 0
static int o5(const Pt& p, const Pt& q, const Line& l, Line* o) {
    if (p == q) return 0;
    Rat qx, qy, px, py, Px, Py, cc, R2, D, t1, t2, t3;
    rmk(q.x, q.d, qx); rmk(q.y, q.d, qy); rmk(p.x, p.d, px); rmk(p.y, p.d, py);
    if (!radd(px, rneg(qx), Px) || !radd(py, rneg(qy), Py)) return 0;
    if (!rmul(Rat{l.a, 1}, qx, t1) || !rmul(Rat{l.b, 1}, qy, t2) || !radd(t1, t2, t3) || !radd(Rat{l.c, 1}, rneg(t3), cc)) return 0;
    if (!rmul(Px, Px, t1) || !rmul(Py, Py, t2) || !radd(t1, t2, R2)) return 0;
    LL N = (LL)l.a * l.a + (LL)l.b * l.b;
    if (!rmul(R2, Rat{N, 1}, t1) || !rmul(cc, cc, t2) || !radd(t1, rneg(t2), D)) return 0;
    LL sn, sd;
    if (D.n < 0 || !isqrt_exact(D.n, sn) || !isqrt_exact(D.d, sd)) return 0;
    Rat sR{sn, sd};
    int n = 0;
    for (int sg = -1; sg <= 1; sg += 2) {
        if (sn == 0 && sg == 1) break;
        Rat ac, bc, bs, as, X, Y, nx, ny, c1, c2, C;
        if (!rmul(Rat{l.a, 1}, cc, ac) || !rmul(Rat{l.b, 1}, cc, bc) || !rmul(Rat{(LL)l.b * sg, 1}, sR, bs) || !rmul(Rat{(LL)l.a * sg, 1}, sR, as)) continue;
        if (!radd(ac, rneg(bs), X) || !radd(bc, as, Y)) continue;
        Rat invN; rmk(1, N, invN);
        if (!rmul(X, invN, X) || !rmul(Y, invN, Y)) continue;
        if (!radd(X, rneg(Px), nx) || !radd(Y, rneg(Py), ny)) continue;
        if (nx.n == 0 && ny.n == 0) continue;
        {   // the image p' = q + (X, Y) must land on the paper
            Rat ix, iy;
            if (!radd(qx, X, ix) || !radd(qy, Y, iy)) continue;
            if (ix.n < 0 || ix.n > ix.d || iy.n < 0 || iy.n > iy.d) continue;
        }
        if (!rmul(nx, qx, c1) || !rmul(ny, qy, c2) || !radd(c1, c2, C)) continue;
        LL g = g128(nx.d, ny.d), m1, LCM, A, B, Cn;
        if (!mul(nx.d / g, ny.d, m1)) continue;
        LL g2 = g128(m1, C.d);
        if (!mul(m1 / g2, C.d, LCM)) continue;
        if (!mul(nx.n, LCM / nx.d, A) || !mul(ny.n, LCM / ny.d, B) || !mul(C.n, LCM / C.d, Cn)) continue;
        if (mkline(A, B, Cn, o[n])) n++;
    }
    return n;
}
// O7: bring p onto l1 by a crease perpendicular to l2
static bool o7(const Pt& p, const Line& l1, const Line& l2, Line& o) {
    // p moves along n = (-l2.b, l2.a): p + t n on l1: l1.a (px + t nx) + l1.b (py + t ny) = l1.c
    LL nx = -l2.b, ny = l2.a, den = (LL)l1.a * nx + (LL)l1.b * ny;
    if (den == 0) return false;
    // t = (c pd - a px - b py) / (pd den)
    LL tn = (LL)l1.c * p.d - (LL)l1.a * p.x - (LL)l1.b * p.y;
    if (tn == 0) return false;
    // image p' = (px den + tn nx, py den + tn ny) / (pd den)
    Pt q;
    LL t1, t2;
    if (!mul(p.x, den, t1) || !mul(p.y, den, t2)) return false;
    LL u1, u2, u3; if (!mul(tn, nx, u1) || !mul(tn, ny, u2) || !mul(p.d, den, u3)) return false;
    if (!mkpt(t1 + u1, t2 + u2, u3, q)) return false;
    if (!inside_closed(q)) return false;  // the image must land on the paper
    return bisect(p, q, o);
}

// ---------------------------------------------------------------- state handling
static const Line EDGES[4] = {{0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}};
// 8 symmetries: inverse maps (x, y) -> (sx * u + tx, sy * v + ty) with (u, v) = (x, y) or swapped
struct Sym { int swap, sx, tx, sy, ty; };
static const Sym SYMS[8] = {{0, 1, 0, 1, 0}, {0, -1, 1, 1, 0}, {0, 1, 0, -1, 1}, {0, -1, 1, -1, 1},
                            {1, 1, 0, 1, 0}, {1, -1, 1, 1, 0}, {1, 1, 0, -1, 1}, {1, -1, 1, -1, 1}};
static Line map_line(const Line& l, const Sym& s) {
    // image line: points q with g^-1(q) on l; g^-1(q) = (sx * qu + tx, sy * qv + ty), (qu, qv) = q or swapped
    // a (sx qu + tx) + b (sy qv + ty) = c
    LL A = (LL)l.a * s.sx, B = (LL)l.b * s.sy, C = (LL)l.c - (LL)l.a * s.tx - (LL)l.b * s.ty;
    Line o;
    if (s.swap) mkline(B, A, C, o); else mkline(A, B, C, o);
    return o;
}
struct Key { unsigned long long h1, h2; bool operator==(const Key& o) const { return h1 == o.h1 && h2 == o.h2; } };
struct KeyHash { size_t operator()(const Key& k) const { return k.h1 ^ (k.h2 * 0x9E3779B97F4A7C15ULL); } };
static inline unsigned long long mix(unsigned long long h, unsigned long long v, unsigned long long k) {
    h ^= v + k + (h << 6) + (h >> 2); h *= 0xff51afd7ed558ccdULL; h ^= h >> 33; return h;
}
static Key canon(const vector<Line>& cr) {
    Key best{~0ULL, ~0ULL};
    vector<Line> im(cr.size());
    for (auto& s : SYMS) {
        for (size_t i = 0; i < cr.size(); i++) im[i] = map_line(cr[i], s);
        sort(im.begin(), im.end());
        unsigned long long h1 = 1469598103934665603ULL, h2 = 0x84222325cbf29ce4ULL;
        for (auto& l : im) {
            h1 = mix(h1, (unsigned long long)l.a, 0x9E37); h1 = mix(h1, (unsigned long long)l.b, 0x7F4A); h1 = mix(h1, (unsigned long long)l.c, 0x15AB);
            h2 = mix(h2, (unsigned long long)l.c, 0x1234567); h2 = mix(h2, (unsigned long long)l.a, 0x89ABCDE); h2 = mix(h2, (unsigned long long)l.b, 0xF0F0F0F);
        }
        Key k{h1, h2};
        if (k.h1 < best.h1 || (k.h1 == best.h1 && k.h2 < best.h2)) best = k;
    }
    return best;
}
struct LineHash { size_t operator()(const Line& l) const { return (size_t)l.a * 1000003u ^ (size_t)l.b * 998244353u ^ (size_t)l.c * 1000000007u; } };

static void points_of(const vector<Line>& L, vector<Pt>& P) {
    P.clear();
    for (size_t i = 0; i < L.size(); i++)
        for (size_t j = i + 1; j < L.size(); j++) {
            Pt p;
            if (meet(L[i], L[j], p) && find(P.begin(), P.end(), p) == P.end()) P.push_back(p);
        }
}
static int OPS = 0x7F;  // bit k-1 enables operation Ok (O6 never used)
static void moves_of(const vector<Line>& L, const vector<Pt>& P, vector<Line>& out) {
    unordered_set<Line, LineHash> seen(L.begin(), L.end());
    out.clear();
    auto add = [&](const Line& l) { if (crosses(l) && seen.insert(l).second) out.push_back(l); };
    Line t, tt[2];
    for (size_t i = 0; i < P.size(); i++)
        for (size_t j = i + 1; j < P.size(); j++) {
            if ((OPS & 1) && through(P[i], P[j], t)) add(t);
            if ((OPS & 2) && bisect(P[i], P[j], t)) add(t);
        }
    for (size_t i = 0; i < L.size(); i++) {
        if (OPS & 8) for (auto& p : P) if (perp(L[i], p, t)) add(t);
        if (OPS & 4) for (size_t j = i + 1; j < L.size(); j++) { int n = bisectors(L[i], L[j], tt); for (int k = 0; k < n; k++) add(tt[k]); }
    }
    if (OPS & 16) for (auto& p : P)
        for (auto& q : P)
            if (!(p == q))
                for (auto& l : L) { int n = o5(p, q, l, tt); for (int k = 0; k < n; k++) add(tt[k]); }
    if (OPS & 64) for (auto& p : P)
        for (auto& l1 : L)
            for (auto& l2 : L) if (o7(p, l1, l2, t)) add(t);
}

#include "big.hpp"
struct Target { int folds; vector<Line> seq; string text; };
// ---------------------------------------------------------------- one more fold, axis-parallel only (depth D+1 crease targets)
// Axis-parallel creases a state can make: O4/O1/O5 through a point -> that point's coordinate; O2 between two points in
// the same row/column -> their midpoint; O3 -> bisectors of two lines that are axis-parallel; O7 with an axis direction ->
// halfway between a point and the place it lands on a line when moved straight (the place must be on the paper).
static inline pair<ll, ll> rfrac(ll n, ll d) { ll g = __gcd(n < 0 ? -n : n, d); if (g == 0) g = 1; return {n / g, d / g}; }
struct PairHash { size_t operator()(const pair<ll, ll>& p) const { return (size_t)p.first * 1000003u ^ (size_t)p.second * 998244353u; } };
static inline bool axis_line(int vert, LL num, LL den, Line& o) {  // x = num/den (vert) or y = num/den
    if (den < 0) { num = -num; den = -den; }
    if (num <= 0 || num >= den) return false;
    return vert ? mkline(den, 0, num, o) : mkline(0, den, num, o);
}
// candidate axis lines that involve the new line m or the new points NP (P = all points incl. NP, rows/cols of old points)
static void axis_new(const vector<Line>& L, const Line& m, const vector<Pt>& NP, const vector<Pt>& P,
                     const unordered_map<pair<ll, ll>, vector<pair<ll, ll>>, PairHash>* rowcol, vector<Line>& out) {
    Line t, tt[2];
    for (auto& p : NP) {
        if (axis_line(1, p.x, p.d, t)) out.push_back(t);
        if (axis_line(0, p.y, p.d, t)) out.push_back(t);
        // O2 with any point in the same row (vertical crease) / column (horizontal crease)
        for (int dir = 0; dir < 2; dir++) {
            auto key = dir == 0 ? rfrac(p.y, p.d) : rfrac(p.x, p.d);
            auto it = rowcol[dir].find(key);
            auto other = dir == 0 ? rfrac(p.x, p.d) : rfrac(p.y, p.d);
            auto tryv = [&](pair<ll, ll> v) {  // midpoint of other and v
                if (v == other) return;
                if (axis_line(dir == 0, (LL)other.first * v.second + (LL)v.first * other.second, 2 * (LL)other.second * v.second, t)) out.push_back(t);
            };
            if (it != rowcol[dir].end()) for (auto& v : it->second) tryv(v);
            for (auto& q : NP) {
                if (dir == 0 ? rfrac(q.y, q.d) != key : rfrac(q.x, q.d) != key) continue;
                tryv(dir == 0 ? rfrac(q.x, q.d) : rfrac(q.y, q.d));
            }
        }
        for (auto& l1 : L) for (int e : {0, 2}) if (o7(p, l1, EDGES[e], t) && (t.a == 0 || t.b == 0)) out.push_back(t);
    }
    for (auto& p : P) for (int e : {0, 2}) if (o7(p, m, EDGES[e], t) && (t.a == 0 || t.b == 0)) out.push_back(t);
    for (auto& l : L) { int n = bisectors(m, l, tt); for (int k = 0; k < n; k++) if (tt[k].a == 0 || tt[k].b == 0) out.push_back(tt[k]); }
}
// can the state (L, P) make the axis line x = v (vert) / y = v with one fold?
static bool can_make(const vector<Line>& L, const vector<Pt>& P, int vert, LL vn, LL vd) {
    Line target, t, tt[2];
    if (!axis_line(vert, vn, vd, target)) return false;
    for (auto& p : P) if ((vert ? (LL)p.x * vd : (LL)p.y * vd) == vn * p.d) return true;
    for (size_t i = 0; i < P.size(); i++)
        for (size_t j = i + 1; j < P.size(); j++) if (bisect(P[i], P[j], t) && t == target) return true;
    for (size_t i = 0; i < L.size(); i++)
        for (size_t j = i + 1; j < L.size(); j++) { int n = bisectors(L[i], L[j], tt); for (int k = 0; k < n; k++) if (tt[k] == target) return true; }
    for (auto& p : P) for (auto& l1 : L) if (o7(p, l1, EDGES[vert ? 0 : 2], t) && t == target) return true;
    return false;
}

static inline bool axis_pos(const Line& l, ll& n, ll& d) {
    // a x = c (b == 0) or b y = c (a == 0); position c/a; we report min(t, 1 - t)
    LL a, c;
    if (l.b == 0) { a = l.a; c = l.c; } else if (l.a == 0) { a = l.b; c = l.c; } else return false;
    if (c <= 0 || c >= a) return false;
    if (2 * c > a) c = a - c;
    LL g = g128(a, c); n = (ll)(c / g); d = (ll)(a / g);
    return true;
}

int main(int argc, char** argv) {
    int D = argc > 1 ? atoi(argv[1]) : 4;
    ll MAXDEN = argc > 2 ? atoll(argv[2]) : 1024;
    if (argc > 3) OPS = (int)strtol(argv[3], nullptr, 0);
    const bool FORCE_EXACT = getenv("FORCE_EXACT") != nullptr;  // test: everything through the GMP path
    bool LAST = argc > 4 && string(argv[4]) == "last";  // also find crease / split targets one fold deeper (axis-parallel last fold)
    map<pair<ll, ll>, Target> crease7, split7;
    vector<vector<Line>> level = {{}};
    unordered_set<Key, KeyHash> seen;
    seen.insert(canon({}));
    map<pair<ll, ll>, Target> crease, mark;  // (num, den) of min(t, 1 - t)
    map<pair<ll, ll>, Target> split;  // (n, 0): all creases k/n (k = 1..n-1) parallel to one edge
    auto t0 = chrono::steady_clock::now();
    if (D < 0) {  // self-test: each stored state and its 8 images must have the same number of moves
        int bad = 0; long long tested = 0;
        vector<vector<Line>> lv = {{}};
        for (int d = 1; d <= -D; d++) {
            vector<vector<Line>> nx;
            for (auto& cr : lv) {
                vector<Line> L(EDGES, EDGES + 4); L.insert(L.end(), cr.begin(), cr.end());
                vector<Pt> P; points_of(L, P); vector<Line> mv; moves_of(L, P, mv);
                for (auto& s : SYMS) {
                    vector<Line> L2(EDGES, EDGES + 4); for (auto& l : cr) L2.push_back(map_line(l, s));
                    vector<Pt> P2; points_of(L2, P2); vector<Line> mv2; moves_of(L2, P2, mv2);
                    if (mv2.size() != mv.size() && bad++ < 5) fprintf(stderr, "asymmetric moves at depth %d: %zu vs %zu\n", d, mv.size(), mv2.size());
                    tested++;
                }
                for (auto& m : mv) { auto c = cr; c.push_back(m); if (seen.insert(canon(c)).second) nx.push_back(c); }
            }
            lv.swap(nx);
        }
        fprintf(stderr, "self-test: %lld state images, %d asymmetric, overflow %lld\n", tested, bad, (long long)overflow_count);
        return bad ? 1 : 0;
    }
    for (int d = 1; d <= D; d++) {
        int T = omp_get_max_threads();
        vector<vector<vector<Line>>> next(T);
        vector<map<pair<ll, ll>, Target>> lc(T), lm(T), ls(T), lc7(T), ls7(T);
        long long nmoves = 0, big_parents = 0, big_children = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : nmoves, big_parents, big_children)
        for (size_t si = 0; si < level.size(); si++) {
            int tid = omp_get_thread_num();
            const vector<Line>& cr = level[si];
            vector<Line> L(EDGES, EDGES + 4);
            L.insert(L.end(), cr.begin(), cr.end());
            vector<Pt> P;
            tl_over = 0;
            points_of(L, P);
            vector<Line> mv;
            moves_of(L, P, mv);
            bool parent_big = tl_over > 0 || FORCE_EXACT;  // the fast lists may be incomplete: redo this parent exactly
            vector<BL> BLs, bmv;
            vector<BP> BPs;
            auto exact_parent = [&]() {
                if (!BLs.empty()) return;
                for (auto& l : L) BLs.push_back(from_line(l));
                bpoints(BLs, BPs);
            };
            if (parent_big) {
                exact_parent();
                bmoves(BLs, BPs, bmv);
                mv.clear();
                big_parents++;
            }
            nmoves += parent_big ? bmv.size() : mv.size();
            auto seqtext = [&](const string& tail) {
                string t;
                for (auto& l : cr) t += to_string(l.a) + "," + to_string(l.b) + "," + to_string(l.c) + " ";
                return t + tail;
            };
            auto rec = [&](map<pair<ll, ll>, Target>& M, const map<pair<ll, ll>, Target>& G, const mpq_class& v, int folds, const string& text) {
                if (v <= 0 || v >= 1) return;
                mpq_class u = v * 2 > 1 ? 1 - v : v;
                if (u.get_den() > (long)MAXDEN) return;
                auto key = make_pair((ll)u.get_num().get_si(), (ll)u.get_den().get_si());
                if (!G.count(key) && !M.count(key)) M[key] = {folds, {}, text};
            };
            auto child_exact = [&](const BL& m) {
                exact_parent();
                string text = seqtext(btext(m));
                bool axis = m.a == 0 || m.b == 0;
                if (axis) rec(lc[tid], crease, m.c, d, text);
                for (auto& l : BLs) {
                    BP p;
                    if (!bmeet(m, l, p) || !(p.x == 0 || p.x == 1 || p.y == 0 || p.y == 1)) continue;
                    rec(lm[tid], mark, p.x, d, text);
                    rec(lm[tid], mark, p.y, d, text);
                }
                vector<BL> Lc = BLs; Lc.push_back(m);
                auto split_check = [&](const vector<BL>& lines, map<pair<ll, ll>, Target>& M, int folds, const string& tx, const vector<BL>* cands) {
                    for (int vert = 0; vert < 2; vert++) {
                        vector<mpq_class> pos;
                        for (auto& l : lines) if (bcrosses(l) && (vert ? l.b == 0 : l.a == 0)) pos.push_back(l.c);
                        for (ll N = 3; N <= 12; N++) {
                            if (split.count({1, N}) || M.count({1, N})) continue;
                            int nm = 0; ll miss = -1;
                            for (ll k = 1; k < N && nm < 2; k++) {
                                mpq_class want((long)k, (long)N); want.canonicalize();
                                if (find(pos.begin(), pos.end(), want) == pos.end()) { nm++; miss = k; }
                            }
                            if (!cands && nm == 0) M[{1, N}] = {folds, {}, tx};
                            if (cands && nm == 1) {
                                mpq_class want((long)miss, (long)N); want.canonicalize();
                                BL target = vert ? BL{1, 0, want} : BL{0, 1, want};
                                if (find(cands->begin(), cands->end(), target) != cands->end()) M[{1, N}] = {folds, {}, tx + " " + btext(target)};
                            }
                        }
                    }
                };
                if (axis) split_check(Lc, ls[tid], d, text, nullptr);
                if (LAST && d == D) {
                    vector<BP> Pc; bpoints(Lc, Pc);
                    vector<BL> cand; baxis_all(Lc, Pc, cand);
                    for (auto& c : cand) if (find(Lc.begin(), Lc.end(), c) == Lc.end()) rec(lc7[tid], crease, c.c, d + 1, text + " " + btext(c));
                    split_check(Lc, ls7[tid], d + 1, text, &cand);
                }
            };
            if (parent_big) {
                for (auto& m : bmv) {
                    child_exact(m);
                    Line sm;
                    if (d < D) {
                        if (!to_small(m, sm)) { fprintf(stderr, "a stored state needs big numbers; stop\n"); exit(2); }
                        auto c = cr; c.push_back(sm); next[tid].push_back(c);
                    }
                }
            }
            unordered_map<pair<ll, ll>, vector<pair<ll, ll>>, PairHash> rowcol[2];  // row y -> xs, column x -> ys
            if (LAST && d == D)
                for (auto& p : P) { rowcol[0][rfrac(p.y, p.d)].push_back(rfrac(p.x, p.d)); rowcol[1][rfrac(p.x, p.d)].push_back(rfrac(p.y, p.d)); }
            for (auto& m : mv) {
                tl_over = 0;
                ll n, dd;
                vector<Line> seq;
                auto mkseq = [&]() { seq = cr; seq.push_back(m); return seq; };
                if (axis_pos(m, n, dd) && dd <= MAXDEN) {
                    auto key = make_pair(n, dd);
                    if (!crease.count(key) && !lc[tid].count(key)) lc[tid][key] = {d, mkseq()};
                }
                // marks: new points on the edges
                for (auto& l : L) {
                    Pt p;
                    if (!meet(m, l, p)) continue;
                    bool onedge = p.x == 0 || p.x == p.d || p.y == 0 || p.y == p.d;
                    if (!onedge) continue;
                    for (ll v : {p.x, p.y}) {
                        if (v <= 0 || v >= p.d) continue;
                        ll c = v, a = p.d;
                        if (2 * c > a) c = a - c;
                        ll g = __gcd(a, c);
                        if (a / g > MAXDEN) continue;
                        auto key = make_pair(c / g, a / g);
                        if (!mark.count(key) && !lm[tid].count(key)) lm[tid][key] = {d, mkseq()};
                    }
                }
                if (axis_pos(m, n, dd)) {  // does the state now hold every k/n crease in this direction?
                    bool vert = m.b == 0;
                    vector<pair<ll, ll>> pos;  // (num, den) of all creases parallel to m (exact position, not folded to <= 1/2)
                    for (auto& l : cr) if ((vert && l.b == 0) || (!vert && l.a == 0)) pos.push_back({l.c, vert ? l.a : l.b});
                    pos.push_back({m.c, vert ? m.a : m.b});
                    for (ll N = 3; N <= 12; N++) {
                        if (split.count({1, N}) || ls[tid].count({1, N})) continue;
                        bool all = true;
                        for (ll k = 1; k < N && all; k++) {
                            bool f = false;
                            for (auto& q : pos) if ((LL)q.first * N == (LL)k * q.second) { f = true; break; }
                            all = f;
                        }
                        if (all) ls[tid][{1, N}] = {d, mkseq()};
                    }
                }
                if (LAST && d == D) {
                    vector<Line> Lc = L; Lc.push_back(m);
                    vector<Pt> NP, Pc = P;
                    for (auto& l : L) { Pt p; if (meet(m, l, p) && find(Pc.begin(), Pc.end(), p) == Pc.end()) { NP.push_back(p); Pc.push_back(p); } }
                    vector<Line> cand;
                    axis_new(L, m, NP, Pc, rowcol, cand);
                    for (auto& c : cand) {
                        ll n2, d2;
                        if (!crosses(c) || !axis_pos(c, n2, d2) || d2 > MAXDEN) continue;
                        auto key = make_pair(n2, d2);
                        if (crease.count(key) || lc7[tid].count(key)) continue;
                        auto sq = mkseq(); sq.push_back(c);
                        lc7[tid][key] = {d + 1, sq};
                    }
                    // splits one fold deeper: the child lacks exactly one k/N in one direction and can make it
                    for (int vert = 0; vert < 2; vert++) {
                        vector<pair<ll, ll>> pos;
                        for (auto& l : Lc) if (crosses(l) && ((vert && l.b == 0) || (!vert && l.a == 0))) pos.push_back({l.c, vert ? l.a : l.b});
                        for (ll N = 3; N <= 12; N++) {
                            if (split.count({1, N}) || ls7[tid].count({1, N}) || (ll)pos.size() < N - 2) continue;
                            ll miss = -1; int nm = 0;
                            for (ll k = 1; k < N && nm < 2; k++) {
                                bool f = false;
                                for (auto& q : pos) if ((LL)q.first * N == (LL)k * q.second) { f = true; break; }
                                if (!f) { nm++; miss = k; }
                            }
                            if (nm == 1 && can_make(Lc, Pc, vert, miss, N)) {
                                Line c; axis_line(vert, miss, N, c);
                                auto sq = mkseq(); sq.push_back(c);
                                ls7[tid][{1, N}] = {d + 1, sq};
                            }
                        }
                    }
                }
                if (d < D) next[tid].push_back(mkseq());
                if (tl_over > 0) { big_children++; child_exact(from_line(m)); }
            }
        }
        for (int t = 0; t < T; t++) {
            for (auto& kv : lc[t]) if (!crease.count(kv.first)) crease[kv.first] = kv.second;
            for (auto& kv : lm[t]) if (!mark.count(kv.first)) mark[kv.first] = kv.second;
            for (auto& kv : ls[t]) if (!split.count(kv.first)) split[kv.first] = kv.second;
        }
        for (int t = 0; t < T; t++) {  // one fold deeper: only what is not reachable within d folds
            for (auto& kv : lc7[t]) if (!crease.count(kv.first) && !crease7.count(kv.first)) crease7[kv.first] = kv.second;
            for (auto& kv : ls7[t]) if (!split.count(kv.first) && !split7.count(kv.first)) split7[kv.first] = kv.second;
        }
        vector<vector<Line>> nl;
        if (d < D) {
            for (int t = 0; t < T; t++) {
                for (auto& s : next[t]) {
                    Key k = canon(s);
                    if (seen.insert(k).second) nl.push_back(move(s));
                }
                vector<vector<Line>>().swap(next[t]);
            }
        }
        double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        fprintf(stderr, "depth %d: from %zu states, %lld moves, new states %zu, crease targets %zu, marks %zu, overflow %lld (exact redo: %lld parents, %lld children), %.1fs\n",
                d, level.size(), nmoves, nl.size(), crease.size(), mark.size(), (long long)overflow_count, big_parents, big_children, secs);
        level.swap(nl);
    }
    auto dump = [](const char* tag, map<pair<ll, ll>, Target>& M) {
        for (auto& kv : M) {
            printf("%s %lld/%lld %d", tag, kv.first.first, kv.first.second, kv.second.folds);
            if (!kv.second.text.empty()) { string t = kv.second.text; while (!t.empty() && t.back() == ' ') t.pop_back(); printf(" %s", t.c_str()); }
            for (auto& l : kv.second.seq) printf(" %lld,%lld,%lld", l.a, l.b, l.c);
            printf("\n");
        }
    };
    dump("crease", crease);
    dump("mark", mark);
    dump("split", split);
    if (LAST) { dump("crease", crease7); dump("split", split7); fprintf(stderr, "one fold deeper: crease targets %zu, splits %zu\n", crease7.size(), split7.size()); }
}
