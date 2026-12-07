// Exact fallback with GMP rationals, used when the 128-bit fast path overflows.
// Lines are normalised so that the first nonzero of (a, b) is 1; points are (x, y) rationals.
#include <gmpxx.h>
struct BL { mpq_class a, b, c; };
struct BP { mpq_class x, y; };
static inline bool operator==(const BL& p, const BL& q) { return p.a == q.a && p.b == q.b && p.c == q.c; }
static inline bool operator<(const BL& p, const BL& q) {
    if (p.a != q.a) return p.a < q.a;
    if (p.b != q.b) return p.b < q.b;
    return p.c < q.c;
}
static inline bool operator==(const BP& p, const BP& q) { return p.x == q.x && p.y == q.y; }
static inline bool operator<(const BP& p, const BP& q) { return p.x != q.x ? p.x < q.x : p.y < q.y; }
static bool bnorm(mpq_class a, mpq_class b, mpq_class c, BL& o) {
    if (a == 0 && b == 0) return false;
    mpq_class s = a != 0 ? a : b;
    o = {a / s, b / s, c / s};
    return true;
}
static BL from_line(const Line& l) { BL o; bnorm(mpq_class((long)l.a), mpq_class((long)l.b), mpq_class((long)l.c), o); return o; }
static inline bool binside(const BP& p) { return p.x >= 0 && p.x <= 1 && p.y >= 0 && p.y <= 1; }
static bool bcrosses(const BL& l) {
    mpq_class v[4] = {-l.c, l.a - l.c, l.b - l.c, l.a + l.b - l.c};
    bool neg = false, pos = false;
    for (auto& x : v) { if (x < 0) neg = true; if (x > 0) pos = true; }
    return neg && pos;
}
static bool bmeet(const BL& p, const BL& q, BP& o) {
    mpq_class det = p.a * q.b - q.a * p.b;
    if (det == 0) return false;
    o = {(p.c * q.b - q.c * p.b) / det, (p.a * q.c - q.a * p.c) / det};
    return binside(o);
}
static bool bthrough(const BP& p, const BP& q, BL& o) {
    if (p == q) return false;
    mpq_class a = q.y - p.y, b = p.x - q.x;
    return bnorm(a, b, a * p.x + b * p.y, o);
}
static bool bbisect(const BP& p, const BP& q, BL& o) {
    if (p == q) return false;
    return bnorm(q.x - p.x, q.y - p.y, (q.x * q.x + q.y * q.y - p.x * p.x - p.y * p.y) / 2, o);
}
static bool bperp(const BL& l, const BP& p, BL& o) { return bnorm(-l.b, l.a, -l.b * p.x + l.a * p.y, o); }
static bool bsqrt(const mpq_class& v, mpq_class& r) {
    if (v < 0) return false;
    mpz_class n = v.get_num(), d = v.get_den();
    if (!mpz_perfect_square_p(n.get_mpz_t()) || !mpz_perfect_square_p(d.get_mpz_t())) return false;
    mpz_class sn, sd;
    mpz_sqrt(sn.get_mpz_t(), n.get_mpz_t());
    mpz_sqrt(sd.get_mpz_t(), d.get_mpz_t());
    r = mpq_class(sn, sd);
    r.canonicalize();
    return true;
}
static int bbisectors(const BL& p, const BL& q, BL* o) {
    int n = 0;
    mpq_class det = p.a * q.b - q.a * p.b;
    if (det == 0) {  // parallel; normalised lines have identical (a, b)
        if (p.c == q.c) return 0;
        if (bnorm(p.a, p.b, (p.c + q.c) / 2, o[n])) n++;
        return n;
    }
    mpq_class N1 = p.a * p.a + p.b * p.b, N2 = q.a * q.a + q.b * q.b, m;
    if (!bsqrt(N1 * N2, m)) return 0;
    for (int s = -1; s <= 1; s += 2)
        if (bnorm(p.a * m - s * q.a * N1, p.b * m - s * q.b * N1, p.c * m - s * q.c * N1, o[n])) n++;
    return n;
}
static inline BP breflect(const BP& p, const BL& l) {
    mpq_class t = (l.a * p.x + l.b * p.y - l.c) / (l.a * l.a + l.b * l.b);
    return {p.x - 2 * l.a * t, p.y - 2 * l.b * t};
}
static int bo5(const BP& p, const BP& q, const BL& l, BL* o) {
    if (p == q) return 0;
    mpq_class Px = p.x - q.x, Py = p.y - q.y, cc = l.c - l.a * q.x - l.b * q.y, N = l.a * l.a + l.b * l.b, s;
    if (!bsqrt((Px * Px + Py * Py) * N - cc * cc, s)) return 0;
    int n = 0;
    for (int sg = -1; sg <= 1; sg += 2) {
        if (s == 0 && sg == 1) break;
        mpq_class X = (l.a * cc - sg * l.b * s) / N, Y = (l.b * cc + sg * l.a * s) / N;
        BP img{q.x + X, q.y + Y};
        if (img == p || !binside(img)) continue;
        if (bbisect(p, img, o[n])) n++;
    }
    return n;
}
static bool bo7(const BP& p, const BL& l1, const BL& l2, BL& o) {
    mpq_class nx = -l2.b, ny = l2.a, den = l1.a * nx + l1.b * ny;
    if (den == 0) return false;
    mpq_class t = (l1.c - l1.a * p.x - l1.b * p.y) / den;
    if (t == 0) return false;
    BP img{p.x + t * nx, p.y + t * ny};
    if (!binside(img)) return false;
    return bbisect(p, img, o);
}
static void bpoints(const vector<BL>& L, vector<BP>& P) {
    P.clear();
    for (size_t i = 0; i < L.size(); i++)
        for (size_t j = i + 1; j < L.size(); j++) { BP p; if (bmeet(L[i], L[j], p)) P.push_back(p); }
    sort(P.begin(), P.end());
    P.erase(unique(P.begin(), P.end()), P.end());
}
static void bmoves(const vector<BL>& L, const vector<BP>& P, vector<BL>& out) {
    out.clear();
    BL t, tt[2];
    for (size_t i = 0; i < P.size(); i++)
        for (size_t j = i + 1; j < P.size(); j++) {
            if ((OPS & 1) && bthrough(P[i], P[j], t)) out.push_back(t);
            if ((OPS & 2) && bbisect(P[i], P[j], t)) out.push_back(t);
        }
    for (size_t i = 0; i < L.size(); i++) {
        if (OPS & 8) for (auto& p : P) if (bperp(L[i], p, t)) out.push_back(t);
        if (OPS & 4) for (size_t j = i + 1; j < L.size(); j++) { int n = bbisectors(L[i], L[j], tt); for (int k = 0; k < n; k++) out.push_back(tt[k]); }
    }
    if (OPS & 16) for (auto& p : P) for (auto& q : P) if (!(p == q)) for (auto& l : L) { int n = bo5(p, q, l, tt); for (int k = 0; k < n; k++) out.push_back(tt[k]); }
    if (OPS & 64) for (auto& p : P) for (auto& l1 : L) for (auto& l2 : L) if (bo7(p, l1, l2, t)) out.push_back(t);
    sort(out.begin(), out.end());
    out.erase(unique(out.begin(), out.end()), out.end());
    vector<BL> keep;
    for (auto& m : out) if (bcrosses(m) && find(L.begin(), L.end(), m) == L.end()) keep.push_back(m);
    out.swap(keep);
}
// axis-parallel lines the state can make with one more fold (complete list, brute force)
static void baxis_all(const vector<BL>& L, const vector<BP>& P, vector<BL>& out) {
    BL t, tt[2];
    auto add = [&](const BL& l) { if ((l.a == 0 || l.b == 0) && bcrosses(l)) out.push_back(l); };
    for (auto& p : P) { BL v{1, 0, p.x}, h{0, 1, p.y}; add(v); add(h); }
    for (size_t i = 0; i < P.size(); i++)
        for (size_t j = i + 1; j < P.size(); j++) if ((P[i].x == P[j].x || P[i].y == P[j].y) && bbisect(P[i], P[j], t)) add(t);
    for (size_t i = 0; i < L.size(); i++)
        for (size_t j = i + 1; j < L.size(); j++) { int n = bbisectors(L[i], L[j], tt); for (int k = 0; k < n; k++) add(tt[k]); }
    BL e0 = from_line(EDGES[0]), e2 = from_line(EDGES[2]);
    for (auto& p : P) for (auto& l1 : L) { if (bo7(p, l1, e0, t)) add(t); if (bo7(p, l1, e2, t)) add(t); }
}
// a line as integers "a,b,c"
static string btext(const BL& l) {
    mpz_class den = lcm(lcm(mpz_class(l.a.get_den()), mpz_class(l.b.get_den())), mpz_class(l.c.get_den()));
    mpq_class qa = l.a * den, qb = l.b * den, qc = l.c * den;
    mpz_class A = qa.get_num(), B = qb.get_num(), C = qc.get_num();
    mpz_class g = gcd(gcd(A, B), C);
    A /= g; B /= g; C /= g;
    if (A < 0 || (A == 0 && B < 0)) { A = -A; B = -B; C = -C; }
    return A.get_str() + "," + B.get_str() + "," + C.get_str();
}
static bool to_small(const BL& l, Line& o) {  // fits the fast representation?
    mpz_class den = lcm(lcm(mpz_class(l.a.get_den()), mpz_class(l.b.get_den())), mpz_class(l.c.get_den()));
    mpq_class qa = l.a * den, qb = l.b * den, qc = l.c * den;
    mpz_class A = qa.get_num(), B = qb.get_num(), C = qc.get_num();
    mpz_class lim = mpz_class(1) << 61;
    if (abs(A) > lim || abs(B) > lim || abs(C) > lim) return false;
    return mkline((LL)A.get_si(), (LL)B.get_si(), (LL)C.get_si(), o);
}
