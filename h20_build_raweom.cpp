// Fast C++17 + OpenMP D4-irrep-blocked normal-ordered Hubbard builder for PC-4354 H20.
// Uses 256-bit bitmasks (11x11 lattice x 2 spins = 242 bits; coords in [-5, 5]).
// Computes exact integer coefficients of:
//   - N^-(r), N^+(r) for all 5 D4 irreps (A1, A2, B1, B2, Ex)
//   - A_T^-(r), A_V^-(r), A_T^+(r), A_V^+(r) (symmetrized) + exact A_eom skew-symmetric equations!
// Outputs flat binary CSR/COO files readable instantly by Python SCS/BM AND exact Fraction verifier.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr int BOX = 11;
static constexpr int OFF = 5;  // coords in [-5, 5] -> [0, 10]
static constexpr int MAX_MODES = BOX * BOX * 2; // 242 <= 256

inline int mode_id(int x, int y, int s) {
    int xi = x + OFF, yi = y + OFF;
    if (xi < 0 || xi >= BOX || yi < 0 || yi >= BOX) {
        std::fprintf(stderr, "COORD OUT OF BOX: (%d, %d)\n", x, y);
        std::exit(2);
    }
    return (xi * BOX + yi) * 2 + s;
}

inline void id_to_xys(int m, int& x, int& y, int& s) {
    s = m & 1;
    int xy = m >> 1;
    y = (xy % BOX) - OFF;
    x = (xy / BOX) - OFF;
}

struct Mask {
    uint64_t w[4] = {0, 0, 0, 0};
    bool operator==(const Mask& o) const {
        return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3];
    }
    bool operator!=(const Mask& o) const { return !(*this == o); }
    bool operator<(const Mask& o) const {
        for (int i = 3; i >= 0; --i) if (w[i] != o.w[i]) return w[i] < o.w[i];
        return false;
    }
    bool empty() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }
    bool test(int b) const { return (w[b >> 6] >> (b & 63)) & 1ULL; }
    void set(int b) { w[b >> 6] |= (1ULL << (b & 63)); }
    void flip(int b) { w[b >> 6] ^= (1ULL << (b & 63)); }
    int popcount() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) +
               __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]);
    }
    int count_below(int b) const {
        int q = b >> 6, r = b & 63;
        int c = 0;
        for (int i = 0; i < q; ++i) c += __builtin_popcountll(w[i]);
        if (r > 0) c += __builtin_popcountll(w[q] & ((1ULL << r) - 1ULL));
        return c;
    }
    int count_above(int b) const {
        int q = b >> 6, r = b & 63;
        int c = 0;
        if (r < 63) c += __builtin_popcountll(w[q] >> (r + 1));
        for (int i = q + 1; i < 4; ++i) c += __builtin_popcountll(w[i]);
        return c;
    }
    Mask bit_and(const Mask& o) const {
        return {{w[0]&o.w[0], w[1]&o.w[1], w[2]&o.w[2], w[3]&o.w[3]}};
    }
    Mask bit_or(const Mask& o) const {
        return {{w[0]|o.w[0], w[1]|o.w[1], w[2]|o.w[2], w[3]|o.w[3]}};
    }
    template <typename F>
    void for_each(F&& fn) const {
        for (int i = 0; i < 4; ++i) {
            uint64_t x = w[i];
            while (x) {
                int tz = __builtin_ctzll(x);
                fn((i << 6) + tz);
                x &= x - 1;
            }
        }
    }
};

struct Mono {
    Mask c, a;
    bool operator==(const Mono& o) const { return c == o.c && a == o.a; }
    bool operator<(const Mono& o) const { return (c != o.c) ? (c < o.c) : (a < o.a); }
};

struct MonoHash {
    size_t operator()(const Mono& m) const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        auto mix = [&](uint64_t x) {
            x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27; x *= 0x94d049bb133111ebULL;
            x ^= x >> 31; h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        };
        for (int i = 0; i < 4; ++i) mix(m.c.w[i]);
        for (int i = 0; i < 4; ++i) mix(m.a.w[i]);
        return (size_t)h;
    }
};

inline int swap_parity(const Mask& m1, const Mask& m2) {
    int p = 0;
    m1.for_each([&](int b) { p ^= m2.count_below(b) & 1; });
    return p;
}

inline void add_term(std::vector<std::pair<Mono, int>>& out, const Mono& m, int v) {
    if (v == 0) return;
    out.push_back({m, v});
}

inline void compress_terms(std::vector<std::pair<Mono, int>>& v) {
    if (v.size() <= 1) {
        if (v.size() == 1 && v[0].second == 0) v.clear();
        return;
    }
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y){ return x.first < y.first; });
    size_t w = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        if (w > 0 && v[w - 1].first == v[i].first) {
            v[w - 1].second += v[i].second;
        } else {
            v[w++] = v[i];
        }
    }
    v.resize(w);
    w = 0;
    for (size_t i = 0; i < v.size(); ++i) if (v[i].second != 0) v[w++] = v[i];
    v.resize(w);
}

inline void mul_mono_add(const Mono& m1, const Mono& m2, int coeff, std::vector<std::pair<Mono, int>>& out) {
    if (coeff == 0) return;
    Mask ov = m1.a.bit_and(m2.c);
    if (ov.empty()) {
        if (!m1.c.bit_and(m2.c).empty() || !m1.a.bit_and(m2.a).empty()) return;
        int p = ((m1.a.popcount() * m2.c.popcount()) & 1) ^ swap_parity(m1.c, m2.c) ^ swap_parity(m1.a, m2.a);
        out.push_back({{m1.c.bit_or(m2.c), m1.a.bit_or(m2.a)}, p ? -coeff : coeff});
        return;
    }
    struct State { Mask c1, a1, c2, a2; int sgn; };
    std::vector<State> cur;
    cur.reserve(16);
    cur.push_back({m1.c, m1.a, m2.c, m2.a, coeff});
    std::vector<State> nxt;
    nxt.reserve(32);
    ov.for_each([&](int p) {
        nxt.clear();
        for (const auto& st : cur) {
            int r_pos = st.a1.count_above(p);
            int l_pos = st.c2.count_below(p);
            int bs = ((r_pos + l_pos) & 1) ? -st.sgn : st.sgn;
            Mask a1p = st.a1; a1p.flip(p);
            Mask c2p = st.c2; c2p.flip(p);
            nxt.push_back({st.c1, a1p, c2p, st.a2, bs});
            if (!st.c1.test(p) && !st.a2.test(p)) {
                int ep = 1 ^ (a1p.popcount() & 1) ^ (c2p.popcount() & 1)
                           ^ (st.c1.count_above(p) & 1) ^ (st.a2.count_below(p) & 1);
                Mask nc1 = st.c1; nc1.set(p);
                Mask na2 = st.a2; na2.set(p);
                nxt.push_back({nc1, a1p, c2p, na2, ep ? -bs : bs});
            }
        }
        cur.swap(nxt);
    });
    for (const auto& st : cur) {
        if (!st.c1.bit_and(st.c2).empty() || !st.a1.bit_and(st.a2).empty()) continue;
        int p = ((st.a1.popcount() * st.c2.popcount()) & 1) ^ swap_parity(st.c1, st.c2) ^ swap_parity(st.a1, st.a2);
        out.push_back({{st.c1.bit_or(st.c2), st.a1.bit_or(st.a2)}, p ? -st.sgn : st.sgn});
    }
}

inline Mono mono_T(const Mono& m, int& sgn) {
    int r = m.c.popcount(), s = m.a.popcount();
    sgn = (((r * (r - 1) / 2) + (s * (s - 1) / 2)) & 1) ? -1 : 1;
    return {m.a, m.c};
}

// D4 group matching h20_d4_sdp.py D4_LIST
struct D4Op { int fx, fy, sw; };
static const D4Op D4_LIST[8] = {
    { 1,  1, 0}, // e
    {-1,  1, 1}, // R270
    {-1, -1, 0}, // R180
    { 1, -1, 1}, // R90
    { 1, -1, 0}, // sx
    {-1,  1, 0}, // sy
    { 1,  1, 1}, // sd1
    {-1, -1, 1}, // sd2
};

inline int map_mask_d4(const Mask& m, const D4Op& g, Mask& out) {
    int arr[16], n = 0;
    m.for_each([&](int b) {
        int x, y, s; id_to_xys(b, x, y, s);
        int nx = g.sw ? g.fy * y : g.fx * x;
        int ny = g.sw ? g.fx * x : g.fy * y;
        arr[n++] = mode_id(nx, ny, s);
    });
    int sgn = 1;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (arr[i] > arr[j]) { std::swap(arr[i], arr[j]); sgn = -sgn; }
    out = Mask{};
    for (int i = 0; i < n; ++i) out.set(arr[i]);
    return sgn;
}

inline Mono act_d4_mono(const Mono& m, const D4Op& g, int& sgn) {
    Mask nc, na;
    int sc = map_mask_d4(m.c, g, nc);
    int sa = map_mask_d4(m.a, g, na);
    sgn = sc * sa;
    return {nc, na};
}

// Canonical key (packed small bytes for ultra-fast hashing!)
struct CanonKey {
    uint8_t nc = 0, na = 0;
    // up to 8 cre + 8 ann, each packed as (dx+16, dy+16, s) -> uint16_t
    uint16_t c[8] = {0}, a[8] = {0};
    bool operator==(const CanonKey& o) const {
        if (nc != o.nc || na != o.na) return false;
        for (int i = 0; i < nc; ++i) if (c[i] != o.c[i]) return false;
        for (int i = 0; i < na; ++i) if (a[i] != o.a[i]) return false;
        return true;
    }
    bool operator<(const CanonKey& o) const {
        if (nc != o.nc) return nc < o.nc;
        if (na != o.na) return na < o.na;
        for (int i = 0; i < nc; ++i) if (c[i] != o.c[i]) return c[i] < o.c[i];
        for (int i = 0; i < na; ++i) if (a[i] != o.a[i]) return a[i] < o.a[i];
        return false;
    }
};

struct CanonHash {
    size_t operator()(const CanonKey& k) const {
        uint64_t h = (uint64_t)k.nc * 31 + k.na;
        for (int i = 0; i < k.nc; ++i) { h ^= k.c[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); }
        for (int i = 0; i < k.na; ++i) { h ^= k.a[i] + 0x517cc1b727220a95ULL + (h << 6) + (h >> 2); }
        return (size_t)h;
    }
};

static inline uint16_t pack_xys(int x, int y, int s) {
    return (uint16_t)(((x + 16) << 7) | ((y + 16) << 1) | (s & 1));
}

// Compute canonical Lo key and sign; returns false if identically 0 under symmetries.
bool canon_mono(const Mono& m, CanonKey& best, int& best_sgn) {
    if (m.c.empty() && m.a.empty()) {
        best = CanonKey{}; best_sgn = 1; return true;
    }
    int nc = m.c.popcount(), na = m.a.popcount();
    if (nc != na || nc > 8) return false;
    int cx[8], cy[8], cs[8], ax[8], ay[8], as_[8];
    int sc_sum = 0, sa_sum = 0, i = 0;
    m.c.for_each([&](int b) { id_to_xys(b, cx[i], cy[i], cs[i]); sc_sum += cs[i]; ++i; });
    i = 0;
    m.a.for_each([&](int b) { id_to_xys(b, ax[i], ay[i], as_[i]); sa_sum += as_[i]; ++i; });
    if (sc_sum != sa_sum) return false;

    bool has_best = false;
    for (int tr = 0; tr < 2; ++tr) {
        const int *ox = tr ? ax : cx, *oy = tr ? ay : cy, *os = tr ? as_ : cs;
        const int *ux = tr ? cx : ax, *uy = tr ? cy : ay, *us = tr ? cs : as_;
        for (int sf = 0; sf < 2; ++sf) {
            for (int gi = 0; gi < 8; ++gi) {
                const auto& g = D4_LIST[gi];
                int tcx[8], tcy[8], tcs[8], tax[8], tay[8], tas[8];
                int minx = 100, miny = 100;
                for (int k = 0; k < nc; ++k) {
                    tcx[k] = g.sw ? g.fy * oy[k] : g.fx * ox[k];
                    tcy[k] = g.sw ? g.fx * ox[k] : g.fy * oy[k];
                    tcs[k] = os[k] ^ sf;
                    tax[k] = g.sw ? g.fy * uy[k] : g.fx * ux[k];
                    tay[k] = g.sw ? g.fx * ux[k] : g.fy * uy[k];
                    tas[k] = us[k] ^ sf;
                    if (tcx[k] < minx || (tcx[k] == minx && tcy[k] < miny)) { minx = tcx[k]; miny = tcy[k]; }
                    if (tax[k] < minx || (tax[k] == minx && tay[k] < miny)) { minx = tax[k]; miny = tay[k]; }
                }
                uint16_t pc[8], pa[8];
                for (int k = 0; k < nc; ++k) {
                    pc[k] = pack_xys(tcx[k] - minx, tcy[k] - miny, tcs[k]);
                    pa[k] = pack_xys(tax[k] - minx, tay[k] - miny, tas[k]);
                }
                int sgn = 1;
                for (int p = 0; p < nc; ++p) for (int q = p + 1; q < nc; ++q) {
                    if (pc[p] > pc[q]) { std::swap(pc[p], pc[q]); sgn = -sgn; }
                    if (pa[p] > pa[q]) { std::swap(pa[p], pa[q]); sgn = -sgn; }
                }
                CanonKey cand; cand.nc = nc; cand.na = nc;
                for (int k = 0; k < nc; ++k) { cand.c[k] = pc[k]; cand.a[k] = pa[k]; }
                if (!has_best || cand < best) {
                    best = cand; best_sgn = sgn; has_best = true;
                } else if (cand == best && sgn != best_sgn) {
                    return false;
                }
            }
        }
    }
    return has_best;
}

void br_H_mono(const Mono& m, std::vector<std::pair<Mono, int>>& t_out, std::vector<std::pair<Mono, int>>& v_out) {
    static const int nb[4][2] = {{1,0},{-1,0},{0,1},{0,-1}};
    int cbits[8], abits[8], nc = 0, na = 0;
    m.c.for_each([&](int b) { cbits[nc++] = b; });
    m.a.for_each([&](int b) { abits[na++] = b; });

    for (int pos = 0; pos < nc; ++pos) {
        int bi = cbits[pos], x, y, s; id_to_xys(bi, x, y, s);
        Mask rest_c = m.c; rest_c.flip(bi);
        int fsgn = (pos & 1) ? -1 : 1;
        for (int e = 0; e < 4; ++e) {
            int nbi = mode_id(x + nb[e][0], y + nb[e][1], s);
            if (!rest_c.test(nbi)) {
                int ins = rest_c.count_below(nbi);
                int sg = (ins & 1) ? -fsgn : fsgn;
                Mask nc_m = rest_c; nc_m.set(nbi);
                t_out.push_back({{nc_m, m.a}, -sg});
            }
        }
        int oid = mode_id(x, y, 1 - s);
        if (rest_c.test(oid) && oid > bi) {
            v_out.push_back({m, 1});
        } else if (rest_c.test(oid) || m.a.test(oid)) {
            v_out.push_back({m, -1});
        } else {
            int sg = (m.c.count_above(oid) + m.a.count_below(oid)) & 1;
            Mask nc_m = m.c; nc_m.set(oid);
            Mask na_m = m.a; na_m.set(oid);
            v_out.push_back({{nc_m, na_m}, sg ? -2 : 2});
            v_out.push_back({m, -1});
        }
    }
    for (int pos = 0; pos < na; ++pos) {
        int bi = abits[pos], x, y, s; id_to_xys(bi, x, y, s);
        Mask rest_a = m.a; rest_a.flip(bi);
        int fsgn = ((na - 1 - pos) & 1) ? -1 : 1;
        for (int e = 0; e < 4; ++e) {
            int nbi = mode_id(x + nb[e][0], y + nb[e][1], s);
            if (!rest_a.test(nbi)) {
                int ins = rest_a.count_above(nbi);
                int sg = (ins & 1) ? -fsgn : fsgn;
                Mask na_m = rest_a; na_m.set(nbi);
                t_out.push_back({{m.c, na_m}, sg});
            }
        }
        int oid = mode_id(x, y, 1 - s);
        if (rest_a.test(oid) && oid < bi) {
            v_out.push_back({m, -1});
        } else if (rest_a.test(oid) || m.c.test(oid)) {
            v_out.push_back({m, 1});
        } else {
            int sg = (m.c.count_above(oid) + m.a.count_below(oid)) & 1;
            Mask nc_m = m.c; nc_m.set(oid);
            Mask na_m = m.a; na_m.set(oid);
            v_out.push_back({{nc_m, na_m}, sg ? 2 : -2});
            v_out.push_back({m, 1});
        }
    }
    compress_terms(t_out);
    compress_terms(v_out);
}

std::vector<Mono> read_orbits(const char* path) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "Cannot open %s\n", path); std::exit(1); }
    int n; in >> n;
    std::vector<Mono> out(n);
    for (int i = 0; i < n; ++i) {
        int k; in >> k;
        for (int j = 0; j < k; ++j) {
            int d, x, y, s; in >> d >> x >> y >> s;
            int id = mode_id(x, y, s);
            if (d) out[i].c.set(id); else out[i].a.set(id);
        }
    }
    return out;
}

// D4 irreps matching h20_d4_sdp.py IRREP_CHARS
static const int IRREP_CHARS[5][8] = {
    {1,  1,  1,  1,  1,  1,  1,  1}, // A1
    {1,  1,  1,  1, -1, -1, -1, -1}, // A2
    {1, -1,  1, -1,  1,  1, -1, -1}, // B1
    {1, -1,  1, -1, -1, -1,  1,  1}, // B2
    {2,  0, -2,  0,  2, -2,  0,  0}, // Ex
};
static const char* IRREP_NAMES[5] = {"A1", "A2", "B1", "B2", "Ex"};

struct BasisVec {
    // linear combination of D4-closed monomial indices (normalized by gcd -> exact small ints)
    std::vector<std::pair<int, int>> terms;
};

// Build D4-closed monomial list and orthogonal integer irrep basis per irrep
void build_d4_basis(const std::vector<Mono>& reps,
                    std::vector<Mono>& closed,
                    std::array<std::vector<BasisVec>, 5>& basis,
                    std::vector<std::array<std::pair<int, int>, 8>>& act) {
    std::map<Mono, int> mp;
    for (const auto& r : reps) {
        for (int gi = 0; gi < 8; ++gi) {
            int sg; Mono nm = act_d4_mono(r, D4_LIST[gi], sg);
            mp[nm] = 0;
        }
    }
    closed.clear();
    int idx = 0;
    for (auto& kv : mp) { kv.second = idx++; closed.push_back(kv.first); }
    int n = (int)closed.size();
    act.resize(n);
    for (int i = 0; i < n; ++i) {
        for (int gi = 0; gi < 8; ++gi) {
            int sg; Mono nm = act_d4_mono(closed[i], D4_LIST[gi], sg);
            act[i][gi] = {mp[nm], sg};
        }
    }
    // Build irrep bases per orbit using exact integer row echelon check for linear independence!
    // Group monomials by D4 orbit
    std::vector<int> orb_id(n, -1);
    std::vector<std::vector<int>> orbits;
    for (int i = 0; i < n; ++i) {
        if (orb_id[i] >= 0) continue;
        int oid = (int)orbits.size();
        std::vector<int> orb;
        for (int gi = 0; gi < 8; ++gi) {
            int j = act[i][gi].first;
            if (orb_id[j] < 0) { orb_id[j] = oid; orb.push_back(j); }
        }
        std::sort(orb.begin(), orb.end());
        orbits.push_back(orb);
    }
    for (int r = 0; r < 5; ++r) {
        basis[r].clear();
        for (const auto& orb : orbits) {
            std::map<int, int> lpos;
            for (size_t t = 0; t < orb.size(); ++t) lpos[orb[t]] = (int)t;
            // Exact rational RREF over orbit (size <= 8!) using __int128 or double (entries in {-2,-1,0,1,2} -> exact!)
            std::vector<std::vector<double>> pivots;
            for (int i : orb) {
                std::vector<int> v(orb.size(), 0);
                for (int gi = 0; gi < 8; ++gi) {
                    int c = IRREP_CHARS[r][gi];
                    if (!c) continue;
                    auto [j, sg] = act[i][gi];
                    v[lpos[j]] += c * sg;
                }
                int g = 0;
                for (int val : v) g = std::gcd(g, std::abs(val));
                if (g == 0) continue;
                int first = -1;
                for (size_t t = 0; t < v.size(); ++t) { if (v[t]) { first = (int)t; break; } }
                int s0 = (v[first] < 0) ? -1 : 1;
                for (int& val : v) val = (s0 * val) / g;
                // Check independence against pivots
                std::vector<double> w(v.begin(), v.end());
                for (const auto& pv : pivots) {
                    double dot = 0, nn = 0;
                    for (size_t t = 0; t < w.size(); ++t) { dot += w[t] * pv[t]; nn += pv[t] * pv[t]; }
                    double fac = dot / nn;
                    for (size_t t = 0; t < w.size(); ++t) w[t] -= fac * pv[t];
                }
                double nrm = 0;
                for (double x : w) nrm += x * x;
                if (nrm > 1e-8) {
                    pivots.push_back(w);
                    BasisVec bv;
                    for (size_t t = 0; t < v.size(); ++t) if (v[t]) bv.terms.push_back({orb[t], v[t]});
                    basis[r].push_back(bv);
                }
            }
        }
    }
}

// Sparse block output format:
// Write binary file:
//   int32 n_keys (including 0=one_key, 1=n_key, 2=t_key, 3=d_key)
//   int32 n_blocks
//   for each block:
//     int32 name_len, char[name_len]
//     int32 k (dim), int32 is_A (0=N, 1=A_T, 2=A_V)
//     int64 n_triples
//     repeated: int32 a, int32 b, int32 key_id, int32 coeff_x2 (EXACT integer = 2 * coeff!)
//   Note: is_A=1 means A_T, is_A=2 means A_V (both share same block name, coeff_x2 handles 0.5*(t1+t2) EXACTLY!)

struct Triple { int32_t a, b, kid, c2; };

static void sort_triples(std::vector<Triple>& v) {
    std::sort(v.begin(), v.end(), [](const Triple& x, const Triple& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        if (x.kid != y.kid) return x.kid < y.kid;
        return x.c2 < y.c2;
    });
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <A_orbits.txt> <N_orbits.txt> <out.bin> [eom_mode: 0=none, 1=RAW, 2=D4]\n", argv[0]);
        return 1;
    }
    auto repsA = read_orbits(argv[1]);
    auto repsN = read_orbits(argv[2]);
    const char* out_path = argv[3];
    int include_eom = (argc >= 5) ? std::atoi(argv[4]) : 0;

    double t0 = 0;
#ifdef _OPENMP
    t0 = omp_get_wtime();
    std::printf("OpenMP threads: %d\n", omp_get_max_threads());
#endif

    std::vector<Mono> clA, clN;
    std::array<std::vector<BasisVec>, 5> basA, basN;
    std::vector<std::array<std::pair<int, int>, 8>> actA, actN;
    build_d4_basis(repsA, clA, basA, actA);
    build_d4_basis(repsN, clN, basN, actN);
    std::printf("D4 A: |cl|=%zu  [%zu %zu %zu %zu %zu]\n", clA.size(),
                basA[0].size(), basA[1].size(), basA[2].size(), basA[3].size(), basA[4].size());
    std::printf("D4 N: |cl|=%zu  [%zu %zu %zu %zu %zu]\n", clN.size(),
                basN[0].size(), basN[1].size(), basN[2].size(), basN[3].size(), basN[4].size());
    std::fflush(stdout);

    // Build global canonical key table with fixed IDs 0=one, 1=n, 2=t, 3=d
    std::unordered_map<CanonKey, int32_t, CanonHash> key_id;
    auto reg_key = [&](const CanonKey& ck) -> int32_t {
        auto it = key_id.find(ck);
        if (it != key_id.end()) return it->second;
        int32_t id = (int32_t)key_id.size();
        key_id.emplace(ck, id);
        return id;
    };
    CanonKey k_one{}, k_n{}, k_t{}, k_d{}; int dsgn;
    canon_mono({Mask{}, Mask{}}, k_one, dsgn);
    { Mask m0; m0.set(mode_id(0,0,0)); canon_mono({m0, m0}, k_n, dsgn); }
    { Mask m0, m1; m0.set(mode_id(0,0,0)); m1.set(mode_id(1,0,0)); canon_mono({m0, m1}, k_t, dsgn); }
    { Mask md; md.set(mode_id(0,0,0)); md.set(mode_id(0,0,1)); canon_mono({md, md}, k_d, dsgn); }
    reg_key(k_one); reg_key(k_n); reg_key(k_t); reg_key(k_d);

    // Fast helper: build N-blocks using ONLY orbit representative pairs (i in reps, j in cl)!
    // Because N(g(i), g(j)) == N(i, j):
    //   sum_{p, q} c_p c_q lo(p^T q)
    // For each basis vec u_a, expand u_a into sorted terms; for N, compute using canonical orbit lookup!
    // Precompute table: for each representative r in repsN (say |repsN|=312) and each j in clN (|clN|=2234):
    //   Nm_rep[r][j] = lo(r^T * j), Np_rep[r][j] = lo(r * j^T)!
    // Wait: |repsN|*|clN| = 312 * 2234 = 697k pairs -> < 0.5s with OpenMP!
    // And wait: for any (p, q) in clN x clN, find g in D4 such that g(p) is in repsN!
    // Then lo(p^T q) = lo((g p)^T (g q)) * (sg_p * sg_q) = Nm_rep[rep(p)][g q] * (sg_p * sg_q)!

    auto build_orbit_lookup = [&](const std::vector<Mono>& reps, const std::vector<Mono>& cl,
                                  const std::vector<std::array<std::pair<int, int>, 8>>& act,
                                  std::vector<std::pair<int, std::pair<int, int>>>& to_rep) {
        std::map<Mono, int> rep_map;
        for (size_t i = 0; i < reps.size(); ++i) rep_map[reps[i]] = (int)i;
        to_rep.resize(cl.size());
        for (size_t i = 0; i < cl.size(); ++i) {
            bool found = false;
            for (int gi = 0; gi < 8; ++gi) {
                int j = act[i][gi].first;
                auto it = rep_map.find(cl[j]);
                if (it != rep_map.end()) {
                    to_rep[i] = {it->second, {gi, act[i][gi].second}};
                    found = true; break;
                }
            }
            if (!found) { std::fprintf(stderr, "rep lookup failed\n"); std::exit(3); }
        }
    };

    // Precompute N lookup tables (both Nm and Np)
    std::vector<std::pair<int, std::pair<int, int>>> to_repN;
    build_orbit_lookup(repsN, clN, actN, to_repN);
    size_t RN = repsN.size(), CN = clN.size();
    std::printf("Computing N orbit table %zu x %zu = %zu pairs...\n", RN, CN, RN * CN);
    std::fflush(stdout);

    // Store per-(r, j) vector of (CanonKey, int coeff) — use thread-local canon_mono cache!
    struct CKVal { CanonKey k; int v; };
    auto sort_ckvals = [](std::vector<CKVal>& v) {
        std::sort(v.begin(), v.end(), [](const CKVal& x, const CKVal& y) { return x.k < y.k; });
    };
    std::vector<std::vector<CKVal>> tab_Nm(RN * CN), tab_Np(RN * CN);
    // Note: since every pair (i, j) maps via g to (r, g(j)), and Lo is invariant under g,
    //   we only need raw products for (r, j)!
    //   For exact key IDs, collect keys after OpenMP loop!
    #pragma omp parallel for schedule(dynamic, 4)
    for (size_t ri = 0; ri < RN; ++ri) {
        int sT_r; Mono rT = mono_T(repsN[ri], sT_r);
        std::vector<std::pair<Mono, int>> tmp;
        std::unordered_map<CanonKey, int, CanonHash> acc;
        for (size_t j = 0; j < CN; ++j) {
            int sT_j; Mono jT = mono_T(clN[j], sT_j);
            // Nm: rT * j
            tmp.clear();
            mul_mono_add(rT, clN[j], sT_r, tmp);
            compress_terms(tmp);
            acc.clear();
            for (const auto& [m, cv] : tmp) {
                CanonKey ck; int sg;
                if (canon_mono(m, ck, sg)) acc[ck] += cv * sg;
            }
            auto& om = tab_Nm[ri * CN + j];
            for (const auto& kv : acc) if (kv.second) om.push_back({kv.first, kv.second});
            sort_ckvals(om);
            // Np: r * jT
            tmp.clear();
            mul_mono_add(repsN[ri], jT, sT_j, tmp);
            compress_terms(tmp);
            acc.clear();
            for (const auto& [m, cv] : tmp) {
                CanonKey ck; int sg;
                if (canon_mono(m, ck, sg)) acc[ck] += cv * sg;
            }
            auto& op = tab_Np[ri * CN + j];
            for (const auto& kv : acc) if (kv.second) op.push_back({kv.first, kv.second});
            sort_ckvals(op);
        }
    }
    // Register all keys from N tables (sequential, instant!)
    for (const auto& vec : tab_Nm) for (const auto& kv : vec) reg_key(kv.k);
    for (const auto& vec : tab_Np) for (const auto& kv : vec) reg_key(kv.k);
    struct KVal { int32_t id, v; };
    std::vector<std::vector<KVal>> id_Nm(RN * CN), id_Np(RN * CN);
    for (size_t p = 0; p < RN * CN; ++p) {
        id_Nm[p].reserve(tab_Nm[p].size());
        for (const auto& kv : tab_Nm[p]) id_Nm[p].push_back({key_id[kv.k], kv.v});
        tab_Nm[p].clear(); tab_Nm[p].shrink_to_fit();
        id_Np[p].reserve(tab_Np[p].size());
        for (const auto& kv : tab_Np[p]) id_Np[p].push_back({key_id[kv.k], kv.v});
        tab_Np[p].clear(); tab_Np[p].shrink_to_fit();
    }
#ifdef _OPENMP
    std::printf("N orbit tables done in %.2fs, keys=%zu\n", omp_get_wtime() - t0, key_id.size());
#endif
    std::fflush(stdout);

    // Precompute A orbit tables: for each r in repsA and j in clA:
    //   ATm(r, j) = lo(r^T [T, j]), AVm(r, j) = lo(r^T 2[W-N/2, j])
    //   ATp(r, j) = lo(r [T, j^T]), AVp(r, j) = lo(r 2[W-N/2, j^T])
    std::vector<std::pair<int, std::pair<int, int>>> to_repA;
    build_orbit_lookup(repsA, clA, actA, to_repA);
    size_t RA = repsA.size(), CA = clA.size();
    std::printf("Computing A orbit table %zu x %zu = %zu pairs...\n", RA, CA, RA * CA);
    std::fflush(stdout);
    // Precompute br_H_mono for all clA (both m and p)
    std::vector<std::vector<std::pair<Mono, int>>> bmT(CA), bmV(CA), bpT(CA), bpV(CA);
    #pragma omp parallel for
    for (size_t j = 0; j < CA; ++j) {
        br_H_mono(clA[j], bmT[j], bmV[j]);
        int sT; Mono jT = mono_T(clA[j], sT);
        br_H_mono(jT, bpT[j], bpV[j]);
        if (sT == -1) {
            for (auto& kv : bpT[j]) kv.second = -kv.second;
            for (auto& kv : bpV[j]) kv.second = -kv.second;
        }
    }
    std::vector<std::vector<CKVal>> tab_ATm(RA * CA), tab_AVm(RA * CA), tab_ATp(RA * CA), tab_AVp(RA * CA);
    #pragma omp parallel for schedule(dynamic, 2)
    for (size_t ri = 0; ri < RA; ++ri) {
        int sT_r; Mono rT = mono_T(repsA[ri], sT_r);
        std::vector<std::pair<Mono, int>> tmp;
        std::unordered_map<CanonKey, int, CanonHash> acc;
        auto do_one = [&](const Mono& L, int sL, const std::vector<std::pair<Mono, int>>& R, std::vector<CKVal>& out) {
            tmp.clear();
            for (const auto& [rm, rv] : R) mul_mono_add(L, rm, sL * rv, tmp);
            compress_terms(tmp);
            acc.clear();
            for (const auto& [m, cv] : tmp) {
                CanonKey ck; int sg;
                if (canon_mono(m, ck, sg)) acc[ck] += cv * sg;
            }
            for (const auto& kv : acc) if (kv.second) out.push_back({kv.first, kv.second});
            sort_ckvals(out);
        };
        for (size_t j = 0; j < CA; ++j) {
            do_one(rT, sT_r, bmT[j], tab_ATm[ri * CA + j]);
            do_one(rT, sT_r, bmV[j], tab_AVm[ri * CA + j]);
            do_one(repsA[ri], 1, bpT[j], tab_ATp[ri * CA + j]);
            do_one(repsA[ri], 1, bpV[j], tab_AVp[ri * CA + j]);
        }
    }
    for (auto* tp : {&tab_ATm, &tab_AVm, &tab_ATp, &tab_AVp})
        for (const auto& vec : *tp) for (const auto& kv : vec) reg_key(kv.k);
    std::vector<std::vector<KVal>> id_ATm(RA * CA), id_AVm(RA * CA), id_ATp(RA * CA), id_AVp(RA * CA);
    auto conv = [&](std::vector<std::vector<CKVal>>& src, std::vector<std::vector<KVal>>& dst) {
        for (size_t p = 0; p < RA * CA; ++p) {
            dst[p].reserve(src[p].size());
            for (const auto& kv : src[p]) dst[p].push_back({key_id[kv.k], kv.v});
            src[p].clear(); src[p].shrink_to_fit();
        }
    };
    conv(tab_ATm, id_ATm); conv(tab_AVm, id_AVm); conv(tab_ATp, id_ATp); conv(tab_AVp, id_AVp);
#ifdef _OPENMP
    std::printf("A orbit tables done in %.2fs, total keys=%zu\n", omp_get_wtime() - t0, key_id.size());
#endif
    std::fflush(stdout);

    // Assemble irrep blocks into binary file!
    std::ofstream out(out_path, std::ios::binary);
    if (!out) { std::fprintf(stderr, "Cannot write %s\n", out_path); return 1; }
    int32_t n_keys = (int32_t)key_id.size();
    int32_t n_blocks = 0;
    for (int r = 0; r < 5; ++r) {
        if (!basN[r].empty()) n_blocks += 2;
        if (!basA[r].empty()) n_blocks += (include_eom == 2 ? 8 : 4);
    }
    if (include_eom == 1) n_blocks += 8; // RAW_Am (1,2,3,4) and RAW_Ap (1,2,3,4)
    out.write((const char*)&n_keys, 4);
    out.write((const char*)&n_blocks, 4);

    auto write_block = [&](const std::string& name, int32_t k, int32_t kind, const std::vector<Triple>& trs) {
        int32_t nl = (int32_t)name.size();
        int64_t nt = (int64_t)trs.size();
        out.write((const char*)&nl, 4);
        out.write(name.data(), nl);
        out.write((const char*)&k, 4);
        out.write((const char*)&kind, 4);
        out.write((const char*)&nt, 8);
        if (nt > 0) out.write((const char*)trs.data(), nt * sizeof(Triple));
        std::printf("  Block %-10s (k=%3d, kind=%d): %lld triples\n", name.c_str(), k, kind, (long long)nt);
        std::fflush(stdout);
    };

    // Assemble N blocks (exact integer c2 = 2 * coeff)
    for (int r = 0; r < 5; ++r) {
        int k = (int)basN[r].size();
        if (k == 0) continue;
        std::vector<Triple> trm, trp;
        #pragma omp parallel
        {
            std::vector<Triple> lm, lp;
            std::unordered_map<int32_t, int32_t> am, ap;
            #pragma omp for schedule(dynamic, 4)
            for (int a = 0; a < k; ++a) {
                for (int b = a; b < k; ++b) {
                    am.clear(); ap.clear();
                    for (auto [i, ci] : basN[r][a].terms) {
                        auto [ri, gsig] = to_repN[i];
                        int gi = gsig.first, sgi = gsig.second;
                        for (auto [j, cj] : basN[r][b].terms) {
                            auto [gj, sgj] = actN[j][gi];
                            int coeff = ci * cj * sgi * sgj;
                            for (const auto& kv : id_Nm[ri * CN + gj]) am[kv.id] += coeff * kv.v;
                            for (const auto& kv : id_Np[ri * CN + gj]) ap[kv.id] += coeff * kv.v;
                        }
                    }
                    for (const auto& kv : am) if (kv.second) lm.push_back({a, b, kv.first, 2 * kv.second});
                    for (const auto& kv : ap) if (kv.second) lp.push_back({a, b, kv.first, 2 * kv.second});
                }
            }
            #pragma omp critical
            {
                trm.insert(trm.end(), lm.begin(), lm.end());
                trp.insert(trp.end(), lp.begin(), lp.end());
            }
        }
        sort_triples(trm);
        sort_triples(trp);
        write_block(std::string(IRREP_NAMES[r]) + "_Nm", k, 0, trm);
        write_block(std::string(IRREP_NAMES[r]) + "_Np", k, 0, trp);
    }

    // Assemble A blocks:
    //   kind=1,2: symmetric t1 + t2 (AT, AV)
    //   kind=3,4: skew-symmetric t1 - t2 (exact A_eom: Lo([H_p, r_a^T r_b]) = 0!)
    for (int r = 0; r < 5; ++r) {
        int k = (int)basA[r].size();
        if (k == 0) continue;
        std::vector<Triple> t_tm, t_vm, t_tp, t_vp, s_tm, s_vm, s_tp, s_vp;
        #pragma omp parallel
        {
            std::vector<Triple> ltm, lvm, ltp, lvp, lstm, lsvm, lstp, lsvp;
            std::unordered_map<int32_t, int32_t> m1, m2;
            auto acc_pair = [&](int p, int q, const std::vector<std::vector<KVal>>& tb, std::unordered_map<int32_t, int32_t>& mp) {
                for (auto [i, ci] : basA[r][p].terms) {
                    auto [ri, gsig] = to_repA[i];
                    int gi = gsig.first, sgi = gsig.second;
                    for (auto [j, cj] : basA[r][q].terms) {
                        auto [gj, sgj] = actA[j][gi];
                        int coeff = ci * cj * sgi * sgj;
                        for (const auto& kv : tb[ri * CA + gj]) mp[kv.id] += coeff * kv.v;
                    }
                }
            };
            auto emit_sym_skew = [&](int a, int b, const std::vector<std::vector<KVal>>& tb,
                                     std::vector<Triple>& lsym, std::vector<Triple>& lsk) {
                m1.clear(); acc_pair(a, b, tb, m1);
                if (a == b) {
                    for (const auto& kv : m1) if (kv.second) lsym.push_back({a, b, kv.first, 2 * kv.second});
                } else {
                    m2.clear(); acc_pair(b, a, tb, m2);
                    for (const auto& kv : m1) {
                        auto it = m2.find(kv.first);
                        int v2 = (it != m2.end()) ? it->second : 0;
                        int vs = kv.second + v2;
                        if (vs) lsym.push_back({a, b, kv.first, vs});
                        if (include_eom == 2) {
                            int vk = kv.second - v2;
                            if (vk) lsk.push_back({a, b, kv.first, vk});
                        }
                    }
                    for (const auto& kv : m2) {
                        if (m1.find(kv.first) != m1.end()) continue;
                        if (kv.second) lsym.push_back({a, b, kv.first, kv.second});
                        if (include_eom == 2 && kv.second) lsk.push_back({a, b, kv.first, -kv.second});
                    }
                }
            };
            #pragma omp for schedule(dynamic, 2)
            for (int a = 0; a < k; ++a) {
                for (int b = a; b < k; ++b) {
                    emit_sym_skew(a, b, id_ATm, ltm, lstm);
                    emit_sym_skew(a, b, id_AVm, lvm, lsvm);
                    emit_sym_skew(a, b, id_ATp, ltp, lstp);
                    emit_sym_skew(a, b, id_AVp, lvp, lsvp);
                }
            }
            #pragma omp critical
            {
                t_tm.insert(t_tm.end(), ltm.begin(), ltm.end());
                t_vm.insert(t_vm.end(), lvm.begin(), lvm.end());
                t_tp.insert(t_tp.end(), ltp.begin(), ltp.end());
                t_vp.insert(t_vp.end(), lvp.begin(), lvp.end());
                if (include_eom == 2) {
                    s_tm.insert(s_tm.end(), lstm.begin(), lstm.end());
                    s_vm.insert(s_vm.end(), lsvm.begin(), lsvm.end());
                    s_tp.insert(s_tp.end(), lstp.begin(), lstp.end());
                    s_vp.insert(s_vp.end(), lsvp.begin(), lsvp.end());
                }
            }
        }
        sort_triples(t_tm); sort_triples(t_vm); sort_triples(t_tp); sort_triples(t_vp);
        write_block(std::string(IRREP_NAMES[r]) + "_Am", k, 1, t_tm);
        write_block(std::string(IRREP_NAMES[r]) + "_Am", k, 2, t_vm);
        write_block(std::string(IRREP_NAMES[r]) + "_Ap", k, 1, t_tp);
        write_block(std::string(IRREP_NAMES[r]) + "_Ap", k, 2, t_vp);
        if (include_eom == 2) {
            sort_triples(s_tm); sort_triples(s_vm); sort_triples(s_tp); sort_triples(s_vp);
            write_block(std::string(IRREP_NAMES[r]) + "_Am", k, 3, s_tm);
            write_block(std::string(IRREP_NAMES[r]) + "_Am", k, 4, s_vm);
            write_block(std::string(IRREP_NAMES[r]) + "_Ap", k, 3, s_tp);
            write_block(std::string(IRREP_NAMES[r]) + "_Ap", k, 4, s_vp);
        }
    }
    if (include_eom == 1) {
        // Emit SPARSE raw-monomial skew-symmetric EOM equations: Lo(w_a^T [H, w_b] - w_b^T [H, w_a]) = 0
        // over D4-orbit deduplicated pairs (a, b) with a < b in clA x clA!
        // Strictly equivalent to full D4-basis A_eom, ~6-10x sparser for QDLDL!
        std::vector<int> is_rep(CA, 0);
        for (const auto& rp : repsA) {
            for (size_t i = 0; i < CA; ++i) if (clA[i] == rp) is_rep[i] = 1;
        }
        std::vector<Triple> raw_tm, raw_vm, raw_tp, raw_vp, empty_tr;
        auto emit_raw = [&](int a, int b, const std::vector<std::vector<KVal>>& tb, std::vector<Triple>& out) {
            std::unordered_map<int32_t, int32_t> acc;
            auto [ri1, g1] = to_repA[a];
            auto [gj1, s1] = actA[b][g1.first];
            int sg1 = g1.second * s1;
            for (const auto& kv : tb[ri1 * CA + gj1]) acc[kv.id] += sg1 * kv.v;
            auto [ri2, g2] = to_repA[b];
            auto [gj2, s2] = actA[a][g2.first];
            int sg2 = g2.second * s2;
            for (const auto& kv : tb[ri2 * CA + gj2]) acc[kv.id] -= sg2 * kv.v;
            for (const auto& kv : acc) if (kv.second) out.push_back({a, b, kv.first, kv.second});
        };
        for (int a = 0; a < (int)CA; ++a) {
            for (int b = a + 1; b < (int)CA; ++b) {
                if (!is_rep[a] && !is_rep[b]) continue;
                emit_raw(a, b, id_ATm, raw_tm);
                emit_raw(a, b, id_AVm, raw_vm);
                emit_raw(a, b, id_ATp, raw_tp);
                emit_raw(a, b, id_AVp, raw_vp);
            }
        }
        sort_triples(raw_tm); sort_triples(raw_vm); sort_triples(raw_tp); sort_triples(raw_vp);
        write_block("RAW_Am", (int32_t)CA, 1, empty_tr);
        write_block("RAW_Am", (int32_t)CA, 2, empty_tr);
        write_block("RAW_Am", (int32_t)CA, 3, raw_tm);
        write_block("RAW_Am", (int32_t)CA, 4, raw_vm);
        write_block("RAW_Ap", (int32_t)CA, 1, empty_tr);
        write_block("RAW_Ap", (int32_t)CA, 2, empty_tr);
        write_block("RAW_Ap", (int32_t)CA, 3, raw_tp);
        write_block("RAW_Ap", (int32_t)CA, 4, raw_vp);
    }

#ifdef _OPENMP
    std::printf("TOTAL BUILD TIME: %.2fs\n", omp_get_wtime() - t0);
#endif
    return 0;
}
