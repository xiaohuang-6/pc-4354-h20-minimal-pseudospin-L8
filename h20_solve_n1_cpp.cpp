// Fast C++17 + OpenMP solver for Identity (II) of MinimalPseudospinFrom(U0):
// Given fixed bias vector av_vec.bin = d(A_V / 2) from a verified Identity (I) cert
// (n_keys doubles, binary), finds factor R_N1 (k x rb) such that:
//   Tr(R_N1^T R_N1 N) + av_vec = c0' + c1'*n + rem',  c1' >= 0, c0' + (7/8)*c1' + ||rem'||_1 <= 0.
// Outputs flat JSON R_N1 dictionary for merging into the final exact cert verified by verify_h20_bin.py!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

struct RawTriple { int32_t a, b, kid, c2; };
struct PairEntry { int32_t a, b, start, len; };
struct NBlock {
    std::string name;
    int k = 0, rb = 0;
    size_t z_off = 0;
    std::vector<PairEntry> pairs;
    std::vector<int32_t> kids;
    std::vector<double> v;
    std::vector<double> Q, G;
};

static bool load_n_blocks(const char* path, int32_t& n_keys, std::vector<NBlock>& blocks) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    int32_t n_blks = 0;
    f.read((char*)&n_keys, 4); f.read((char*)&n_blks, 4);
    blocks.clear();
    for (int i = 0; i < n_blks; ++i) {
        int32_t nl = 0; f.read((char*)&nl, 4);
        std::string nm(nl, '\0'); f.read(nm.data(), nl);
        int32_t k = 0, kind = 0; int64_t nt = 0;
        f.read((char*)&k, 4); f.read((char*)&kind, 4); f.read((char*)&nt, 8);
        std::vector<RawTriple> arr(nt);
        if (nt > 0) f.read((char*)arr.data(), nt * sizeof(RawTriple));
        if (kind != 0 || k == 0 || arr.empty()) continue;
        NBlock b; b.name = nm; b.k = k;
        struct Tmp { int32_t a, b, kid; double v; };
        std::vector<Tmp> ts; ts.reserve(arr.size());
        for (const auto& tr : arr) ts.push_back({tr.a, tr.b, tr.kid, (tr.a == tr.b ? 0.5 : 1.0) * (double)tr.c2});
        std::sort(ts.begin(), ts.end(), [](const Tmp& x, const Tmp& y) {
            if (x.a != y.a) return x.a < y.a;
            if (x.b != y.b) return x.b < y.b;
            return x.kid < y.kid;
        });
        for (size_t j = 0; j < ts.size(); ) {
            int32_t a = ts[j].a, bb = ts[j].b, st = (int32_t)b.kids.size();
            while (j < ts.size() && ts[j].a == a && ts[j].b == bb) {
                int32_t kd = ts[j].kid; double s = 0.0;
                while (j < ts.size() && ts[j].a == a && ts[j].b == bb && ts[j].kid == kd) s += ts[j++].v;
                if (s != 0.0) { b.kids.push_back(kd); b.v.push_back(s); }
            }
            if ((int32_t)b.kids.size() > st) b.pairs.push_back({a, bb, st, (int32_t)b.kids.size() - st});
        }
        b.Q.assign((size_t)k * k, 0.0); b.G.assign((size_t)k * k, 0.0);
        blocks.push_back(std::move(b));
    }
    return !blocks.empty();
}

static inline uint64_t xs64(uint64_t& s) { s ^= s >> 12; s ^= s << 25; s ^= s >> 27; return s * 0x2545F4914F6CDD1DULL; }
static inline double rn(uint64_t& s) {
    double u1 = ((xs64(s) >> 11) + 0.5) / 9007199254740992.0;
    double u2 = ((xs64(s) >> 11) + 0.5) / 9007199254740992.0;
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
}
static inline double vdot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0; size_t n = a.size();
    #pragma omp parallel for reduction(+:s) if(n > 20000)
    for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

struct CtxII {
    int32_t n_keys = 0;
    std::vector<NBlock>* blocks = nullptr;
    std::vector<double> bias, d, gd;
    std::vector<std::vector<double>> d_loc;
    int nt = 1;
    double eps_h = 1e-4, pen_c1 = 1000.0;
    double fg(const std::vector<double>& z, std::vector<double>& grad) {
        for (int t = 0; t < nt; ++t) std::fill(d_loc[t].begin(), d_loc[t].end(), 0.0);
        for (auto& b : *blocks) {
            int k = b.k, rb = b.rb, np = (int)b.pairs.size();
            const double* R = z.data() + b.z_off;
            #pragma omp parallel
            {
                int tid = 0;
#ifdef _OPENMP
                tid = omp_get_thread_num();
#endif
                double* dl = d_loc[tid].data();
                #pragma omp for schedule(static)
                for (int pi = 0; pi < np; ++pi) {
                    const auto& pe = b.pairs[pi];
                    const double *Ra = R + (size_t)pe.a * rb, *Rb = R + (size_t)pe.b * rb;
                    double qab = 0.0;
                    for (int r = 0; r < rb; ++r) qab += Ra[r] * Rb[r];
                    b.Q[(size_t)pe.a * k + pe.b] = qab;
                    for (int j = pe.start; j < pe.start + pe.len; ++j) dl[b.kids[j]] += b.v[j] * qab;
                }
            }
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n_keys; ++i) {
            double s = bias[i];
            for (int t = 0; t < nt; ++t) s += d_loc[t][i];
            d[i] = s;
        }
        double c0 = d[0], c1 = 0.5 * d[1], e2 = eps_h * eps_h, sh = 0.0;
        #pragma omp parallel for reduction(+:sh) if(n_keys > 20000)
        for (int i = 2; i < n_keys; ++i) {
            double sa = std::sqrt(d[i] * d[i] + e2);
            sh += sa; gd[i] = d[i] / sa;
        }
        double loss = c0 + 0.875 * c1 + sh + (c1 < 0.0 ? pen_c1 * c1 * c1 : 0.0);
        gd[0] = 1.0;
        gd[1] = 0.5 * (0.875 + (c1 < 0.0 ? 2.0 * pen_c1 * c1 : 0.0));
        for (auto& b : *blocks) {
            int k = b.k, rb = b.rb, np = (int)b.pairs.size();
            std::fill(b.G.begin(), b.G.end(), 0.0);
            #pragma omp parallel for schedule(static)
            for (int pi = 0; pi < np; ++pi) {
                const auto& pe = b.pairs[pi];
                double g_ab = 0.0;
                for (int j = pe.start; j < pe.start + pe.len; ++j) g_ab += b.v[j] * gd[b.kids[j]];
                if (pe.a == pe.b) b.G[(size_t)pe.a * k + pe.a] = 2.0 * g_ab;
                else { b.G[(size_t)pe.a * k + pe.b] = g_ab; b.G[(size_t)pe.b * k + pe.a] = g_ab; }
            }
            const double* R = z.data() + b.z_off;
            double* gR = grad.data() + b.z_off;
            #pragma omp parallel for schedule(static)
            for (int a = 0; a < k; ++a) {
                double* ga = gR + (size_t)a * rb;
                for (int r = 0; r < rb; ++r) ga[r] = 0.0;
                const double* Ga = b.G.data() + (size_t)a * k;
                for (int bb = 0; bb < k; ++bb) {
                    double gab = Ga[bb]; if (gab == 0.0) continue;
                    const double* Rb = R + (size_t)bb * rb;
                    for (int r = 0; r < rb; ++r) ga[r] += gab * Rb[r];
                }
            }
        }
        return loss;
    }
};

static int lbfgs(CtxII& ctx, std::vector<double>& x, int maxiter, int m) {
    size_t n = x.size();
    std::vector<double> g(n), gn(n), xn(n), dir(n), q(n);
    std::vector<std::vector<double>> S, Y; std::vector<double> Rh;
    double f = ctx.fg(x, g);
    int it = 0;
    for (; it < maxiter; ++it) {
        double g2 = vdot(g, g); if (std::sqrt(g2) < 1e-10) break;
        q = g; int cm = (int)S.size(); std::vector<double> al(cm);
        for (int i = cm - 1; i >= 0; --i) {
            al[i] = Rh[i] * vdot(S[i], q);
            double ai = al[i];
            #pragma omp parallel for if(n > 20000)
            for (size_t j = 0; j < n; ++j) q[j] -= ai * Y[i][j];
        }
        double gam = (cm > 0 && vdot(Y.back(), Y.back()) > 1e-30) ? (vdot(S.back(), Y.back()) / vdot(Y.back(), Y.back())) : 1.0;
        if (gam <= 0.0) gam = 1.0;
        #pragma omp parallel for if(n > 20000)
        for (size_t j = 0; j < n; ++j) dir[j] = gam * q[j];
        for (int i = 0; i < cm; ++i) {
            double bt = Rh[i] * vdot(Y[i], dir), df = al[i] - bt;
            #pragma omp parallel for if(n > 20000)
            for (size_t j = 0; j < n; ++j) dir[j] += df * S[i][j];
        }
        #pragma omp parallel for if(n > 20000)
        for (size_t j = 0; j < n; ++j) dir[j] = -dir[j];
        double dp = vdot(g, dir);
        if (dp >= 0.0) { S.clear(); Y.clear(); Rh.clear(); for (size_t j = 0; j < n; ++j) dir[j] = -g[j]; dp = -g2; }
        double step = (cm == 0) ? std::min(1.0, 1.0 / std::max(1.0, std::sqrt(g2))) : 1.0;
        double fn = f; bool ok = false;
        for (int ls = 0; ls < 40; ++ls) {
            #pragma omp parallel for if(n > 20000)
            for (size_t j = 0; j < n; ++j) xn[j] = x[j] + step * dir[j];
            fn = ctx.fg(xn, gn);
            if (std::isfinite(fn) && fn <= f + 1e-4 * step * dp) { ok = true; break; }
            step *= 0.5;
        }
        if (!ok) break;
        std::vector<double> sk(n), yk(n);
        #pragma omp parallel for if(n > 20000)
        for (size_t j = 0; j < n; ++j) { sk[j] = xn[j] - x[j]; yk[j] = gn[j] - g[j]; }
        double sy = vdot(sk, yk);
        if (sy > 1e-20 * std::sqrt(vdot(sk, sk) * vdot(yk, yk))) {
            if ((int)S.size() == m) { S.erase(S.begin()); Y.erase(Y.begin()); Rh.erase(Rh.begin()); }
            S.push_back(std::move(sk)); Y.push_back(std::move(yk)); Rh.push_back(1.0 / sy);
        }
        x.swap(xn); g.swap(gn);
        if (f - fn >= 0.0 && f - fn < 1e-13 * std::max(1.0, std::abs(f))) break;
        f = fn;
    }
    return it;
}

int main(int argc, char** argv) {
    if (argc < 4) { std::fprintf(stderr, "Usage: %s <file.bin> <av_vec.bin> <out_rn1.json> [--rank 300] [--iters 800] [--scale 10000000]\n", argv[0]); return 1; }
    int max_rank = 300, iters = 800; int64_t scale = 10000000LL;
    for (int i = 4; i + 1 < argc; i += 2) {
        std::string a = argv[i], v = argv[i + 1];
        if (a == "--rank") max_rank = std::stoi(v);
        else if (a == "--iters") iters = std::stoi(v);
        else if (a == "--scale") scale = std::stoll(v);
    }
    int32_t n_keys = 0; std::vector<NBlock> blocks;
    if (!load_n_blocks(argv[1], n_keys, blocks)) return 1;
    std::vector<double> bias(n_keys, 0.0);
    {
        std::ifstream fb(argv[2], std::ios::binary);
        if (!fb) { std::fprintf(stderr, "Cannot open %s\n", argv[2]); return 1; }
        fb.read((char*)bias.data(), (size_t)n_keys * sizeof(double));
    }
    size_t tp = 0;
    for (auto& b : blocks) { b.rb = std::min(max_rank, b.k); b.z_off = tp; tp += (size_t)b.k * b.rb; }
    std::vector<double> z(tp);
    uint64_t rng = 7777777ULL;
    for (const auto& b : blocks) {
        double sc = 0.03 / std::sqrt((double)b.k);
        for (size_t i = 0; i < (size_t)b.k * b.rb; ++i) z[b.z_off + i] = sc * rn(rng);
    }
    CtxII ctx; ctx.n_keys = n_keys; ctx.blocks = &blocks; ctx.bias = std::move(bias);
    ctx.d.assign(n_keys, 0.0); ctx.gd.assign(n_keys, 0.0);
#ifdef _OPENMP
    ctx.nt = omp_get_max_threads();
#endif
    ctx.d_loc.assign(ctx.nt, std::vector<double>(n_keys, 0.0));
    const double eps_s[4] = {1e-2, 1e-4, 1e-6, 1e-7};
    const double pen_s[4] = {200.0, 500.0, 1500.0, 3000.0};
    const int mit_s[4] = {iters / 3, iters / 3, iters, iters};
    double wub = 1e9;
    for (int s = 0; s < 4; ++s) {
        ctx.eps_h = eps_s[s]; ctx.pen_c1 = pen_s[s];
        int nit = lbfgs(ctx, z, mit_s[s], 20);
        double l1 = 0.0; for (int i = 2; i < n_keys; ++i) l1 += std::abs(ctx.d[i]);
        double c0 = ctx.d[0], c1 = 0.5 * ctx.d[1];
        wub = c0 + 0.875 * c1 + l1;
        std::printf("  [II eps=%.0e] c0'=%+.6f c1'=%+.6f rem'=%.3e wub_II=%+.6f nit=%d\n", eps_s[s], c0, c1, l1, wub, nit);
        std::fflush(stdout);
    }
    std::ofstream out(argv[3]);
    out << "{";
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
        const auto& b = blocks[bi]; if (bi) out << ",";
        out << "\"" << b.name << "\":[";
        const double* R = z.data() + b.z_off;
        for (int r = 0; r < b.rb; ++r) {
            if (r) out << ","; out << "[";
            for (int a = 0; a < b.k; ++a) {
                if (a) out << ",";
                out << (int64_t)std::llround(R[(size_t)a * b.rb + r] * (double)scale);
            }
            out << "]";
        }
        out << "]";
    }
    out << "}\n";
    return (wub <= 0.0) ? 0 : 2;
}
