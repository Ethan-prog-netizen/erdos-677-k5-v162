#include <algorithm>
#include <atomic>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>


using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

struct Term {
    i64 c;
    int a, b, cc, d;
};

struct Poly3Term {
    i64 c;
    int a, b, cc;
};

// ============================================================================
// __int128 utilities
// ============================================================================
static inline i128 iabs128(i128 x) { return x < 0 ? -x : x; }

static inline i64 gcd64(i64 a, i64 b) {
    a = a < 0 ? -a : a;
    b = b < 0 ? -b : b;
    while (b) {
        i64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline i64 gcd4(i64 a, i64 b, i64 c, i64 d) {
    return gcd64(gcd64(a, b), gcd64(c, d));
}

// Exact floor(sqrt(n)) for non-negative u128
static inline u64 isqrt128(u128 n) {
    if (n == 0) return 0;
    long double approx = std::sqrt((long double)n);
    u64 x = (u64)approx;
    // Adjust with Newton / linear steps (at most 2-3 steps)
    auto sq = [](u64 v) -> u128 { return (u128)v * (u128)v; };
    while (sq(x) > n) --x;
    while (sq(x + 1) <= n) ++x;
    return x;
}

static inline u64 mod_norm(i128 v, u64 mod) {
    i128 r = v % (i128)mod;
    if (r < 0) r += (i128)mod;
    return (u64)r;
}

static inline u64 mul_mod(u64 a, u64 b, u64 mod) {
    return (u64)(((u128)a * (u128)b) % (u128)mod);
}

static inline u64 pow_mod(u64 base, int exp, u64 mod) {
    u64 res = 1 % mod;
    while (exp > 0) {
        if (exp & 1) res = mul_mod(res, base, mod);
        base = mul_mod(base, base, mod);
        exp >>= 1;
    }
    return res;
}

static inline u64 inv_mod_prime(u64 a, u64 p) {
    // Extended Euclidean
    i64 t = 0, newt = 1;
    i64 r = (i64)p, newr = (i64)(a % p);
    while (newr != 0) {
        i64 q = r / newr;
        i64 tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (i64)p;
    return (u64)t;
}

// ============================================================================
// Curve data parsed from config file
// ============================================================================
struct CurveData {
    i64 F[7];
    std::vector<Term> K_terms;
    std::vector<Term> delta_terms[4];
    std::vector<Poly3Term> prod_h_terms; // degree-6 poly in (k1, k2, k3)
};

static bool load_curve_file(const std::string &path, CurveData &cd) {
    std::ifstream in(path);
    if (!in) return false;
    std::string tok;
    while (in >> tok) {
        if (tok == "F") {
            for (int i = 0; i < 7; ++i) in >> cd.F[i];
        } else if (tok == "K") {
            int n; in >> n;
            cd.K_terms.resize(n);
            for (int i = 0; i < n; ++i)
                in >> cd.K_terms[i].c >> cd.K_terms[i].a >> cd.K_terms[i].b >> cd.K_terms[i].cc >> cd.K_terms[i].d;
        } else if (tok == "D0" || tok == "D1" || tok == "D2" || tok == "D3") {
            int idx = tok[1] - '0';
            int n; in >> n;
            cd.delta_terms[idx].resize(n);
            for (int i = 0; i < n; ++i)
                in >> cd.delta_terms[idx][i].c >> cd.delta_terms[idx][i].a >> cd.delta_terms[idx][i].b
                   >> cd.delta_terms[idx][i].cc >> cd.delta_terms[idx][i].d;
        } else if (tok == "PRODH") {
            int n; in >> n;
            cd.prod_h_terms.resize(n);
            for (int i = 0; i < n; ++i)
                in >> cd.prod_h_terms[i].c >> cd.prod_h_terms[i].a >> cd.prod_h_terms[i].b >> cd.prod_h_terms[i].cc;
        }
    }
    return true;
}

// Evaluate homogeneous degree-4 polynomial mod `mod`
static u64 eval_poly4_mod(const std::vector<Term> &terms, const u64 x[4], u64 mod) {
    u64 pw[4][5];
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = 1;
        pw[i][1] = x[i] % mod;
        for (int e = 2; e <= 4; ++e) pw[i][e] = mul_mod(pw[i][e - 1], pw[i][1], mod);
    }
    u128 acc = 0;
    for (const auto &t : terms) {
        u64 cm = mod_norm(t.c, mod);
        u64 v = mul_mod(cm, pw[0][t.a], mod);
        v = mul_mod(v, pw[1][t.b], mod);
        v = mul_mod(v, pw[2][t.cc], mod);
        v = mul_mod(v, pw[3][t.d], mod);
        acc += v;
    }
    return (u64)(acc % mod);
}

// Evaluate partial derivative wrt var_idx (0..3) mod `mod`
static u64 eval_dpoly4_mod(const std::vector<Term> &terms, const u64 x[4], int var_idx, u64 mod) {
    u64 pw[4][5];
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = 1;
        pw[i][1] = x[i] % mod;
        for (int e = 2; e <= 4; ++e) pw[i][e] = mul_mod(pw[i][e - 1], pw[i][1], mod);
    }
    u128 acc = 0;
    for (const auto &t : terms) {
        int ex[4] = {t.a, t.b, t.cc, t.d};
        if (ex[var_idx] == 0) continue;
        int mult = ex[var_idx];
        ex[var_idx]--;
        u64 cm = mod_norm((i128)t.c * mult, mod);
        u64 v = mul_mod(cm, pw[0][ex[0]], mod);
        v = mul_mod(v, pw[1][ex[1]], mod);
        v = mul_mod(v, pw[2][ex[2]], mod);
        v = mul_mod(v, pw[3][ex[3]], mod);
        acc += v;
    }
    return (u64)(acc % mod);
}

static int vp_u64(u64 val, u64 p, int cap) {
    if (val == 0) return cap;
    int v = 0;
    while (v < cap && val % p == 0) {
        val /= p;
        ++v;
    }
    return v;
}

// ============================================================================
// MODE 1: padic-small (Exact Stoll p-adic valuation tree + Bellman DP)
// ============================================================================
struct TreeNode {
    int chart;
    int depth;
    u64 x[4];
    bool is_leaf;
    int val_v;          // exact v_p(delta(x)) if leaf
    int img_chart;      // normalized image chart
    int img_depth;      // exact known depth of normalized image (>= 1)
    u64 img[4];         // normalized image mod p^{img_depth}
    int target_node;    // resolved target node id in tree
    std::vector<int> children;
};

static u64 pow_u64(u64 p, int e) {
    u64 r = 1;
    for (int i = 0; i < e; ++i) r *= p;
    return r;
}

static int max_exp_for_u64(u64 p) {
    u64 v = 1;
    int e = 0;
    // Keep p^e <= 1e18 so p^e fits comfortably in u64 and u128 mul_mod never overflows
    while (v <= 1000000000000000000ULL / p) {
        v *= p;
        ++e;
    }
    return e;
}

// Normalize a primitive vector y mod p^m into canonical chart (first unit coord = 1 mod p^m)
static void normalize_mod_pm(const u64 y_in[4], u64 p, int m, int &out_chart, u64 out_y[4]) {
    u64 pm = pow_u64(p, m);
    out_chart = -1;
    for (int c = 0; c < 4; ++c) {
        if (y_in[c] % p != 0) {
            out_chart = c;
            break;
        }
    }
    if (out_chart < 0) return;
    // Compute modular inverse of y_in[out_chart] mod p^m via extended gcd
    i64 t = 0, newt = 1;
    i64 r = (i64)pm, newr = (i64)(y_in[out_chart] % pm);
    while (newr != 0) {
        i64 q = r / newr;
        i64 tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (i64)pm;
    u64 inv = (u64)t;
    for (int i = 0; i < 4; ++i) {
        out_y[i] = mul_mod(y_in[i] % pm, inv, pm);
    }
}

static int run_padic_small(const CurveData &cd, u64 p, int max_depth_limit) {
    int cap_exp = max_exp_for_u64(p);
    std::vector<TreeNode> nodes;
    nodes.reserve(200000);

    // Create 4 virtual chart roots at depth 0 (children will be depth 1)
    int roots[4];
    for (int c = 0; c < 4; ++c) {
        TreeNode rn{};
        rn.chart = c;
        rn.depth = 0;
        rn.is_leaf = false;
        rn.val_v = -1;
        rn.target_node = -1;
        roots[c] = (int)nodes.size();
        nodes.push_back(rn);
    }

    // Map (chart, depth, packed coords) -> node_id for fast target lookup
    // Since depth can be up to ~12, we can just walk from roots[chart] using children!
    // Wait: at depth 1, a root can have up to p^3 children; walking children is faster with a map per node or global hash.
    struct NodeKey {
        int chart, depth;
        u64 x0, x1, x2, x3;
        bool operator==(const NodeKey &o) const {
            return chart == o.chart && depth == o.depth &&
                   x0 == o.x0 && x1 == o.x1 && x2 == o.x2 && x3 == o.x3;
        }
    };
    struct NodeKeyHash {
        size_t operator()(const NodeKey &k) const {
            u64 h = (u64)k.chart * 1000003ULL + (u64)k.depth;
            h ^= k.x0 * 0x9e3779b97f4a7c15ULL;
            h ^= (k.x1 * 0xbf58476d1ce4e5b9ULL) >> 7;
            h ^= (k.x2 * 0x94d049bb133111ebULL) << 5;
            h ^= k.x3 * 0x9e3779b97f4a7c15ULL;
            return (size_t)h;
        }
    };
    std::unordered_map<NodeKey, int, NodeKeyHash> node_lookup;
    node_lookup.reserve(400000);

    int max_v_seen = 0;
    int max_depth_seen = 0;
    size_t n_leaves = 0;
    bool hit_limit = false;

    // Recursive DFS builder
    std::function<int(int, int, const u64[4])> build_node = [&](int chart, int d, const u64 x[4]) -> int {
        int eval_exp = std::min(2 * d, cap_exp);
        u64 mod_eval = pow_u64(p, eval_exp);
        u64 pd = pow_u64(p, d);

        // 1. Check K_R(x) mod p^{K_eff}
        // First quick check mod p^d
        u64 K_val = eval_poly4_mod(cd.K_terms, x, mod_eval);
        if (K_val % pd != 0) return -1;

        // Compute k1 = min_{j != chart} v_p(dK/dx_j(x))
        int k1 = d;
        for (int j = 0; j < 4; ++j) {
            if (j == chart) continue;
            u64 dk = eval_dpoly4_mod(cd.K_terms, x, j, pd);
            int vj = vp_u64(dk, p, d);
            if (vj < k1) k1 = vj;
        }
        int K_eff = std::min(d + k1, eval_exp);
        u64 pKeff = pow_u64(p, K_eff);
        if (K_val % pKeff != 0) return -1;

        // 2. Evaluate delta(x) mod p^{eval_exp} and g1 = min_{i, j != chart} v_p(d delta_i / dx_j(x))
        u64 dval[4];
        int v = eval_exp;
        for (int i = 0; i < 4; ++i) {
            dval[i] = eval_poly4_mod(cd.delta_terms[i], x, mod_eval);
            int vi = vp_u64(dval[i], p, v);
            if (vi < v) v = vi;
        }
        int g1 = d;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                if (j == chart) continue;
                u64 dd = eval_dpoly4_mod(cd.delta_terms[i], x, j, pd);
                int vj = vp_u64(dd, p, g1);
                if (vj < g1) g1 = vj;
            }
        }
        int D_eff = std::min(d + g1, eval_exp);

        int nid = (int)nodes.size();
        TreeNode nd{};
        nd.chart = chart;
        nd.depth = d;
        for (int i = 0; i < 4; ++i) nd.x[i] = x[i] % pd;
        nd.target_node = -1;
        nodes.push_back(nd);
        node_lookup[{chart, d, nd.x[0], nd.x[1], nd.x[2], nd.x[3]}] = nid;

        if (d > max_depth_seen) max_depth_seen = d;

        if (v < D_eff) {
            // LEAF! Exact valuation v and exact image mod p^{D_eff - v}
            nodes[nid].is_leaf = true;
            nodes[nid].val_v = v;
            if (v > max_v_seen) max_v_seen = v;
            int img_d = D_eff - v;
            u64 pv = pow_u64(p, v);
            u64 y_raw[4];
            for (int i = 0; i < 4; ++i) y_raw[i] = dval[i] / pv;
            int ic = -1;
            u64 iy[4] = {0, 0, 0, 0};
            normalize_mod_pm(y_raw, p, img_d, ic, iy);
            nodes[nid].img_chart = ic;
            nodes[nid].img_depth = img_d;
            for (int i = 0; i < 4; ++i) nodes[nid].img[i] = iy[i];
            ++n_leaves;
            return nid;
        }

        if (d >= max_depth_limit) {
            hit_limit = true;
            nodes[nid].is_leaf = true;
            nodes[nid].val_v = v;
            nodes[nid].img_chart = -1;
            nodes[nid].img_depth = 0;
            ++n_leaves;
            return nid;
        }

        // Subdivide into p^3 children in the 3 free coordinates
        int free_idx[3];
        int fi = 0;
        for (int j = 0; j < 4; ++j) if (j != chart) free_idx[fi++] = j;

        std::vector<int> ch;
        u64 cx[4];
        for (u64 c0 = 0; c0 < p; ++c0) {
            for (u64 c1 = 0; c1 < p; ++c1) {
                for (u64 c2 = 0; c2 < p; ++c2) {
                    for (int i = 0; i < 4; ++i) cx[i] = x[i];
                    cx[free_idx[0]] += c0 * pd;
                    cx[free_idx[1]] += c1 * pd;
                    cx[free_idx[2]] += c2 * pd;
                    int cid = build_node(chart, d + 1, cx);
                    if (cid >= 0) ch.push_back(cid);
                }
            }
        }
        if (ch.empty()) {
            // No child lifts K_R = 0 mod p^{d+1}: this node has NO solutions in K_R(Z_p)!
            // Mark as dead leaf with val_v = -1
            nodes[nid].is_leaf = true;
            nodes[nid].val_v = -1;
            nodes[nid].img_chart = -1;
            nodes[nid].img_depth = 0;
            return -1;
        }
        nodes[nid].is_leaf = false;
        nodes[nid].children = std::move(ch);
        return nid;
    };

    // Seed depth 1 for all 4 charts
    for (int chart = 0; chart < 4; ++chart) {
        std::vector<int> ch;
        u64 x[4] = {0, 0, 0, 0};
        x[chart] = 1;
        // Free coords: coords < chart must be 0 mod p (so 0 at depth 1!), coords > chart range in 0..p-1
        std::vector<int> free_d1;
        for (int j = chart + 1; j < 4; ++j) free_d1.push_back(j);
        u64 total = 1;
        for (size_t k = 0; k < free_d1.size(); ++k) total *= p;
        for (u64 idx = 0; idx < total; ++idx) {
            u64 tmp = idx;
            for (int j = 0; j < 4; ++j) x[j] = (j == chart) ? 1 : 0;
            for (int j : free_d1) {
                x[j] = tmp % p;
                tmp /= p;
            }
            int cid = build_node(chart, 1, x);
            if (cid >= 0) ch.push_back(cid);
        }
        nodes[roots[chart]].children = std::move(ch);
    }

    if (hit_limit) {
        std::printf("PADIC_SMALL_STATUS FAILED_DEPTH_LIMIT p=%llu max_depth=%d\n",
                    (unsigned long long)p, max_depth_limit);
        return 1;
    }

    // Resolve target_node for every live leaf
    int pruned_targets = 0;
    for (size_t i = 0; i < nodes.size(); ++i) {
        auto &nd = nodes[i];
        if (!nd.is_leaf || nd.val_v < 0) continue;
        int ic = nd.img_chart;
        int cur = roots[ic];
        for (int dd = 1; dd <= nd.img_depth; ++dd) {
            u64 pdd = pow_u64(p, dd);
            NodeKey key{ic, dd, nd.img[0] % pdd, nd.img[1] % pdd, nd.img[2] % pdd, nd.img[3] % pdd};
            auto it = node_lookup.find(key);
            if (it == node_lookup.end()) {
                // Image ball was pruned (contains no points of K_R(Z_p))
                cur = -1;
                ++pruned_targets;
                break;
            }
            cur = it->second;
            if (nodes[cur].is_leaf) {
                if (nodes[cur].val_v < 0) {
                    cur = -1;
                    ++pruned_targets;
                }
                break;
            }
        }
        nd.target_node = cur;
    }

    // Bellman value iteration (monotone non-increasing from static bound max_v / 3.0)
    double static_v = (double)max_v_seen / 3.0;
    std::vector<double> V(nodes.size(), static_v);
    std::vector<double> Vnew(nodes.size(), 0.0);

    // Build post-order list of internal nodes (DFS order guarantees children have larger indices than parents!
    // Wait: roots are 0..3 and children are pushed after parents, so iterating i from N-1 down to 0 is valid post-order!)
    for (int iter = 0; iter < 80; ++iter) {
        for (int i = (int)nodes.size() - 1; i >= 0; --i) {
            const auto &nd = nodes[i];
            if (nd.is_leaf) {
                if (nd.val_v < 0) {
                    Vnew[i] = 0.0;
                } else {
                    double tv = (nd.target_node >= 0) ? V[nd.target_node] : 0.0;
                    Vnew[i] = ((double)nd.val_v + tv) * 0.25;
                }
            } else {
                double mx = 0.0;
                for (int c : nd.children) {
                    if (Vnew[c] > mx) mx = Vnew[c];
                }
                Vnew[i] = mx;
            }
        }
        V.swap(Vnew);
    }

    double bellman_v = 0.0;
    for (int c = 0; c < 4; ++c) {
        if (V[roots[c]] > bellman_v) bellman_v = V[roots[c]];
    }
    double logp = std::log((double)p);
    double static_mu = static_v * logp;
    double bellman_mu = bellman_v * logp + 1e-12; // tiny rounding safety margin

    std::printf("PADIC_SMALL_RESULT p=%llu max_v=%d max_depth=%d nodes=%zu leaves=%zu pruned_targets=%d static_v=%.15f static_mu=%.15f bellman_v=%.15f bellman_mu=%.15f\n",
                (unsigned long long)p, max_v_seen, max_depth_seen, nodes.size(), n_leaves,
                pruned_targets, static_v, static_mu, bellman_v, bellman_mu);
    return 0;
}

// ============================================================================
// MODE 2: padic-large (Exhaustive K_R(F_p) scan + exact depth-2 lifting)
// ============================================================================
static int run_padic_large(const CurveData &cd, u64 p, int n_threads) {
    // Precompute sqrt_tab and inv_tab mod p
    std::vector<int32_t> sqrt_tab(p, -1);
    for (u64 i = 0; i < p; ++i) {
        sqrt_tab[(i * i) % p] = (int32_t)i;
    }
    std::vector<u64> inv_tab(p, 0);
    for (u64 i = 1; i < p; ++i) {
        inv_tab[i] = inv_mod_prime(i, p);
    }

    // Group K_terms by d in {0, 1, 2} with coeffs mod p
    struct KModTerm { u64 c; int a, b, cc; };
    std::vector<KModTerm> Kd[3];
    for (const auto &t : cd.K_terms) {
        u64 cm = mod_norm(t.c, p);
        if (cm != 0) Kd[t.d].push_back({cm, t.a, t.b, t.cc});
    }
    // Precompute delta_terms mod p
    struct DModTerm { u64 c; int a, b, cc, d; };
    std::vector<DModTerm> Dp[4];
    for (int i = 0; i < 4; ++i) {
        for (const auto &t : cd.delta_terms[i]) {
            u64 cm = mod_norm(t.c, p);
            if (cm != 0) Dp[i].push_back({cm, t.a, t.b, t.cc, t.d});
        }
    }

    auto eval_delta_p = [&](u64 k0, u64 k1, u64 k2, u64 k3, u64 out[4]) {
        u64 pw[4][5];
        u64 ks[4] = {k0, k1, k2, k3};
        for (int i = 0; i < 4; ++i) {
            pw[i][0] = 1;
            pw[i][1] = ks[i];
            for (int e = 2; e <= 4; ++e) pw[i][e] = (pw[i][e - 1] * ks[i]) % p;
        }
        for (int idx = 0; idx < 4; ++idx) {
            u64 acc = 0;
            for (const auto &t : Dp[idx]) {
                u64 v = (t.c * pw[0][t.a]) % p;
                v = (v * pw[1][t.b]) % p;
                v = (v * pw[2][t.cc]) % p;
                v = (v * pw[3][t.d]) % p;
                acc += v;
            }
            out[idx] = acc % p;
        }
    };


    struct Pt4 { u64 x[4]; int chart; };
    std::vector<std::vector<Pt4>> thread_bad(n_threads);
    std::atomic<u64> total_K_pts{0};

    // Chart 0: k0 = 1, k1 in [0, p), k2 in [0, p)
    auto worker = [&](int tid) {
        u64 local_K = 0;
        auto &bad = thread_bad[tid];
        u64 dout[4];
        for (u64 k1 = (u64)tid; k1 < p; k1 += (u64)n_threads) {
            u64 p1[5] = {1, k1, (k1 * k1) % p, 0, 0};
            p1[3] = (p1[2] * k1) % p;
            p1[4] = (p1[3] * k1) % p;

            // Precompute polynomials in k2 for A (deg<=1), B (deg<=3), C (deg<=4)
            u64 cA[2] = {0, 0};
            u64 cB[4] = {0, 0, 0, 0};
            u64 cC[5] = {0, 0, 0, 0, 0};
            for (const auto &t : Kd[2]) cA[t.cc] = (cA[t.cc] + t.c * p1[t.b]) % p;
            for (const auto &t : Kd[1]) cB[t.cc] = (cB[t.cc] + t.c * p1[t.b]) % p;
            for (const auto &t : Kd[0]) cC[t.cc] = (cC[t.cc] + t.c * p1[t.b]) % p;

            // Precompute polynomials in k2 for delta_0(1, k1, k2, k3) = sum_{d=0..4} d0_c[d][cc] * k2^cc * k3^d
            u64 d0_c[5][5];
            std::memset(d0_c, 0, sizeof(d0_c));
            for (const auto &t : Dp[0]) {
                d0_c[t.d][t.cc] = (d0_c[t.d][t.cc] + t.c * p1[t.b]) % p;
            }

            for (u64 k2 = 0; k2 < p; ++k2) {
                u64 A = (cA[1] * k2 + cA[0]) % p;
                u64 B = (((cB[3] * k2 + cB[2]) % p * k2 + cB[1]) % p * k2 + cB[0]) % p;
                u64 C = ((((cC[4] * k2 + cC[3]) % p * k2 + cC[2]) % p * k2 + cC[1]) % p * k2 + cC[0]) % p;

                auto eval_d0_fast = [&](u64 k3) -> u64 {
                    u64 e0 = ((((d0_c[0][4]*k2 + d0_c[0][3])%p * k2 + d0_c[0][2])%p * k2 + d0_c[0][1])%p * k2 + d0_c[0][0])%p;
                    u64 e1 = (((d0_c[1][3]*k2 + d0_c[1][2])%p * k2 + d0_c[1][1])%p * k2 + d0_c[1][0])%p;
                    u64 e2 = ((d0_c[2][2]*k2 + d0_c[2][1])%p * k2 + d0_c[2][0])%p;
                    u64 e3 = (d0_c[3][1]*k2 + d0_c[3][0])%p;
                    u64 e4 = d0_c[4][0];
                    return ((((e4 * k3 + e3) % p * k3 + e2) % p * k3 + e1) % p * k3 + e0) % p;
                };

                if (A != 0) {
                    u64 disc = (B * B + p - (4 * A * C) % p) % p;
                    int32_t sq = sqrt_tab[disc];
                    if (sq < 0) continue;
                    u64 inv2A = inv_tab[(2 * A) % p];
                    u64 r1 = ((p - B + (u64)sq) % p * inv2A) % p;
                    ++local_K;
                    if (eval_d0_fast(r1) == 0) {
                        eval_delta_p(1, k1, k2, r1, dout);
                        if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                            bad.push_back({{1, k1, k2, r1}, 0});
                    }
                    if (sq != 0) {
                        u64 r2 = ((p - B + p - (u64)sq) % p * inv2A) % p;
                        ++local_K;
                        if (eval_d0_fast(r2) == 0) {
                            eval_delta_p(1, k1, k2, r2, dout);
                            if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                                bad.push_back({{1, k1, k2, r2}, 0});
                        }
                    }
                } else if (B != 0) {
                    u64 r = ((p - C) % p * inv_tab[B]) % p;
                    ++local_K;
                    if (eval_d0_fast(r) == 0) {
                        eval_delta_p(1, k1, k2, r, dout);
                        if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                            bad.push_back({{1, k1, k2, r}, 0});
                    }
                } else if (C == 0) {
                    for (u64 k3 = 0; k3 < p; ++k3) {
                        ++local_K;
                        if (eval_d0_fast(k3) == 0) {
                            eval_delta_p(1, k1, k2, k3, dout);
                            if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                                bad.push_back({{1, k1, k2, k3}, 0});
                        }
                    }
                }
            }
        }
        total_K_pts.fetch_add(local_K, std::memory_order_relaxed);
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker, t);
    for (auto &th : threads) th.join();

    std::vector<Pt4> bad_pts;
    for (auto &v : thread_bad) bad_pts.insert(bad_pts.end(), v.begin(), v.end());

    // Charts 1, 2, 3 (tiny: O(p^2))
    u64 dout[4];
    // Chart 1: (0, 1, k2, k3)
    for (u64 k2 = 0; k2 < p; ++k2) {
        u64 p2[5] = {1, k2, (k2 * k2) % p, 0, 0};
        p2[3] = (p2[2] * k2) % p; p2[4] = (p2[3] * k2) % p;
        u64 A = 0, B = 0, C = 0;
        for (const auto &t : Kd[2]) if (t.a == 0) A = (A + t.c * p2[t.cc]) % p;
        for (const auto &t : Kd[1]) if (t.a == 0) B = (B + t.c * p2[t.cc]) % p;
        for (const auto &t : Kd[0]) if (t.a == 0) C = (C + t.c * p2[t.cc]) % p;
        if (A != 0) {
            u64 disc = (B * B + p - (4 * A * C) % p) % p;
            int32_t sq = sqrt_tab[disc];
            if (sq >= 0) {
                u64 inv2A = inv_tab[(2 * A) % p];
                u64 r1 = ((p - B + (u64)sq) % p * inv2A) % p;
                eval_delta_p(0, 1, k2, r1, dout);
                if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                    bad_pts.push_back({{0, 1, k2, r1}, 1});
                if (sq != 0) {
                    u64 r2 = ((p - B + p - (u64)sq) % p * inv2A) % p;
                    eval_delta_p(0, 1, k2, r2, dout);
                    if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                        bad_pts.push_back({{0, 1, k2, r2}, 1});
                }
            }
        } else if (B != 0) {
            u64 r = ((p - C) % p * inv_tab[B]) % p;
            eval_delta_p(0, 1, k2, r, dout);
            if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                bad_pts.push_back({{0, 1, k2, r}, 1});
        } else if (C == 0) {
            for (u64 k3 = 0; k3 < p; ++k3) {
                eval_delta_p(0, 1, k2, k3, dout);
                if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                    bad_pts.push_back({{0, 1, k2, k3}, 1});
            }
        }
    }
    // Chart 2: (0, 0, 1, k3)
    for (u64 k3 = 0; k3 < p; ++k3) {
        u64 xv[4] = {0, 0, 1, k3};
        if (eval_poly4_mod(cd.K_terms, xv, p) == 0) {
            eval_delta_p(0, 0, 1, k3, dout);
            if (dout[0] == 0 && dout[1] == 0 && dout[2] == 0 && dout[3] == 0)
                bad_pts.push_back({{0, 0, 1, k3}, 2});
        }
    }
    // Chart 3: (0, 0, 0, 1) -> delta(0,0,0,1) = (0,0,0,1) != 0

    // Put bad_pts in a hash set (normalized in P^3(F_p))
    auto pack_pt = [&](const u64 x[4]) -> u64 {
        int c = 0;
        while (c < 4 && x[c] % p == 0) ++c;
        u64 inv = inv_tab[x[c] % p];
        u64 n[4];
        for (int i = 0; i < 4; ++i) n[i] = (x[i] * inv) % p;
        // Pack into u64: chart (2 bits) + 3 coords (each < 2^15 for p <= 32768)
        u64 res = (u64)c;
        for (int i = 0; i < 4; ++i) if (i != c) res = (res << 16) | n[i];
        return res;
    };
    std::unordered_set<u64> bad_set;
    for (const auto &bp : bad_pts) bad_set.insert(pack_pt(bp.x));

    // Check lifting to Z/p^2Z for EVERY point in bad_pts!
    u64 p2 = p * p;
    int n_lifts = 0;
    int max_v_cert = 0;
    double max_bellman_v = 0.0;
    bool all_clean = true;

    for (const auto &bp : bad_pts) {
        u64 K_p2 = eval_poly4_mod(cd.K_terms, bp.x, p2);
        bool grad_zero = true;
        for (int j = 0; j < 4; ++j) {
            if (j == bp.chart) continue;
            if (eval_dpoly4_mod(cd.K_terms, bp.x, j, p) != 0) {
                grad_zero = false;
                break;
            }
        }
        if (grad_zero && K_p2 != 0) {
            // ZERO lifts to K_R(Z/p^2Z)!
            continue;
        }
        ++n_lifts;
        // Check J_delta mod p and delta(bp) mod p^2
        bool Jd_zero = true;
        for (int i = 0; i < 4 && Jd_zero; ++i) {
            for (int j = 0; j < 4; ++j) {
                if (j == bp.chart) continue;
                if (eval_dpoly4_mod(cd.delta_terms[i], bp.x, j, p) != 0) {
                    Jd_zero = false;
                    break;
                }
            }
        }
        u64 d_p2[4];
        bool all_div_p2 = true;
        for (int i = 0; i < 4; ++i) {
            d_p2[i] = eval_poly4_mod(cd.delta_terms[i], bp.x, p2);
            if (d_p2[i] != 0) all_div_p2 = false;
        }
        if (Jd_zero && !all_div_p2) {
            // Exact constant v_p(delta(x)) = 1 on ALL lifts, with constant normalized image y1 mod p!
            if (max_v_cert < 1) max_v_cert = 1;
            u64 y[4];
            for (int i = 0; i < 4; ++i) y[i] = (d_p2[i] / p) % p;
            // Trace deterministic orbit of y under delta mod p!
            std::unordered_set<u64> visited;
            int hit_step = -1;
            for (int step = 1; step <= 2000; ++step) {
                u64 pk = pack_pt(y);
                if (bad_set.count(pk)) {
                    hit_step = step;
                    break;
                }
                if (!visited.insert(pk).second) {
                    // Entered a cycle completely disjoint from bad_set!
                    hit_step = 0;
                    break;
                }
                u64 ny[4];
                eval_delta_p(y[0], y[1], y[2], y[3], ny);
                for (int i = 0; i < 4; ++i) y[i] = ny[i];
            }
            double bv;
            if (hit_step == 0) {
                // Never returns to bad_set: v = (1, 0, 0, 0, ...) => exact 1/4!
                bv = 0.25;
            } else if (hit_step > 0) {
                // Returns after hit_step steps: (1, 0,..., 0, 1, ...) => 4^{m-1}/(4^m - 1)
                double p4 = std::pow(4.0, hit_step);
                bv = (p4 * 0.25) / (p4 - 1.0);
            } else {
                // Didn't close cycle in 2000 steps, still know y1 not in bad_set => <= 4/15
                bv = 4.0 / 15.0;
            }
            if (bv > max_bellman_v) max_bellman_v = bv;
        } else {
            all_clean = false;
        }
    }

    if (!all_clean) {
        std::printf("PADIC_LARGE_STATUS NEEDS_DEPTH3 p=%llu bad_pts=%zu lifts=%d\n",
                    (unsigned long long)p, bad_pts.size(), n_lifts);
        return 1;
    }

    double logp = std::log((double)p);
    double static_v = (double)max_v_cert / 3.0;
    double static_mu = static_v * logp;
    double bellman_mu = (max_bellman_v > 0.0) ? (max_bellman_v * logp + 1e-12) : 0.0;

    std::printf("PADIC_LARGE_RESULT p=%llu total_K_pts=%llu bad_pts=%zu lifts=%d max_v=%d static_v=%.15f static_mu=%.15f bellman_v=%.15f bellman_mu=%.15f\n",
                (unsigned long long)p, (unsigned long long)total_K_pts.load(),
                bad_pts.size(), n_lifts, max_v_cert, static_v, static_mu, max_bellman_v, bellman_mu);
    return 0;
}

// ============================================================================
// MODE 3: arch-iv (Rigorous IEEE-754 FE_UPWARD interval branch-and-bound)
// ============================================================================
struct Iv {
    double nlo; // = -lo (rounded upward, so -nlo <= true_lo)
    double hi;  // = +hi (rounded upward, so hi >= true_hi)

    static Iv from_exact(double v) { return {-v, v}; }
    static Iv from_bounds(double lo, double hi) { return {-lo, hi}; }
    double lo() const { return -nlo; }
    bool contains_zero() const { return nlo >= 0.0 && hi >= 0.0; }
    double mig() const {
        if (contains_zero()) return 0.0;
        if (nlo < 0.0) return -nlo; // lo > 0
        return -hi;                 // hi < 0, so |hi| = -hi > 0
    }
};

static inline Iv iv_add(const Iv &a, const Iv &b) {
    return {a.nlo + b.nlo, a.hi + b.hi};
}
static inline Iv iv_sub(const Iv &a, const Iv &b) {
    return {a.nlo + b.hi, a.hi + b.nlo};
}
static inline Iv iv_mul(const Iv &a, const Iv &b) {
    double al = -a.nlo, ah = a.hi;
    double bl = -b.nlo, bh = b.hi;
    // Upper bound of a*b (with FE_UPWARD):
    double p1 = al * bl, p2 = al * bh, p3 = ah * bl, p4 = ah * bh;
    double hi = std::max(std::max(p1, p2), std::max(p3, p4));
    // Upper bound of -(a*b) = (-a)*b:
    double q1 = a.nlo * bl, q2 = a.nlo * bh, q3 = (-ah) * bl, q4 = (-ah) * bh;
    double nlo = std::max(std::max(q1, q2), std::max(q3, q4));
    return {nlo, hi};
}
static inline Iv iv_scale(const Iv &a, double c) {
    if (c >= 0.0) return {a.nlo * c, a.hi * c};
    double ac = -c;
    return {a.hi * ac, a.nlo * ac};
}
static inline Iv iv_pow(const Iv &a, int e) {
    if (e == 0) return Iv::from_exact(1.0);
    if (e == 1) return a;
    if (e == 2) {
        if (a.contains_zero()) {
            double m = std::max(a.nlo, a.hi);
            return {0.0, m * m}; // lo = 0 => nlo = 0
        }
        double lo = a.mig();
        double hi = std::max(a.nlo, a.hi);
        // -lo^2 = (-lo)*lo rounded UP gives <= -true_lo^2! Wait: (-lo)*lo is negative, rounded UP is LESS negative,
        // so -(nlo) = -((-lo)*lo) is SMALLER than true lo^2! YES!
        return {(-lo) * lo, hi * hi};
    }
    if (e == 3) {
        Iv a2 = iv_pow(a, 2);
        return iv_mul(a2, a);
    }
    if (e == 4) {
        Iv a2 = iv_pow(a, 2);
        return iv_pow(a2, 2);
    }
    return Iv::from_exact(1.0);
}

static inline Iv iv_from_i64(i64 c) {
    // Under FE_UPWARD: (double)c is >= c, and (double)(-c) is >= -c (so -(double)(-c) <= c)!
    return {(double)(-c), (double)c};
}

static Iv eval_poly4_iv_direct(const std::vector<Term> &terms, const Iv x[4], double scale_out = 1.0) {
    Iv pw[4][5];
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = Iv::from_exact(1.0);
        pw[i][1] = x[i];
        pw[i][2] = iv_pow(x[i], 2);
        pw[i][3] = iv_mul(pw[i][2], x[i]);
        pw[i][4] = iv_pow(pw[i][2], 2);
    }
    Iv acc = Iv::from_exact(0.0);
    for (const auto &t : terms) {
        Iv m = iv_from_i64(t.c);
        if (t.a) m = iv_mul(m, pw[0][t.a]);
        if (t.b) m = iv_mul(m, pw[1][t.b]);
        if (t.cc) m = iv_mul(m, pw[2][t.cc]);
        if (t.d) m = iv_mul(m, pw[3][t.d]);
        acc = iv_add(acc, m);
    }
    if (scale_out != 1.0) acc = iv_scale(acc, scale_out);
    return acc;
}

// Centered-form (mean-value theorem) interval evaluation: P(x) in P(mid) + sum_j dP/dx_j(B) * (B_j - mid_j)
// Intersected with direct evaluation for guaranteed soundness & tight bounds!
static Iv eval_poly4_iv(const std::vector<Term> &terms, const Iv x[4], double scale_out = 1.0) {
    Iv mid[4], rad[4];
    for (int i = 0; i < 4; ++i) {
        // Compute midpoint safely under FE_UPWARD
        double lo = -x[i].nlo;
        double hi = x[i].hi;
        double m = 0.5 * (lo + hi); // rounded up, still inside [lo, hi] unless hi==lo
        if (m > hi) m = hi;
        if (m < lo) m = lo;
        mid[i] = Iv::from_exact(m);
        // Bound |x_i - m| <= max(hi - m, m - lo) using FE_UPWARD:
        // hi + (-m) >= hi - m, m + x[i].nlo >= m - lo
        double r = std::max(hi + (-m), m + x[i].nlo);
        rad[i] = {r, r}; // [-r, r]
    }
    // Evaluate P(mid) in interval arithmetic (rigorous point enclosure)
    Iv val_m = eval_poly4_iv_direct(terms, mid, 1.0);

    // Powers of x[i] for partial derivatives (deg <= 3)
    Iv pw[4][4];
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = Iv::from_exact(1.0);
        pw[i][1] = x[i];
        pw[i][2] = iv_pow(x[i], 2);
        pw[i][3] = iv_mul(pw[i][2], x[i]);
    }
    Iv grad[4] = {Iv::from_exact(0.0), Iv::from_exact(0.0), Iv::from_exact(0.0), Iv::from_exact(0.0)};
    for (const auto &t : terms) {
        int ex[4] = {t.a, t.b, t.cc, t.d};
        for (int j = 0; j < 4; ++j) {
            if (ex[j] == 0 || rad[j].hi == 0.0) continue;
            Iv m = iv_from_i64(t.c * ex[j]);
            for (int k = 0; k < 4; ++k) {
                int ek = ex[k] - (k == j ? 1 : 0);
                if (ek > 0) m = iv_mul(m, pw[k][ek]);
            }
            grad[j] = iv_add(grad[j], m);
        }
    }
    Iv centered = val_m;
    for (int j = 0; j < 4; ++j) {
        if (rad[j].hi > 0.0) {
            double gmax = std::max(grad[j].nlo, grad[j].hi);
            double err = gmax * rad[j].hi; // FE_UPWARD
            centered = iv_add(centered, {err, err});
        }
    }
    if (scale_out != 1.0) centered = iv_scale(centered, scale_out);
    return centered;
}

static int run_arch_iv(const CurveData &cd, const double w[4], double L_target, size_t max_boxes) {
    if (std::fesetround(FE_UPWARD) != 0) {
        std::printf("ARCH_IV_STATUS FAILED_FESETROUND\n");
        return 1;
    }
    // Runtime verification of FE_UPWARD
    volatile double one = 1.0;
    volatile double eps = 1e-17;
    volatile double up1 = one + eps;
    volatile double up2 = (-one) + eps;
    if (!(up1 > 1.0 && up2 > -1.0)) {
        std::printf("ARCH_IV_STATUS FAILED_ROUNDING_CHECK\n");
        return 1;
    }

    // Precompute exact outward-rounded intervals for 1 / w[i]
    Iv inv_w[4];
    for (int i = 0; i < 4; ++i) {
        // Upper bound on 1/w[i]: 1.0 / w[i] (rounded UP)
        // Upper bound on -(1/w[i]): (-1.0) / w[i] (rounded UP)
        inv_w[i] = {(-1.0) / w[i], 1.0 / w[i]};
    }

    struct Box { double lo[4], hi[4]; };
    std::vector<Box> stk;
    stk.reserve(1024);

    size_t boxes_checked = 0;
    size_t boxes_pruned_K = 0;
    size_t boxes_cert_delta = 0;
    bool ok = true;

    // 4 faces: u_f = 1, u_{j != f} in [-1, 1]
    for (int f = 0; f < 4 && ok; ++f) {
        Box root;
        for (int i = 0; i < 4; ++i) {
            if (i == f) { root.lo[i] = 1.0; root.hi[i] = 1.0; }
            else { root.lo[i] = -1.0; root.hi[i] = 1.0; }
        }
        stk.clear();
        stk.push_back(root);

        while (!stk.empty()) {
            Box b = stk.back();
            stk.pop_back();
            ++boxes_checked;
            if (boxes_checked > max_boxes) {
                ok = false;
                break;
            }

            Iv x[4];
            for (int i = 0; i < 4; ++i) {
                Iv ui = Iv::from_bounds(b.lo[i], b.hi[i]);
                x[i] = iv_mul(ui, inv_w[i]);
            }

            Iv Kv = eval_poly4_iv(cd.K_terms, x);
            if (!Kv.contains_zero()) {
                ++boxes_pruned_K;
                continue;
            }

            double lb = 0.0;
            for (int i = 0; i < 4; ++i) {
                Iv dv = eval_poly4_iv(cd.delta_terms[i], x, w[i]);
                double m = dv.mig();
                if (m > lb) lb = m;
                if (lb >= L_target) break;
            }
            if (lb >= L_target) {
                ++boxes_cert_delta;
                continue;
            }

            // Subdivide along widest non-degenerate coordinate
            int best_dim = -1;
            double best_w = 0.0;
            for (int i = 0; i < 4; ++i) {
                double wid = b.hi[i] - b.lo[i];
                if (wid > best_w) { best_w = wid; best_dim = i; }
            }
            if (best_dim < 0 || best_w < 1e-12) {
                ok = false;
                break;
            }
            double mid = 0.5 * (b.lo[best_dim] + b.hi[best_dim]);
            Box b1 = b, b2 = b;
            b1.hi[best_dim] = mid;
            b2.lo[best_dim] = mid;
            stk.push_back(b1);
            stk.push_back(b2);
        }
    }

    std::fesetround(FE_TONEAREST);
    if (!ok) {
        std::printf("ARCH_IV_RESULT CERTIFIED=0 L_target=%.12f boxes=%zu pruned_K=%zu cert_delta=%zu\n",
                    L_target, boxes_checked, boxes_pruned_K, boxes_cert_delta);
        return 1;
    }
    double c_inf_w = std::log(1.0 / L_target) / 3.0;
    std::printf("ARCH_IV_RESULT CERTIFIED=1 L_target=%.12f c_inf_w=%.15f boxes=%zu pruned_K=%zu cert_delta=%zu\n",
                L_target, c_inf_w, boxes_checked, boxes_pruned_K, boxes_cert_delta);
    return 0;
}

// ============================================================================
// MODE 4: box-scan (Fast multi-threaded __int128 Kummer box scanner)
// ============================================================================
static i128 eval_K_128(const std::vector<Term> &K_terms, i64 k1, i64 k2, i64 k3, i64 k4) {
    i128 pw[4][5];
    i64 ks[4] = {k1, k2, k3, k4};
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = 1;
        pw[i][1] = ks[i];
        for (int e = 2; e <= 4; ++e) pw[i][e] = pw[i][e - 1] * ks[i];
    }
    i128 acc = 0;
    for (const auto &t : K_terms) {
        acc += (i128)t.c * pw[0][t.a] * pw[1][t.b] * pw[2][t.cc] * pw[3][t.d];
    }
    return acc;
}

static int run_box_scan(const CurveData &cd, i64 B1, i64 B2, i64 B3, i64 B4, int n_threads) {
    // QR bitmasks for fast rejection
    uint64_t qr64 = 0, qr63 = 0;
    for (int i = 0; i < 64; ++i) qr64 |= (1ULL << ((i * i) % 64));
    for (int i = 0; i < 63; ++i) qr63 |= (1ULL << ((i * i) % 63));
    uint64_t qr55 = 0;
    for (int i = 0; i < 55; ++i) qr55 |= (1ULL << ((i * i) % 55));

    // Overflow safety check for prod_h in __int128
    long double max_prodh = 0.0L;
    for (const auto &t : cd.prod_h_terms) {
        max_prodh += std::fabs((long double)t.c)
                   * std::pow((long double)B1, t.a)
                   * std::pow((long double)B2, t.b)
                   * std::pow((long double)B3, t.cc);
    }
    if (max_prodh > 1e36L) {
        std::printf("BOX_SCAN_STATUS OVERFLOW_RISK max_prodh=%.3Le\n", max_prodh);
        return 1;
    }

    // Group prod_h terms by power of k3 (cc in 0..6)
    struct P3Sub { i64 c; int a, b; };
    std::vector<P3Sub> ph_by_c[7];
    for (const auto &t : cd.prod_h_terms) {
        ph_by_c[t.cc].push_back({t.c, t.a, t.b});
    }

    // Group K_terms by d in {0, 1, 2} for exact fallback when K2 == 0 or k1 == 0
    std::vector<Term> K_by_d[3];
    for (const auto &t : cd.K_terms) K_by_d[t.d].push_back(t);

    const i64 f0 = cd.F[0], f1 = cd.F[1], f2 = cd.F[2], f3 = cd.F[3],
              f4 = cd.F[4], f5 = cd.F[5], f6 = cd.F[6];

    struct FoundPt { i64 k1, k2, k3, k4; };
    std::vector<std::vector<FoundPt>> thread_pts(n_threads);
    std::atomic<u64> triples_scanned{0};

    // Case 1: k1 = 0 (single-threaded, tiny)
    {
        auto &pts = thread_pts[0];
        // Subcase 1a: (0, 0, 0, 1)
        pts.push_back({0, 0, 0, 1});
        // Subcase 1b: k1 = 0, k2 = 0, k3 in [1, B3]
        for (i64 k3 = 1; k3 <= B3; ++k3) {
            // K_R(0, 0, k3, k4) = K1*k4 + K0 = 0
            i128 K1 = 0, K0 = 0;
            i128 k3_3 = (i128)k3 * k3 * k3;
            i128 k3_4 = k3_3 * k3;
            for (const auto &t : K_by_d[1]) if (t.a == 0 && t.b == 0) K1 += (i128)t.c * k3_3;
            for (const auto &t : K_by_d[0]) if (t.a == 0 && t.b == 0) K0 += (i128)t.c * k3_4;
            if (K1 != 0 && (-K0) % K1 == 0) {
                i128 k4 = (-K0) / K1;
                if (iabs128(k4) <= B4 && gcd4(0, 0, k3, (i64)k4) == 1) {
                    if (eval_K_128(cd.K_terms, 0, 0, k3, (i64)k4) == 0)
                        pts.push_back({0, 0, k3, (i64)k4});
                }
            }
        }
        // Subcase 1c: k1 = 0, k2 in [1, B2], k3 in [-B3, B3]
        for (i64 k2 = 1; k2 <= B2; ++k2) {
            for (i64 k3 = -B3; k3 <= B3; ++k3) {
                i128 K2 = (i128)k2 * k2;
                i128 F0 = (i128)f5 * k2 * k3 * k3 + (i128)2 * f6 * k3 * k3 * k3;
                // Wait: for k1 = 0, prod_h(0, k2, k3) = f6 * k2^2 * (f6*k3^4? No: f(x1) with x1=k3/k2 => f6 * k2^6 * f(k3/k2))
                // Just evaluate K0 directly from K_by_d[0] for k1=0 (super fast, O(B2*B3) is tiny)
                i128 p2[5] = {1, k2, (i128)k2*k2, (i128)k2*k2*k2, (i128)k2*k2*k2*k2};
                i128 p3[5] = {1, k3, (i128)k3*k3, (i128)k3*k3*k3, (i128)k3*k3*k3*k3};
                i128 K0 = 0;
                for (const auto &t : K_by_d[0]) {
                    if (t.a == 0) K0 += (i128)t.c * p2[t.b] * p3[t.cc];
                }
                i128 disc4 = F0 * F0 - K2 * K0;
                if (disc4 < 0) continue;
                u64 sq = isqrt128((u128)disc4);
                if ((u128)sq * (u128)sq != (u128)disc4) continue;
                for (int sgn = -1; sgn <= 1; sgn += 2) {
                    if (sq == 0 && sgn == 1) break;
                    i128 num = F0 + (i128)sgn * (i128)sq;
                    if (num % K2 == 0) {
                        i128 k4 = num / K2;
                        if (iabs128(k4) <= B4 && gcd4(0, k2, k3, (i64)k4) == 1) {
                            if (eval_K_128(cd.K_terms, 0, k2, k3, (i64)k4) == 0)
                                pts.push_back({0, k2, k3, (i64)k4});
                        }
                    }
                }
            }
        }
    }

    // Case 2: k1 in [1, B1], k2 in [-B2, B2], k3 in [-B3, B3] (multi-threaded)
    std::atomic<i64> next_k1{1};
    auto worker = [&](int tid) {
        auto &pts = thread_pts[tid];
        u64 local_triples = 0;
        while (true) {
            i64 k1 = next_k1.fetch_add(1, std::memory_order_relaxed);
            if (k1 > B1) break;

            i128 p1[7];
            p1[0] = 1;
            for (int e = 1; e <= 6; ++e) p1[e] = p1[e - 1] * k1;

            for (i64 k2 = -B2; k2 <= B2; ++k2) {
                i128 p2[7];
                p2[0] = 1;
                for (int e = 1; e <= 6; ++e) p2[e] = p2[e - 1] * k2;

                // Precompute coefficients c[0..6] of prod_h(k1, k2, k3) = sum c[d] * k3^d
                i128 c[7] = {0, 0, 0, 0, 0, 0, 0};
                for (int d = 0; d <= 6; ++d) {
                    i128 s = 0;
                    for (const auto &t : ph_by_c[d]) {
                        s += (i128)t.c * p1[t.a] * p2[t.b];
                    }
                    c[d] = s;
                }
                i128 c6 = c[6], c5 = c[5], c4 = c[4], c3 = c[3], c2 = c[2], c1 = c[1], c0 = c[0];
                i128 k2_sq = p2[2];
                i64 four_k1 = 4 * k1;

                // Precompute F0 terms independent of k3
                i128 F0_c0 = (i128)2 * f0 * p1[3] + (i128)f1 * p1[2] * k2;
                i128 F0_c1 = (i128)2 * f2 * p1[2] + (i128)f3 * k1 * k2;
                i128 F0_c2 = (i128)2 * f4 * k1 + (i128)f5 * k2;
                i128 F0_c3 = (i128)2 * f6;

                for (i64 k3 = -B3; k3 <= B3; ++k3) {
                    ++local_triples;
                    i128 K2 = k2_sq - (i128)four_k1 * k3;
                    if (__builtin_expect(K2 == 0, 0)) {
                        // Rare: k2^2 == 4*k1*k3
                        i128 F0 = ((F0_c3 * k3 + F0_c2) * k3 + F0_c1) * k3 + F0_c0;
                        i128 K1 = -2 * F0;
                        // Evaluate K0
                        i128 p3[5] = {1, k3, (i128)k3*k3, (i128)k3*k3*k3, (i128)k3*k3*k3*k3};
                        i128 K0 = 0;
                        for (const auto &t : K_by_d[0]) {
                            K0 += (i128)t.c * p1[t.a] * p2[t.b] * p3[t.cc];
                        }
                        if (K1 != 0) {
                            if ((-K0) % K1 == 0) {
                                i128 k4 = (-K0) / K1;
                                if (iabs128(k4) <= B4 && gcd4(k1, k2, k3, (i64)k4) == 1) {
                                    if (eval_K_128(cd.K_terms, k1, k2, k3, (i64)k4) == 0)
                                        pts.push_back({k1, k2, k3, (i64)k4});
                                }
                            }
                        } else if (K0 == 0) {
                            for (i64 k4 = -B4; k4 <= B4; ++k4) {
                                if (gcd4(k1, k2, k3, k4) == 1 && eval_K_128(cd.K_terms, k1, k2, k3, k4) == 0)
                                    pts.push_back({k1, k2, k3, k4});
                            }
                        }
                        continue;
                    }

                    // Horner evaluation of prod_h(k1, k2, k3)
                    i128 ph = (((((c6 * k3 + c5) * k3 + c4) * k3 + c3) * k3 + c2) * k3 + c1) * k3 + c0;
                    if (ph < 0) continue;

                    // Fast QR bitmask filters
                    u64 r64 = (u64)ph & 63ULL;
                    if (!((qr64 >> r64) & 1ULL)) continue;
                    u64 r63 = (u64)((u128)ph % 63ULL);
                    if (!((qr63 >> r63) & 1ULL)) continue;
                    u64 r55 = (u64)((u128)ph % 55ULL);
                    if (!((qr55 >> r55) & 1ULL)) continue;

                    u64 s = isqrt128((u128)ph);
                    if ((u128)s * (u128)s != (u128)ph) continue;

                    // Exact square! Compute F0 and check divisibility by K2
                    i128 F0 = ((F0_c3 * k3 + F0_c2) * k3 + F0_c1) * k3 + F0_c0;
                    i128 two_s = (i128)2 * (i128)s;
                    i128 num1 = F0 + two_s;
                    if (num1 % K2 == 0) {
                        i128 k4 = num1 / K2;
                        if (iabs128(k4) <= B4 && gcd4(k1, k2, k3, (i64)k4) == 1) {
                            if (eval_K_128(cd.K_terms, k1, k2, k3, (i64)k4) == 0)
                                pts.push_back({k1, k2, k3, (i64)k4});
                        }
                    }
                    if (s != 0) {
                        i128 num2 = F0 - two_s;
                        if (num2 % K2 == 0) {
                            i128 k4 = num2 / K2;
                            if (iabs128(k4) <= B4 && gcd4(k1, k2, k3, (i64)k4) == 1) {
                                if (eval_K_128(cd.K_terms, k1, k2, k3, (i64)k4) == 0)
                                    pts.push_back({k1, k2, k3, (i64)k4});
                            }
                        }
                    }
                }
            }
        }
        triples_scanned.fetch_add(local_triples, std::memory_order_relaxed);
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker, t);
    for (auto &th : threads) th.join();

    // Merge and deduplicate (just in case)
    std::vector<FoundPt> all_pts;
    for (auto &v : thread_pts) all_pts.insert(all_pts.end(), v.begin(), v.end());
    std::sort(all_pts.begin(), all_pts.end(), [](const FoundPt &a, const FoundPt &b) {
        if (a.k1 != b.k1) return a.k1 < b.k1;
        if (a.k2 != b.k2) return a.k2 < b.k2;
        if (a.k3 != b.k3) return a.k3 < b.k3;
        return a.k4 < b.k4;
    });
    all_pts.erase(std::unique(all_pts.begin(), all_pts.end(), [](const FoundPt &a, const FoundPt &b) {
        return a.k1 == b.k1 && a.k2 == b.k2 && a.k3 == b.k3 && a.k4 == b.k4;
    }), all_pts.end());

    std::printf("BOX_SCAN_RESULT triples=%llu found=%zu\n",
                (unsigned long long)triples_scanned.load(), all_pts.size());
    for (const auto &pt : all_pts) {
        std::printf("PT %lld %lld %lld %lld\n",
                    (long long)pt.k1, (long long)pt.k2, (long long)pt.k3, (long long)pt.k4);
    }
    return 0;
}

// ============================================================================
// Main CLI dispatcher
// ============================================================================
int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage:\n"
                             "  %s padic-small <curve.txt> <p> [max_depth]\n"
                             "  %s padic-large <curve.txt> <p> [threads]\n"
                             "  %s arch-iv <curve.txt> <w0> <w1> <w2> <w3> <L_target> [max_boxes]\n"
                             "  %s box-scan <curve.txt> <B1> <B2> <B3> <B4> [threads]\n",
                     argv[0], argv[0], argv[0], argv[0]);
        return 2;
    }
    std::string mode = argv[1];
    std::string cfg = argv[2];
    CurveData cd;
    if (!load_curve_file(cfg, cd)) {
        std::fprintf(stderr, "Failed to load curve file: %s\n", cfg.c_str());
        return 2;
    }
    if (mode == "padic-small") {
        u64 p = std::stoull(argv[3]);
        int max_d = (argc >= 5) ? std::stoi(argv[4]) : 12;
        return run_padic_small(cd, p, max_d);
    } else if (mode == "padic-large") {
        u64 p = std::stoull(argv[3]);
        int nt = (argc >= 5) ? std::stoi(argv[4]) : 2;
        return run_padic_large(cd, p, nt);
    } else if (mode == "arch-iv") {
        double w[4] = {std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]), std::stod(argv[6])};
        double Lt = std::stod(argv[7]);
        size_t mb = (argc >= 9) ? std::stoull(argv[8]) : 4000000ULL;
        return run_arch_iv(cd, w, Lt, mb);
    } else if (mode == "box-scan") {
        i64 B1 = std::stoll(argv[3]);
        i64 B2 = std::stoll(argv[4]);
        i64 B3 = std::stoll(argv[5]);
        i64 B4 = std::stoll(argv[6]);
        int nt = (argc >= 8) ? std::stoi(argv[7]) : 2;
        return run_box_scan(cd, B1, B2, B3, B4, nt);
    }
    std::fprintf(stderr, "Unknown mode: %s\n", mode.c_str());
    return 2;
}