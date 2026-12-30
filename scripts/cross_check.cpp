// Independent ISO C++17 cross-check for PC-1603 (Irrational Brick Tiling Billiards B(theta)).
// Compile with: g++ -std=c++17 -O2 -Wall -Wextra -Werror cross_check.cpp -o cross_check
// Emits deterministic JSON report to stdout (or path given as argv[1]).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

constexpr long double PI_LD = 3.141592653589793238462643383279502884L;

long double frac_ld(long double x) {
    return x - std::floor(x);
}

// 64-point Gauss-Legendre quadrature on [a, b] via Newton roots of P_64(x).
long double legendre_P(int n, long double x, long double& dp) {
    long double p0 = 1.0L;
    long double p1 = x;
    for (int k = 2; k <= n; ++k) {
        long double p2 = ((2.0L * k - 1.0L) * x * p1 - (k - 1.0L) * p0) / static_cast<long double>(k);
        p0 = p1;
        p1 = p2;
    }
    dp = static_cast<long double>(n) * (x * p1 - p0) / (x * x - 1.0L);
    return p1;
}

template <typename Fn>
long double gl64(Fn f, long double a, long double b) {
    constexpr int N = 64;
    long double sum = 0.0L;
    long double xm = 0.5L * (b + a);
    long double xl = 0.5L * (b - a);
    for (int i = 1; i <= N / 2; ++i) {
        long double z = std::cos(PI_LD * (static_cast<long double>(i) - 0.25L) / (static_cast<long double>(N) + 0.5L));
        for (int it = 0; it < 40; ++it) {
            long double dp = 0.0L;
            long double p = legendre_P(N, z, dp);
            long double dz = p / dp;
            z -= dz;
            if (std::fabsl(dz) < 1e-19L) break;
        }
        long double dp = 0.0L;
        legendre_P(N, z, dp);
        long double w = 2.0L / ((1.0L - z * z) * dp * dp);
        sum += w * (f(xm - xl * z) + f(xm + xl * z));
    }
    return xl * sum;
}

// Physical planar brick billiard ray tracer (Regime 1 check: m > 1).
struct SteepResult {
    bool ok;
    int steps;
    long double dx_abs;
    int dy;
};

SteepResult trace_steep_physical(long double th, long double m, long double x0, int s0, int max_steps) {
    long double x = x0;
    long double y = 0.0L;
    long double ux = (s0 == 1) ? 1.0L : -1.0L;
    long double uy = (s0 == 1) ? m : -m;
    int64_t j = (s0 == 1) ? 0 : -1;
    long double off = (j & 1) ? th : 0.0L;
    int64_t i = static_cast<int64_t>(std::floor(x - off));

    for (int step = 1; step <= max_steps; ++step) {
        off = (j & 1) ? th : 0.0L;
        long double ex = static_cast<long double>(i + ((ux > 0.0L) ? 1 : 0)) + off;
        long double ey = static_cast<long double>(j + ((uy > 0.0L) ? 1 : 0));
        long double tx = (ex - x) / ux;
        long double ty = (ey - y) / uy;
        if (std::fabsl(tx - ty) < 1e-15L) {
            return {false, step, 0.0L, 0};
        }
        if (tx < ty) {
            x = ex;
            y += tx * uy;
            i += (ux > 0.0L) ? 1 : -1;
            uy = -uy;
        } else {
            x += ty * ux;
            y = ey;
            j += (uy > 0.0L) ? 1 : -1;
            ux = -ux;
            long double off2 = (j & 1) ? th : 0.0L;
            i = static_cast<int64_t>(std::floor(x - off2));
            long double yr = std::round(y);
            if (std::fabsl(y - yr) < 1e-12L && (static_cast<int64_t>(yr) % 2 == 0)) {
                bool same_dir = (s0 == 1 && uy > 0.0L && ux > 0.0L) || (s0 == -1 && uy < 0.0L && ux < 0.0L);
                if (same_dir && std::fabsl(x - x0) < 1e-9L) {
                    int dy = static_cast<int>(std::llround(yr));
                    if (dy == -2 || dy == 0 || dy == 2) {
                        return {true, step, std::fabsl(x - x0), dy};
                    }
                }
            }
        }
    }
    return {false, max_steps, std::fabsl(x - x0), 0};
}

// Long-run Regime 2b skew-product check: excursion, recurrence, mean return time, and 50-bin u coverage at k=0.
struct SkewStats {
    std::string name;
    int64_t N;
    int64_t k_min;
    int64_t k_max;
    int64_t k_final;
    int64_t visits_k0;
    int bins_hit_at_k0;
    long double mean_tau_over_speed;
    long double drift_x_over_N;
    long double max_u_err_check;
};

SkewStats run_skew_2b(const std::string& name, long double th, long double u0, int64_t N) {
    long double u = u0;
    int64_t k = 0;
    int64_t k_min = 0, k_max = 0, visits_k0 = 0;
    std::vector<int64_t> bins(50, 0);
    long double sum_tau = 0.0L;
    for (int64_t n = 0; n < N; ++n) {
        long double xi1 = (u < 1.0L - th) ? (1.0L - u - th) : (2.0L - u - th);
        sum_tau += 2.0L * ((1.0L - u) + xi1);
        long double xn = (u < 1.0L - th) ? (u + 2.0L * th) : (u + 2.0L * th - 2.0L);
        int64_t dk = static_cast<int64_t>(std::floor(xn));
        u = xn - static_cast<long double>(dk);
        k += dk;
        if (k < k_min) k_min = k;
        if (k > k_max) k_max = k;
        if (k == 0) {
            ++visits_k0;
            int bi = std::min(49, std::max(0, static_cast<int>(u * 50.0L)));
            bins[bi] += 1;
        }
    }
    int hit = 0;
    for (int64_t c : bins) if (c > 0) ++hit;
    long double drift = (static_cast<long double>(k) + u - u0) / static_cast<long double>(N);
    return {name, N, k_min, k_max, k, visits_k0, hit, sum_tau / static_cast<long double>(N), drift, 0.0L};
}

// Check Three-Gap interleaving and min_pair_ratio > 0.25 for large convergents in C++17.
struct GapCheck {
    std::string name;
    int p;
    int q;
    int q_prev;
    std::string type;
    bool ok;
    double min_ratio;
    double zero_len;
    double balance_abs;
};

GapCheck check_three_gap_cpp(const std::string& name, long double alpha, int p, int q, int q_prev, const std::string& typ) {
    struct Jump { long double pos; int w; };
    std::vector<Jump> raw;
    raw.reserve(3 * q);
    for (int j = 0; j < q; ++j) {
        raw.push_back({frac_ld(-(static_cast<long double>(j + 1)) * alpha), 1});
        raw.push_back({frac_ld(-(static_cast<long double>(j) + 0.5L) * alpha), -2});
        raw.push_back({frac_ld(-(static_cast<long double>(j)) * alpha), 1});
    }
    std::sort(raw.begin(), raw.end(), [](const Jump& a, const Jump& b) { return a.pos < b.pos; });
    std::vector<Jump> merged;
    merged.reserve(2 * q + 1);
    for (const auto& jb : raw) {
        if (!merged.empty() && std::fabsl(jb.pos - merged.back().pos) < 1e-15L) {
            merged.back().w += jb.w;
        } else {
            merged.push_back(jb);
        }
    }
    long double u0 = 0.5L * (merged[0].pos + merged[1].pos);
    int cur = 0;
    for (int j = 0; j < q; ++j) {
        long double z = frac_ld(u0 + static_cast<long double>(j) * alpha);
        if (z > 1.0L - alpha && z < 1.0L - 0.5L * alpha) ++cur;
        else if (z > 1.0L - 0.5L * alpha) --cur;
    }
    std::vector<std::pair<int, long double>> seq;
    seq.reserve(merged.size());
    long double m_pos = 0.0L, m_neg = 0.0L, m_zero = 0.0L;
    bool vals_ok = true;
    int z_idx = -1;
    for (size_t i = 0; i < merged.size(); ++i) {
        long double x1 = merged[i].pos;
        long double x2 = (i + 1 < merged.size()) ? merged[i + 1].pos : (merged[0].pos + 1.0L);
        if (i > 0) cur += merged[i].w;
        long double L = x2 - x1;
        if (cur == 1) m_pos += L;
        else if (cur == -1) m_neg += L;
        else if (cur == 0) { m_zero += L; z_idx = static_cast<int>(i); }
        else vals_ok = false;
        seq.push_back({cur, L});
    }
    int z_count = 0;
    for (const auto& s : seq) if (s.first == 0) ++z_count;
    bool alt_ok = vals_ok && (z_count == 1) && (static_cast<int>(seq.size()) == 2 * q + 1);
    long double min_ratio = 0.0L;
    if (alt_ok) {
        std::vector<std::pair<int, long double>> rot;
        rot.reserve(2 * q);
        for (size_t i = static_cast<size_t>(z_idx + 1); i < seq.size(); ++i) rot.push_back(seq[i]);
        for (int i = 0; i < z_idx; ++i) rot.push_back(seq[i]);
        for (int i = 0; i < 2 * q; ++i) {
            int expected = (i % 2 == 0) ? rot[0].first : -rot[0].first;
            if (rot[i].first != expected) alt_ok = false;
        }
        min_ratio = 1.0L;
        for (int i = 0; i < q; ++i) {
            long double a = rot[2 * i].second;
            long double b = rot[2 * i + 1].second;
            min_ratio = std::min(min_ratio, std::min(a, b) / (a + b));
        }
    }
    long double bal = std::fabsl(m_pos - m_neg);
    bool ok = alt_ok && (min_ratio > 0.25L) && (bal < 1e-13L);
    return {name, p, q, q_prev, typ, ok, static_cast<double>(min_ratio), static_cast<double>(m_zero), static_cast<double>(bal)};
}

}  // namespace

int main(int argc, char** argv) {
    // 1. 64-point Gauss-Legendre quadrature for mu_2b, mu_2a, and mu_2b(lambda*)
    long double mu2b_gl = (2.0L / PI_LD) * gl64([](long double t) { return std::tan(t); }, 0.0L, PI_LD / 4.0L);
    long double mu2b_exact = std::log(2.0L) / PI_LD;
    long double gl_err = std::fabsl(mu2b_gl - mu2b_exact);

    long double mu2a_gl = (2.0L / PI_LD) * gl64([](long double t) { return 1.0L - std::tan(t); }, 0.0L, PI_LD / 4.0L);
    long double mu2a_exact = 0.5L - mu2b_exact;
    long double gl_2a_err = std::fabsl(mu2a_gl - mu2a_exact);

    // Independent lambda* via bisection in long double
    long double lo = 0.3L, hi = 0.9L;
    for (int it = 0; it < 100; ++it) {
        long double mid = 0.5L * (lo + hi);
        long double gv = std::log(1.0L + 1.0L / (mid * mid)) - 2.0L / (1.0L + mid * mid);
        if (gv > 0.0L) lo = mid; else hi = mid;
    }
    long double lam_star = 0.5L * (lo + hi);
    long double mu2b_max_gl = (2.0L / PI_LD) * gl64(
        [lam_star](long double t) { return lam_star * std::tan(t); },
        0.0L, std::atan(1.0L / lam_star)
    );
    long double mu2b_max_exact = (lam_star / PI_LD) * std::log(1.0L + 1.0L / (lam_star * lam_star));
    long double lam_gl_err = std::fabsl(mu2b_max_gl - mu2b_max_exact);

    // 2. Deterministic 500,000-sample phase-space Monte Carlo check for mu_1, mu_2a, mu_2b
    // Sample (x, y, phi) uniformly in [0, 1] x [0, 1] x [0, pi/2) (unit brick + first quadrant, symmetric in all 4)
    constexpr int64_t N_MC = 500000;
    std::mt19937_64 rng(20261603ULL);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    int64_t cnt_1 = 0, cnt_2a = 0, cnt_2b = 0;
    for (int64_t s = 0; s < N_MC; ++s) {
        double x = uni(rng);
        double y = uni(rng);
        double phi = uni(rng) * (static_cast<double>(PI_LD) * 0.5);
        if (phi > static_cast<double>(PI_LD) * 0.25) {
            ++cnt_1;
        } else {
            double m = std::tan(phi);
            double y1 = y + m * (1.0 - x);
            if (y1 > m && y1 < 1.0) ++cnt_2a;
            else ++cnt_2b;
        }
    }
    double f1 = static_cast<double>(cnt_1) / static_cast<double>(N_MC);
    double f2a = static_cast<double>(cnt_2a) / static_cast<double>(N_MC);
    double f2b = static_cast<double>(cnt_2b) / static_cast<double>(N_MC);
    double mc_max_err = std::max({
        std::fabs(f1 - 0.5),
        std::fabs(f2a - static_cast<double>(mu2a_exact)),
        std::fabs(f2b - static_cast<double>(mu2b_exact))
    });

    // 3. Physical Regime 1 (m > 1) planar ray-tracing stress test: 600 trajectories across 4 irrationals and m in [1.02, 3.5]
    const std::vector<long double> th_list = {
        (std::sqrt(5.0L) - 1.0L) * 0.5L,
        std::sqrt(2.0L) - 1.0L,
        PI_LD - 3.0L,
        std::exp(1.0L) - 2.0L
    };
    int steep_total = 0, steep_ok = 0, steep_c = 0, steep_p2 = 0, steep_m2 = 0;
    long double max_steep_dx = 0.0L;
    std::mt19937_64 rng2(987654321ULL);
    for (long double th : th_list) {
        for (int k = 0; k < 150; ++k) {
            long double m = 1.02L + 2.48L * static_cast<long double>(uni(rng2));
            long double x0 = 0.01L + 0.98L * static_cast<long double>(uni(rng2));
            int s0 = (k % 2 == 0) ? 1 : -1;
            SteepResult res = trace_steep_physical(th, m, x0, s0, 20000);
            ++steep_total;
            if (res.ok) {
                ++steep_ok;
                max_steep_dx = std::max(max_steep_dx, res.dx_abs);
                if (res.dy == 0) ++steep_c;
                else if (res.dy == 2) ++steep_p2;
                else if (res.dy == -2) ++steep_m2;
            }
        }
    }

    // 4. Long-run Regime 2b skew-product runs (N = 2,000,000 each)
    const std::vector<SkewStats> skew_runs = {
        run_skew_2b("phi_inv", (std::sqrt(5.0L) - 1.0L) * 0.5L, 0.23L, 2000000),
        run_skew_2b("1_minus_phi_inv", 1.0L - (std::sqrt(5.0L) - 1.0L) * 0.5L, 0.23L, 2000000),
        run_skew_2b("sqrt2_m1", std::sqrt(2.0L) - 1.0L, 0.17L, 2000000),
        run_skew_2b("sqrt3_m1", std::sqrt(3.0L) - 1.0L, 0.31L, 2000000),
        run_skew_2b("pi_m3", PI_LD - 3.0L, 0.41L, 2000000),
        run_skew_2b("e_m2", std::exp(1.0L) - 2.0L, 0.19L, 2000000),
    };
    bool all_skew_unbounded_both = true;
    bool all_skew_50bins = true;
    long double max_tau_err = 0.0L;
    long double max_drift_abs = 0.0L;
    for (const auto& st : skew_runs) {
        if (!(st.k_min < 0 && st.k_max > 0 && st.visits_k0 > 100)) all_skew_unbounded_both = false;
        if (st.bins_hit_at_k0 != 50) all_skew_50bins = false;
        max_tau_err = std::max(max_tau_err, std::fabsl(st.mean_tau_over_speed - 2.0L));
        max_drift_abs = std::max(max_drift_abs, std::fabsl(st.drift_x_over_N));
    }

    // 5. Large-q Three-Gap verification in C++17 (convergents computed dynamically from alpha)
    std::vector<GapCheck> gaps;
    auto scan_alpha = [&gaps](const std::string& label, long double alpha, int q_min, int q_max, int& t1_cnt, int& t2_cnt) {
        long double x = alpha;
        long double a0 = std::floor(x);
        int64_t p_prev = 1, p = static_cast<int64_t>(a0);
        int64_t q_prev = 0, q = 1;
        std::vector<std::tuple<int64_t, int64_t, int64_t>> convs;
        convs.push_back({p, q, static_cast<int64_t>(a0)});
        for (int it = 0; it < 20; ++it) {
            long double rem = x - std::floor(x);
            if (rem < 1e-15L) break;
            x = 1.0L / rem;
            long double ak_ld = std::floor(x);
            int64_t ak = static_cast<int64_t>(ak_ld);
            if (ak > 100000 || q > 10000) break;
            int64_t pn = ak * p + p_prev;
            int64_t qn = ak * q + q_prev;
            p_prev = p; p = pn;
            q_prev = q; q = qn;
            convs.push_back({p, q, ak});
        }
        for (size_t k = 2; k + 1 < convs.size(); ++k) {
            auto [pk, qk, ak] = convs[k];
            auto [pp, qp, ap] = convs[k - 1];
            auto [pn, qn, an] = convs[k + 1];
            (void)ak; (void)ap; (void)pn; (void)qn;
            if (qk < q_min || qk > q_max) continue;
            bool t1 = (pp % 2 == 0) && (qp % 2 == 1) && (pk % 2 == 1);
            bool t2 = (pp % 2 == 1) && (qp % 2 == 0) && (pk % 2 == 1) && (qk % 2 == 1) && (an >= 2);
            if (t1 || t2) {
                gaps.push_back(check_three_gap_cpp(
                    label + "_q" + std::to_string(qk),
                    alpha, static_cast<int>(pk), static_cast<int>(qk), static_cast<int>(qp),
                    t1 ? "I" : "II"
                ));
                if (t1) ++t1_cnt; else ++t2_cnt;
            }
        }
    };
    int t1_checked = 0, t2_checked = 0;
    scan_alpha("phi_inv", (std::sqrt(5.0L) - 1.0L) * 0.5L, 200, 2000, t1_checked, t2_checked);
    scan_alpha("sqrt2_m1", std::sqrt(2.0L) - 1.0L, 100, 2000, t1_checked, t2_checked);
    scan_alpha("sqrt3_m1", std::sqrt(3.0L) - 1.0L, 100, 2000, t1_checked, t2_checked);
    long double only_II = 0.0L;
    for (int it = 0; it < 40; ++it) only_II = 1.0L / (2.0L + only_II);
    only_II = 1.0L / (1.0L + 1.0L / (1.0L + only_II));
    scan_alpha("only_type_II", only_II, 5, 2000, t1_checked, t2_checked);
    bool all_gaps_ok = true;
    double min_gap_ratio = 1.0;
    for (const auto& g : gaps) {
        if (!g.ok) all_gaps_ok = false;
        min_gap_ratio = std::min(min_gap_ratio, g.min_ratio);
    }

    // 6. Emit JSON
    std::ostringstream os;
    os << std::setprecision(18);
    os << "{\n";
    os << "  \"tool\": \"cross_check_cpp17\",\n";
    os << "  \"gl64_quadrature\": {\n";
    os << "    \"mu_2b_gl64\": " << static_cast<double>(mu2b_gl) << ",\n";
    os << "    \"mu_2b_err\": " << static_cast<double>(gl_err) << ",\n";
    os << "    \"mu_2a_err\": " << static_cast<double>(gl_2a_err) << ",\n";
    os << "    \"lambda_star\": " << static_cast<double>(lam_star) << ",\n";
    os << "    \"mu_2b_max_gl64\": " << static_cast<double>(mu2b_max_gl) << ",\n";
    os << "    \"mu_2b_max_err\": " << static_cast<double>(lam_gl_err) << "\n";
    os << "  },\n";
    os << "  \"monte_carlo_phase_space\": {\n";
    os << "    \"samples\": " << N_MC << ",\n";
    os << "    \"f_1\": " << f1 << ",\n";
    os << "    \"f_2a\": " << f2a << ",\n";
    os << "    \"f_2b\": " << f2b << ",\n";
    os << "    \"max_abs_err\": " << mc_max_err << "\n";
    os << "  },\n";
    os << "  \"steep_physical_stress\": {\n";
    os << "    \"total\": " << steep_total << ",\n";
    os << "    \"ok\": " << steep_ok << ",\n";
    os << "    \"closed\": " << steep_c << ",\n";
    os << "    \"drift_plus2\": " << steep_p2 << ",\n";
    os << "    \"drift_minus2\": " << steep_m2 << ",\n";
    os << "    \"max_dx_abs\": " << static_cast<double>(max_steep_dx) << "\n";
    os << "  },\n";
    os << "  \"skew_2b_long_runs\": [\n";
    for (size_t i = 0; i < skew_runs.size(); ++i) {
        const auto& st = skew_runs[i];
        os << "    {\"name\": \"" << st.name << "\", \"N\": " << st.N
           << ", \"k_min\": " << st.k_min << ", \"k_max\": " << st.k_max
           << ", \"k_final\": " << st.k_final << ", \"visits_k0\": " << st.visits_k0
           << ", \"bins_hit_at_k0\": " << st.bins_hit_at_k0
           << ", \"mean_tau_over_speed\": " << static_cast<double>(st.mean_tau_over_speed)
           << ", \"drift_x_over_N\": " << static_cast<double>(st.drift_x_over_N) << "}"
           << (i + 1 < skew_runs.size() ? "," : "") << "\n";
    }
    os << "  ],\n";
    os << "  \"three_gap_large_q\": [\n";
    for (size_t i = 0; i < gaps.size(); ++i) {
        const auto& g = gaps[i];
        os << "    {\"name\": \"" << g.name << "\", \"type\": \"" << g.type
           << "\", \"p\": " << g.p << ", \"q\": " << g.q << ", \"q_prev\": " << g.q_prev
           << ", \"ok\": " << (g.ok ? "true" : "false")
           << ", \"min_ratio\": " << g.min_ratio
           << ", \"zero_len\": " << g.zero_len
           << ", \"balance_abs\": " << g.balance_abs << "}"
           << (i + 1 < gaps.size() ? "," : "") << "\n";
    }
    os << "  ],\n";
    os << "  \"checked_by_calculation\": {\n";
    os << "    \"gl64_err_lt_1e15\": " << ((gl_err < 1e-15L && gl_2a_err < 1e-15L && lam_gl_err < 1e-15L) ? "true" : "false") << ",\n";
    os << "    \"mc_500k_within_3e3\": " << ((mc_max_err < 3e-3) ? "true" : "false") << ",\n";
    os << "    \"steep_600_all_zero_dx\": " << ((steep_ok == steep_total && max_steep_dx < 1e-9L) ? "true" : "false") << ",\n";
    os << "    \"skew_all_unbounded_both_sides\": " << (all_skew_unbounded_both ? "true" : "false") << ",\n";
    os << "    \"skew_all_50_bins_hit_at_k0\": " << (all_skew_50bins ? "true" : "false") << ",\n";
    os << "    \"skew_tau_and_drift_converged\": " << ((max_tau_err < 1e-3L && max_drift_abs < 1e-3L) ? "true" : "false") << ",\n";
    os << "    \"three_gap_large_q_all_passed\": " << ((all_gaps_ok && t2_checked >= 2 && min_gap_ratio > 0.25) ? "true" : "false") << "\n";
    os << "  }\n";
    os << "}\n";

    if (argc > 1) {
        std::ofstream ofs(argv[1]);
        ofs << os.str();
        ofs.close();
    } else {
        std::cout << os.str();
    }
    bool overall = (gl_err < 1e-15L && gl_2a_err < 1e-15L && lam_gl_err < 1e-15L
                    && mc_max_err < 3e-3 && steep_ok == steep_total && max_steep_dx < 1e-9L
                    && all_skew_unbounded_both && all_skew_50bins
                    && max_tau_err < 1e-3L && max_drift_abs < 1e-3L
                    && all_gaps_ok && t2_checked >= 2 && min_gap_ratio > 0.25);
    if (!overall) {
        std::cerr << "CPP CROSS-CHECK FAILED: gl=" << static_cast<double>(gl_err)
                  << " mc=" << mc_max_err
                  << " steep=" << steep_ok << "/" << steep_total << " dx=" << static_cast<double>(max_steep_dx)
                  << " skew_ub=" << all_skew_unbounded_both << " skew_bins=" << all_skew_50bins
                  << " tau_err=" << static_cast<double>(max_tau_err) << " drift=" << static_cast<double>(max_drift_abs)
                  << " gaps_ok=" << all_gaps_ok << " t2=" << t2_checked << " min_r=" << min_gap_ratio << "\n";
        return 1;
    }
    return 0;
}
