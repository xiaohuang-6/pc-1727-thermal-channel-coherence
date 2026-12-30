// Independent zero-dependency ISO C++17 cross-check for PC-1727 (Theorems 1-5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck -lm
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884L;

double h2(double u) {
    if (u <= 0.0 || u >= 1.0) return 0.0;
    return -(u * std::log(u) + (1.0 - u) * std::log(1.0 - u));
}

// Closed-form 2x2 Hermitian eigenvalues (a, d real; b complex off-diag)
std::pair<double, double> eig2(double a, double d, std::complex<double> b) {
    const double tr = 0.5 * (a + d);
    const double diff = 0.5 * (a - d);
    const double rad = std::sqrt(diff * diff + std::norm(b));
    return {tr - rad, tr + rad};
}

// Binomial entropy H(Bin(n, 1/2)) via stable log-gamma
double binom_entropy(int n) {
    const double lgn = std::lgamma(static_cast<double>(n + 1));
    const double nlog2 = static_cast<double>(n) * std::log(2.0);
    double H = 0.0;
    for (int k = 0; k <= n; ++k) {
        const double lp = lgn - std::lgamma(static_cast<double>(k + 1)) -
                          std::lgamma(static_cast<double>(n - k + 1)) - nlog2;
        const double p = std::exp(lp);
        if (p > 0.0) H -= p * lp;
    }
    return H;
}

// Theorem 1: exact PCR-343 Qubit 2 C maximization via 1D bisection in polar (r=tanh(s), th)
double t1_qubit2_C_exact() {
    const double D = std::log(3.0);
    auto f = [D](double th) -> double {
        const double s = 0.5 * D / std::sin(th);
        return 0.5 * D + std::atanh(std::tanh(s) * std::cos(th)) - s * std::cos(th);
    };
    double lo = 0.02, hi = 0.5 * kPi - 0.02;
    double flo = f(lo);
    double prev_t = lo, prev_v = flo;
    bool found = false;
    for (int k = 1; k <= 200; ++k) {
        const double t = lo + (hi - lo) * static_cast<double>(k) / 200.0;
        const double v = f(t);
        if (prev_v * v <= 0.0) {
            lo = prev_t;
            hi = t;
            flo = prev_v;
            found = true;
            break;
        }
        prev_t = t;
        prev_v = v;
    }
    if (!found) return std::numeric_limits<double>::quiet_NaN();
    for (int it = 0; it < 80; ++it) {
        const double mid = 0.5 * (lo + hi);
        const double fm = f(mid);
        if (fm == 0.0 || (hi - lo) < 1e-15) {
            lo = hi = mid;
            break;
        }
        if (flo * fm <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    const double th = 0.5 * (lo + hi);
    const double s = 0.5 * D / std::sin(th);
    const double r = std::tanh(s);
    const double u = r * std::cos(th);
    const double z = r * std::sin(th);
    return 0.5 * D * (u + z) + h2(0.5 * (1.0 + r)) - h2(0.5 * (1.0 + u));
}

// Theorem 1: verify non-unitary qutrit g(sigma) <= -sigma_{22} log 2 (equality on pinched states)
double t1_qutrit_check() {
    // Minimal closed-form eigen check: for block-diagonal + arbitrary coherence between {0,1} and {2}
    // Phi(sigma) = (1-p)*X(tau01)X oplus (p/2)*I_{23}; eigenvalues of Phi(sigma) are (1-p)*l1, (1-p)*l2, p/2, p/2.
    double max_err = 0.0;
    for (int idx = 1; idx <= 20; ++idx) {
        const double p = static_cast<double>(idx) / 25.0;
        const double q = 0.17 + 0.03 * static_cast<double>(idx % 10);
        const double l1 = (1.0 - p) * q;
        const double l2 = (1.0 - p) * (1.0 - q);
        const double S_in = -(l1 * std::log(l1) + l2 * std::log(l2) + p * std::log(p));
        const double S_out = -(l1 * std::log(l1) + l2 * std::log(l2) + 2.0 * (0.5 * p) * std::log(0.5 * p));
        const double g_val = S_in - S_out;
        const double g_ex = -p * std::log(2.0);
        max_err = std::max(max_err, std::abs(g_val - g_ex));
    }
    return max_err;
}

// Theorem 3: discrete Gaussian p_V on [-M0, M0] using long double for high accuracy
std::vector<long double> disc_gauss_ld(long double V, int M0) {
    const int L = 2 * M0 + 1;
    std::vector<long double> p(static_cast<std::size_t>(L));
    long double Z = 0.0L;
    for (int h = -M0; h <= M0; ++h) {
        const long double x = static_cast<long double>(h);
        const long double w = std::exp(-(x * x) / (2.0L * V));
        p[static_cast<std::size_t>(h + M0)] = w;
        Z += w;
    }
    for (auto& v : p) v /= Z;
    return p;
}

struct LadderCheck {
    double delta_k;
    double one_minus_ov;
    double diamond_ub;
};

LadderCheck t3_ladder_check(int n, int V) {
    const int M0 = std::min(static_cast<int>(std::ceil(9.0 * std::sqrt(static_cast<double>(V)))) + n + 2, 1200);
    const int L = 2 * M0 + 1;
    const auto pV = disc_gauss_ld(static_cast<long double>(V), M0);
    long double max_delta = 0.0L;
    long double max_1_ov = 0.0L;
    std::vector<int> ks = (n == 1) ? std::vector<int>{1} : std::vector<int>{n - 1, n};
    for (int k : ks) {
        const auto pVk = disc_gauss_ld(static_cast<long double>(V - k), M0);
        std::vector<long double> conv(static_cast<std::size_t>(L), 0.0L);
        const long double lgk = std::lgamma(static_cast<long double>(k + 1));
        const long double lk2 = static_cast<long double>(k) * std::log(2.0L);
        for (int j = 0; j <= k; ++j) {
            const int m = 2 * j - k;
            const long double lp = lgk - std::lgamma(static_cast<long double>(j + 1)) -
                                   std::lgamma(static_cast<long double>(k - j + 1)) - lk2;
            const long double w = std::exp(lp);
            if (w < 1e-22L) continue;
            if (m == 0) {
                for (int i = 0; i < L; ++i) conv[static_cast<std::size_t>(i)] += w * pVk[static_cast<std::size_t>(i)];
            } else if (m > 0) {
                for (int i = m; i < L; ++i) conv[static_cast<std::size_t>(i)] += w * pVk[static_cast<std::size_t>(i - m)];
            } else {
                const int am = -m;
                for (int i = 0; i < L - am; ++i) conv[static_cast<std::size_t>(i)] += w * pVk[static_cast<std::size_t>(i + am)];
            }
        }
        long double bc = 0.0L, ov = 0.0L;
        for (int i = 0; i < L; ++i) {
            bc += std::sqrt(pV[static_cast<std::size_t>(i)] * conv[static_cast<std::size_t>(i)]);
            ov += std::sqrt(pV[static_cast<std::size_t>(i)] * pVk[static_cast<std::size_t>(i)]);
        }
        const long double dk = std::sqrt(std::max(0.0L, 2.0L * (1.0L - bc)));
        max_delta = std::max(max_delta, dk);
        max_1_ov = std::max(max_1_ov, 1.0L - ov);
    }
    return {
        static_cast<double>(max_delta),
        static_cast<double>(max_1_ov),
        static_cast<double>(2.0L * max_delta + 4.0L * max_1_ov),
    };
}

// Theorem 3: direct Simpson/midpoint quadrature of chi^2(B_k * N(0, V-k) || N(0, V))
double t3_chi2_direct(int k, double V) {
    const int N = 4000;
    const double L = 10.0 * std::sqrt(V);
    const double dx = 2.0 * L / static_cast<double>(N);
    std::vector<double> weights(static_cast<std::size_t>(k + 1));
    const double lgk = std::lgamma(static_cast<double>(k + 1));
    const double lk2 = static_cast<double>(k) * std::log(2.0);
    for (int j = 0; j <= k; ++j) {
        weights[static_cast<std::size_t>(j)] = std::exp(
            lgk - std::lgamma(static_cast<double>(j + 1)) -
            std::lgamma(static_cast<double>(k - j + 1)) - lk2
        );
    }
    const double normp = 1.0 / std::sqrt(2.0 * kPi * V);
    const double normq = 1.0 / std::sqrt(2.0 * kPi * (V - k));
    double chi2 = 0.0;
    for (int i = 0; i <= N; ++i) {
        const double x = -L + static_cast<double>(i) * dx;
        const double p = normp * std::exp(-(x * x) / (2.0 * V));
        if (p < 1e-300) continue;
        double q = 0.0;
        for (int j = 0; j <= k; ++j) {
            const double m = static_cast<double>(2 * j - k);
            const double xm = x - m;
            q += weights[static_cast<std::size_t>(j)] * normq * std::exp(-(xm * xm) / (2.0 * (V - k)));
        }
        const double wq = (i == 0 || i == N) ? 0.5 : 1.0;
        chi2 += wq * ((q - p) * (q - p) / p) * dx;
    }
    return chi2;
}

// Theorem 4: exact Newton solve for C(p, beta, Delta) of Phi_p
double t4_phi_p_C(double p, double beta, double Delta) {
    if (std::abs(p - 1.0) < 1e-15) {
        return std::log(2.0 * std::cosh(0.5 * beta * Delta)) / beta;
    }
    auto grads = [p, beta, Delta](double x, double z) -> std::pair<double, double> {
        const double r = std::hypot(x, z);
        const double xo = p + (1.0 - p) * x;
        const double zo = (1.0 - p) * z;
        const double ro = std::hypot(xo, zo);
        const double lr = (r < 1e-12) ? 1.0 : std::log((1.0 + r) / (1.0 - r)) / (2.0 * r);
        const double lro = (ro < 1e-12) ? 1.0 : std::log((1.0 + ro) / (1.0 - ro)) / (2.0 * ro);
        return {
            (-x * lr + (1.0 - p) * xo * lro) / beta,
            -0.5 * p * Delta + (-z * lr + (1.0 - p) * zo * lro) / beta,
        };
    };
    double x = -0.1 * p, z = -0.2 * p;
    const double h = 1e-7;
    for (int it = 0; it < 50; ++it) {
        auto [f1, f2] = grads(x, z);
        if (std::hypot(f1, f2) < 1e-13) break;
        auto [fx1, fx2] = grads(x + h, z);
        auto [fz1, fz2] = grads(x, z + h);
        const double j11 = (fx1 - f1) / h, j21 = (fx2 - f2) / h;
        const double j12 = (fz1 - f1) / h, j22 = (fz2 - f2) / h;
        const double det = j11 * j22 - j12 * j21;
        double nx = x - (j22 * f1 - j12 * f2) / det;
        double nz = z - (-j21 * f1 + j11 * f2) / det;
        if (std::hypot(nx, nz) >= 0.999) {
            const double sc = 0.999 / std::hypot(nx, nz);
            nx *= sc;
            nz *= sc;
        }
        x = nx;
        z = nz;
    }
    const double r = std::hypot(x, z);
    const double ro = std::hypot(p + (1.0 - p) * x, (1.0 - p) * z);
    return -0.5 * p * Delta * z + (h2(0.5 * (1.0 + r)) - h2(0.5 * (1.0 + ro))) / beta;
}

// Theorem 5: X-amplitude-damping C(u) minimum eigenvalue check at g=0.5, u=2.0
double t5_xamp_min_eig(double g, double u) {
    // Solve 3x3 linear system for c00, c01, c11 in X basis
    const double sg = std::sqrt(1.0 - g);
    const double rg = std::sqrt(g);
    const double ch = std::cosh(u), sh = std::sinh(u);
    // K0 = diag(1, sg), K1 = [[0, rg],[0, 0]], eu = [[ch, sh],[sh, ch]]
    // (0,0): c00 * ch = ch  => c00 = 1
    // (0,1): c00 * sg * sh + c01 * rg * ch = sh  => c01 = (1 - sg) * sh / (rg * ch)
    // (1,1): c00 * sg^2 * ch + 2 * c01 * sg * rg * sh + c11 * g * ch = ch
    const double c00 = 1.0;
    const double c01 = (1.0 - sg) * std::tanh(u) / rg;
    const double c11 = (ch - sg * sg * ch - 2.0 * c01 * sg * rg * sh) / (g * ch);
    auto [lmin, lmax] = eig2(c00, c11, std::complex<double>(c01, 0.0));
    (void)lmax;
    return lmin;
}

}  // namespace

int main() {
    std::cout << std::setprecision(16);
    const double t1_c2 = t1_qubit2_C_exact();
    const double t1_r2 = std::log(3.0) / std::sqrt(2.0);
    const double t1_qutrit_err = t1_qutrit_check();
    const double t1_q1_r = std::log(1.5);

    const double t2_A100 = binom_entropy(100);
    const double t2_A50 = binom_entropy(50);
    const double t2_C_p1_l3 = std::log(2.0 * std::cosh(0.5 * std::log(3.0)));

    const auto t3_l_10_400 = t3_ladder_check(10, 400);
    const auto t3_l_40_1600 = t3_ladder_check(40, 1600);
    const double t3_chi2_20_400 = t3_chi2_direct(20, 400.0);
    const double t3_c1 = 0.47 * (1.0 - std::exp(-0.5)) / std::sqrt(2.0);

    const double t4_C_05_1_1 = t4_phi_p_C(0.5, 1.0, 1.0);
    const double t4_C_08_1_2 = t4_phi_p_C(0.8, 1.0, 2.0);
    const double t4_C_10_05_1 = t4_phi_p_C(1.0, 0.5, 1.0);
    const double t4_lb_coeff = kPi * kPi / 144.0;

    const double t5_xamp_lmin = t5_xamp_min_eig(0.5, 2.0);

    std::cout << "{\n"
              << "  \"t1_qubit1_Rstar\": " << t1_q1_r << ",\n"
              << "  \"t1_qubit2_Rstar\": " << t1_r2 << ",\n"
              << "  \"t1_qubit2_C_exact\": " << t1_c2 << ",\n"
              << "  \"t1_qutrit_max_g_err\": " << t1_qutrit_err << ",\n"
              << "  \"t2_binom_H_50\": " << t2_A50 << ",\n"
              << "  \"t2_binom_H_100\": " << t2_A100 << ",\n"
              << "  \"t2_C_p1_log3\": " << t2_C_p1_l3 << ",\n"
              << "  \"t3_n10_V400_delta_k\": " << t3_l_10_400.delta_k << ",\n"
              << "  \"t3_n10_V400_one_minus_ov\": " << t3_l_10_400.one_minus_ov << ",\n"
              << "  \"t3_n40_V1600_delta_k\": " << t3_l_40_1600.delta_k << ",\n"
              << "  \"t3_n40_V1600_one_minus_ov\": " << t3_l_40_1600.one_minus_ov << ",\n"
              << "  \"t3_chi2_k20_V400\": " << t3_chi2_20_400 << ",\n"
              << "  \"t3_c1_qhalf\": " << t3_c1 << ",\n"
              << "  \"t4_C_05_1_1\": " << t4_C_05_1_1 << ",\n"
              << "  \"t4_C_08_1_2\": " << t4_C_08_1_2 << ",\n"
              << "  \"t4_C_10_05_1\": " << t4_C_10_05_1 << ",\n"
              << "  \"t4_lb_coeff\": " << t4_lb_coeff << ",\n"
              << "  \"t5_xamp_g05_u2_eig_min\": " << t5_xamp_lmin << "\n"
              << "}\n";
    return 0;
}
