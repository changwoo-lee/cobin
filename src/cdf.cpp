#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <map>
#include <memory>
#include <vector>
#include "cdf-weights.h"

namespace {
const double neg_inf = -std::numeric_limits<double>::infinity();

double add_logs(double x, double y) {
    if (x == neg_inf) return y;
    if (y == neg_inf) return x;
    if (x < y) std::swap(x, y);
    return x + std::log1p(std::exp(y - x));
}

struct Spline {
    int n;
    std::vector<double> coef; // log Bernstein coefficients, interval-major
    explicit Spline(int order) : n(order) {}
};

// M_m(x) = [x M_{m-1}(x) + (m-x) M_{m-1}(x-1)]/(m-1).
// Multiplication by the two linear factors preserves nonnegative Bernstein
// coefficients. Row scaling prevents the factorial-sized edge coefficients
// from underflowing. Beyond order 1000, use log arithmetic throughout, since
// even coefficients within a single scaled row can span more than 300 digits.
std::shared_ptr<Spline> build_spline(int n) {
    std::vector<double> previous(1, 1.0), scales(1, 0.0);
    bool logarithmic = false;
    for (int m = 2; m <= n; ++m) {
        Rcpp::checkUserInterrupt();
        const int d = m - 1;
        if (m == 1001) {
            for (int j = 0; j < d; ++j)
                for (int i = 0; i < d; ++i) {
                    double &v = previous[static_cast<size_t>(j) * d + i];
                    v = v > 0 ? std::log(v) : neg_inf;
                }
            logarithmic = true;
        }
        std::vector<double> next(static_cast<size_t>(m) * m,
                                 logarithmic ? neg_inf : 0.0);
        std::vector<double> new_scales(m, 0.0);
        for (int j = 0; j <= (m - 1) / 2; ++j) {
            const double sa = j < d ? scales[j] : neg_inf;
            const double sb = j > 0 ? scales[j - 1] : neg_inf;
            const double scale = std::max(sa, sb);
            const double fa = j < d ? std::exp(sa - scale) : 0;
            const double fb = j > 0 ? std::exp(sb - scale) : 0;
            double maximum = logarithmic ? neg_inf : 0.0;
            for (int i = 0; i < m; ++i) {
                double value = logarithmic ? neg_inf : 0.0;
                for (int side = 0; side < 2; ++side) {
                    const int r = i - side;
                    if (r < 0 || r >= d) continue;
                    const double degree_weight = side ? i : d - i;
                    const double wa = degree_weight * (j + side) / (double(d) * d);
                    const double wb = degree_weight * (m - j - side) / (double(d) * d);
                    if (j < d && wa > 0) {
                        const double v = previous[static_cast<size_t>(j) * d + r];
                        if (logarithmic) value = add_logs(value, std::log(wa) + (sa - scale) + v);
                        else value += wa * fa * v;
                    }
                    if (j > 0 && wb > 0) {
                        const double v = previous[static_cast<size_t>(j - 1) * d + r];
                        if (logarithmic) value = add_logs(value, std::log(wb) + (sb - scale) + v);
                        else value += wb * fb * v;
                    }
                }
                next[static_cast<size_t>(j) * m + i] = value;
                maximum = std::max(maximum, value);
            }
            if (logarithmic) {
                new_scales[j] = scale + maximum;
                for (int i = 0; i < m; ++i)
                    next[static_cast<size_t>(j) * m + i] -= maximum;
            } else {
                new_scales[j] = scale + std::log(maximum);
                for (int i = 0; i < m; ++i)
                    next[static_cast<size_t>(j) * m + i] /= maximum;
            }
            const int mirror = m - 1 - j;
            new_scales[mirror] = new_scales[j];
            if (mirror != j)
                for (int i = 0; i < m; ++i)
                    next[static_cast<size_t>(mirror) * m + i] =
                        next[static_cast<size_t>(j) * m + m - 1 - i];
        }
        previous.swap(next);
        scales.swap(new_scales);
    }
    if (!logarithmic)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                double &v = previous[static_cast<size_t>(j) * n + i];
                v = v > 0 ? std::log(v) + scales[j] : neg_inf;
            }
    if (logarithmic)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
                previous[static_cast<size_t>(j) * n + i] += scales[j];
    std::shared_ptr<Spline> result(new Spline(n));
    result->coef.swap(previous);
    return result;
}

// A bounded cache matters for pmicobin(), which visits many different orders.
std::shared_ptr<Spline> spline_for(int n) {
    static std::map<int, std::shared_ptr<Spline> > cache;
    static std::deque<int> recent;
    static size_t bytes = 0;
    const size_t limit = 64 * 1024 * 1024;
    std::map<int, std::shared_ptr<Spline> >::iterator found = cache.find(n);
    if (found != cache.end()) {
        recent.erase(std::find(recent.begin(), recent.end(), n));
        recent.push_back(n);
        return found->second;
    }
    std::shared_ptr<Spline> result = build_spline(n);
    const size_t size = result->coef.size() * sizeof(double);
    if (size <= limit) {
        while (!recent.empty() && bytes + size > limit) {
            const int old = recent.front();
            bytes -= cache[old]->coef.size() * sizeof(double);
            cache.erase(old);
            recent.pop_front();
        }
        cache[n] = result;
        recent.push_back(n);
        bytes += size;
    }
    return result;
}

struct Cdf {
    int n;
    double a, normalizer;
    const std::vector<double>& coef;
    std::vector<double> mass, prefix, suffix;

    Cdf(const Spline& spline, double tilt) : n(spline.n), a(tilt),
        coef(spline.coef), mass(n), prefix(n + 1, neg_inf),
        suffix(n + 1, neg_inf) {
        const std::vector<double> weights = cobin_cdf::log_weights(n, a);
        for (int j = 0; j < n; ++j) {
            double v = neg_inf;
            for (int i = 0; i < n; ++i)
                v = add_logs(v, coef[static_cast<size_t>(j) * n + i] + weights[i]);
            mass[j] = v - a * j;
            prefix[j + 1] = add_logs(prefix[j], mass[j]);
        }
        for (int j = n - 1; j >= 0; --j)
            suffix[j] = add_logs(suffix[j + 1], mass[j]);
        // Normalize the positive interval masses, rather than subtracting two
        // large log partition terms for strongly concentrated distributions.
        normalizer = prefix[n];
        if (!std::isfinite(normalizer)) Rcpp::stop("CDF normalization failed");
    }

    double partial(int j, double left, double right, bool lower) const {
        const double length = lower ? left : right;
        if (length <= 0) return neg_inf;
        if (length >= 1) return mass[j];
        const double log_left = left <= 0.5 ? std::log(left) : std::log1p(-right);
        const double log_right = right <= 0.5 ? std::log(right) : std::log1p(-left);
        std::vector<double> work(coef.begin() + static_cast<size_t>(j) * n,
                                 coef.begin() + static_cast<size_t>(j + 1) * n);
        const double coefficient_scale = *std::max_element(work.begin(), work.end());
        for (int i = 0; i < n; ++i) work[i] -= coefficient_scale;
        std::vector<double> restricted(n);
        restricted[lower ? 0 : n - 1] = work[lower ? 0 : n - 1];
        // de Casteljau subdivision in log coordinates retains tiny endpoint
        // coefficients that would underflow before exponential tilting.
        for (int level = 1; level < n; ++level) {
            for (int i = 0; i < n - level; ++i)
                work[i] = add_logs(log_right + work[i], log_left + work[i + 1]);
            restricted[lower ? level : n - 1 - level] = work[lower ? 0 : n - 1 - level];
        }
        const std::vector<double> weights = cobin_cdf::log_weights(n, a * length);
        double value = neg_inf;
        for (int i = 0; i < n; ++i)
            value = add_logs(value, restricted[i] + weights[i]);
        return (lower ? log_left : log_right) + value + coefficient_scale - a * j - (lower ? 0 : a * left);
    }

    double tail(int j, double left, double right, bool lower) const {
        return add_logs(lower ? prefix[j] : suffix[j + 1],
                        partial(j, left, right, lower)) - normalizer;
    }
};

double negative_mean(double a) {
    if (a < 0.1) {
        const double aa = a * a;
        return 0.5 - a * (1.0 / 12 - aa * (1.0 / 720 - aa * (1.0 / 30240 - aa / 1209600)));
    }
    return 1 / a - std::exp(-a) / (-std::expm1(-a));
}

double continuous_bernoulli(double q, double theta) {
    const double a = std::abs(theta);
    if (a < 1e-5) {
        const double x = theta * q;
        const double num = 1 + x * (0.5 + x * (1.0 / 6 + x / 24));
        const double den = 1 + theta * (0.5 + theta * (1.0 / 6 + theta / 24));
        return q * (num / den);
    }
    const double t = a * q;
    const double log_num = t > 1e-5 ? std::log(-std::expm1(-t)) :
        std::log(a) + std::log(q) + std::log1p(t * (-0.5 + t / 6));
    return std::exp(log_num - std::log(-std::expm1(-a)) -
                    (theta > 0 ? a * (1 - q) : 0));
}
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector pcobin_spline_cpp(Rcpp::NumericVector q, double theta, int n) {
    Rcpp::NumericVector answer(q.size());
    bool interior = false;
    for (R_xlen_t i = 0; i < q.size(); ++i) {
        if (Rcpp::NumericVector::is_na(q[i])) answer[i] = q[i];
        else if (q[i] == 0 || q[i] == 1) answer[i] = q[i];
        else if (n == 1) answer[i] = continuous_bernoulli(q[i], theta);
        else interior = true;
    }
    if (!interior) return answer;
    const double a = std::abs(theta);
    // For negative tilt the variables are exponentials conditioned to be <=1.
    // The probability of excluding any of n unconditioned variables is at
    // most n*exp(-a). Only use their gamma sum when that bound is below half
    // the smallest representable positive double, including subnormals. This
    // also avoids forming and cancelling enormous log scales at extreme tilt.
    if (a > std::log(double(n)) -
            std::log(std::numeric_limits<double>::denorm_min()) + 2.0) {
        for (R_xlen_t k = 0; k < q.size(); ++k) {
            if (Rcpp::NumericVector::is_na(q[k]) || q[k] == 0 || q[k] == 1) continue;
            const double distance = theta < 0 ? q[k] : 1 - q[k];
            answer[k] = R::pgamma(a * (n * distance), n, 1.0, theta < 0, false);
        }
        return answer;
    }
    const double mean = negative_mean(a);
    const std::shared_ptr<Spline> spline = spline_for(n);
    const Cdf cdf(*spline, a);
    for (R_xlen_t k = 0; k < q.size(); ++k) {
        const double qi = q[k];
        if (Rcpp::NumericVector::is_na(qi) || qi == 0 || qi == 1) continue;
        if (k % 32 == 0) Rcpp::checkUserInterrupt();
        // The first interval has one polynomial term. This exact gamma CDF
        // also avoids cancellation of log scales at extreme negative theta.
        const double x = n * qi;
        if (theta < 0 && a >= 0.5 && x <= 1) {
            const double log_z = a < 0.5 ? std::log(-std::expm1(-a)) : std::log1p(-std::exp(-a));
            const double log_p = R::pgamma(a * x, n, 1.0, true, true) - n * log_z;
            // For tiny a*x the product can underflow: the spline path retains
            // q on the log scale without forming that product.
            if (a * x > 0 && std::isfinite(log_p)) {
                answer[k] = std::exp(std::min(0.0, log_p));
                continue;
            }
        }
        int j;
        double left, right;
        // Form the small distance to the nearest endpoint first. Computing
        // n-n*q would lose accuracy for sharply concentrated distributions.
        if (qi <= 0.5) {
            const double z = n * qi;
            j = std::min(n - 1, static_cast<int>(std::floor(z)));
            left = z - j;
            right = 1 - left;
        } else {
            const double z = n * (1 - qi);
            const int from_right = std::min(n - 1, static_cast<int>(std::floor(z)));
            j = n - 1 - from_right;
            right = z - from_right;
            left = 1 - right;
        }
        bool requested_lower = theta <= 0;
        if (theta > 0) {
            j = n - 1 - j;
            std::swap(left, right);
        }
        const bool evaluate_lower = theta <= 0 ? qi <= mean : (1 - qi) <= mean;
        double log_p = cdf.tail(j, left, right, evaluate_lower);
        if (!std::isfinite(log_p) && log_p != neg_inf)
            Rcpp::stop("Nonfinite spline CDF calculation");
        if (log_p > 1e-10) Rcpp::stop("Spline CDF probability exceeds one");
        log_p = std::min(0.0, log_p);
        answer[k] = requested_lower == evaluate_lower ? std::exp(log_p) : -std::expm1(log_p);
    }
    return answer;
}
