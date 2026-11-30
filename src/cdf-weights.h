#ifndef COBIN_CDF_WEIGHTS_H
#define COBIN_CDF_WEIGHTS_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cobin_cdf {

// log integral_0^1 exp(-t*u) du, including the removable limit at t = 0.
inline double log_exponential_mass(double t) {
    if (t == 0.0) return 0.0;
    if (t <= 1.0) return std::log(-std::expm1(-t) / t);
    return std::log(-std::expm1(-t)) - std::log(t);
}

// Normalize relative log weights using the known sum of all Bernstein bases.
inline void normalize_log_weights(std::vector<double>& values, double t) {
    const double maximum = *std::max_element(values.begin(), values.end());
    double total = 0.0;
    double correction = 0.0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        values[i] -= maximum;
        const double increment = std::exp(values[i]) - correction;
        const double updated = total + increment;
        correction = (updated - total) - increment;
        total = updated;
    }
    const double offset = log_exponential_mass(t) - std::log(total);
    for (std::size_t i = 0; i < values.size(); ++i) values[i] += offset;
}

// W_i = integral_0^1 exp(-t*u) B_{i,n-1}(u) du, i = 0,...,n-1.
//
// For t < n-1, Kummer's transformation gives
//   W_i = exp(-t) M(n-i,n+1,t)/n,
// whose power series has only positive terms (DLMF 13.2.2 and 13.2.39).
// For t >= n-1, DLMF 13.3.1 yields a positive backward recurrence:
//   W_{i-1} = ((n+t-2*i-1) W_i + (i+1) W_{i+1})/(n-i).
// Its boundary ratio W_n/W_{n-1} is Poisson(n;t)/P(Gamma(n,1)<=t).
// Rmath supplies both boundary probabilities on the log scale. Evaluating
// ratios and normalizing their sum avoids cancellation of n*log(t) at large t.
inline std::vector<double> log_weights(int n, double t) {
    if (n < 1 || !std::isfinite(t) || t < 0.0)
        Rcpp::stop("invalid exponential spline weight parameters");
    std::vector<double> values(static_cast<std::size_t>(n), 0.0);
    if (t == 0.0) {
        std::fill(values.begin(), values.end(), -std::log(static_cast<double>(n)));
        return values;
    }
    if (n == 1) {
        values[0] = log_exponential_mass(t);
        return values;
    }

    if (t >= n - 1.0) {
        const double log_boundary = R::dpois(static_cast<double>(n), t, true) -
            R::pgamma(t, static_cast<double>(n), 1.0, true, true);
        double next_ratio = std::exp(log_boundary);
        if (!std::isfinite(next_ratio))
            Rcpp::stop("could not initialize exponential spline weights");
        for (int i = n - 1; i >= 1; --i) {
            // This arrangement keeps every summand nonnegative at t=n-1.
            const double denominator = t - (n - 1.0) +
                2.0 * (n - 1 - i) + (i + 1.0) * next_ratio;
            next_ratio = (n - i) / denominator;
            if (!(next_ratio > 0.0) || !std::isfinite(next_ratio))
                Rcpp::stop("could not evaluate exponential spline weight ratios");
            values[static_cast<std::size_t>(i)] = std::log(next_ratio);
            if ((i & 255) == 0) Rcpp::checkUserInterrupt();
        }
        double cumulative = 0.0;
        double correction = 0.0;
        for (int i = 1; i < n; ++i) {
            const double increment = values[static_cast<std::size_t>(i)] - correction;
            const double updated = cumulative + increment;
            correction = (updated - cumulative) - increment;
            cumulative = updated;
            values[static_cast<std::size_t>(i)] = cumulative;
        }
    } else {
        // Per-component scaling avoids exp(-t) underflow and exp(t) overflow;
        // compensated summation retains small positive contributions.
        std::vector<double> term(static_cast<std::size_t>(n), 1.0);
        std::vector<double> total(static_cast<std::size_t>(n), 1.0);
        std::vector<double> correction(static_cast<std::size_t>(n), 0.0);
        std::vector<double> log_scale(static_cast<std::size_t>(n), 0.0);
        const double tolerance = 2e-16;
        const long long maximum_steps = 10000LL + 4LL * n;
        bool converged = false;
        for (long long k = 1; k <= maximum_steps; ++k) {
            double largest_relative_term = 0.0;
            for (int i = 0; i < n; ++i) {
                const std::size_t index = static_cast<std::size_t>(i);
                term[index] *= (t / static_cast<double>(k)) *
                    ((n - i + k - 1.0) / (n + k));
                const double increment = term[index] - correction[index];
                const double updated = total[index] + increment;
                correction[index] = (updated - total[index]) - increment;
                total[index] = updated;
                if (total[index] > 1e200) {
                    const double scale = total[index];
                    term[index] /= scale;
                    correction[index] /= scale;
                    log_scale[index] += std::log(scale);
                    total[index] = 1.0;
                }
                largest_relative_term = std::max(largest_relative_term,
                                                term[index] / total[index]);
            }
            // Each subsequent term ratio is <= r=t/(k+1). Thus the entire
            // unsummed tail is bounded by term_k*r/(1-r), componentwise.
            if (k + 1.0 > t &&
                largest_relative_term * (t / (k + 1.0 - t)) <= tolerance) {
                converged = true;
                break;
            }
            if ((k & 255) == 0) Rcpp::checkUserInterrupt();
        }
        if (!converged) Rcpp::stop("exponential spline weight series did not converge");
        for (int i = 0; i < n; ++i) {
            const std::size_t index = static_cast<std::size_t>(i);
            values[index] = std::log(total[index]) + log_scale[index];
        }
    }
    normalize_log_weights(values, t);
    for (std::size_t i = 0; i < values.size(); ++i)
        if (!std::isfinite(values[i]))
            Rcpp::stop("nonfinite exponential spline weights");
    return values;
}

} // namespace cobin_cdf

#endif
