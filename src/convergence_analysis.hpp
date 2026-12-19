#pragma once
#include <algorithm>
#include <cmath>
#include <string>

// ==========================================================================
// CONVERGENCE ANALYSIS -- observed order, Richardson extrapolation and GCI
// for three grids ordered coarse (1), medium (2), fine (3).
// ==========================================================================

namespace convergence_study {

struct Result {
    bool valid = false;
    bool monotonic = false;
    bool oscillatory = false;
    double observed_order = 0.0;
    double refinement_ratio_21 = 0.0;
    double refinement_ratio_32 = 0.0;
    double richardson_value = 0.0;
    double gci_fine_relative = 0.0;
    double gci_fine_absolute = 0.0;
    double relative_change_fine = 0.0;
    std::string reason;
};

// Solve (h2^p - h1^p) - ratio * (h3^p - h2^p) = 0 for p in [1e-6, 10].
inline bool solve_order(double h1, double h2, double h3, double ratio,
                        double& p_out, std::string& reason) {
    auto f = [&](double p) {
        const double h1p = std::pow(h1, p);
        const double h2p = std::pow(h2, p);
        const double h3p = std::pow(h3, p);
        return (h2p - h1p) - ratio * (h3p - h2p);
    };
    double p_lo = 1e-6;
    double p_hi = 10.0;
    double a = f(p_lo);
    double b = f(p_hi);
    if (!std::isfinite(a) || !std::isfinite(b)) {
        reason = "observed order equation produced non-finite values";
        return false;
    }
    if (a == 0.0) { p_out = p_lo; return true; }
    if (b == 0.0) { p_out = p_hi; return true; }
    if ((a > 0.0) == (b > 0.0)) {
        reason = "no positive observed order in [1e-6, 10] for the given meshes";
        return false;
    }
    for (int it = 0; it < 120; ++it) {
        const double mid = 0.5 * (p_lo + p_hi);
        const double m = f(mid);
        if (!std::isfinite(m)) {
            reason = "observed order equation failed";
            return false;
        }
        if ((m > 0.0) == (a > 0.0)) {
            p_lo = mid;
            a = m;
        } else {
            p_hi = mid;
            b = m;
        }
        if (p_hi - p_lo < 1e-12) break;
    }
    p_out = 0.5 * (p_lo + p_hi);
    return true;
}

inline Result compute(double f1, double h1, double f2, double h2, double f3, double h3,
                      double safety_factor = 1.25) {
    Result r;
    r.refinement_ratio_21 = h1 / h2;
    r.refinement_ratio_32 = h2 / h3;
    r.relative_change_fine = (std::abs(f3) > 1e-30)
                                 ? std::abs(f3 - f2) / std::abs(f3)
                                 : (std::abs(f3 - f2) > 1e-30 ? 1.0 : 0.0);
    if (!(h1 > h2 && h2 > h3 && h3 > 0.0) ||
        !std::isfinite(f1) || !std::isfinite(f2) || !std::isfinite(f3)) {
        r.reason = "levels must have finite values and strictly decreasing positive h (coarse, medium, fine)";
        return r;
    }
    const double e21 = f2 - f1;
    const double e32 = f3 - f2;
    if (std::abs(e21) < 1e-30 || std::abs(e32) < 1e-30) {
        r.reason = "zero or negligible difference between levels; observed order is indeterminate";
        r.monotonic = true;
        return r;
    }
    r.monotonic = (e21 * e32 > 0.0);
    if (!r.monotonic) {
        r.oscillatory = true;
        r.reason = "non-monotonic convergence between coarse, medium and fine levels";
        return r;
    }
    const double ratio = e21 / e32;
    double p = 0.0;
    std::string order_reason;
    if (!solve_order(h1, h2, h3, ratio, p, order_reason)) {
        r.reason = order_reason;
        return r;
    }
    if (!(p > 0.0) || !std::isfinite(p)) {
        r.reason = "observed order is not positive and finite";
        return r;
    }
    r.observed_order = p;
    const double r32p = std::pow(r.refinement_ratio_32, p);
    const double denom = r32p - 1.0;
    if (!(denom > 1e-12) || !std::isfinite(denom)) {
        r.reason = "GCI denominator is zero or non-finite (refinement ratio or order too small)";
        return r;
    }
    r.richardson_value = f3 + (f3 - f2) / denom;
    r.gci_fine_absolute = safety_factor * std::abs(e32) / denom;
    if (std::abs(f3) <= 1e-30) {
        r.reason = "finest value is zero; relative GCI is undefined";
        return r;
    }
    r.gci_fine_relative = r.gci_fine_absolute / std::abs(f3);
    if (!std::isfinite(r.richardson_value) || !std::isfinite(r.gci_fine_relative) ||
        !std::isfinite(r.gci_fine_absolute)) {
        r.reason = "GCI computation produced non-finite values";
        return r;
    }
    r.valid = true;
    if (r.reason.empty()) r.reason = "monotonic convergence within the fitted asymptotic model";
    return r;
}

}  // namespace convergence_study
