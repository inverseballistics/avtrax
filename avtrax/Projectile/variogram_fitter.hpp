#include <Eigen/Dense>
#include <vector>
#include <limits>
#include <cmath>
#include <functional>
#include <algorithm>
#include <iostream>

namespace avtrax {

    struct VarioBin {
        double h;       // bin center (lag)
        double gamma;   // empirical semivariogram at h
        int    nPairs;  // number of pairs used
    };

    struct SphericalFit {
        double sill;    // fixed sill S
        double nugget;  // c0
        double range;   // a
        // spherical model gamma(h)
        double gamma_of(double h) const {
            if (h <= 0.0) return nugget;
            if (h >= range) return sill;
            const double t = h / range;
            const double m = 1.5 * t - 0.5 * t * t * t;     // spherical basis in [0,1]
            return nugget + (sill - nugget) * m;
        }
        // covariance C(h) = sill - gamma(h)
        double cov_of(double h) const {
            return sill - gamma_of(h);
        }
    };

    /* Weighted LS fit of spherical variogram with fixed sill.
       - bins: empirical (h_k, gamma_k, N_k)
       - sill: target sill S (e.g., sample variance of apogee or residuals)
       - Hmax: maximum IV-space lag (your H())
       - force_range_eq_H: if true, set range=a=Hmax (plateau exactly at H)
       - minPairs: ignore bins with < minPairs pairs
       - wfun: weight per bin (default: N_k; you can use Cressie weights if you want)
    */
    SphericalFit fit_spherical_variogram(
        const std::vector<VarioBin>& bins,
        double sill,
        double Hmax,
        bool force_range_eq_H = false,
        int   minPairs = 10,
        std::function<double(const VarioBin&)> wfun = [](const VarioBin& b) { return std::max(1, b.nPairs); }
    ) {
        // Keep only valid bins
        std::vector<VarioBin> B;
        B.reserve(bins.size());
        for (auto& b : bins) {
            if (b.nPairs >= minPairs && std::isfinite(b.gamma) && b.h >= 0.0 && b.h <= Hmax) {
                B.push_back(b);
            }
        }
        if (B.size() < 3) {
            throw std::runtime_error("Not enough valid bins to fit variogram.");
        }

        // Helper: for given range 'a', compute closed-form optimal nugget c0 and LS loss
        auto loss_for_range = [&](double a, double& c0_out)->double {
            // basis m_k(a) = spherical factor in [0,1]
            double num = 0.0, den = 0.0;
            for (const auto& b : B) {
                const double w = wfun(b);
                const double h = b.h;
                const double mk = (h >= a) ? 1.0 : (1.5 * (h / a) - 0.5 * std::pow(h / a, 3));
                const double one_minus_m = (1.0 - mk);
                // gamma_model = c0*(1-mk) + sill*mk
                // minimize sum w (gamma_model - gamma)^2 w.r.t c0 -> closed form:
                num += w * ((b.gamma - sill * mk) * one_minus_m);
                den += w * (one_minus_m * one_minus_m);
            }
            double c0 = (den > 0.0) ? (num / den) : 0.0;
            // clamp nugget to [0, sill)
            c0 = std::max(0.0, std::min(c0, 0.99 * sill));
            c0_out = c0;

            // Compute LS loss
            double L = 0.0;
            for (const auto& b : B) {
                const double w = wfun(b);
                const double h = b.h;
                const double mk = (h >= a) ? 1.0 : (1.5 * (h / a) - 0.5 * std::pow(h / a, 3));
                const double ghat = c0 * (1.0 - mk) + sill * mk;
                const double r = ghat - b.gamma;
                L += w * r * r;
            }
            return L;
        };

        // Search for best range 'a' in [a_min, Hmax]
        double best_a = Hmax;
        double best_c0 = 0.1 * sill;
        double best_L = std::numeric_limits<double>::infinity();

        if (force_range_eq_H) {
            double c0; best_L = loss_for_range(Hmax, c0);
            best_a = Hmax; best_c0 = c0;
        }
        else {
            // bracket and golden-section search
            const double a_min = std::max(1e-6, 0.2 * Hmax);
            const double a_max = Hmax;
            // simple coarse grid to seed
            const int G = 20;
            double a_lo = a_min, a_hi = a_max;
            for (int i = 0; i <= G; i++) {
                double a = a_min + (a_max - a_min) * double(i) / double(G);
                double c0, L = loss_for_range(a, c0);
                if (L < best_L) { best_L = L; best_a = a; best_c0 = c0; }
            }
            // refine with golden-section
            auto f = [&](double a)->double { double c0; return loss_for_range(a, c0); };
            double gr = (std::sqrt(5.0) - 1.0) / 2.0;
            double aL = std::max(a_min, best_a - 0.3 * (a_max - a_min));
            double aR = std::min(a_max, best_a + 0.3 * (a_max - a_min));
            double c = aR - gr * (aR - aL);
            double d = aL + gr * (aR - aL);
            for (int it = 0; it < 40; ++it) {
                double Lc = f(c), Ld = f(d);
                if (Lc < Ld) { aR = d; d = c; c = aR - gr * (aR - aL); }
                else { aL = c; c = d; d = aL + gr * (aR - aL); }
            }
            double c0L, LL = loss_for_range((aL + aR) / 2, c0L);
            if (LL < best_L) { best_L = LL; best_a = (aL + aR) / 2; best_c0 = c0L; }
        }

        SphericalFit fit{ sill, best_c0, best_a };
        return fit;
    }
}