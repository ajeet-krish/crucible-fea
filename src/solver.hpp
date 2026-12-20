#pragma once
#include "fea_types.hpp"
#include "sparse.hpp"
#include "preconditioners.hpp"
#include "runtime.hpp"
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <memory>

// ==========================================================================
// SOLVERS -- Cholesky direct + Conjugate Gradient iterative
// ==========================================================================

// ------------------------------------------------------------------
// Cholesky decomposition: K = L * L^T (for symmetric positive definite)
// Input: dense symmetric matrix, output: lower triangular L
// ------------------------------------------------------------------
struct CholeskySolver {
    int n = 0;
    std::vector<double> L;  // n*n, lower triangular (row-major)

    CholeskySolver() = default;

    // Factor K = L * L^T
    void factor(const DenseMatrix& K) {
        n = K.n;
        L.resize(n * n, 0.0);

        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double sum = 0.0;
                for (int k = 0; k < j; ++k) {
                    sum += L[i * n + k] * L[j * n + k];
                }
                if (i == j) {
                    double diag = K.at(i, i) - sum;
                    const double scale = std::max(std::abs(K.at(i, i)), 1e-300);
                    if (diag <= 0.0 || diag <= 1e-12 * scale)
                        throw std::runtime_error(
                            "Cholesky: matrix is singular or not SPD at row " + std::to_string(i) +
                            " (diag=" + std::to_string(diag) + ", Kii=" + std::to_string(K.at(i, i)) + ")");
                    L[i * n + j] = std::sqrt(diag);
                } else {
                    L[i * n + j] = (K.at(i, j) - sum) / L[j * n + j];
                }
            }
        }
    }

    // Solve L * y = b (forward substitution)
    std::vector<double> forward(const std::vector<double>& b) const {
        std::vector<double> y(n, 0.0);
        for (int i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int k = 0; k < i; ++k) {
                sum += L[i * n + k] * y[k];
            }
            y[i] = (b[i] - sum) / L[i * n + i];
        }
        return y;
    }

    // Solve L^T * x = y (back substitution)
    std::vector<double> backward(const std::vector<double>& y) const {
        std::vector<double> x(n, 0.0);
        for (int i = n - 1; i >= 0; --i) {
            double sum = 0.0;
            for (int k = i + 1; k < n; ++k) {
                sum += L[k * n + i] * x[k];
            }
            x[i] = (y[i] - sum) / L[i * n + i];
        }
        return x;
    }

    // Full solve: K * x = b
    std::vector<double> solve(const std::vector<double>& b) const {
        auto y = forward(b);
        return backward(y);
    }
};

// ------------------------------------------------------------------
// Conjugate Gradient solver (for large sparse SPD systems)
// Supports pluggable preconditioners via template parameter
// ------------------------------------------------------------------
struct CGSolver {
    int max_iter = 10000;
    double tol = 1e-10;

    CGSolver() = default;
    CGSolver(int maxit, double tolerance) : max_iter(maxit), tol(tolerance) {}

    struct Result {
        std::vector<double> x;
        int iterations = 0;
        double residual_norm = 0.0;
        bool converged = false;
        preconditioners::PreconditionerType prec_type =
            preconditioners::PreconditionerType::JACOBI;
    };

    // Solve K * x = b using preconditioned CG with a specific preconditioner.
    // An optional initial guess x0 is used by shift-invert modal iteration.
    template<typename Preconditioner>
    Result solve(const CSRMatrix& K, const std::vector<double>& b,
                 const Preconditioner& M,
                 const std::vector<double>* x0 = nullptr) const {
        int n = K.nrows;
        if (static_cast<int>(b.size()) != n)
            throw std::runtime_error("CG: dimension mismatch");

        // Initialize (all work vectors allocated once, reused every iteration)
        std::vector<double> x(n, 0.0);
        const bool have_guess = (x0 != nullptr && static_cast<int>(x0->size()) == n);
        if (have_guess) x = *x0;
        std::vector<double> r = b;
        if (have_guess) {
            K.multiply(x, r);
            for (int i = 0; i < n; ++i) r[i] = b[i] - r[i];
        }
        std::vector<double> z(n, 0.0);
        std::vector<double> p(n, 0.0);
        std::vector<double> Kp(n, 0.0);

        double b_norm = 0.0;
        for (int i = 0; i < n; ++i) b_norm += b[i] * b[i];
        b_norm = std::sqrt(b_norm);

        Result result;
        result.x = x;

        if (have_guess) {
            double r0 = 0.0;
            for (int i = 0; i < n; ++i) r0 += r[i] * r[i];
            r0 = std::sqrt(r0);
            if (b_norm > 0.0 ? (r0 / b_norm < tol) : (r0 < tol)) {
                result.residual_norm = r0;
                result.converged = true;
                return result;
            }
        }

        // z = M^{-1} * r
        M.apply(r, z);
        #pragma omp parallel for schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) p[i] = z[i];

        double rz = 0.0;
        for (int i = 0; i < n; ++i) rz += r[i] * z[i];

        for (int iter = 0; iter < max_iter; ++iter) {
            runtime::check_interrupt_now();

            K.multiply(p, Kp);
            double pKp = 0.0;
            for (int i = 0; i < n; ++i) pKp += p[i] * Kp[i];

            if (!std::isfinite(pKp) || pKp <= 0.0) break;

            const double alpha = rz / pKp;

            #pragma omp parallel for schedule(static) if(n >= 4096)
            for (int i = 0; i < n; ++i) {
                x[i] += alpha * p[i];
                r[i] -= alpha * Kp[i];
            }
            double r_norm_sq = 0.0;
            for (int i = 0; i < n; ++i) r_norm_sq += r[i] * r[i];
            const double r_norm = std::sqrt(r_norm_sq);

            result.iterations = iter + 1;
            result.residual_norm = r_norm;

            if (b_norm > 0.0 ? (r_norm / b_norm < tol) : (r_norm < tol)) {
                result.converged = true;
                result.x = x;
                return result;
            }

            // z = M^{-1} * r
            M.apply(r, z);

            double rz_new = 0.0;
            for (int i = 0; i < n; ++i) rz_new += r[i] * z[i];

            const double beta = (std::abs(rz) > 1e-300) ? (rz_new / rz) : 0.0;
            #pragma omp parallel for schedule(static) if(n >= 4096)
            for (int i = 0; i < n; ++i) {
                p[i] = z[i] + beta * p[i];
            }
            rz = rz_new;
        }

        result.x = x;
        return result;
    }

    // Convenience: solve with Jacobi preconditioner (backward compatible)
    Result solve(const CSRMatrix& K, const std::vector<double>& b) const {
        preconditioners::Jacobi M;
        M.setup(K);
        auto result = solve(K, b, M);
        result.prec_type = preconditioners::PreconditionerType::JACOBI;
        return result;
    }
};

// ------------------------------------------------------------------
// Optional Eigen3 sparse direct LDLT backend (implemented in crucible_fea.cpp)
// ------------------------------------------------------------------
bool has_eigen_backend();
std::vector<double> solve_eigen_ldlt(const CSRMatrix& K, const std::vector<double>& b);

class EigenLDLTFactor {
public:
    EigenLDLTFactor();
    ~EigenLDLTFactor();
    EigenLDLTFactor(EigenLDLTFactor&&) noexcept;
    EigenLDLTFactor& operator=(EigenLDLTFactor&&) noexcept;
    EigenLDLTFactor(const EigenLDLTFactor&) = delete;
    EigenLDLTFactor& operator=(const EigenLDLTFactor&) = delete;

    void factor(const CSRMatrix& K);
    std::vector<double> solve(const std::vector<double>& b) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
