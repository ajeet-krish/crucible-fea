#include "solver_backend.hpp"
#ifdef CRUCIBLE_HAS_CHOLMOD
#include <Eigen/CholmodSupport>
#include <Eigen/Sparse>
#include <stdexcept>
#include <vector>

namespace {

class CholmodFactor : public solver_backend::Factor {
public:
    void factor(const CSRMatrix& K) override {
        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(K.values.size());
        for (int i = 0; i < K.nrows; ++i) {
            for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
                triplets.emplace_back(i, K.col_ind[k], K.values[k]);
            }
        }
        Eigen::SparseMatrix<double> A(K.nrows, K.nrows);
        A.setFromTriplets(triplets.begin(), triplets.end());
        A.makeCompressed();
        solver_.compute(A);
        if (solver_.info() != Eigen::Success) {
            throw std::runtime_error("cholmod backend factorization failed");
        }
        n_ = K.nrows;
    }

    std::vector<double> solve(const std::vector<double>& b) override {
        if (static_cast<int>(b.size()) != n_) {
            throw std::runtime_error("cholmod backend dimension mismatch");
        }
        Eigen::VectorXd rhs(n_);
        for (int i = 0; i < n_; ++i) rhs[i] = b[i];
        Eigen::VectorXd sol = solver_.solve(rhs);
        if (solver_.info() != Eigen::Success) {
            throw std::runtime_error("cholmod backend solve failed");
        }
        std::vector<double> out(static_cast<size_t>(n_));
        for (int i = 0; i < n_; ++i) out[static_cast<size_t>(i)] = sol[i];
        return out;
    }

private:
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> solver_;
    int n_ = 0;
};

std::unique_ptr<solver_backend::Factor> make_cholmod() {
    return std::make_unique<CholmodFactor>();
}

}  // namespace

void register_cholmod_backend() {
    solver_backend::Info info;
    info.name = "cholmod";
    info.license = "LGPL-2.1-or-later CHOLMOD core modules (optional external library; not bundled)";
    info.determinism = "supernodal BLAS/OpenMP ordering may change rounding; fixed ordering and thread policy required for bitwise hashes";
    info.threaded = true;
    solver_backend::register_backend(info, &make_cholmod);
}
#endif
