#include "solver_backend.hpp"
#ifdef CRUCIBLE_HAS_MUMPS
#include <dmumps_c.h>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

class MumpsFactor : public solver_backend::Factor {
public:
    ~MumpsFactor() override {
        terminate();
    }

    void factor(const CSRMatrix& K) override {
        terminate();
        if (K.nrows <= 0) throw std::runtime_error("mumps backend: empty matrix");
        n_ = K.nrows;
        std::memset(&id_, 0, sizeof(id_));
        irn_.clear();
        jcn_.clear();
        a_.clear();
        irn_.reserve(K.values.size());
        jcn_.reserve(K.values.size());
        a_.reserve(K.values.size());
        // MUMPS symmetric positive definite mode (sym=1) expects one
        // triangular part only; the stiffness matrix is symmetric so store
        // its lower triangle with 1-based coordinate indices.
        for (int i = 0; i < K.nrows; ++i) {
            for (int k = K.row_ptr[static_cast<size_t>(i)];
                 k < K.row_ptr[static_cast<size_t>(i + 1)]; ++k) {
                const int j = K.col_ind[static_cast<size_t>(k)];
                if (j > i) continue;
                irn_.push_back(static_cast<MUMPS_INT>(i + 1));
                jcn_.push_back(static_cast<MUMPS_INT>(j + 1));
                a_.push_back(K.values[static_cast<size_t>(k)]);
            }
        }
        if (a_.empty()) throw std::runtime_error("mumps backend: matrix has no entries");
        rhs_.assign(static_cast<size_t>(n_), 0.0);

        // MUMPS job=-1 initializes default parameters and clears problem
        // fields, so specify the matrix and controls after that call.
        id_.comm_fortran = -987654;  // sequential libseq build
        id_.sym = 1;                 // symmetric positive definite
        id_.par = 1;
        id_.job = -1;
        dmumps_c(&id_);
        if (id_.infog[0] < 0 || id_.info[0] < 0) {
            const int code = id_.info[0] < 0 ? id_.info[0] : id_.infog[0];
            terminate();
            throw std::runtime_error("mumps backend initialization failed (info=" +
                                     std::to_string(code) + ")");
        }

        id_.icntl[0] = -1;           // suppress error output
        id_.icntl[1] = -1;           // suppress diagnostic output
        id_.icntl[2] = -1;           // suppress global info
        id_.icntl[3] = 0;            // print level
        id_.n = n_;
        id_.nnz = static_cast<MUMPS_INT8>(a_.size());
        id_.nrhs = 1;
        id_.lrhs = n_;
        id_.irn = irn_.data();
        id_.jcn = jcn_.data();
        id_.a = a_.data();
        id_.rhs = rhs_.data();
        id_.job = 4;  // analysis and factorization
        dmumps_c(&id_);
        if (id_.infog[0] < 0 || id_.info[0] < 0) {
            const int code = id_.info[0] < 0 ? id_.info[0] : id_.infog[0];
            terminate();
            throw std::runtime_error("mumps backend factorization failed (info=" +
                                     std::to_string(code) + ")");
        }
        initialized_ = true;
    }

    std::vector<double> solve(const std::vector<double>& b) override {
        if (static_cast<int>(b.size()) != n_) {
            throw std::runtime_error("mumps backend dimension mismatch");
        }
        if (!initialized_) throw std::runtime_error("mumps backend is not factored");
        for (int i = 0; i < n_; ++i) rhs_[static_cast<size_t>(i)] = b[static_cast<size_t>(i)];
        id_.rhs = rhs_.data();
        id_.job = 3;  // solve
        dmumps_c(&id_);
        if (id_.infog[0] < 0 || id_.info[0] < 0) {
            const int code = id_.info[0] < 0 ? id_.info[0] : id_.infog[0];
            throw std::runtime_error("mumps backend solve failed (info=" +
                                     std::to_string(code) + ")");
        }
        return rhs_;
    }

private:
    void terminate() {
        if (initialized_) {
            id_.job = -2;
            dmumps_c(&id_);
            initialized_ = false;
        }
    }

    DMUMPS_STRUC_C id_{};
    std::vector<MUMPS_INT> irn_;
    std::vector<MUMPS_INT> jcn_;
    std::vector<double> a_;
    std::vector<double> rhs_;
    int n_ = 0;
    bool initialized_ = false;
};

std::unique_ptr<solver_backend::Factor> make_mumps() {
    return std::make_unique<MumpsFactor>();
}

}  // namespace

void register_mumps_backend() {
    solver_backend::Info info;
    info.name = "mumps";
    info.license = "CeCILL-C (optional external library; not bundled)";
    info.determinism = "dynamic multifrontal scheduling and threaded BLAS may change rounding; fixed ordering and thread policy required for bitwise hashes";
    info.threaded = true;
    solver_backend::register_backend(info, &make_mumps);
}
#endif
