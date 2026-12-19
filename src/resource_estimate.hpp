#pragma once
#include "fea_types.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>

// ==========================================================================
// RESOURCE ESTIMATOR -- predict DOFs, nonzeros and peak memory before a solve
//
// Estimates are conservative. Calibrated against measured peak RSS on shipped
// T10 cases:
//   Lug bracket    (8,664 DOF)  measured ~107 MB (solver) / ~143 MB (CLI), estimate ~191 MB
//   Nozzle         (10,941 DOF) measured ~150 MB, estimate ~235 MB
//   Regen chamber  (30,906 DOF) measured ~561 MB, estimate ~1,000 MB
// The documented margin is up to 1.8x measured peak on those cases. Report and
// plot rendering after the solve adds a bounded working set (one canvas plus
// HTML text) that remains below this estimate for the shipped cases.
// ==========================================================================

namespace resources {

inline constexpr long long BASE_PROCESS_BYTES = 64LL * 1024LL * 1024LL;

struct Estimate {
    long long nodes = 0;
    long long elements = 0;
    long long dofs = 0;
    long long triplets = 0;            // entries appended during assembly
    long long nnz_est = 0;             // compressed CSR nonzeros estimate
    long long assembly_bytes = 0;      // per-thread buffers + COO + sort copy
    long long csr_bytes = 0;           // values + col_ind + row_ptr
    long long cg_bytes = 0;            // CG vectors + preconditioner storage
    long long dense_cholesky_bytes = 0;
    long long eigen_ldlt_bytes = 0;
    double eigen_fill_ratio = 0.0;

    long long solver_workspace_bytes(LinearSolverType solver) const {
        switch (solver) {
            case LinearSolverType::CHOLESKY_DENSE:
                return dense_cholesky_bytes;
            case LinearSolverType::EIGEN_LDLT:
                return eigen_ldlt_bytes;
            case LinearSolverType::CG:
            case LinearSolverType::AUTO:
            default:
                return cg_bytes;
        }
    }

    long long peak_bytes(LinearSolverType solver, int threads = 1) const {
        (void)threads;
        // Assembly buffers and solver workspace do not coexist with the
        // element matrices; peak is the larger of the two phases.
        long long assembly_phase = assembly_bytes + csr_bytes;
        long long solver_workspace = solver_workspace_bytes(solver);
        long long solve_phase = csr_bytes + solver_workspace;
        return BASE_PROCESS_BYTES + std::max(assembly_phase, solve_phase);
    }
};

inline Estimate estimate_mesh(const Mesh& m) {
    Estimate e;
    e.nodes = m.num_nodes();
    const int dim = m.effective_dim();
    e.dofs = static_cast<long long>(m.num_dofs());
    e.elements = static_cast<long long>(m.num_quads()) + m.num_quad8s() +
                 m.num_tris() + m.num_bars() + m.num_hexes() +
                 m.num_tets() + m.num_tet10s();

    long long max_cols = 0;
    auto add_elements = [&](long long count, long long dofs_per_elem, long long cols_per_dof) {
        if (count <= 0) return;
        e.triplets += count * dofs_per_elem * dofs_per_elem;
        max_cols = std::max(max_cols, cols_per_dof);
    };

    add_elements(m.num_quads(), 8, 22);
    add_elements(m.num_quad8s(), 16, 45);
    add_elements(m.num_tris(), 6, 12);
    add_elements(m.num_bars(), 4, 8);
    add_elements(m.num_hexes(), 24, 90);
    add_elements(m.num_tets(), 12, 40);
    add_elements(m.num_tet10s(), 30, 75);

    // Tie springs / point masses add a handful of entries.
    const long long extra = static_cast<long long>(m.springs.size() + m.point_masses.size());
    e.triplets += extra * 16;
    max_cols = std::max(max_cols, 8LL);

    // Fallback for empty meshes: one diagonal per DOF.
    if (e.triplets == 0 && e.dofs > 0) {
        e.triplets = e.dofs;
        max_cols = 1;
    }

    // Compressed nonzeros estimated from total DOFs times the expected
    // neighbors per row for the dominant element order, capped by triplets.
    e.nnz_est = std::min(e.triplets, e.dofs * std::max(1LL, max_cols));
    if (e.dofs == 0) {
        e.assembly_bytes = 0;
        e.csr_bytes = 0;
        e.cg_bytes = 0;
        e.dense_cholesky_bytes = 0;
        e.eigen_ldlt_bytes = 0;
        return e;
    }

    // Assembly: distributed per-thread entry buffers (16 B/entry), final COO
    // (16 B/entry), sort/compress copy (16 B/entry). 25 percent headroom.
    e.assembly_bytes = static_cast<long long>(1.25 * 48.0 * static_cast<double>(e.triplets));

    // CSR: values (8 B) + col index (4 B) per nonzero + row pointer.
    e.csr_bytes = e.nnz_est * 12 + (e.dofs + 1) * 4 + 64;

    // CG: x, r, z, p, Kp, u, f, diagonal and preconditioner factor storage.
    e.cg_bytes = e.dofs * 64 + e.nnz_est * 16 + 4096;

    // Dense Cholesky: dense K (n^2 doubles) + factor L (n^2 doubles) + vectors.
    e.dense_cholesky_bytes = 16LL * e.dofs * e.dofs + e.dofs * 64;

    // Eigen SimplicialLDLT: fill grows with DOF count. Ratio calibrated on
    // T10 cases above (conservative since 16 B is used per factor entry).
    e.eigen_fill_ratio = 6.0 + 0.0006 * static_cast<double>(e.dofs);
    const double fill_entries = static_cast<double>(e.nnz_est) * e.eigen_fill_ratio;
    e.eigen_ldlt_bytes = static_cast<long long>(fill_entries * 16.0) +
                         e.dofs * 128 + 8LL * 1024 * 1024;

    (void)dim;
    return e;
}

// Thermal problems have one DOF per node. Estimate memory from the scalar
// thermal matrix, not from the structural 2 or 3 DOF per node model.
inline Estimate estimate_thermal_mesh(const Mesh& m) {
    Estimate e;
    e.nodes = m.num_nodes();
    e.dofs = static_cast<long long>(m.num_nodes());
    long long max_cols = 0;
    if (m.num_quads() > 0) {
        e.elements += m.num_quads();
        e.triplets += static_cast<long long>(m.num_quads()) * 16;
        max_cols = std::max(max_cols, 10LL);
    }
    if (m.num_tet10s() > 0) {
        e.elements += m.num_tet10s();
        e.triplets += static_cast<long long>(m.num_tet10s()) * 100;
        max_cols = std::max(max_cols, 45LL);
    }
    e.nnz_est = std::min(e.triplets, e.dofs * std::max(1LL, max_cols));
    if (e.dofs == 0) {
        return e;
    }
    e.assembly_bytes = static_cast<long long>(1.25 * 48.0 * static_cast<double>(e.triplets));
    e.csr_bytes = e.nnz_est * 12 + (e.dofs + 1) * 4 + 64;
    e.cg_bytes = e.dofs * 64 + e.nnz_est * 16 + 4096;
    e.dense_cholesky_bytes = 16LL * e.dofs * e.dofs + e.dofs * 64;
    e.eigen_fill_ratio = 6.0 + 0.0006 * static_cast<double>(e.dofs);
    const double fill_entries = static_cast<double>(e.nnz_est) * e.eigen_fill_ratio;
    e.eigen_ldlt_bytes = static_cast<long long>(fill_entries * 16.0) +
                         e.dofs * 128 + 8LL * 1024 * 1024;
    return e;
}

inline const char* solver_name(LinearSolverType s) {
    switch (s) {
        case LinearSolverType::AUTO: return "auto";
        case LinearSolverType::CHOLESKY_DENSE: return "cholesky";
        case LinearSolverType::EIGEN_LDLT: return "eigen";
        case LinearSolverType::CG: return "cg";
    }
    return "auto";
}

inline LinearSolverType recommend_solver(const Estimate& e, bool has_eigen,
                                         long long budget_bytes) {
    if (e.dofs <= 2000 && e.peak_bytes(LinearSolverType::CHOLESKY_DENSE) <= budget_bytes) {
        return LinearSolverType::CHOLESKY_DENSE;
    }
    // Measured on T10 30k to 95k: CG with IC(0) is faster than single-thread
    // direct factorization when both fit. Keep direct fallback for smaller
    // models where factor setup is cheap and robustness matters most.
    if (e.dofs >= 20000) {
        return LinearSolverType::CG;
    }
    if (has_eigen && e.peak_bytes(LinearSolverType::EIGEN_LDLT) <= budget_bytes) {
        return LinearSolverType::EIGEN_LDLT;
    }
    return LinearSolverType::CG;
}

// Estimate for a matrix that was already assembled (used by thermal solvers).
inline long long matrix_solve_bytes(int n, long long nnz, LinearSolverType solver,
                                    bool has_eigen) {
    long long csr = nnz * 12 + (static_cast<long long>(n) + 1) * 4 + 64;
    long long cg = static_cast<long long>(n) * 64 + nnz * 16 + 4096;
    long long dense = 16LL * n * n + static_cast<long long>(n) * 64;
    double ratio = 6.0 + 0.0006 * static_cast<double>(n);
    long long eig = static_cast<long long>(static_cast<double>(nnz) * ratio * 16.0) +
                    static_cast<long long>(n) * 128 + 8LL * 1024 * 1024;
    long long ws = cg;
    if (solver == LinearSolverType::EIGEN_LDLT && has_eigen) ws = eig;
    else if (solver == LinearSolverType::CHOLESKY_DENSE) ws = dense;
    return BASE_PROCESS_BYTES + csr + ws;
}

}  // namespace resources
