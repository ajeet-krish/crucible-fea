#pragma once
#include "sparse.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <numeric>

// ==========================================================================
// PRECONDITIONERS -- Jacobi, IC(0), SSOR, Block Jacobi (Additive Schwarz)
// ==========================================================================

namespace preconditioners {

// ------------------------------------------------------------------
// Preconditioner interface (concept-like for C++20)
// All preconditioners implement:
//   void setup(const CSRMatrix& A)
//   void apply(const std::vector<double>& r, std::vector<double>& z) const
// ------------------------------------------------------------------

// ------------------------------------------------------------------
// Jacobi preconditioner: M = diag(A), z = D^{-1} r
// Fastest setup, weakest convergence acceleration
// ------------------------------------------------------------------
struct Jacobi {
    std::vector<double> d_inv;

    void setup(const CSRMatrix& A) {
        d_inv.resize(A.nrows);
        for (int i = 0; i < A.nrows; ++i) {
            double d = A.diagonal(i);
            d_inv[i] = (std::abs(d) > 1e-15) ? (1.0 / d) : 1.0;
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int n = static_cast<int>(r.size());
        #pragma omp parallel for schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            z[static_cast<size_t>(i)] = d_inv[static_cast<size_t>(i)] * r[static_cast<size_t>(i)];
        }
    }
};

// ------------------------------------------------------------------
// SSOR preconditioner: Symmetric Successive Over-Relaxation
// z = (D + omega*L)^{-1} * (omega*D) * (D + omega*U)^{-1} * r
// where A = D + L + U (D diagonal, L strictly lower, U strictly upper)
//
// Implementation uses forward/backward sweeps:
//   Forward:  (D + omega*L) z_temp = omega * D * r
//   Backward: (D + omega*U) z     = z_temp
//
// omega = 1.0 reduces to Gauss-Seidel
// omega in (0, 2) for convergence; optimal omega depends on spectral radius
// ------------------------------------------------------------------
struct SSOR {
    double omega = 1.0;
    std::vector<double> diag;       // diagonal of A
    std::vector<double> omega_diag; // omega * diagonal

    // CSR representation of L and U parts
    std::vector<double> L_vals;
    std::vector<int> L_cols;
    std::vector<int> L_row_ptr;
    std::vector<double> U_vals;
    std::vector<int> U_cols;
    std::vector<int> U_row_ptr;

    SSOR() = default;
    explicit SSOR(double w) : omega(w) {}

    void setup(const CSRMatrix& A) {
        diag.resize(A.nrows);
        omega_diag.resize(A.nrows);
        L_row_ptr.assign(A.nrows + 1, 0);
        U_row_ptr.assign(A.nrows + 1, 0);

        // Count L and U entries per row
        for (int i = 0; i < A.nrows; ++i) {
            diag[i] = A.diagonal(i);
            omega_diag[i] = omega * diag[i];

            for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
                int j = A.col_ind[k];
                if (j < i) L_row_ptr[i + 1]++;       // strictly lower
                else if (j > i) U_row_ptr[i + 1]++;  // strictly upper
            }
        }

        // Prefix sum
        for (int i = 0; i < A.nrows; ++i) {
            L_row_ptr[i + 1] += L_row_ptr[i];
            U_row_ptr[i + 1] += U_row_ptr[i];
        }

        int nnz_L = L_row_ptr[A.nrows];
        int nnz_U = U_row_ptr[A.nrows];
        L_vals.resize(nnz_L);
        L_cols.resize(nnz_L);
        U_vals.resize(nnz_U);
        U_cols.resize(nnz_U);

        // Fill L and U
        std::vector<int> L_pos(A.nrows + 1);
        std::vector<int> U_pos(A.nrows + 1);
        std::copy(L_row_ptr.begin(), L_row_ptr.end(), L_pos.begin());
        std::copy(U_row_ptr.begin(), U_row_ptr.end(), U_pos.begin());

        for (int i = 0; i < A.nrows; ++i) {
            for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
                int j = A.col_ind[k];
                double v = A.values[k];
                if (j < i) {
                    L_vals[L_pos[i]] = omega * v;
                    L_cols[L_pos[i]] = j;
                    L_pos[i]++;
                } else if (j > i) {
                    U_vals[U_pos[i]] = omega * v;
                    U_cols[U_pos[i]] = j;
                    U_pos[i]++;
                }
            }
        }
    }

    // Forward sweep: (D + omega*L) z_temp = omega * D * r
    std::vector<double> forward(const std::vector<double>& r) const {
        int n = static_cast<int>(r.size());
        std::vector<double> z(n, 0.0);

        for (int i = 0; i < n; ++i) {
            double sum = omega_diag[i] * r[i];
            for (int k = L_row_ptr[i]; k < L_row_ptr[i + 1]; ++k) {
                sum -= L_vals[k] * z[L_cols[k]];
            }
            z[i] = (std::abs(diag[i]) > 1e-15) ? (sum / diag[i]) : 0.0;
        }
        return z;
    }

    // Backward sweep: (D + omega*U) z = z_temp
    std::vector<double> backward(const std::vector<double>& z_temp) const {
        int n = static_cast<int>(z_temp.size());
        std::vector<double> z(n, 0.0);

        for (int i = n - 1; i >= 0; --i) {
            double sum = z_temp[i];
            for (int k = U_row_ptr[i]; k < U_row_ptr[i + 1]; ++k) {
                sum -= U_vals[k] * z[U_cols[k]];
            }
            z[i] = (std::abs(diag[i]) > 1e-15) ? (sum / diag[i]) : 0.0;
        }
        return z;
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        auto z_temp = forward(r);
        z = backward(z_temp);
    }
};

// ------------------------------------------------------------------
// Incomplete Cholesky IC(0): M = L * L^T where L has same sparsity as A
//
// Algorithm (Cholesky factorization with zero fill-in):
//   For each row i:
//     For each nonzero (i,j) with j < i:
//       L[i][j] = (A[i][j] - sum_k L[i][k]*L[j][k]) / L[j][j]
//       where k runs over common nonzeros of rows i and j in L
//     L[i][i] = sqrt(A[i][i] - sum_k L[i][k]^2)
//
// Solve M*z = r:
//   Forward:  L * y = r
//   Backward: L^T * z = y
// ------------------------------------------------------------------
struct IncompleteCholesky {
    int n = 0;
    std::vector<double> L_vals;
    std::vector<int> L_cols;
    std::vector<int> L_row_ptr;
    std::vector<int> diag_pos;          // index of diagonal entry in L_vals per row

    void setup(const CSRMatrix& A) {
        n = A.nrows;
        L_vals.clear();
        L_cols.clear();
        L_row_ptr.assign(n + 1, 0);
        diag_pos.assign(n, -1);
        if (n == 0) return;

        // Build the lower-triangular part of A with each row sorted by column,
        // diagonal last. This is the IC(0) sparsity pattern.
        std::vector<std::pair<int, double>> row_entries;
        L_row_ptr[0] = 0;
        for (int i = 0; i < n; ++i) {
            row_entries.clear();
            for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
                int j = A.col_ind[k];
                if (j <= i) row_entries.emplace_back(j, A.values[k]);
            }
            if (row_entries.empty()) {
                throw std::runtime_error(
                    "IncompleteCholesky::setup: row " + std::to_string(i) + " has no entries");
            }
            std::sort(row_entries.begin(), row_entries.end(),
                      [](const auto& a, const auto& b) { return a.first < b.first; });

            // Keep the first diagonal entry (CSR should be unique, but be safe).
            int prev_col = -1;
            int diag_index = -1;
            for (const auto& e : row_entries) {
                if (e.first == prev_col) continue;
                prev_col = e.first;
                L_cols.push_back(e.first);
                L_vals.push_back(e.second);
                if (e.first == i) diag_index = static_cast<int>(L_vals.size()) - 1;
            }
            if (diag_index < 0) {
                // No diagonal stored: append a unit diagonal placeholder.
                L_cols.push_back(i);
                L_vals.push_back(1.0);
                diag_index = static_cast<int>(L_vals.size()) - 1;
            }
            diag_pos[i] = diag_index;
            L_row_ptr[i + 1] = static_cast<int>(L_vals.size());
        }

        // IC(0) factorization, left-looking row by row.
        // For each lower entry (i,j): L_ij = (A_ij - sum_{k<j} L_ik L_jk) / L_jj.
        for (int i = 0; i < n; ++i) {
            const int row_begin = L_row_ptr[i];
            const int diag_i = diag_pos[i];

            for (int p = row_begin; p < diag_i; ++p) {
                const int j = L_cols[p];
                const int row_j_begin = L_row_ptr[j];
                const int diag_j = diag_pos[j];

                double sum = L_vals[p];
                int jj = row_j_begin;
                for (int k = row_begin; k < p; ++k) {
                    const int col = L_cols[k];
                    while (jj < diag_j && L_cols[jj] < col) ++jj;
                    if (jj < diag_j && L_cols[jj] == col) {
                        sum -= L_vals[k] * L_vals[jj];
                        ++jj;
                    }
                }
                const double diag_val = L_vals[diag_j];
                L_vals[p] = (std::abs(diag_val) > 1e-30) ? (sum / diag_val) : 0.0;
            }

            // Diagonal: L_ii = sqrt(A_ii - sum_{k<i} L_ik^2)
            double sum_sq = 0.0;
            for (int k = row_begin; k < diag_i; ++k) {
                sum_sq += L_vals[k] * L_vals[k];
            }
            double diag_ii = L_vals[diag_i] - sum_sq;
            if (diag_ii <= 0.0) {
                // Fallback: keep a positive diagonal for indefinite/incomplete cases.
                diag_ii = std::abs(L_vals[diag_i]);
                if (diag_ii < 1e-15) diag_ii = 1e-10;
            }
            L_vals[diag_i] = std::sqrt(diag_ii);
        }
    }

    // Forward solve: L * y = r, O(nnz)
    std::vector<double> forward(const std::vector<double>& r) const {
        std::vector<double> y(n, 0.0);
        for (int i = 0; i < n; ++i) {
            double sum = r[i];
            const int row_begin = L_row_ptr[i];
            const int diag_i = diag_pos[i];
            for (int k = row_begin; k < diag_i; ++k) {
                sum -= L_vals[k] * y[L_cols[k]];
            }
            y[i] = sum / L_vals[diag_i];
        }
        return y;
    }

    // Backward solve: L^T * z = y, O(nnz).
    // Row j of L scatters its strictly-lower entries into earlier unknowns.
    std::vector<double> backward(const std::vector<double>& y) const {
        std::vector<double> z = y;
        for (int j = n - 1; j >= 0; --j) {
            const double zj = z[j] / L_vals[diag_pos[j]];
            z[j] = zj;
            for (int k = L_row_ptr[j]; k < diag_pos[j]; ++k) {
                z[L_cols[k]] -= L_vals[k] * zj;
            }
        }
        return z;
    }

    // Allocation-free across CG iterations: work_ and z are resized in place.
    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        // Per-thread buffer so independent RHS solves can share the factor.
        thread_local std::vector<double> work;
        if (static_cast<int>(work.size()) != n) work.resize(n);
        if (static_cast<int>(z.size()) != n) z.assign(n, 0.0);
        for (int i = 0; i < n; ++i) {
            double sum = r[i];
            const int row_begin = L_row_ptr[i];
            const int diag_i = diag_pos[i];
            for (int k = row_begin; k < diag_i; ++k) {
                sum -= L_vals[k] * work[L_cols[k]];
            }
            work[i] = sum / L_vals[diag_i];
        }
        for (int i = 0; i < n; ++i) z[i] = work[i];
        for (int j = n - 1; j >= 0; --j) {
            const double zj = z[j] / L_vals[diag_pos[j]];
            z[j] = zj;
            for (int k = L_row_ptr[j]; k < diag_pos[j]; ++k) {
                z[L_cols[k]] -= L_vals[k] * zj;
            }
        }
    }
};

// ------------------------------------------------------------------
// Block Jacobi (Additive Schwarz): partition DOFs into overlapping blocks,
// solve each block independently.
//
// For FEA meshes: natural partition by node index ranges (block size = b).
// Block i handles DOFs [i*b, (i+1)*b).
// Overlap: each block extends `overlap` DOFs on each side.
//
// For each block:
//   Extract submatrix A_II and RHS r_I
//   Solve A_II * z_I = r_I via dense Cholesky
//   Scatter z_I back to global z
//
// In practice, for FEA problems, block size = DOF_PER_NODE (2 or 3)
// gives good results since DOFs at a node are strongly coupled.
// ------------------------------------------------------------------
struct BlockJacobi {
    int block_size = 2;   // DOFs per block (default: 2 for 2D)
    int overlap = 0;      // overlap in DOFs (0 = non-overlapping)

    // Block data
    struct Block {
        std::vector<int> global_dofs;   // mapping: local -> global
        std::vector<double> K_dense;    // dense submatrix (row-major)
        std::vector<int> pivot;         // for LU solve
    };
    std::vector<Block> blocks;

    BlockJacobi() = default;
    BlockJacobi(int bs, int ol = 0) : block_size(bs), overlap(ol) {}

    void setup(const CSRMatrix& A) {
        int n = A.nrows;
        blocks.clear();

        // Partition DOFs into blocks
        int num_blocks = (n + block_size - 1) / block_size;
        blocks.resize(num_blocks);

        for (int b = 0; b < num_blocks; ++b) {
            int start = b * block_size - overlap;
            int end = std::min((b + 1) * block_size + overlap, n);
            start = std::max(start, 0);

            int block_n = end - start;
            blocks[b].global_dofs.resize(block_n);
            std::iota(blocks[b].global_dofs.begin(), blocks[b].global_dofs.end(), start);

            // Extract dense submatrix
            blocks[b].K_dense.resize(block_n * block_n, 0.0);
            blocks[b].pivot.resize(block_n);

            for (int li = 0; li < block_n; ++li) {
                int gi = blocks[b].global_dofs[li];
                for (int k = A.row_ptr[gi]; k < A.row_ptr[gi + 1]; ++k) {
                    int gj = A.col_ind[k];
                    if (gj >= start && gj < end) {
                        int lj = gj - start;
                        blocks[b].K_dense[li * block_n + lj] = A.values[k];
                    }
                }
            }

            // LU factorization (in-place, no pivoting for SPD)
            lu_factorize(blocks[b].K_dense.data(), blocks[b].pivot.data(), block_n);
        }
    }

    // Simple LU factorization for dense block (SPD, no pivoting needed)
    static void lu_factorize(double* A, int* pivot, int n) {
        for (int i = 0; i < n; ++i) pivot[i] = i;

        for (int k = 0; k < n; ++k) {
            // Find pivot (for numerical stability)
            int max_row = k;
            double max_val = std::abs(A[k * n + k]);
            for (int i = k + 1; i < n; ++i) {
                if (std::abs(A[i * n + k]) > max_val) {
                    max_val = std::abs(A[i * n + k]);
                    max_row = i;
                }
            }
            if (max_row != k) {
                for (int j = 0; j < n; ++j) {
                    std::swap(A[k * n + j], A[max_row * n + j]);
                }
                std::swap(pivot[k], pivot[max_row]);
            }

            if (std::abs(A[k * n + k]) < 1e-30) {
                A[k * n + k] = 1e-10;  // regularize
            }

            // Eliminate below
            for (int i = k + 1; i < n; ++i) {
                double factor = A[i * n + k] / A[k * n + k];
                A[i * n + k] = factor;
                for (int j = k + 1; j < n; ++j) {
                    A[i * n + j] -= factor * A[k * n + j];
                }
            }
        }
    }

    // Solve block system via LU
    static std::vector<double> lu_solve(const double* LU, const int* pivot, int n,
                                         const std::vector<double>& b) {
        std::vector<double> x(n);

        // Forward substitution with row swaps
        for (int i = 0; i < n; ++i) x[i] = b[pivot[i]];
        for (int i = 1; i < n; ++i) {
            for (int j = 0; j < i; ++j) {
                x[i] -= LU[i * n + j] * x[j];
            }
        }

        // Back substitution
        for (int i = n - 1; i >= 0; --i) {
            for (int j = i + 1; j < n; ++j) {
                x[i] -= LU[i * n + j] * x[j];
            }
            x[i] /= LU[i * n + i];
        }

        return x;
    }

    mutable std::vector<double> x_buf;  // reusable solve buffer, max block_n

    static void solve_block(const Block& blk, const std::vector<double>& r,
                            std::vector<double>& xbuf, std::vector<double>& z) {
        const int block_n = static_cast<int>(blk.global_dofs.size());
        if (block_n == 0) return;
        const double* LU = blk.K_dense.data();
        const int* pivot = blk.pivot.data();
        if (static_cast<int>(xbuf.size()) < block_n) xbuf.resize(static_cast<size_t>(block_n));

        // Permuted right-hand side: x[i] = r[global[pivot[i]]]
        for (int i = 0; i < block_n; ++i) {
            xbuf[static_cast<size_t>(i)] = r[static_cast<size_t>(blk.global_dofs[static_cast<size_t>(pivot[i])])];
        }
        // Forward substitution (unit lower triangular L)
        for (int i = 1; i < block_n; ++i) {
            double sum = xbuf[static_cast<size_t>(i)];
            for (int j = 0; j < i; ++j) sum -= LU[i * block_n + j] * xbuf[static_cast<size_t>(j)];
            xbuf[static_cast<size_t>(i)] = sum;
        }
        // Back substitution (U)
        for (int i = block_n - 1; i >= 0; --i) {
            double sum = xbuf[static_cast<size_t>(i)];
            for (int j = i + 1; j < block_n; ++j) sum -= LU[i * block_n + j] * xbuf[static_cast<size_t>(j)];
            xbuf[static_cast<size_t>(i)] = sum / LU[i * block_n + i];
        }
        // Scatter back
        for (int i = 0; i < block_n; ++i) {
            z[static_cast<size_t>(blk.global_dofs[static_cast<size_t>(i)])] = xbuf[static_cast<size_t>(i)];
        }
    }

    // Allocation-free per apply after the first call.
    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int total = static_cast<int>(z.size());
        if (static_cast<int>(r.size()) < total) return;
        if (total == 0) return;
        std::fill(z.begin(), z.end(), 0.0);

        if (overlap == 0 && blocks.size() >= 512) {
            #pragma omp parallel
            {
                std::vector<double> local_buf;
                #pragma omp for schedule(static)
                for (int bi = 0; bi < static_cast<int>(blocks.size()); ++bi) {
                    solve_block(blocks[static_cast<size_t>(bi)], r, local_buf, z);
                }
            }
            return;
        }

        size_t max_block = 0;
        for (const auto& blk : blocks) max_block = std::max(max_block, blk.global_dofs.size());
        if (x_buf.size() < max_block) x_buf.resize(max_block);
        for (const auto& blk : blocks) {
            solve_block(blk, r, x_buf, z);
        }
    }
};

// ------------------------------------------------------------------
// AggregationAMG: multi-level recursive V-cycle unsmoothed aggregation
// algebraic multigrid with symmetric damped-Jacobi smoother (guarantees
// strictly linear SPD M for CG).
// ------------------------------------------------------------------
struct AggregationAMG {
    struct Level {
        CSRMatrix A;
        std::vector<double> d_inv;
        std::vector<int> agg_of;
        int n_coarse = 0;
    };

    std::vector<Level> levels;
    double omega = 0.45;
    int max_levels = 4;

    void setup(const CSRMatrix& A_top, double theta = 0.25) {
        levels.clear();
        if (A_top.nrows == 0) return;
        CSRMatrix cur = A_top;
        for (int lvl = 0; lvl < max_levels; ++lvl) {
            Level L;
            L.A = cur;
            const int n = L.A.nrows;
            L.d_inv.assign(static_cast<size_t>(n), 1.0);
            std::vector<double> diag(static_cast<size_t>(n), 1.0);
            for (int i = 0; i < n; ++i) {
                const double d = L.A.diagonal(i);
                diag[static_cast<size_t>(i)] = std::max(std::abs(d), 1e-30);
                L.d_inv[static_cast<size_t>(i)] = (std::abs(d) > 1e-15) ? (omega / d) : 1.0;
            }

            if (lvl + 1 >= max_levels || n <= 64) {
                levels.push_back(std::move(L));
                break;
            }

            L.agg_of.assign(static_cast<size_t>(n), -1);
            L.n_coarse = 0;
            for (int i = 0; i < n; ++i) {
                if (L.agg_of[static_cast<size_t>(i)] >= 0) continue;
                const int cid = L.n_coarse++;
                L.agg_of[static_cast<size_t>(i)] = cid;
                for (int k = L.A.row_ptr[i]; k < L.A.row_ptr[i + 1]; ++k) {
                    const int j = L.A.col_ind[k];
                    if (j == i || L.agg_of[static_cast<size_t>(j)] >= 0) continue;
                    const double thresh = theta * std::sqrt(diag[static_cast<size_t>(i)] * diag[static_cast<size_t>(j)]);
                    if (std::abs(L.A.values[k]) >= thresh) {
                        L.agg_of[static_cast<size_t>(j)] = cid;
                    }
                }
            }

            if (L.n_coarse <= 0 || L.n_coarse > static_cast<int>(0.85 * n)) {
                L.agg_of.clear();
                L.n_coarse = 0;
                levels.push_back(std::move(L));
                break;
            }

            COOMatrix Ac_coo(L.n_coarse, L.n_coarse);
            for (int i = 0; i < n; ++i) {
                const int ci = L.agg_of[static_cast<size_t>(i)];
                for (int k = L.A.row_ptr[i]; k < L.A.row_ptr[i + 1]; ++k) {
                    const int cj = L.agg_of[static_cast<size_t>(L.A.col_ind[k])];
                    Ac_coo.add(ci, cj, L.A.values[k]);
                }
            }
            cur = Ac_coo.to_csr();
            levels.push_back(std::move(L));
        }
    }

    void v_cycle(size_t lvl, const std::vector<double>& r, std::vector<double>& z) const {
        const Level& L = levels[lvl];
        const int n = L.A.nrows;
        z.assign(static_cast<size_t>(n), 0.0);
        if (n == 0) return;

        // Pre-smooth: z = S * r
        for (int i = 0; i < n; ++i) {
            z[static_cast<size_t>(i)] = L.d_inv[static_cast<size_t>(i)] * r[static_cast<size_t>(i)];
        }

        if (lvl + 1 < levels.size() && L.n_coarse > 0) {
            std::vector<double> Az(static_cast<size_t>(n), 0.0);
            L.A.multiply(z, Az);
            std::vector<double> rc(static_cast<size_t>(L.n_coarse), 0.0);
            for (int i = 0; i < n; ++i) {
                rc[static_cast<size_t>(L.agg_of[static_cast<size_t>(i)])] +=
                    r[static_cast<size_t>(i)] - Az[static_cast<size_t>(i)];
            }
            std::vector<double> ec;
            v_cycle(lvl + 1, rc, ec);
            for (int i = 0; i < n; ++i) {
                z[static_cast<size_t>(i)] += ec[static_cast<size_t>(L.agg_of[static_cast<size_t>(i)])];
            }
        }

        // Post-smooth: z += S * (r - A * z)
        std::vector<double> Az2(static_cast<size_t>(n), 0.0);
        L.A.multiply(z, Az2);
        for (int i = 0; i < n; ++i) {
            z[static_cast<size_t>(i)] +=
                L.d_inv[static_cast<size_t>(i)] * (r[static_cast<size_t>(i)] - Az2[static_cast<size_t>(i)]);
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        if (levels.empty() || static_cast<int>(r.size()) < levels[0].A.nrows) return;
        v_cycle(0, r, z);
    }
};

// ------------------------------------------------------------------
// Preconditioner selection: auto-select based on matrix properties
// ------------------------------------------------------------------
enum class PreconditionerType { JACOBI, SSOR, IC0, BLOCK_JACOBI, AMG };

inline const char* preconditioner_name(PreconditionerType t) {
    switch (t) {
        case PreconditionerType::JACOBI:       return "Jacobi";
        case PreconditionerType::SSOR:         return "SSOR";
        case PreconditionerType::IC0:          return "IC(0)";
        case PreconditionerType::BLOCK_JACOBI: return "Block Jacobi";
        case PreconditionerType::AMG:          return "AMG";
    }
    return "Unknown";
}

// Estimate condition number via Gershgorin circle theorem (rough)
inline double estimate_spectral_radius(const CSRMatrix& A) {
    double max_radius = 0.0;
    for (int i = 0; i < A.nrows; ++i) {
        double diag = 0.0;
        double off_diag_sum = 0.0;
        for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
            if (A.col_ind[k] == i) diag = std::abs(A.values[k]);
            else off_diag_sum += std::abs(A.values[k]);
        }
        double radius = off_diag_sum / std::max(diag, 1e-15);
        max_radius = std::max(max_radius, radius);
    }
    return 1.0 + 2.0 * max_radius;  // Gershgorin upper bound
}

}  // namespace preconditioners
