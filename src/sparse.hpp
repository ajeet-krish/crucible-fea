#pragma once
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

// ==========================================================================
// SPARSE MATRIX -- COO (assembly) and CSR (solve) formats
// ==========================================================================

// ------------------------------------------------------------------
// CSR format: fast SpMV for iterative solvers
// ------------------------------------------------------------------
struct CSRMatrix {
    std::vector<double> values;
    std::vector<int> col_ind;
    std::vector<int> row_ptr;
    int nrows = 0;

    CSRMatrix() = default;

    // Matrix-vector product: y = A * x (OpenMP parallel for large systems)
    // Writes into pre-sized y to avoid allocating inside iterative solvers.
    void multiply(const std::vector<double>& x, std::vector<double>& y) const {
        if (static_cast<int>(x.size()) != nrows)
            throw std::runtime_error("CSR: dimension mismatch in multiply");
        if (static_cast<int>(y.size()) != nrows) y.resize(nrows, 0.0);
        const double* xp = x.data();
        double* yp = y.data();
        const int* rp = row_ptr.data();
        const int* ci = col_ind.data();
        const double* vv = values.data();
        #pragma omp parallel for schedule(static) if(nrows >= 512)
        for (int i = 0; i < nrows; ++i) {
            double sum = 0.0;
            for (int k = rp[i]; k < rp[i + 1]; ++k) {
                sum += vv[k] * xp[ci[k]];
            }
            yp[i] = sum;
        }
    }

    // Convenience allocating product
    std::vector<double> operator*(const std::vector<double>& x) const {
        std::vector<double> y;
        multiply(x, y);
        return y;
    }

    // Diagonal element
    double diagonal(int i) const {
        for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) {
            if (col_ind[k] == i) return values[k];
        }
        return 0.0;
    }

    // Extract diagonal as vector
    std::vector<double> diagonal() const {
        std::vector<double> d(nrows, 0.0);
        for (int i = 0; i < nrows; ++i) {
            d[i] = diagonal(i);
        }
        return d;
    }
};

// ------------------------------------------------------------------
// COO format: natural for element assembly (append-only)
// ------------------------------------------------------------------
struct COOMatrix {
    std::vector<int> row;
    std::vector<int> col;
    std::vector<double> val;
    int nrows = 0;
    int ncols = 0;

    COOMatrix() = default;
    COOMatrix(int n) : nrows(n), ncols(n) {}
    COOMatrix(int nr, int nc) : nrows(nr), ncols(nc) {}

    // Append an entry (allows duplicates, sorted later)
    void add(int r, int c, double v) {
        row.push_back(r);
        col.push_back(c);
        val.push_back(v);
    }

    // Convert to CSR by bucketing entries by row and sorting each row
    // independently. Duplicate summation is ordered by original entry index,
    // so the compressed matrix is identical for any thread count.
    CSRMatrix to_csr() const {
        CSRMatrix csr;
        csr.nrows = nrows;
        csr.row_ptr.assign(nrows + 1, 0);
        const size_t nnz = val.size();
        if (nrows <= 0 || nnz == 0) return csr;

        for (size_t k = 0; k < nnz; ++k) {
            const int r = row[k];
            if (r >= 0 && r < nrows) csr.row_ptr[r + 1]++;
        }
        for (int i = 0; i < nrows; ++i) csr.row_ptr[i + 1] += csr.row_ptr[i];
        const std::vector<int> old_ptr = csr.row_ptr;

        struct Entry {
            double val;
            int col;
            int ord;  // row-local original order for deterministic duplicate sums
        };
        std::vector<Entry> tmp(static_cast<size_t>(old_ptr[nrows]));
        std::vector<int> cursor(old_ptr.begin(), old_ptr.end() - 1);
        for (size_t k = 0; k < nnz; ++k) {
            const int r = row[k];
            if (r < 0 || r >= nrows) continue;
            const int pos = cursor[static_cast<size_t>(r)]++;
            tmp[static_cast<size_t>(pos)] = {val[k], col[k], pos - old_ptr[static_cast<size_t>(r)]};
        }

        std::vector<int> unique_counts(static_cast<size_t>(nrows), 0);
        #pragma omp parallel for schedule(static) if(nrows >= 512)
        for (int r = 0; r < nrows; ++r) {
            const int start = old_ptr[static_cast<size_t>(r)];
            const int end = old_ptr[static_cast<size_t>(r + 1)];
            if (start == end) continue;
            std::sort(tmp.begin() + start, tmp.begin() + end,
                      [](const Entry& a, const Entry& b) {
                          if (a.col != b.col) return a.col < b.col;
                          return a.ord < b.ord;
                      });
            int out = start;
            for (int k = start; k < end;) {
                const int c = tmp[static_cast<size_t>(k)].col;
                double sum = tmp[static_cast<size_t>(k)].val;
                int kk = k + 1;
                while (kk < end && tmp[static_cast<size_t>(kk)].col == c) {
                    sum += tmp[static_cast<size_t>(kk)].val;
                    ++kk;
                }
                tmp[static_cast<size_t>(out)].col = c;
                tmp[static_cast<size_t>(out)].val = sum;
                ++out;
                k = kk;
            }
            unique_counts[static_cast<size_t>(r)] = out - start;
        }

        csr.row_ptr.assign(nrows + 1, 0);
        for (int r = 0; r < nrows; ++r) {
            csr.row_ptr[r + 1] = csr.row_ptr[r] + unique_counts[static_cast<size_t>(r)];
        }
        const int new_nnz = csr.row_ptr[nrows];
        csr.values.resize(static_cast<size_t>(new_nnz));
        csr.col_ind.resize(static_cast<size_t>(new_nnz));
        #pragma omp parallel for schedule(static) if(nrows >= 512)
        for (int r = 0; r < nrows; ++r) {
            const int dst = csr.row_ptr[r];
            const int src = old_ptr[static_cast<size_t>(r)];
            const int count = unique_counts[static_cast<size_t>(r)];
            for (int j = 0; j < count; ++j) {
                csr.values[static_cast<size_t>(dst + j)] = tmp[static_cast<size_t>(src + j)].val;
                csr.col_ind[static_cast<size_t>(dst + j)] = tmp[static_cast<size_t>(src + j)].col;
            }
        }
        return csr;
    }
};

// ------------------------------------------------------------------
// Dense matrix utilities (for Cholesky)
// ------------------------------------------------------------------
struct DenseMatrix {
    int n = 0;
    std::vector<double> data;  // row-major: data[i*n + j]

    DenseMatrix() = default;
    explicit DenseMatrix(int size) : n(size), data(size * size, 0.0) {}

    double& at(int i, int j) { return data[i * n + j]; }
    double at(int i, int j) const { return data[i * n + j]; }

    // Convert sparse CSR to dense
    static DenseMatrix from_csr(const CSRMatrix& csr) {
        DenseMatrix D(csr.nrows);
        for (int i = 0; i < csr.nrows; ++i) {
            for (int k = csr.row_ptr[i]; k < csr.row_ptr[i + 1]; ++k) {
                D.at(i, csr.col_ind[k]) = csr.values[k];
            }
        }
        return D;
    }
};
