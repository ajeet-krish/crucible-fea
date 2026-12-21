#pragma once
#include "fea.hpp"
#include "dynamics.hpp"
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace buckling {

struct BucklingResult {
    std::vector<double> load_factors;
    std::vector<std::vector<double>> mode_shapes;
    int iterations = 0;
    bool converged = false;
};

inline std::array<std::array<double, 3>, 3> constitutive_2d(const Material& mat, PlaneType plane) {
    std::array<std::array<double, 3>, 3> D{};
    double E = mat.E, nu = mat.nu;
    if (plane == PlaneType::STRESS) {
        double c = E / (1.0 - nu * nu);
        D[0][0] = c;      D[0][1] = c * nu;
        D[1][0] = c * nu; D[1][1] = c;
        D[2][2] = c * (1.0 - nu) * 0.5;
    } else {
        double c = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
        D[0][0] = c * (1.0 - nu); D[0][1] = c * nu;
        D[1][0] = c * nu;         D[1][1] = c * (1.0 - nu);
        D[2][2] = c * (1.0 - 2.0 * nu) * 0.5;
    }
    return D;
}

inline std::array<std::array<double, 6>, 6> constitutive_3d(const Material& mat) {
    std::array<std::array<double, 6>, 6> D{};
    double c = mat.E / ((1.0 + mat.nu) * (1.0 - 2.0 * mat.nu));
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) D[i][j] = c * mat.nu;
        D[i][i] = c * (1.0 - mat.nu);
    }
    double g = c * (1.0 - 2.0 * mat.nu) * 0.5;
    D[3][3] = g; D[4][4] = g; D[5][5] = g;
    return D;
}

// ------------------------------------------------------------------
// Assemble 2D Q4 Geometric Stiffness Matrix K_sigma from reference u
// ------------------------------------------------------------------
inline CSRMatrix assemble_geometric_stiffness_q4(const Mesh& m, const std::vector<double>& u) {
    int ndof = m.num_dofs();
    COOMatrix Kg(ndof, ndof);

    const double gp[2] = { -1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0) };
    const auto D = constitutive_2d(m.mat, m.plane);

    for (int e = 0; e < m.num_quads(); ++e) {
        const auto& elem = m.quad_elements[e];
        std::array<Node, 4> en;
        for (int i = 0; i < 4; ++i) en[i] = m.nodes[elem[i]];
        auto dof_idx = elements::Q4Element::dof_indices(elem);

        std::array<double, 8> ue;
        for (int i = 0; i < 8; ++i) ue[i] = u[dof_idx[i]];

        std::array<std::array<double, 8>, 8> Ke_g{};
        for (int gi = 0; gi < 2; ++gi) {
            for (int gj = 0; gj < 2; ++gj) {
                double xi = gp[gi], eta = gp[gj];
                std::array<std::array<double, 2>, 4> dN_nat{};
                for (int i = 0; i < 4; ++i) dN_nat[i] = elements::Q4Element::shape_deriv(i, xi, eta);

                double J[2][2] = {{0, 0}, {0, 0}};
                for (int i = 0; i < 4; ++i) {
                    J[0][0] += dN_nat[i][0] * en[i].x;
                    J[0][1] += dN_nat[i][0] * en[i].y;
                    J[1][0] += dN_nat[i][1] * en[i].x;
                    J[1][1] += dN_nat[i][1] * en[i].y;
                }
                double detJ = J[0][0] * J[1][1] - J[0][1] * J[1][0];
                if (detJ <= 0.0) continue;
                double invJ[2][2] = {
                    {  J[1][1] / detJ, -J[0][1] / detJ },
                    { -J[1][0] / detJ,  J[0][0] / detJ }
                };

                std::array<double, 4> dNdx, dNdy;
                for (int i = 0; i < 4; ++i) {
                    dNdx[i] = invJ[0][0] * dN_nat[i][0] + invJ[0][1] * dN_nat[i][1];
                    dNdy[i] = invJ[1][0] * dN_nat[i][0] + invJ[1][1] * dN_nat[i][1];
                }

                // Compute strain -> reference stress (sigma_xx, sigma_yy, sigma_xy)
                double eps[3] = {0.0, 0.0, 0.0};
                for (int i = 0; i < 4; ++i) {
                    eps[0] += dNdx[i] * ue[2 * i];
                    eps[1] += dNdy[i] * ue[2 * i + 1];
                    eps[2] += dNdy[i] * ue[2 * i] + dNdx[i] * ue[2 * i + 1];
                }
                double sxx = D[0][0] * eps[0] + D[0][1] * eps[1] + D[0][2] * eps[2];
                double syy = D[1][0] * eps[0] + D[1][1] * eps[1] + D[1][2] * eps[2];
                double sxy = D[2][0] * eps[0] + D[2][1] * eps[1] + D[2][2] * eps[2];

                double w = detJ * m.mat.t;
                for (int a = 0; a < 4; ++a) {
                    for (int b = 0; b < 4; ++b) {
                        double g_ab = sxx * dNdx[a] * dNdx[b]
                                    + sxy * (dNdx[a] * dNdy[b] + dNdy[a] * dNdx[b])
                                    + syy * dNdy[a] * dNdy[b];
                        Ke_g[2 * a][2 * b]         += w * g_ab;
                        Ke_g[2 * a + 1][2 * b + 1] += w * g_ab;
                    }
                }
            }
        }

        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                if (std::abs(Ke_g[i][j]) > 0.0) {
                    Kg.add(dof_idx[i], dof_idx[j], Ke_g[i][j]);
                }
            }
        }
    }

    return Kg.to_csr();
}

// ------------------------------------------------------------------
// Assemble 3D T10 Geometric Stiffness Matrix K_sigma from reference u
// ------------------------------------------------------------------
inline CSRMatrix assemble_geometric_stiffness_t10(const Mesh& m, const std::vector<double>& u) {
    int ndof = m.num_dofs();
    COOMatrix Kg(ndof, ndof);

    // 4-point Keast quadrature on reference tet
    const double a = (5.0 - std::sqrt(5.0)) / 20.0;
    const double b = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = {
        {a, a, a}, {b, a, a}, {a, b, a}, {a, a, b}
    };
    const double wq = 1.0 / 24.0;

    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& elem = m.tet10_elements[e];
        std::array<Node, 10> en;
        for (int i = 0; i < 10; ++i) en[i] = m.nodes[elem[i]];
        auto dof_idx = elements::T10Element::dof_indices(elem);
        const auto& mat_e = m.material_for_element(e);
        auto D = constitutive_3d(mat_e);

        std::array<double, 30> ue;
        for (int i = 0; i < 30; ++i) ue[i] = u[dof_idx[i]];

        std::array<std::array<double, 30>, 30> Ke_g{};
        for (int q = 0; q < 4; ++q) {
            auto dN_nat = elements::T10Element::shape_derivs(gp[q][0], gp[q][1], gp[q][2]);
            double J[3][3] = {};
            for (int i = 0; i < 10; ++i) {
                J[0][0] += dN_nat[i][0] * en[i].x;
                J[0][1] += dN_nat[i][0] * en[i].y;
                J[0][2] += dN_nat[i][0] * en[i].z;
                J[1][0] += dN_nat[i][1] * en[i].x;
                J[1][1] += dN_nat[i][1] * en[i].y;
                J[1][2] += dN_nat[i][1] * en[i].z;
                J[2][0] += dN_nat[i][2] * en[i].x;
                J[2][1] += dN_nat[i][2] * en[i].y;
                J[2][2] += dN_nat[i][2] * en[i].z;
            }
            double detJ =
                J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1])
              - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0])
              + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
            if (detJ <= 0.0) continue;

            double invJ[3][3];
            invJ[0][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / detJ;
            invJ[0][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / detJ;
            invJ[0][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / detJ;
            invJ[1][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / detJ;
            invJ[1][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / detJ;
            invJ[1][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / detJ;
            invJ[2][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / detJ;
            invJ[2][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / detJ;
            invJ[2][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / detJ;

            std::array<std::array<double, 3>, 10> dNdx{};
            for (int i = 0; i < 10; ++i) {
                for (int c = 0; c < 3; ++c) {
                    dNdx[i][c] = invJ[c][0] * dN_nat[i][0] + invJ[c][1] * dN_nat[i][1] + invJ[c][2] * dN_nat[i][2];
                }
            }

            // Strain [exx, eyy, ezz, gxy, gyz, gxz]
            double eps[6] = {};
            for (int i = 0; i < 10; ++i) {
                double ux = ue[3 * i], uy = ue[3 * i + 1], uz = ue[3 * i + 2];
                eps[0] += dNdx[i][0] * ux;
                eps[1] += dNdx[i][1] * uy;
                eps[2] += dNdx[i][2] * uz;
                eps[3] += dNdx[i][1] * ux + dNdx[i][0] * uy;
                eps[4] += dNdx[i][2] * uy + dNdx[i][1] * uz;
                eps[5] += dNdx[i][2] * ux + dNdx[i][0] * uz;
            }
            double sig[6] = {};
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c)
                    sig[r] += D[r][c] * eps[c];

            double S[3][3] = {
                { sig[0], sig[3], sig[5] },
                { sig[3], sig[1], sig[4] },
                { sig[5], sig[4], sig[2] }
            };

            double w = wq * detJ;
            for (int a_i = 0; a_i < 10; ++a_i) {
                for (int b_i = 0; b_i < 10; ++b_i) {
                    double val = 0.0;
                    for (int p = 0; p < 3; ++p)
                        for (int q2 = 0; q2 < 3; ++q2)
                            val += dNdx[a_i][p] * S[p][q2] * dNdx[b_i][q2];
                    val *= w;
                    Ke_g[3 * a_i][3 * b_i]         += val;
                    Ke_g[3 * a_i + 1][3 * b_i + 1] += val;
                    Ke_g[3 * a_i + 2][3 * b_i + 2] += val;
                }
            }
        }

        for (int i = 0; i < 30; ++i) {
            for (int j = 0; j < 30; ++j) {
                if (std::abs(Ke_g[i][j]) > 0.0) {
                    Kg.add(dof_idx[i], dof_idx[j], Ke_g[i][j]);
                }
            }
        }
    }
    return Kg.to_csr();
}

// ------------------------------------------------------------------
// Linear Eigenvalue Buckling: K_ff * phi = lambda * (-K_sigma_ff) * phi
// Finds lowest positive critical load factors via inverse iteration + Rayleigh-Ritz
// ------------------------------------------------------------------
inline BucklingResult linear_buckling(
    const Mesh& m,
    const std::vector<double>& u_ref,
    int num_modes = 3,
    int max_iter = 80,
    double tol = 1e-7,
    IntegrationType integration = IntegrationType::FULL) {

    const int ndof = m.num_dofs();
    auto K_csr = fea::assemble(m, integration).to_csr();
    CSRMatrix Kg_csr = (m.num_tet10s() > 0)
        ? assemble_geometric_stiffness_t10(m, u_ref)
        : assemble_geometric_stiffness_q4(m, u_ref);

    // Build free DOF mapping
    std::vector<bool> is_fixed(ndof, false);
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) is_fixed[dof] = true;
    }
    std::vector<int> free_to_full;
    std::vector<int> full_to_free(ndof, -1);
    for (int i = 0; i < ndof; ++i) {
        if (!is_fixed[i]) {
            full_to_free[i] = static_cast<int>(free_to_full.size());
            free_to_full.push_back(i);
        }
    }
    const int nfree = static_cast<int>(free_to_full.size());
    if (nfree == 0) return {};

    // Extract K_ff and N_ff = -K_sigma_ff
    COOMatrix Kff_coo(nfree, nfree), Nff_coo(nfree, nfree);
    for (int i = 0; i < nfree; ++i) {
        int fi = free_to_full[i];
        for (int k = K_csr.row_ptr[fi]; k < K_csr.row_ptr[fi + 1]; ++k) {
            int j = full_to_free[K_csr.col_ind[k]];
            if (j >= 0) Kff_coo.add(i, j, K_csr.values[k]);
        }
        for (int k = Kg_csr.row_ptr[fi]; k < Kg_csr.row_ptr[fi + 1]; ++k) {
            int j = full_to_free[Kg_csr.col_ind[k]];
            if (j >= 0) Nff_coo.add(i, j, -Kg_csr.values[k]);
        }
    }
    CSRMatrix K_ff = Kff_coo.to_csr();
    CSRMatrix N_ff = Nff_coo.to_csr();

    // Factorize K_ff (SPD) once
    bool use_eigen = has_eigen_backend();
    EigenLDLTFactor eigen_factor;
    CholeskySolver dense_chol;
    if (use_eigen) {
        eigen_factor.factor(K_ff);
    } else {
        auto K_dense = DenseMatrix::from_csr(K_ff);
        dense_chol.factor(K_dense);
    }
    auto solve_K = [&](const std::vector<double>& rhs) {
        return use_eigen ? eigen_factor.solve(rhs) : dense_chol.solve(rhs);
    };

    const int q_dim = std::min(nfree, std::max(num_modes + 4, 2 * num_modes));
    std::vector<std::vector<double>> V(q_dim, std::vector<double>(nfree, 0.0));
    for (int j = 0; j < q_dim; ++j) {
        for (int i = 0; i < nfree; ++i) {
            V[j][i] = std::sin((j + 1) * 3.14159265358979323846 * (i + 1.0) / (nfree + 1.0))
                    + 0.25 * std::cos((j + 2) * (i + 0.5));
        }
        // K-orthonormalize
        for (int p = 0; p < j; ++p) {
            auto Kv_p = K_ff * V[p];
            double dot = 0.0;
            for (int i = 0; i < nfree; ++i) dot += V[j][i] * Kv_p[i];
            for (int i = 0; i < nfree; ++i) V[j][i] -= dot * V[p][i];
        }
        auto Kv_j = K_ff * V[j];
        double norm2 = 0.0;
        for (int i = 0; i < nfree; ++i) norm2 += V[j][i] * Kv_j[i];
        double invn = (norm2 > 1e-30) ? 1.0 / std::sqrt(norm2) : 0.0;
        for (int i = 0; i < nfree; ++i) V[j][i] *= invn;
    }

    BucklingResult result;
    std::vector<double> prev_mu(q_dim, 0.0);

    for (int iter = 0; iter < max_iter; ++iter) {
        result.iterations = iter + 1;

        // Z = K_ff^-1 * (N_ff * V) -> eigenvalues mu = 1 / lambda
        std::vector<std::vector<double>> Z(q_dim);
        for (int j = 0; j < q_dim; ++j) {
            auto rhs = N_ff * V[j];
            Z[j] = solve_K(rhs);
        }

        // Project onto subspace: A_sub = Z^T K_ff Z = V^T N_ff Z, B_sub = Z^T K_ff Z
        // Actually in K_ff * phi = lambda * N_ff * phi:
        // K_sub = Z^T K_ff Z, N_sub = Z^T N_ff Z -> K_sub c = lambda N_sub c
        // Equivalent to standard symmetric form on K_sub-orthonormalized Z:
        // Orthonormalize Z w.r.t. K_ff
        for (int j = 0; j < q_dim; ++j) {
            for (int p = 0; p < j; ++p) {
                auto Kz_p = K_ff * Z[p];
                double dot = 0.0;
                for (int i = 0; i < nfree; ++i) dot += Z[j][i] * Kz_p[i];
                for (int i = 0; i < nfree; ++i) Z[j][i] -= dot * Z[p][i];
            }
            auto Kz_j = K_ff * Z[j];
            double n2 = 0.0;
            for (int i = 0; i < nfree; ++i) n2 += Z[j][i] * Kz_j[i];
            double inv = (n2 > 1e-30) ? 1.0 / std::sqrt(n2) : 0.0;
            for (int i = 0; i < nfree; ++i) Z[j][i] *= inv;
        }

        // Compute N_sub = Z^T N_ff Z (symmetric, eigenvalues mu = 1/lambda)
        std::vector<double> N_sub_flat(q_dim * q_dim, 0.0);
        std::vector<std::vector<double>> NZ(q_dim);
        for (int j = 0; j < q_dim; ++j) NZ[j] = N_ff * Z[j];
        for (int a_i = 0; a_i < q_dim; ++a_i) {
            for (int b_i = a_i; b_i < q_dim; ++b_i) {
                double s = 0.0;
                for (int i = 0; i < nfree; ++i) s += Z[a_i][i] * NZ[b_i][i];
                N_sub_flat[a_i * q_dim + b_i] = s;
                N_sub_flat[b_i * q_dim + a_i] = s;
            }
        }

        std::vector<double> mu;
        std::vector<double> Q_flat;
        dynamics::detail::jacobi_symmetric_eigen(q_dim, N_sub_flat, mu, Q_flat);

        // Sort descending by mu (largest positive mu -> smallest positive lambda = 1/mu)
        std::vector<int> idx(q_dim);
        for (int i = 0; i < q_dim; ++i) idx[i] = i;
        std::sort(idx.begin(), idx.end(), [&](int a_i, int b_i) { return mu[a_i] > mu[b_i]; });

        std::vector<std::vector<double>> V_next(q_dim, std::vector<double>(nfree, 0.0));
        std::vector<double> cur_mu(q_dim, 0.0);
        for (int j = 0; j < q_dim; ++j) {
            int col = idx[j];
            cur_mu[j] = mu[col];
            for (int k = 0; k < q_dim; ++k) {
                double c = Q_flat[k * q_dim + col];
                for (int i = 0; i < nfree; ++i) V_next[j][i] += c * Z[k][i];
            }
        }
        V = std::move(V_next);

        double max_diff = 0.0;
        int check_cnt = std::min(num_modes, q_dim);
        for (int j = 0; j < check_cnt; ++j) {
            if (cur_mu[j] > 1e-12) {
                max_diff = std::max(max_diff, std::abs(cur_mu[j] - prev_mu[j]) / std::abs(cur_mu[j]));
            }
        }
        prev_mu = cur_mu;

        if (iter > 3 && max_diff < tol) {
            result.converged = true;
            break;
        }
    }

    for (int j = 0; j < q_dim && static_cast<int>(result.load_factors.size()) < num_modes; ++j) {
        if (prev_mu[j] > 1e-10) {
            result.load_factors.push_back(1.0 / prev_mu[j]);
            std::vector<double> full_mode(ndof, 0.0);
            double mx = 0.0;
            for (int i = 0; i < nfree; ++i) {
                full_mode[free_to_full[i]] = V[j][i];
                mx = std::max(mx, std::abs(V[j][i]));
            }
            if (mx > 1e-15) {
                for (double& x : full_mode) x /= mx;
            }
            result.mode_shapes.push_back(std::move(full_mode));
        }
    }
    return result;
}

inline double max_buckling_residual(
    const Mesh& m,
    const std::vector<double>& u_ref,
    const BucklingResult& res,
    IntegrationType integration = IntegrationType::FULL) {
    if (res.load_factors.empty() || res.mode_shapes.empty()) return 1.0;
    const int ndof = m.num_dofs();
    auto K_csr = fea::assemble(m, integration).to_csr();
    CSRMatrix Kg_csr = (m.num_tet10s() > 0)
        ? assemble_geometric_stiffness_t10(m, u_ref)
        : assemble_geometric_stiffness_q4(m, u_ref);

    std::vector<bool> is_fixed(ndof, false);
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) is_fixed[dof] = true;
    }
    std::vector<int> free_to_full;
    std::vector<int> full_to_free(ndof, -1);
    for (int i = 0; i < ndof; ++i) {
        if (!is_fixed[i]) {
            full_to_free[i] = static_cast<int>(free_to_full.size());
            free_to_full.push_back(i);
        }
    }
    const int nfree = static_cast<int>(free_to_full.size());
    if (nfree == 0) return 1.0;

    COOMatrix Kff_coo(nfree, nfree), Nff_coo(nfree, nfree);
    for (int i = 0; i < nfree; ++i) {
        int fi = free_to_full[i];
        for (int k = K_csr.row_ptr[fi]; k < K_csr.row_ptr[fi + 1]; ++k) {
            int j = full_to_free[K_csr.col_ind[k]];
            if (j >= 0) Kff_coo.add(i, j, K_csr.values[k]);
        }
        for (int k = Kg_csr.row_ptr[fi]; k < Kg_csr.row_ptr[fi + 1]; ++k) {
            int j = full_to_free[Kg_csr.col_ind[k]];
            if (j >= 0) Nff_coo.add(i, j, -Kg_csr.values[k]);
        }
    }
    CSRMatrix K_ff = Kff_coo.to_csr();
    CSRMatrix N_ff = Nff_coo.to_csr();

    double max_res = 0.0;
    const size_t nmodes = std::min(res.load_factors.size(), res.mode_shapes.size());
    for (size_t m_idx = 0; m_idx < nmodes; ++m_idx) {
        double lam = res.load_factors[m_idx];
        const auto& full_phi = res.mode_shapes[m_idx];
        std::vector<double> phi(nfree, 0.0);
        for (int i = 0; i < nfree; ++i) phi[i] = full_phi[free_to_full[i]];
        auto Kphi = K_ff * phi;
        auto Nphi = N_ff * phi;
        double num2 = 0.0, k2 = 0.0, n2 = 0.0;
        for (int i = 0; i < nfree; ++i) {
            double r = Kphi[i] - lam * Nphi[i];
            num2 += r * r;
            k2 += Kphi[i] * Kphi[i];
            n2 += (lam * Nphi[i]) * (lam * Nphi[i]);
        }
        double denom = std::max({std::sqrt(k2), std::sqrt(n2), 1e-300});
        max_res = std::max(max_res, std::sqrt(num2) / denom);
    }
    return max_res;
}

}  // namespace buckling
