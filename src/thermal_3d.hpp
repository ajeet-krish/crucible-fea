#pragma once
#include "fea_types.hpp"
#include "elements_3d.hpp"
#include "loads_3d.hpp"
#include "thermal.hpp"
#include "sparse.hpp"
#include "solver.hpp"
#include <vector>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>

// ==========================================================================
// 3D STEADY-STATE THERMAL SOLVER (T10 quadratic tetrahedra + T6/T3 faces)
// Solves: div(k * grad(T)) + Q = 0
// ==========================================================================

namespace thermal_3d {

struct Thermal3DConfig {
    LinearSolverType solver = LinearSolverType::AUTO;
    int cg_max_iter = 10000;
    double cg_tol = 1e-10;
    int rad_max_iter = 30;
    double rad_tol = 1e-6;
    double rad_initial_T = 300.0;
    bool verbose = false;
};

struct Thermal3DSurfaceFlux {
    std::vector<std::vector<int>> faces;
    double q_n = 0.0;  // W/m^2 (positive = heat into domain)
    std::vector<double> face_q_n; // optional per-face q_n values parallel to faces
};

struct Thermal3DConvection {
    std::vector<std::vector<int>> faces;
    double h = 0.0;      // W/(m^2*K), used when face_h is empty
    double T_inf = 300.0; // K, used when face_T_inf is empty
    std::vector<double> face_h; // optional per-face h values parallel to faces
    std::vector<double> face_T_inf; // optional per-face T_inf values parallel to faces
};

struct Thermal3DRadiation {
    std::vector<std::vector<int>> faces;
    double emissivity = 0.85;
    double T_ambient = 4.0;
};

struct Thermal3DResult {
    std::vector<double> temperature;
    double solve_time_ms = 0.0;
    int cg_iterations = 0;
    int newton_iterations = 0;
    bool success = false;
    bool metrics_available = false;
    double residual_relative = 0.0;
    double equilibrium_relative = 0.0;
    double energy_relative = 0.0;
};

inline Thermal3DResult solve_thermal_3d(
    const Mesh& m,
    const std::vector<thermal::ThermalDirichletBC>& dirichlet_bcs,
    const std::vector<Thermal3DSurfaceFlux>& flux_bcs = {},
    const std::vector<Thermal3DConvection>& conv_bcs = {},
    double volumetric_Q = 0.0,
    Thermal3DConfig config = Thermal3DConfig{},
    const std::vector<Thermal3DRadiation>& rad_bcs = {},
    const std::vector<double>& element_heat_source = {})
{
    auto t_start = std::chrono::high_resolution_clock::now();
    const int n = m.num_nodes();

    COOMatrix K_coo(n, n);
    std::vector<double> f(n, 0.0);

    // 4-point Hammer/Keast quadrature for T10
    const double alpha = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double beta  = (5.0 - std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = {
        { beta,  beta,  beta  },
        { alpha, beta,  beta  },
        { beta,  alpha, beta  },
        { beta,  beta,  alpha }
    };
    const double gw = 1.0 / 24.0;

    // 1. Volume assembly for T10 elements
    for (int e = 0; e < m.num_tet10s(); ++e) {
        if ((e & 255) == 0) runtime::check_interrupt_now();
        const auto& elem = m.tet10_elements[e];
        std::array<Node, 10> elem_nodes;
        for (int i = 0; i < 10; ++i) elem_nodes[i] = m.nodes[elem[i]];
        double k_cond = m.material_for_element(e).k;

        std::array<std::array<double, 10>, 10> Ke{};
        std::array<double, 10> fe{};

        double q_e = (e < static_cast<int>(element_heat_source.size())) ? element_heat_source[e] : volumetric_Q;
        for (int g = 0; g < 4; ++g) {
            auto J = elements::T10Element::jacobian(elem_nodes, gp[g][0], gp[g][1], gp[g][2]);
            double detJ = std::abs(elements::T10Element::det3(J));
            auto invJ = elements::T10Element::inv3(J);
            auto dN = elements::T10Element::shape_derivs(gp[g][0], gp[g][1], gp[g][2]);
            double w = detJ * gw;

            std::array<std::array<double, 3>, 10> dNdx{};
            for (int i = 0; i < 10; ++i) {
                dNdx[i][0] = invJ[0]*dN[i][0] + invJ[1]*dN[i][1] + invJ[2]*dN[i][2];
                dNdx[i][1] = invJ[3]*dN[i][0] + invJ[4]*dN[i][1] + invJ[5]*dN[i][2];
                dNdx[i][2] = invJ[6]*dN[i][0] + invJ[7]*dN[i][1] + invJ[8]*dN[i][2];
            }

            for (int i = 0; i < 10; ++i) {
                for (int j = i; j < 10; ++j) {
                    double dot = dNdx[i][0]*dNdx[j][0] + dNdx[i][1]*dNdx[j][1] + dNdx[i][2]*dNdx[j][2];
                    Ke[i][j] += k_cond * dot * w;
                }
            }

            if (q_e != 0.0) {
                std::array<double, 10> N{};
                elements::T10Element::shape_funcs(gp[g][0], gp[g][1], gp[g][2], N);
                for (int i = 0; i < 10; ++i) {
                    fe[i] += q_e * N[i] * w;
                }
            }
        }

        for (int i = 0; i < 10; ++i) {
            f[elem[i]] += fe[i];
            for (int j = 0; j < 10; ++j) {
                double val = (i <= j) ? Ke[i][j] : Ke[j][i];
                K_coo.add(elem[i], elem[j], val);
            }
        }
    }

    // 2. Surface Neumann heat flux
    double gu[6], gv[6], tri_w[6];
    loads_3d::TriGauss6::points(gu, gv, tri_w);
    std::vector<double> N_face;

    for (const auto& fbc : flux_bcs) {
        for (size_t fi = 0; fi < fbc.faces.size(); ++fi) {
            const auto& face = fbc.faces[fi];
            const double q_local = (fi < fbc.face_q_n.size()) ? fbc.face_q_n[fi] : fbc.q_n;
            const int nfn = static_cast<int>(face.size());
            for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                Node pos;
                std::array<double, 3> n_hat;
                double j_area = 0.0;
                loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                double w_area = j_area * tri_w[g];
                for (int i = 0; i < nfn; ++i) {
                    f[face[i]] += q_local * N_face[i] * w_area;
                }
            }
        }
    }

    // 3. Surface Robin convection: K += integral(h * N_i * N_j dA), f += integral(h * T_inf * N_i dA)
    for (const auto& cbc : conv_bcs) {
        if (cbc.h == 0.0 && cbc.face_h.empty()) continue;
        for (size_t fi = 0; fi < cbc.faces.size(); ++fi) {
            const auto& face = cbc.faces[fi];
            double h_local = (fi < cbc.face_h.size()) ? cbc.face_h[fi] : cbc.h;
            if (h_local == 0.0) continue;
            double T_inf_local = (fi < cbc.face_T_inf.size()) ? cbc.face_T_inf[fi] : cbc.T_inf;
            const int nfn = static_cast<int>(face.size());
            for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                Node pos;
                std::array<double, 3> n_hat;
                double j_area = 0.0;
                loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                double w_area = j_area * tri_w[g];
                for (int i = 0; i < nfn; ++i) {
                    f[face[i]] += h_local * T_inf_local * N_face[i] * w_area;
                    for (int j = 0; j < nfn; ++j) {
                        K_coo.add(face[i], face[j], h_local * N_face[i] * N_face[j] * w_area);
                    }
                }
            }
        }
    }

    Thermal3DResult result;
    LinearSolverType chosen = config.solver;
    if (chosen == LinearSolverType::AUTO) {
        chosen = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    }

    auto solve_linear_system = [&](const CSRMatrix& A_csr, const std::vector<double>& rhs, int& cg_iters, bool& ok) {
        runtime::check_interrupt_now();
        if (chosen == LinearSolverType::EIGEN_LDLT) {
            ok = true;
            return solve_eigen_ldlt(A_csr, rhs);
        } else if (chosen == LinearSolverType::CHOLESKY_DENSE) {
            CholeskySolver chol;
            chol.factor(DenseMatrix::from_csr(A_csr));
            ok = true;
            return chol.solve(rhs);
        } else {
            preconditioners::SSOR prec(1.0);
            prec.setup(A_csr);
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto cg_res = cg.solve(A_csr, rhs, prec);
            cg_iters += cg_res.iterations;
            ok = cg_res.converged;
            return cg_res.x;
        }
    };

    if (rad_bcs.empty()) {
        // 4. Convert to CSR & apply exact symmetric Dirichlet elimination (1 DOF/node)
        auto K_csr = K_coo.to_csr();
        std::vector<bool> is_constrained(n, false);
        std::vector<double> prescribed(n, 0.0);
        for (const auto& bc : dirichlet_bcs) {
            if (bc.node >= 0 && bc.node < n) {
                is_constrained[bc.node] = true;
                prescribed[bc.node] = bc.value;
            }
        }
        for (int i = 0; i < n; ++i) {
            if (is_constrained[i]) {
                for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
                    K_csr.values[k] = (K_csr.col_ind[k] == i) ? 1.0 : 0.0;
                }
                f[i] = prescribed[i];
            } else {
                for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
                    int j = K_csr.col_ind[k];
                    if (is_constrained[j]) {
                        f[i] -= K_csr.values[k] * prescribed[j];
                        K_csr.values[k] = 0.0;
                    }
                }
            }
        }

        // 5. Linear solve
        result.temperature = solve_linear_system(K_csr, f, result.cg_iterations, result.success);
        if (result.temperature.size() == static_cast<size_t>(n)) {
            std::vector<double> KT;
            K_csr.multiply(result.temperature, KT);
            double r2 = 0.0, f2 = 0.0, rf2 = 0.0, ff2 = 0.0, uKu = 0.0, uf = 0.0;
            for (int i = 0; i < n; ++i) {
                const double Ti = result.temperature[static_cast<size_t>(i)];
                const double fi = f[static_cast<size_t>(i)];
                const double ri = KT[static_cast<size_t>(i)] - fi;
                r2 += ri * ri; f2 += fi * fi;
                if (!is_constrained[i]) { rf2 += ri * ri; ff2 += fi * fi; }
                uKu += Ti * KT[static_cast<size_t>(i)];
                uf += Ti * fi;
            }
            const double rn = std::sqrt(r2), fn = std::sqrt(f2);
            result.residual_relative = (fn > 1e-300) ? (rn / fn) : (rn > 1e-300 ? 1.0 : 0.0);
            const double rfn = std::sqrt(rf2), ffn = std::sqrt(ff2);
            result.equilibrium_relative = (ffn > 1e-300) ? (rfn / ffn) : (rfn > 1e-300 ? 1.0 : 0.0);
            const double e1 = 0.5 * uKu, e2 = 0.5 * uf;
            const double denom = std::max(std::abs(e1), std::abs(e2));
            result.energy_relative = (denom > 1e-300) ? (std::abs(e1 - e2) / denom) : 0.0;
            result.metrics_available = true;
        }
    } else {
        // 4-5. Nonlinear Newton-Raphson solve for surface radiation BCs
        constexpr double SIGMA_SB = 5.670374419e-8;
        auto K_lin = K_coo.to_csr();

        std::vector<bool> is_constrained(n, false);
        std::vector<double> prescribed(n, 0.0);
        for (const auto& bc : dirichlet_bcs) {
            if (bc.node >= 0 && bc.node < n) {
                is_constrained[bc.node] = true;
                prescribed[bc.node] = bc.value;
            }
        }

        std::vector<double> T(n, config.rad_initial_T);
        for (int i = 0; i < n; ++i) {
            if (is_constrained[i]) T[i] = prescribed[i];
        }

        for (int iter = 0; iter < config.rad_max_iter; ++iter) {
            runtime::check_interrupt_now();
            result.newton_iterations = iter + 1;
            std::vector<double> R = K_lin * T;
            for (int i = 0; i < n; ++i) R[i] -= f[i];

            COOMatrix J_coo(n, n);
            for (int i = 0; i < n; ++i) {
                for (int k = K_lin.row_ptr[i]; k < K_lin.row_ptr[i + 1]; ++k) {
                    J_coo.add(i, K_lin.col_ind[k], K_lin.values[k]);
                }
            }

            for (const auto& rbc : rad_bcs) {
                if (rbc.emissivity <= 0.0) continue;
                double T_amb4 = std::pow(rbc.T_ambient, 4);
                for (const auto& face : rbc.faces) {
                    const int nfn = static_cast<int>(face.size());
                    for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                        Node pos;
                        std::array<double, 3> n_hat;
                        double j_area = 0.0;
                        loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                        double w_area = j_area * tri_w[g];

                        double T_g = 0.0;
                        for (int i = 0; i < nfn; ++i) T_g += N_face[i] * T[face[i]];
                        T_g = std::max(1.0, T_g);

                        double T_g3 = T_g * T_g * T_g;
                        double q_rad = rbc.emissivity * SIGMA_SB * (T_g3 * T_g - T_amb4);
                        double dq_dT = 4.0 * rbc.emissivity * SIGMA_SB * T_g3;

                        for (int i = 0; i < nfn; ++i) {
                            R[face[i]] += q_rad * N_face[i] * w_area;
                            for (int j = 0; j < nfn; ++j) {
                                J_coo.add(face[i], face[j], dq_dT * N_face[i] * N_face[j] * w_area);
                            }
                        }
                    }
                }
            }

            auto J_csr = J_coo.to_csr();
            std::vector<double> neg_R(n, 0.0);
            for (int i = 0; i < n; ++i) {
                if (is_constrained[i]) {
                    for (int k = J_csr.row_ptr[i]; k < J_csr.row_ptr[i + 1]; ++k) {
                        J_csr.values[k] = (J_csr.col_ind[k] == i) ? 1.0 : 0.0;
                    }
                    neg_R[i] = 0.0;
                } else {
                    neg_R[i] = -R[i];
                    for (int k = J_csr.row_ptr[i]; k < J_csr.row_ptr[i + 1]; ++k) {
                        if (is_constrained[J_csr.col_ind[k]]) {
                            J_csr.values[k] = 0.0;
                        }
                    }
                }
            }

            bool lin_ok = false;
            std::vector<double> dT = solve_linear_system(J_csr, neg_R, result.cg_iterations, lin_ok);
            if (!lin_ok) break;

            double alpha = 1.0;
            for (int damp = 0; damp < 10; ++damp) {
                bool valid = true;
                for (int i = 0; i < n; ++i) {
                    if (T[i] + alpha * dT[i] <= 1.0) {
                        valid = false;
                        break;
                    }
                }
                if (valid) break;
                alpha *= 0.5;
            }

            double max_step = 0.0;
            for (int i = 0; i < n; ++i) {
                if (!is_constrained[i]) {
                    double step = alpha * dT[i];
                    T[i] += step;
                    max_step = std::max(max_step, std::abs(step));
                }
            }

            if (max_step < config.rad_tol) {
                result.success = true;
                break;
            }
        }
        result.temperature = std::move(T);
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    result.solve_time_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    return result;
}

// ------------------------------------------------------------------
// 3D Transient Heat Conduction: C dT/dt + K T = f(t)
// Supports Backward Euler (theta = 1.0) and Crank-Nicolson (theta = 0.5)
// ------------------------------------------------------------------
struct TransientThermal3DConfig {
    double dt = 1.0;
    int num_steps = 10;
    double theta = 1.0;
    double initial_T = 300.0;
};

struct TransientThermal3DResult {
    std::vector<double> times;
    std::vector<std::vector<double>> history;
    std::vector<double> final_temperature;
    bool success = true;
};

inline CSRMatrix assemble_capacity_3d(const Mesh& m) {
    const int n = m.num_nodes();
    COOMatrix C_coo(n, n);

    const double a = (5.0 - std::sqrt(5.0)) / 20.0;
    const double b = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = { {a, a, a}, {b, a, a}, {a, b, a}, {a, a, b} };
    const double wq = 1.0 / 24.0;

    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& elem = m.tet10_elements[e];
        const auto& mat_e = m.material_for_element(e);
        double rho_cp = mat_e.rho * mat_e.cp;
        if (rho_cp <= 0.0) continue;

        std::array<Node, 10> en;
        for (int i = 0; i < 10; ++i) en[i] = m.nodes[elem[i]];

        double Ce[10][10]{};
        for (int q = 0; q < 4; ++q) {
            std::array<double, 10> N{};
            elements::T10Element::shape_funcs(gp[q][0], gp[q][1], gp[q][2], N);
            auto dN_nat = elements::T10Element::shape_derivs(gp[q][0], gp[q][1], gp[q][2]);
            double J[3][3] = {};
            for (int i = 0; i < 10; ++i) {
                J[0][0] += dN_nat[i][0] * en[i].x; J[0][1] += dN_nat[i][0] * en[i].y; J[0][2] += dN_nat[i][0] * en[i].z;
                J[1][0] += dN_nat[i][1] * en[i].x; J[1][1] += dN_nat[i][1] * en[i].y; J[1][2] += dN_nat[i][1] * en[i].z;
                J[2][0] += dN_nat[i][2] * en[i].x; J[2][1] += dN_nat[i][2] * en[i].y; J[2][2] += dN_nat[i][2] * en[i].z;
            }
            double detJ =
                J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1])
              - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0])
              + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
            if (detJ <= 0.0) continue;

            double w = wq * detJ * rho_cp;
            for (int i = 0; i < 10; ++i)
                for (int j = 0; j < 10; ++j)
                    Ce[i][j] += w * N[i] * N[j];
        }
        for (int i = 0; i < 10; ++i)
            for (int j = 0; j < 10; ++j)
                if (std::abs(Ce[i][j]) > 0.0) C_coo.add(elem[i], elem[j], Ce[i][j]);
    }
    return C_coo.to_csr();
}

template <typename LoadScaleFn>
inline TransientThermal3DResult solve_transient_thermal_3d(
    const Mesh& m,
    const std::vector<thermal::ThermalDirichletBC>& dirichlet_bcs,
    const std::vector<Thermal3DSurfaceFlux>& flux_bcs,
    const std::vector<Thermal3DConvection>& conv_bcs,
    const std::vector<Thermal3DRadiation>& rad_bcs,
    const TransientThermal3DConfig& cfg,
    LoadScaleFn load_scale_fn) {

    const int n = m.num_nodes();
    CSRMatrix C = assemble_capacity_3d(m);

    // Assemble base conductivity + convection matrix K_base and base flux vector f_flux
    COOMatrix K_coo(n, n);
    std::vector<double> f_flux(n, 0.0), f_conv(n, 0.0);

    const double a = (5.0 - std::sqrt(5.0)) / 20.0;
    const double b = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = { {a, a, a}, {b, a, a}, {a, b, a}, {a, a, b} };
    const double wq = 1.0 / 24.0;

    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& elem = m.tet10_elements[e];
        const auto& mat_e = m.material_for_element(e);
        std::array<Node, 10> en;
        for (int i = 0; i < 10; ++i) en[i] = m.nodes[elem[i]];

        double Ke[10][10]{};
        for (int q = 0; q < 4; ++q) {
            auto dN_nat = elements::T10Element::shape_derivs(gp[q][0], gp[q][1], gp[q][2]);
            double J[3][3] = {};
            for (int i = 0; i < 10; ++i) {
                J[0][0] += dN_nat[i][0] * en[i].x; J[0][1] += dN_nat[i][0] * en[i].y; J[0][2] += dN_nat[i][0] * en[i].z;
                J[1][0] += dN_nat[i][1] * en[i].x; J[1][1] += dN_nat[i][1] * en[i].y; J[1][2] += dN_nat[i][1] * en[i].z;
                J[2][0] += dN_nat[i][2] * en[i].x; J[2][1] += dN_nat[i][2] * en[i].y; J[2][2] += dN_nat[i][2] * en[i].z;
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
            for (int i = 0; i < 10; ++i)
                for (int c = 0; c < 3; ++c)
                    dNdx[i][c] = invJ[c][0]*dN_nat[i][0] + invJ[c][1]*dN_nat[i][1] + invJ[c][2]*dN_nat[i][2];

            double w = wq * detJ * mat_e.k;
            for (int i = 0; i < 10; ++i)
                for (int j = 0; j < 10; ++j)
                    Ke[i][j] += w * (dNdx[i][0]*dNdx[j][0] + dNdx[i][1]*dNdx[j][1] + dNdx[i][2]*dNdx[j][2]);
        }
        for (int i = 0; i < 10; ++i)
            for (int j = 0; j < 10; ++j)
                if (std::abs(Ke[i][j]) > 0.0) K_coo.add(elem[i], elem[j], Ke[i][j]);
    }

    double gu[6], gv[6], tri_w[6];
    loads_3d::TriGauss6::points(gu, gv, tri_w);
    std::vector<double> N_face;

    for (const auto& fbc : flux_bcs) {
        for (const auto& face : fbc.faces) {
            int nfn = static_cast<int>(face.size());
            for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                Node pos; std::array<double, 3> n_hat; double j_area = 0.0;
                loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                double w_area = j_area * tri_w[g];
                for (int i = 0; i < nfn; ++i) f_flux[face[i]] += fbc.q_n * N_face[i] * w_area;
            }
        }
    }

    for (const auto& cbc : conv_bcs) {
        if (cbc.h <= 0.0) continue;
        for (const auto& face : cbc.faces) {
            int nfn = static_cast<int>(face.size());
            for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                Node pos; std::array<double, 3> n_hat; double j_area = 0.0;
                loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                double w_area = j_area * tri_w[g];
                for (int i = 0; i < nfn; ++i) {
                    f_conv[face[i]] += cbc.h * cbc.T_inf * N_face[i] * w_area;
                    for (int j = 0; j < nfn; ++j) {
                        K_coo.add(face[i], face[j], cbc.h * N_face[i] * N_face[j] * w_area);
                    }
                }
            }
        }
    }

    CSRMatrix K = K_coo.to_csr();
    std::vector<bool> is_constrained(n, false);
    std::vector<double> prescribed(n, 0.0);
    for (const auto& bc : dirichlet_bcs) {
        if (bc.node >= 0 && bc.node < n) {
            is_constrained[bc.node] = true;
            prescribed[bc.node] = bc.value;
        }
    }

    std::vector<double> T(n, cfg.initial_T);
    for (int i = 0; i < n; ++i) if (is_constrained[i]) T[i] = prescribed[i];

    TransientThermal3DResult res;
    res.times.push_back(0.0);
    res.history.push_back(T);

    constexpr double SIGMA_SB = 5.670374419e-8;
    const double dt = cfg.dt;
    const double th = cfg.theta;

    for (int step = 1; step <= cfg.num_steps; ++step) {
        double t_cur = step * dt;
        double s_prev = load_scale_fn((step - 1) * dt);
        double s_cur = load_scale_fn(t_cur);

        // Linearized radiation tangent evaluated at current T: h_rad = 4 eps sigma T^3, f_rad = eps sigma (3 T^4 + T_amb^4)
        COOMatrix A_coo(n, n);
        for (int i = 0; i < n; ++i) {
            for (int k = C.row_ptr[i]; k < C.row_ptr[i + 1]; ++k)
                A_coo.add(i, C.col_ind[k], C.values[k] / dt);
            for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k)
                A_coo.add(i, K.col_ind[k], th * K.values[k]);
        }

        std::vector<double> rhs(n, 0.0);
        auto CT = C * T;
        auto KT = K * T;
        for (int i = 0; i < n; ++i) {
            rhs[i] = CT[i] / dt - (1.0 - th) * KT[i]
                   + f_conv[i]
                   + (th * s_cur + (1.0 - th) * s_prev) * f_flux[i];
        }

        for (const auto& rbc : rad_bcs) {
            if (rbc.emissivity <= 0.0) continue;
            double Tamb4 = std::pow(rbc.T_ambient, 4);
            for (const auto& face : rbc.faces) {
                int nfn = static_cast<int>(face.size());
                for (int g = 0; g < loads_3d::TriGauss6::NGP; ++g) {
                    Node pos; std::array<double, 3> n_hat; double j_area = 0.0;
                    loads_3d::eval_face_geometry(m, face, gu[g], gv[g], N_face, pos, n_hat, j_area);
                    double w_area = j_area * tri_w[g];
                    double Tg = 0.0;
                    for (int i = 0; i < nfn; ++i) Tg += N_face[i] * T[face[i]];
                    Tg = std::max(1.0, Tg);
                    double Tg3 = Tg * Tg * Tg;
                    double h_rad = 4.0 * rbc.emissivity * SIGMA_SB * Tg3;
                    double f_r = rbc.emissivity * SIGMA_SB * (3.0 * Tg3 * Tg + Tamb4);
                    for (int i = 0; i < nfn; ++i) {
                        rhs[face[i]] += f_r * N_face[i] * w_area;
                        for (int j = 0; j < nfn; ++j) {
                            A_coo.add(face[i], face[j], h_rad * N_face[i] * N_face[j] * w_area);
                        }
                    }
                }
            }
        }

        CSRMatrix A = A_coo.to_csr();
        for (int i = 0; i < n; ++i) {
            if (is_constrained[i]) {
                for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k)
                    A.values[k] = (A.col_ind[k] == i) ? 1.0 : 0.0;
                rhs[i] = prescribed[i];
            } else {
                for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
                    int j = A.col_ind[k];
                    if (is_constrained[j]) {
                        rhs[i] -= A.values[k] * prescribed[j];
                        A.values[k] = 0.0;
                    }
                }
            }
        }

        if (has_eigen_backend()) {
            T = solve_eigen_ldlt(A, rhs);
        } else {
            preconditioners::SSOR prec(1.0);
            prec.setup(A);
            CGSolver cg(10000, 1e-10);
            T = cg.solve(A, rhs, prec).x;
        }
        res.times.push_back(t_cur);
        res.history.push_back(T);
    }

    res.final_temperature = T;
    return res;
}

}  // namespace thermal_3d
