#pragma once
#include "fea_types.hpp"
#include "elements.hpp"
#include "elements_3d.hpp"
#include "sparse.hpp"
#include "solver.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <string>
#include <variant>

// ==========================================================================
// DYNAMICS -- Mass matrix, Newmark-beta, Modal analysis
// ==========================================================================
//
// Time-domain structural dynamics:
//   M * u'' + C * u' + K * u = f(t)
//
// where M = mass matrix, C = damping matrix, K = stiffness matrix
//
// Consistent mass matrix for Q4:
//   M = integral(rho * N^T * N * detJ * t * dxi * deta)
//
// Newmark-beta method:
//   u_{n+1} = u_n + dt*v_n + (dt^2/2)*((1-2*beta)*a_n + 2*beta*a_{n+1})
//   v_{n+1} = v_n + dt*((1-gamma)*a_n + gamma*a_{n+1})
//   where beta and gamma control stability and accuracy:
//     beta=1/4, gamma=1/2: trapezoidal (unconditionally stable, 2nd order)
//     beta=1/6, gamma=1/2: linear acceleration (conditionally stable)
//     beta=0, gamma=1/2: central difference (explicit, conditionally stable)
//
// Modal analysis:
//   K * phi = omega^2 * M * phi
//   Solved via subspace iteration or inverse iteration

namespace dynamics {

// ------------------------------------------------------------------
// Consistent mass matrix for Q4 element (8x8)
// M_ij = integral(rho * N_i * N_j * detJ * t * dxi * deta)
//
// Analytical integration for bilinear Q4:
//   M_consistent = (rho * t * detJ / 4) * [[2,0,1,0,1,0,1,0],
//                                            [0,2,0,1,0,1,0,1],
//                                            [1,0,2,0,1,0,1,0],
//                                            ...]
// ------------------------------------------------------------------
struct Q4MassMatrix {
    static std::array<std::array<double, 8>, 8> consistent(
        const std::array<Node, 4>& elem_nodes,
        double rho, double t) {

        std::array<std::array<double, 8>, 8> M{};

        const double GP = 1.0 / std::sqrt(3.0);
        const double gp2[2] = { -GP, GP };
        const double gw2[2] = { 1.0, 1.0 };

        static const double xi_pts[4]  = { -1.0,  1.0,  1.0, -1.0 };
        static const double eta_pts[4] = { -1.0, -1.0,  1.0,  1.0 };

        for (int gi = 0; gi < 2; ++gi) {
            for (int gj = 0; gj < 2; ++gj) {
                double xi = gp2[gi], eta = gp2[gj];

                // Compute Jacobian at this Gauss point
                double J11 = 0.0, J12 = 0.0, J21 = 0.0, J22 = 0.0;
                for (int i = 0; i < 4; ++i) {
                    double dN_dxi  = 0.25 * xi_pts[i]  * (1.0 + eta_pts[i] * eta);
                    double dN_deta = 0.25 * (1.0 + xi_pts[i] * xi) * eta_pts[i];
                    J11 += dN_dxi  * elem_nodes[i].x;
                    J12 += dN_dxi  * elem_nodes[i].y;
                    J21 += dN_deta * elem_nodes[i].x;
                    J22 += dN_deta * elem_nodes[i].y;
                }
                double detJ = std::abs(J11 * J22 - J12 * J21);

                // Shape functions at this Gauss point
                double N[4];
                for (int i = 0; i < 4; ++i) {
                    N[i] = 0.25 * (1.0 + xi_pts[i] * xi) * (1.0 + eta_pts[i] * eta);
                }

                double factor = rho * t * detJ * gw2[gi] * gw2[gj];

                // M += N^T * N * factor (block diagonal: x-x and y-y only)
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        double val = N[i] * N[j] * factor;
                        M[2*i][2*j]       += val;   // x-x coupling
                        M[2*i+1][2*j+1]   += val;  // y-y coupling
                    }
                }
            }
        }

        return M;
    }

    // Lumped mass matrix (diagonal, simpler but less accurate)
    // M_lumped = (total_mass / num_nodes) * I
    static std::array<std::array<double, 8>, 8> lumped(
        const std::array<Node, 4>& elem_nodes,
        double rho, double t) {

        // Exact quad area via 2x2 Gauss integration of det(J)
        const double GP = 1.0 / std::sqrt(3.0);
        const double gp2[2] = { -GP, GP };
        static const double xi_pts[4]  = { -1.0,  1.0,  1.0, -1.0 };
        static const double eta_pts[4] = { -1.0, -1.0,  1.0,  1.0 };

        double area = 0.0;
        for (int gi = 0; gi < 2; ++gi) {
            for (int gj = 0; gj < 2; ++gj) {
                double xi = gp2[gi], eta = gp2[gj];
                double J11 = 0.0, J12 = 0.0, J21 = 0.0, J22 = 0.0;
                for (int i = 0; i < 4; ++i) {
                    double dN_dxi  = 0.25 * xi_pts[i]  * (1.0 + eta_pts[i] * eta);
                    double dN_deta = 0.25 * (1.0 + xi_pts[i] * xi) * eta_pts[i];
                    J11 += dN_dxi  * elem_nodes[i].x;
                    J12 += dN_dxi  * elem_nodes[i].y;
                    J21 += dN_deta * elem_nodes[i].x;
                    J22 += dN_deta * elem_nodes[i].y;
                }
                area += std::abs(J11 * J22 - J12 * J21);
            }
        }

        double total_mass = rho * area * t;
        double mass_per_node = total_mass / 4.0;

        std::array<std::array<double, 8>, 8> M{};
        for (int i = 0; i < 8; ++i) {
            M[i][i] = mass_per_node;
        }
        return M;
    }
};

// ------------------------------------------------------------------
// Consistent and HRZ-lumped mass matrix for 3D T10 element (30x30)
// Uses 3x3x3 Gauss-Legendre on [0,1]^3 mapped via Duffy transform
// ------------------------------------------------------------------
struct T10MassMatrix {
    static std::array<std::array<double, 30>, 30> consistent(
        const std::array<Node, 10>& elem_nodes,
        double rho) {

        std::array<std::array<double, 30>, 30> M{};

        const double s35 = std::sqrt(3.0 / 5.0);
        const double x_gl[3] = { 0.5 * (1.0 - s35), 0.5, 0.5 * (1.0 + s35) };
        const double w_gl[3] = { 5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0 };

        for (int ia = 0; ia < 3; ++ia) {
            double a = x_gl[ia];
            double wa = w_gl[ia];
            for (int ib = 0; ib < 3; ++ib) {
                double b = x_gl[ib];
                double wb = w_gl[ib];
                for (int ic = 0; ic < 3; ++ic) {
                    double c = x_gl[ic];
                    double wc = w_gl[ic];

                    double xi = a;
                    double eta = (1.0 - a) * b;
                    double zeta = (1.0 - a) * (1.0 - b) * c;
                    double w_duffy = wa * wb * wc * (1.0 - a) * (1.0 - a) * (1.0 - b);

                    auto J = elements::T10Element::jacobian(elem_nodes, xi, eta, zeta);
                    double detJ = std::abs(elements::T10Element::det3(J));

                    std::array<double, 10> N{};
                    elements::T10Element::shape_funcs(xi, eta, zeta, N);

                    double factor = rho * detJ * w_duffy;
                    for (int i = 0; i < 10; ++i) {
                        for (int j = i; j < 10; ++j) {
                            double val = N[i] * N[j] * factor;
                            for (int d = 0; d < 3; ++d) {
                                M[3 * i + d][3 * j + d] += val;
                                if (i != j) {
                                    M[3 * j + d][3 * i + d] += val;
                                }
                            }
                        }
                    }
                }
            }
        }
        return M;
    }

    static std::array<std::array<double, 30>, 30> lumped(
        const std::array<Node, 10>& elem_nodes,
        double rho) {

        auto M_cons = consistent(elem_nodes, rho);
        std::array<std::array<double, 30>, 30> M{};

        const double s35 = std::sqrt(3.0 / 5.0);
        const double x_gl[3] = { 0.5 * (1.0 - s35), 0.5, 0.5 * (1.0 + s35) };
        const double w_gl[3] = { 5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0 };

        double vol = 0.0;
        for (int ia = 0; ia < 3; ++ia) {
            double a = x_gl[ia];
            for (int ib = 0; ib < 3; ++ib) {
                double b = x_gl[ib];
                for (int ic = 0; ic < 3; ++ic) {
                    double c = x_gl[ic];
                    double xi = a;
                    double eta = (1.0 - a) * b;
                    double zeta = (1.0 - a) * (1.0 - b) * c;
                    double w_duffy = w_gl[ia] * w_gl[ib] * w_gl[ic] * (1.0 - a) * (1.0 - a) * (1.0 - b);
                    auto J = elements::T10Element::jacobian(elem_nodes, xi, eta, zeta);
                    vol += std::abs(elements::T10Element::det3(J)) * w_duffy;
                }
            }
        }

        double total_mass = rho * vol;
        double diag_sum = 0.0;
        for (int i = 0; i < 10; ++i) {
            diag_sum += M_cons[3 * i][3 * i];
        }
        double scale = (diag_sum > 1e-30) ? (total_mass / diag_sum) : 1.0;
        for (int i = 0; i < 10; ++i) {
            double m_i = M_cons[3 * i][3 * i] * scale;
            for (int d = 0; d < 3; ++d) {
                M[3 * i + d][3 * i + d] = m_i;
            }
        }
        return M;
    }
};

// ------------------------------------------------------------------
// Assemble global mass matrix
// ------------------------------------------------------------------
inline CSRMatrix assemble_mass(
    const Mesh& m,
    bool use_lumped = false) {

    int ndof = m.num_dofs();
    COOMatrix M_coo(ndof, ndof);

    for (int e = 0; e < m.num_quads(); ++e) {
        const auto& elem = m.quad_elements[e];
        std::array<Node, 4> elem_nodes;
        for (int i = 0; i < 4; ++i) {
            elem_nodes[i] = m.nodes[elem[i]];
        }

        auto Me = use_lumped ?
            Q4MassMatrix::lumped(elem_nodes, m.mat.rho, m.mat.t) :
            Q4MassMatrix::consistent(elem_nodes, m.mat.rho, m.mat.t);

        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                M_coo.add(m.dof_index(elem[i], 0), m.dof_index(elem[j], 0), Me[2*i][2*j]);
                M_coo.add(m.dof_index(elem[i], 0), m.dof_index(elem[j], 1), Me[2*i][2*j+1]);
                M_coo.add(m.dof_index(elem[i], 1), m.dof_index(elem[j], 0), Me[2*i+1][2*j]);
                M_coo.add(m.dof_index(elem[i], 1), m.dof_index(elem[j], 1), Me[2*i+1][2*j+1]);
            }
        }
    }

    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& elem = m.tet10_elements[e];
        std::array<Node, 10> elem_nodes;
        for (int i = 0; i < 10; ++i) {
            elem_nodes[i] = m.nodes[elem[i]];
        }
        double rho = m.material_for_element(e).rho;
        auto Me = use_lumped ?
            T10MassMatrix::lumped(elem_nodes, rho) :
            T10MassMatrix::consistent(elem_nodes, rho);

        for (int i = 0; i < 10; ++i) {
            for (int j = 0; j < 10; ++j) {
                for (int d = 0; d < 3; ++d) {
                    double val = Me[3 * i + d][3 * j + d];
                    if (val != 0.0) {
                        M_coo.add(m.dof_index(elem[i], d), m.dof_index(elem[j], d), val);
                    }
                }
            }
        }
    }

    for (int e = 0; e < m.num_tets(); ++e) {
        const auto& elem = m.tet_elements[e];
        std::array<Node, 4> elem_nodes;
        for (int i = 0; i < 4; ++i) {
            elem_nodes[i] = m.nodes[elem[i]];
        }
        double vol = elements::T4Element::volume(elem_nodes);
        double rho = m.material_for_element(e).rho;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                double val = 0.0;
                if (use_lumped) {
                    if (i == j) val = rho * vol / 4.0;
                } else {
                    val = (rho * vol / 20.0) * ((i == j) ? 2.0 : 1.0);
                }
                if (val != 0.0) {
                    for (int d = 0; d < 3; ++d) {
                        M_coo.add(m.dof_index(elem[i], d), m.dof_index(elem[j], d), val);
                    }
                }
            }
        }
    }

    // Lumped point masses added to the translational diagonal DOFs
    for (const auto& pm : m.point_masses) {
        if (pm.node < 0 || pm.node >= m.num_nodes() || pm.mass == 0.0) continue;
        for (int d = 0; d < m.effective_dim(); ++d) {
            int dof = m.dof_index(pm.node, d);
            M_coo.add(dof, dof, pm.mass);
        }
    }

    return M_coo.to_csr();
}

// ------------------------------------------------------------------
// Rayleigh damping: C = alpha * M + beta * K
// ------------------------------------------------------------------
inline CSRMatrix assemble_damping(
    const CSRMatrix& M,
    const CSRMatrix& K,
    double alpha = 0.0,   // mass-proportional damping
    double beta = 0.0) {  // stiffness-proportional damping

    int n = M.nrows;
    COOMatrix C_coo(n, n);

    for (int i = 0; i < n; ++i) {
        for (int k = M.row_ptr[i]; k < M.row_ptr[i + 1]; ++k) {
            C_coo.add(i, M.col_ind[k], alpha * M.values[k]);
        }
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
            C_coo.add(i, K.col_ind[k], beta * K.values[k]);
        }
    }

    return C_coo.to_csr();
}

// ------------------------------------------------------------------
// Newmark-beta time integration
//
// At each time step:
//   1. Predict: u_pred = u_n + dt*v_n + (dt^2/2)*((1-2*beta)*a_n)
//   2. Predict: v_pred = v_n + dt*(1-gamma)*a_n
//   3. Solve: (M/dt^2*beta + gamma/dt*beta*C + K) * u_{n+1} = f_{n+1} + ...
//   4. Update: a_{n+1} = (u_{n+1} - u_pred) / (dt^2*beta)
//   5. Update: v_{n+1} = v_pred + dt*gamma*a_{n+1}
// ------------------------------------------------------------------
struct NewmarkResult {
    std::vector<std::vector<double>> displacement_history;  // u at each time step
    std::vector<std::vector<double>> velocity_history;      // v at each time step
    std::vector<std::vector<double>> acceleration_history;  // a at each time step
    std::vector<double> time;
    int num_steps;
};

struct NewmarkConfig {
    double beta = 0.25;   // trapezoidal rule (default)
    double gamma = 0.5;   // trapezoidal rule (default)
    double dt = 0.01;     // time step
    double t_final = 1.0; // final time
    bool use_lumped_mass = true;  // lumped mass for efficiency
};

inline NewmarkResult newmark_beta(
    const Mesh& m,
    const CSRMatrix& K,
    std::vector<double> f_ext,  // constant external force
    NewmarkConfig config = NewmarkConfig{}) {

    int ndof = m.num_dofs();
    int num_steps = static_cast<int>(config.t_final / config.dt) + 1;

    // Assemble mass matrix
    std::cout << "Assembling mass matrix..." << std::endl;
    auto M = assemble_mass(m, config.use_lumped_mass);

    // Apply penalty for Dirichlet BCs to M, K
    double penalty = 1e8;
    COOMatrix M_coo(ndof, ndof);
    COOMatrix K_coo(ndof, ndof);

    for (int i = 0; i < ndof; ++i) {
        for (int k = M.row_ptr[i]; k < M.row_ptr[i + 1]; ++k) {
            M_coo.add(i, M.col_ind[k], M.values[k]);
        }
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
            K_coo.add(i, K.col_ind[k], K.values[k]);
        }
    }

    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        M_coo.add(dof, dof, penalty);
        K_coo.add(dof, dof, penalty);
        f_ext[dof] = penalty * bc.value;
    }

    auto M_csr = M_coo.to_csr();
    auto K_csr = K_coo.to_csr();

    // Effective stiffness: K_eff = K + (1/(beta*dt^2)) * M
    // For simplicity, assemble K_eff = K + M / (beta * dt^2)
    double dt = config.dt;
    double beta = config.beta;
    double gamma = config.gamma;

    COOMatrix K_eff_coo(ndof, ndof);
    double mass_factor = 1.0 / (beta * dt * dt);

    for (int i = 0; i < ndof; ++i) {
        // K_eff = K + mass_factor * M
        for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
            K_eff_coo.add(i, K_csr.col_ind[k], K_csr.values[k]);
        }
        for (int k = M_csr.row_ptr[i]; k < M_csr.row_ptr[i + 1]; ++k) {
            K_eff_coo.add(i, M_csr.col_ind[k], mass_factor * M_csr.values[k]);
        }
    }

    auto K_eff = K_eff_coo.to_csr();

    // Initialize
    NewmarkResult result;
    result.num_steps = num_steps;
    result.displacement_history.resize(num_steps + 1, std::vector<double>(ndof, 0.0));
    result.velocity_history.resize(num_steps + 1, std::vector<double>(ndof, 0.0));
    result.acceleration_history.resize(num_steps + 1, std::vector<double>(ndof, 0.0));
    result.time.resize(num_steps + 1);

    // Initial acceleration: a_0 = M^{-1} * (f - K*u_0 - C*v_0)
    // For simplicity: a_0 = 0 (starts from rest)
    std::vector<double> u(ndof, 0.0);
    std::vector<double> v(ndof, 0.0);
    std::vector<double> a(ndof, 0.0);

    result.time[0] = 0.0;

    std::cout << "Running Newmark-beta integration (" << num_steps << " steps)..." << std::endl;

    for (int step = 0; step < num_steps; ++step) {
        double t = (step + 1) * dt;
        result.time[step + 1] = t;

        // Predict
        std::vector<double> u_pred(ndof), v_pred(ndof);
        for (int i = 0; i < ndof; ++i) {
            u_pred[i] = u[i] + dt * v[i] + 0.5 * dt * dt * (1.0 - 2.0 * beta) * a[i];
            v_pred[i] = v[i] + dt * (1.0 - gamma) * a[i];
        }

        // Effective RHS: f_eff = f_ext + M * (u_pred / (beta*dt^2))
        std::vector<double> f_eff(ndof, 0.0);
        for (int i = 0; i < ndof; ++i) {
            f_eff[i] = f_ext[i];
        }

        // Add mass contribution: M * u_pred * mass_factor
        for (int i = 0; i < ndof; ++i) {
            double mass_contrib = 0.0;
            for (int k = M_csr.row_ptr[i]; k < M_csr.row_ptr[i + 1]; ++k) {
                mass_contrib += M_csr.values[k] * u_pred[M_csr.col_ind[k]];
            }
            f_eff[i] += mass_contrib * mass_factor;
        }

        // Apply Dirichlet BCs to RHS
        for (const auto& bc : m.dirichlet) {
            int dof = m.dof_index(bc.node, bc.dof);
            f_eff[dof] = penalty * bc.value;
        }

        // Solve K_eff * u_{n+1} = f_eff
        CGSolver cg(1000, 1e-8);
        preconditioners::Jacobi M_prec;
        M_prec.setup(K_eff);
        auto solve_result = cg.solve(K_eff, f_eff, M_prec);

        if (!solve_result.converged && step % 100 == 0) {
            std::cout << "  Step " << step << ": CG did not converge" << std::endl;
        }

        u = solve_result.x;

        // Update acceleration and velocity
        for (int i = 0; i < ndof; ++i) {
            a[i] = (u[i] - u_pred[i]) / (beta * dt * dt);
            v[i] = v_pred[i] + gamma * dt * a[i];
        }

        // Store results
        result.displacement_history[step + 1] = u;
        result.velocity_history[step + 1] = v;
        result.acceleration_history[step + 1] = a;

        if (step % 100 == 0) {
            double max_disp = 0.0;
            for (int i = 0; i < ndof; ++i) {
                max_disp = std::max(max_disp, std::abs(u[i]));
            }
            std::cout << "  Step " << step + 1 << "/" << num_steps
                      << " t=" << std::fixed << std::setprecision(3) << t
                      << " max_disp=" << std::scientific << max_disp << std::endl;
        }
    }

    std::cout << "Newmark-beta complete." << std::endl;
    return result;
}

// ------------------------------------------------------------------
// Modal analysis via subspace iteration
//
// Solves: K * phi = omega^2 * M * phi
//
// Algorithm:
//   1. Initialize random vectors X (n x n_modes)
//   2. Iterate:
//      a. Solve K * Y = M * X
//      b. Orthogonalize Y (Gram-Schmidt with M)
//      c. X = Y / ||Y||_M
//   3. Eigenvalues: omega_i^2 = (X^T * K * X) / (X^T * M * X)
// ------------------------------------------------------------------
struct ModalConfig {
    LinearSolverType solver = LinearSolverType::AUTO;
    preconditioners::PreconditionerType prec = preconditioners::PreconditionerType::JACOBI;
    int cg_max_iter = 10000;
    double cg_tol = 1e-10;
    double shift_hz = 0.0;
};

struct ModalResult {
    std::vector<double> natural_frequencies;   // omega (rad/s)
    std::vector<double> frequencies_hz;        // f = omega / (2*pi)
    std::vector<std::vector<double>> mode_shapes;  // phi_i (displacement vectors)
    int num_modes = 0;
    int iterations = 0;
    bool converged = false;
    double max_eigen_residual = 0.0;
    bool eigen_residual_available = false;
    LinearSolverType solver_path = LinearSolverType::AUTO;
    preconditioners::PreconditionerType prec_used = preconditioners::PreconditionerType::JACOBI;
    int inner_iterations = 0;
    bool inner_converged = true;
    std::string algorithm;
    double shift_hz = 0.0;
    std::vector<double> iteration_residuals;
};

namespace detail {

// Cyclic Jacobi eigenvalue solver for small dense symmetric matrix A (q x q)
// Returns eigenvalues ascending and corresponding orthonormal eigenvectors V (columns)
inline void jacobi_symmetric_eigen(
    int q,
    std::vector<double>& A,
    std::vector<double>& eigenvalues,
    std::vector<double>& V,
    double tol = 1e-12,
    int max_sweeps = 100) {

    V.assign(q * q, 0.0);
    for (int i = 0; i < q; ++i) V[i * q + i] = 1.0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off_diag_max = 0.0;
        for (int p = 0; p < q; ++p) {
            for (int r = p + 1; r < q; ++r) {
                off_diag_max = std::max(off_diag_max, std::abs(A[p * q + r]));
            }
        }
        if (off_diag_max < tol) break;

        for (int p = 0; p < q; ++p) {
            for (int r = p + 1; r < q; ++r) {
                double apq = A[p * q + r];
                if (std::abs(apq) < tol * 0.1) continue;

                double app = A[p * q + p];
                double arr = A[r * q + r];
                double tau = (arr - app) / (2.0 * apq);
                double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;

                A[p * q + p] = app - t * apq;
                A[r * q + r] = arr + t * apq;
                A[p * q + r] = 0.0;
                A[r * q + p] = 0.0;

                for (int k = 0; k < q; ++k) {
                    if (k == p || k == r) continue;
                    double akp = A[k * q + p];
                    double akr = A[k * q + r];
                    A[k * q + p] = c * akp - s * akr;
                    A[p * q + k] = A[k * q + p];
                    A[k * q + r] = s * akp + c * akr;
                    A[r * q + k] = A[k * q + r];
                }

                for (int k = 0; k < q; ++k) {
                    double vkp = V[k * q + p];
                    double vkr = V[k * q + r];
                    V[k * q + p] = c * vkp - s * vkr;
                    V[k * q + r] = s * vkp + c * vkr;
                }
            }
        }
    }

    // Sort eigenvalues ascending
    std::vector<int> idx(q);
    for (int i = 0; i < q; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        return A[a * q + a] < A[b * q + b];
    });

    eigenvalues.resize(q);
    std::vector<double> V_sorted(q * q);
    for (int j = 0; j < q; ++j) {
        eigenvalues[j] = A[idx[j] * q + idx[j]];
        for (int i = 0; i < q; ++i) {
            V_sorted[i * q + j] = V[i * q + idx[j]];
        }
    }
    V = std::move(V_sorted);
}

// Solve small q x q generalized symmetric eigenproblem: K_sub * Q = M_sub * Q * Lambda
inline void solve_generalized_eigen(
    int q,
    const std::vector<double>& K_sub,
    const std::vector<double>& M_sub,
    std::vector<double>& eigenvalues,
    std::vector<double>& Q) {

    // Cholesky factor M_sub = L * L^T
    std::vector<double> L(q * q, 0.0);
    for (int i = 0; i < q; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = 0.0;
            for (int k = 0; k < j; ++k) sum += L[i * q + k] * L[j * q + k];
            if (i == j) {
                double diag = std::max(M_sub[i * q + i] - sum, 1e-18);
                L[i * q + j] = std::sqrt(diag);
            } else {
                L[i * q + j] = (M_sub[i * q + j] - sum) / L[j * q + j];
            }
        }
    }

    // Compute L^{-1} (lower triangular)
    std::vector<double> Linv(q * q, 0.0);
    for (int j = 0; j < q; ++j) {
        Linv[j * q + j] = 1.0 / L[j * q + j];
        for (int i = j + 1; i < q; ++i) {
            double sum = 0.0;
            for (int k = j; k < i; ++k) sum += L[i * q + k] * Linv[k * q + j];
            Linv[i * q + j] = -sum / L[i * q + i];
        }
    }

    // A = L^{-1} * K_sub * L^{-T}
    std::vector<double> tmp(q * q, 0.0);
    for (int i = 0; i < q; ++i) {
        for (int j = 0; j < q; ++j) {
            double sum = 0.0;
            for (int k = 0; k <= i; ++k) sum += Linv[i * q + k] * K_sub[k * q + j];
            tmp[i * q + j] = sum;
        }
    }

    std::vector<double> A(q * q, 0.0);
    for (int i = 0; i < q; ++i) {
        for (int j = 0; j < q; ++j) {
            double sum = 0.0;
            for (int k = 0; k <= j; ++k) sum += tmp[i * q + k] * Linv[j * q + k];
            A[i * q + j] = sum;
        }
    }

    std::vector<double> V;
    jacobi_symmetric_eigen(q, A, eigenvalues, V);

    // Recover Q = L^{-T} * V
    Q.assign(q * q, 0.0);
    for (int i = 0; i < q; ++i) {
        for (int j = 0; j < q; ++j) {
            double sum = 0.0;
            for (int k = i; k < q; ++k) sum += Linv[k * q + i] * V[k * q + j];
            Q[i * q + j] = sum;
        }
    }
}

}  // namespace detail

inline ModalResult modal_analysis(
    const Mesh& m,
    const CSRMatrix& K,
    int num_modes = 10,
    int max_iterations = 100,
    double tolerance = 1e-8,
    const ModalConfig& config = ModalConfig{}) {

    const double pi = std::acos(-1.0);
    if (!std::isfinite(config.shift_hz) || config.shift_hz < 0.0) {
        throw std::invalid_argument("modal_analysis: shift_hz must be finite and non-negative");
    }
    const double omega_shift = 2.0 * pi * config.shift_hz;
    const double sigma = omega_shift * omega_shift;

    int ndof = m.num_dofs();
    std::vector<bool> is_constrained(ndof, false);
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) is_constrained[dof] = true;
    }

    std::vector<int> free_dofs;
    std::vector<int> full_to_free(ndof, -1);
    for (int i = 0; i < ndof; ++i) {
        if (!is_constrained[i]) {
            full_to_free[i] = static_cast<int>(free_dofs.size());
            free_dofs.push_back(i);
        }
    }

    int nfree = static_cast<int>(free_dofs.size());
    num_modes = std::min(num_modes, nfree);

    std::cout << "Modal analysis: " << num_modes << " modes, " << nfree
              << " free DOFs (total " << ndof << ")" << std::endl;

    // Assemble consistent mass matrix for accurate natural frequencies
    auto M = assemble_mass(m, false);

    // Extract reduced K_ff and M_ff on unconstrained DOFs (exact Dirichlet elimination)
    COOMatrix K_coo(nfree, nfree);
    COOMatrix M_coo(nfree, nfree);
    for (int fi = 0; fi < nfree; ++fi) {
        int i = free_dofs[fi];
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
            int fj = full_to_free[K.col_ind[k]];
            if (fj >= 0) K_coo.add(fi, fj, K.values[k]);
        }
        for (int k = M.row_ptr[i]; k < M.row_ptr[i + 1]; ++k) {
            int fj = full_to_free[M.col_ind[k]];
            if (fj >= 0) M_coo.add(fi, fj, M.values[k]);
        }
    }

    auto K_ff = K_coo.to_csr();
    auto M_ff = M_coo.to_csr();

    // Shift-invert spectral transformation. Default shift 0 is safe for the
    // lowest modes and keeps the operator positive definite for CG.
    CSRMatrix shifted;
    if (sigma > 0.0) {
        COOMatrix A_coo(nfree, nfree);
        for (int i = 0; i < nfree; ++i) {
            for (int k = K_ff.row_ptr[i]; k < K_ff.row_ptr[i + 1]; ++k)
                A_coo.add(i, K_ff.col_ind[k], K_ff.values[k]);
            for (int k = M_ff.row_ptr[i]; k < M_ff.row_ptr[i + 1]; ++k)
                A_coo.add(i, M_ff.col_ind[k], -sigma * M_ff.values[k]);
        }
        shifted = A_coo.to_csr();
    }
    const CSRMatrix& A_ff = (sigma > 0.0) ? shifted : K_ff;

    LinearSolverType path = config.solver;
    if (path == LinearSolverType::AUTO) {
        if (has_eigen_backend()) path = LinearSolverType::EIGEN_LDLT;
        else if (nfree <= 1500) path = LinearSolverType::CHOLESKY_DENSE;
        else path = LinearSolverType::CG;
    }
    if (path == LinearSolverType::EIGEN_LDLT && !has_eigen_backend()) {
        throw std::runtime_error(
            "modal_analysis: Eigen3 sparse direct backend is not available in this build; "
            "use solver cg or rebuild with Eigen");
    }

    // Iterative shift-invert subspace work scales with the subspace width;
    // keep only two guard vectors beyond the requested modes. Direct solves
    // keep the wider subspace width.
    const bool iterative = (path == LinearSolverType::CG);
    const int q = std::min(nfree, iterative ? (num_modes + 2)
                                            : std::max(num_modes + 4, 2 * num_modes));
    const double target_inner_tol = std::max(config.cg_tol, 1e-8);
    const double tight_inner_tol = target_inner_tol;
    const double loose_inner_tol = std::max(tight_inner_tol, 1e-4);
    const double tight_outer_tol = iterative ? std::max(tolerance, 1e-7) : tolerance;
    const double loose_outer_tol = std::max(tight_outer_tol, 1e-4);
    double phase_inner_tol = iterative ? loose_inner_tol : config.cg_tol;
    bool tight_phase = !iterative;

    EigenLDLTFactor eigen_ldlt;
    CholeskySolver chol;
    preconditioners::PreconditionerType prec_used =
        preconditioners::PreconditionerType::JACOBI;
    std::variant<preconditioners::Jacobi, preconditioners::SSOR,
                 preconditioners::IncompleteCholesky,
                 preconditioners::BlockJacobi,
                 preconditioners::AggregationAMG> precond;

    runtime::check_interrupt_now();
    if (path == LinearSolverType::EIGEN_LDLT) {
        eigen_ldlt.factor(A_ff);
    } else if (path == LinearSolverType::CHOLESKY_DENSE) {
        chol.factor(DenseMatrix::from_csr(A_ff));
    } else if (path == LinearSolverType::CG) {
        prec_used = config.prec;
        switch (prec_used) {
            case preconditioners::PreconditionerType::IC0: {
                auto& p = precond.emplace<preconditioners::IncompleteCholesky>();
                p.setup(A_ff);
                break;
            }
            case preconditioners::PreconditionerType::SSOR: {
                auto& p = precond.emplace<preconditioners::SSOR>(1.0);
                p.setup(A_ff);
                break;
            }
            case preconditioners::PreconditionerType::BLOCK_JACOBI: {
                auto& p = precond.emplace<preconditioners::BlockJacobi>(m.effective_dim());
                p.setup(A_ff);
                break;
            }
            case preconditioners::PreconditionerType::AMG: {
                auto& p = precond.emplace<preconditioners::AggregationAMG>();
                p.setup(A_ff);
                break;
            }
            case preconditioners::PreconditionerType::JACOBI:
            default: {
                auto& p = precond.emplace<preconditioners::Jacobi>();
                p.setup(A_ff);
                prec_used = preconditioners::PreconditionerType::JACOBI;
                break;
            }
        }
    } else {
        throw std::runtime_error("modal_analysis: unsupported modal solver selection");
    }

    int inner_iterations = 0;
    bool inner_converged = true;
    struct InnerOutcome {
        std::vector<double> x;
        int iterations = 0;
        bool converged = true;
        double residual_norm = 0.0;
    };
    auto solve_shifted = [&](const std::vector<double>& rhs,
                             const std::vector<double>* warm) -> InnerOutcome {
        if (path == LinearSolverType::EIGEN_LDLT) {
            return {eigen_ldlt.solve(rhs), 0, true, 0.0};
        }
        if (path == LinearSolverType::CHOLESKY_DENSE) {
            return {chol.solve(rhs), 0, true, 0.0};
        }
        CGSolver cg(config.cg_max_iter, phase_inner_tol);
        auto result = std::visit(
            [&](const auto& prec) { return cg.solve(A_ff, rhs, prec, warm); }, precond);
        return {std::move(result.x), result.iterations, result.converged,
                result.residual_norm};
    };

    // Initialize subspace X (nfree x q) with linearly independent smooth modes
    std::vector<std::vector<double>> X(q, std::vector<double>(nfree, 0.0));
    for (int j = 0; j < q; ++j) {
        for (int i = 0; i < nfree; ++i) {
            X[j][i] = std::sin((j + 1) * pi * (i + 1) / (nfree + 1));
        }
    }

    // Maintain MX = M_ff * X explicitly while M-orthonormalizing to avoid
    // O(q^2) mass matrix products per pass.
    std::vector<std::vector<double>> MX(q);
    for (int j = 0; j < q; ++j) MX[j] = M_ff * X[j];
    for (int j = 0; j < q; ++j) {
        for (int k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int i = 0; i < nfree; ++i) dot += X[j][i] * MX[k][i];
            for (int i = 0; i < nfree; ++i) {
                X[j][i] -= dot * X[k][i];
                MX[j][i] -= dot * MX[k][i];
            }
        }
        double norm_M = 0.0;
        for (int i = 0; i < nfree; ++i) norm_M += X[j][i] * MX[j][i];
        norm_M = std::sqrt(std::max(norm_M, 1e-30));
        for (int i = 0; i < nfree; ++i) {
            X[j][i] /= norm_M;
            MX[j][i] /= norm_M;
        }
    }

    std::vector<double> prev_evals(num_modes, 0.0);
    std::vector<double> eigenvalues(q, 0.0);
    std::vector<double> iteration_residuals;
    std::vector<std::vector<double>> warm_guess;
    int iterations = 0;
    bool converged = false;

    for (int iter = 0; iter < max_iterations; ++iter) {
        runtime::check_interrupt_now();
        iterations = iter + 1;

        // 1. Shift-invert operator application: A_ff * Y = M_ff * X.
        // Iterative right-hand sides are independent and solved concurrently;
        // each solve keeps deterministic serial arithmetic.
        std::vector<std::vector<double>> Y(q);
        std::vector<InnerOutcome> outcomes(q);
        auto warm_for = [&](int j) -> const std::vector<double>* {
            if (iter >= 2 && static_cast<int>(warm_guess.size()) == q &&
                static_cast<int>(warm_guess[static_cast<size_t>(j)].size()) == nfree) {
                return &warm_guess[static_cast<size_t>(j)];
            }
            return nullptr;
        };
        bool parallel_rhs = false;
#ifdef _OPENMP
        parallel_rhs = iterative && q > 1 && nfree >= 4096 &&
                       runtime::active_threads() > 1;
#endif
        if (parallel_rhs) {
#ifdef _OPENMP
            const runtime::CancellationToken* tok = runtime::tls_token;
            const runtime::Deadline* dl = runtime::tls_deadline;
            const long long mem_bytes = runtime::tls_memory_budget_bytes;
            std::exception_ptr first_exc = nullptr;
            const int nthreads = std::min(q, runtime::active_threads());
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (int j = 0; j < q; ++j) {
                try {
                    runtime::ScopedControl local(tok, dl, mem_bytes);
                    runtime::check_interrupt_now();
                    outcomes[static_cast<size_t>(j)] =
                        solve_shifted(MX[static_cast<size_t>(j)], warm_for(j));
                } catch (...) {
                    #pragma omp critical
                    {
                        if (!first_exc) first_exc = std::current_exception();
                    }
                }
            }
            if (first_exc) std::rethrow_exception(first_exc);
#endif
        } else {
            for (int j = 0; j < q; ++j) {
                if ((j & 3) == 0) runtime::check_interrupt_now();
                outcomes[static_cast<size_t>(j)] =
                    solve_shifted(MX[static_cast<size_t>(j)], warm_for(j));
            }
        }
        for (int j = 0; j < q; ++j) {
            const auto& oc = outcomes[static_cast<size_t>(j)];
            Y[static_cast<size_t>(j)] = oc.x;
            inner_iterations += oc.iterations;
            if (!oc.converged) {
                inner_converged = false;
                std::cout << "  CG inner solve failed after " << oc.iterations
                          << " iterations; residual_norm=" << oc.residual_norm << std::endl;
            }
        }
        if (!inner_converged) break;
        // Keep raw solutions as a warm start for later outer iterations in
        // the same column ordering.
        if (iterative && iter + 1 < max_iterations) warm_guess = Y;

        // 2. M-orthonormalize Y via Modified Gram-Schmidt (2 passes for
        //    stability) while maintaining MY = M_ff * Y.
        std::vector<std::vector<double>> MY(q);
        for (int j = 0; j < q; ++j) MY[j] = M_ff * Y[j];
        for (int j = 0; j < q; ++j) {
            for (int pass = 0; pass < 2; ++pass) {
                for (int k = 0; k < j; ++k) {
                    double dot = 0.0;
                    for (int i = 0; i < nfree; ++i) dot += Y[j][i] * MY[k][i];
                    for (int i = 0; i < nfree; ++i) {
                        Y[j][i] -= dot * Y[k][i];
                        MY[j][i] -= dot * MY[k][i];
                    }
                }
            }
            double norm_M = 0.0;
            for (int i = 0; i < nfree; ++i) norm_M += Y[j][i] * MY[j][i];
            norm_M = std::sqrt(std::max(norm_M, 1e-30));
            for (int i = 0; i < nfree; ++i) {
                Y[j][i] /= norm_M;
                MY[j][i] /= norm_M;
            }
        }

        // 3. Rayleigh-Ritz projection: K_sub = Y^T K_ff Y
        std::vector<std::vector<double>> KY(q);
        for (int j = 0; j < q; ++j) KY[j] = K_ff * Y[j];

        std::vector<double> K_sub(q * q, 0.0);
        for (int a = 0; a < q; ++a) {
            for (int b = a; b < q; ++b) {
                double kab = 0.0;
                for (int i = 0; i < nfree; ++i) kab += Y[a][i] * KY[b][i];
                K_sub[a * q + b] = K_sub[b * q + a] = kab;
            }
        }

        // 4. Solve standard symmetric eigenproblem K_sub * Q = Q * Lambda
        std::vector<double> Q;
        detail::jacobi_symmetric_eigen(q, K_sub, eigenvalues, Q);

        // 5. Update X = Y * Q and MX = MY * Q
        for (int j = 0; j < q; ++j) {
            std::fill(X[j].begin(), X[j].end(), 0.0);
            std::fill(MX[j].begin(), MX[j].end(), 0.0);
            for (int k = 0; k < q; ++k) {
                const double qkj = Q[k * q + j];
                if (qkj == 0.0) continue;
                for (int i = 0; i < nfree; ++i) {
                    X[j][i] += Y[k][i] * qkj;
                    MX[j][i] += MY[k][i] * qkj;
                }
            }
        }

        // Detect a rigid-body or near-zero mode early instead of iterating to
        // the limit on an underconstrained model.
        double emax = 0.0;
        for (double ev : eigenvalues) emax = std::max(emax, ev);
        bool near_zero = (num_modes > 0) && (emax <= 0.0);
        if (!near_zero) {
            for (int j = 0; j < num_modes; ++j) {
                if (eigenvalues[j] <= 1e-10 * emax) {
                    near_zero = true;
                    break;
                }
            }
        }
        if (near_zero) break;

        // 6. Check convergence on lowest num_modes eigenvalues.
        // Iterative shift-invert runs a loose inner-solve phase first, then
        // tightens the CG tolerance and stabilizes the final eigenpairs.
        double max_rel_diff = 0.0;
        if (iter > 0) {
            for (int j = 0; j < num_modes; ++j) {
                double denom = std::max(std::abs(eigenvalues[j]), 1e-12);
                max_rel_diff = std::max(max_rel_diff,
                                        std::abs(eigenvalues[j] - prev_evals[j]) / denom);
            }
            iteration_residuals.push_back(max_rel_diff);
            const double active_outer_tol = tight_phase ? tight_outer_tol : loose_outer_tol;
            if (max_rel_diff < active_outer_tol) {
                if (!tight_phase) {
                    tight_phase = true;
                    phase_inner_tol = tight_inner_tol;
                    for (int j = 0; j < num_modes; ++j) prev_evals[j] = eigenvalues[j];
                    std::cout << "  Subspace shift-invert switched to tight phase after "
                              << iter + 1 << " iterations" << std::endl;
                    continue;
                }
                std::cout << "  Subspace iteration converged in " << iter + 1
                          << " iterations" << std::endl;
                converged = true;
                break;
            }
        }
        for (int j = 0; j < num_modes; ++j) prev_evals[j] = eigenvalues[j];
    }

    ModalResult result;
    result.num_modes = num_modes;
    result.iterations = iterations;
    result.converged = converged;
    result.solver_path = path;
    result.prec_used = prec_used;
    result.inner_iterations = inner_iterations;
    result.inner_converged = inner_converged;
    result.algorithm = (path == LinearSolverType::CG)
                           ? "iterative_shift_invert_subspace"
                           : "direct_shift_invert_subspace";
    result.shift_hz = config.shift_hz;
    result.iteration_residuals = std::move(iteration_residuals);
    result.natural_frequencies.resize(num_modes);
    result.frequencies_hz.resize(num_modes);
    result.mode_shapes.assign(num_modes, std::vector<double>(ndof, 0.0));

    for (int j = 0; j < num_modes; ++j) {
        double omega = std::sqrt(std::max(eigenvalues[j], 0.0));
        result.natural_frequencies[j] = omega;
        result.frequencies_hz[j] = omega / (2.0 * pi);

        // Normalize mode shape to unit max magnitude and map back to full DOFs
        double max_val = 0.0;
        for (int i = 0; i < nfree; ++i) max_val = std::max(max_val, std::abs(X[j][i]));
        double scale = (max_val > 1e-15) ? (1.0 / max_val) : 1.0;

        for (int fi = 0; fi < nfree; ++fi) {
            result.mode_shapes[j][free_dofs[fi]] = X[j][fi] * scale;
        }

        std::cout << "  Mode " << j + 1
                  << ": f=" << std::fixed << std::setprecision(2) << result.frequencies_hz[j] << " Hz"
                  << ", omega=" << std::scientific << result.natural_frequencies[j] << " rad/s"
                  << std::endl;
    }

    // Eigenproblem residual on the reduced free-DOF system:
    // ||K phi - omega^2 M phi|| / max(||K phi||, omega^2 ||M phi||).
    if (num_modes > 0 && nfree > 0) {
        double max_res = 0.0;
        for (int j = 0; j < num_modes; ++j) {
            auto Kx = K_ff * X[j];
            auto Mx = MX[j];
            const double omega2 = std::max(eigenvalues[j], 0.0);
            double rn2 = 0.0, kn2 = 0.0, mn2 = 0.0;
            for (int i = 0; i < nfree; ++i) {
                double ri = Kx[i] - omega2 * Mx[i];
                rn2 += ri * ri;
                kn2 += Kx[i] * Kx[i];
                double wm = omega2 * Mx[i];
                mn2 += wm * wm;
            }
            double denom = std::max(std::sqrt(kn2), std::sqrt(mn2));
            double rel = (denom > 1e-300) ? (std::sqrt(rn2) / denom) : (std::sqrt(rn2) > 1e-300 ? 1.0 : 0.0);
            max_res = std::max(max_res, rel);
        }
        result.max_eigen_residual = max_res;
        result.eigen_residual_available = true;
    }

    return result;
}

}  // namespace dynamics
