#pragma once
#include "fea_types.hpp"
#include "sparse.hpp"
#include "solver.hpp"
#include <vector>
#include <array>
#include <cmath>
#include <iostream>
#include <chrono>
#include <algorithm>

// ==========================================================================
// THERMAL SOLVER -- Steady-state heat conduction
// div(k * grad(T)) + Q = 0
// 1 DOF per node (temperature), separate from structural solver
// ==========================================================================

namespace thermal {

// ------------------------------------------------------------------
// Thermal boundary condition types
// ------------------------------------------------------------------
struct ThermalDirichletBC {
    int node;       // node index
    double value;   // prescribed temperature (K)
};

struct ThermalNeumannBC {
    int node;       // node index
    double value;   // prescribed heat flux (W/m2), positive = into domain
};

struct ThermalRobinBC {
    int node;       // node index
    double h;       // convection coefficient (W/m2K)
    double T_inf;   // ambient temperature (K)
    double tributary_length = 1.0;  // edge tributary length (m) for proper integration
};

// ------------------------------------------------------------------
// Thermal result structure
// ------------------------------------------------------------------
struct ThermalResult {
    std::vector<double> temperature;    // nodal temperature field
    std::vector<double> heat_flux_x;    // element heat flux x-component
    std::vector<double> heat_flux_y;    // element heat flux y-component
    CSRMatrix K_thermal;                // thermal conductivity matrix (for energy balance)
    std::vector<double> f_thermal;      // thermal RHS vector
    double solve_time_ms = 0.0;
    int cg_iterations = 0;
    bool cg_converged = false;
    bool success = false;
    std::string error_message;
};

// ------------------------------------------------------------------
// Q4 thermal element: 4x4 conductivity matrix (1 DOF per node)
// K_ij = integral(k * (dNi/dx * dNj/dx + dNi/dy * dNj/dy) * det(J) * t * dxi * deta)
// Uses same shape functions and Gauss quadrature as structural Q4
// ------------------------------------------------------------------
struct Q4ThermalElement {
    static inline const double GP = 1.0 / std::sqrt(3.0);
    static inline const double GW = 1.0;

    // Shape function N_i at (xi, eta) - same as structural Q4
    static double shape_func(int i, double xi, double eta) {
        static const double xi_pts[4]  = { -1.0,  1.0,  1.0, -1.0 };
        static const double eta_pts[4] = { -1.0, -1.0,  1.0,  1.0 };
        return 0.25 * (1.0 + xi_pts[i] * xi) * (1.0 + eta_pts[i] * eta);
    }

    // Derivatives of shape functions w.r.t. (xi, eta) - same as structural Q4
    static std::array<double, 2> shape_deriv(int i, double xi, double eta) {
        static const double xi_pts[4]  = { -1.0,  1.0,  1.0, -1.0 };
        static const double eta_pts[4] = { -1.0, -1.0,  1.0,  1.0 };
        double dN_dxi  = 0.25 * xi_pts[i]  * (1.0 + eta_pts[i] * eta);
        double dN_deta = 0.25 * (1.0 + xi_pts[i] * xi) * eta_pts[i];
        return { dN_dxi, dN_deta };
    }

    // Compute 4x4 thermal conductivity matrix
    static std::array<std::array<double, 4>, 4> conductivity(
        const std::array<Node, 4>& elem_nodes,
        double k,       // thermal conductivity (W/mK)
        double t) {     // thickness (m)

        std::array<std::array<double, 4>, 4> K{};

        const double gp[2] = { -GP, GP };
        const double gw[2] = { GW, GW };

        for (int gi = 0; gi < 2; ++gi) {
            for (int gj = 0; gj < 2; ++gj) {
                double xi  = gp[gi];
                double eta = gp[gj];

                // Jacobian
                double J11 = 0.0, J12 = 0.0, J21 = 0.0, J22 = 0.0;
                for (int i = 0; i < 4; ++i) {
                    auto dN = shape_deriv(i, xi, eta);
                    J11 += dN[0] * elem_nodes[i].x;
                    J12 += dN[0] * elem_nodes[i].y;
                    J21 += dN[1] * elem_nodes[i].x;
                    J22 += dN[1] * elem_nodes[i].y;
                }

                double detJ = J11 * J22 - J12 * J21;
                if (detJ <= 0.0) throw std::runtime_error("Q4 thermal: negative Jacobian");

                // Inverse Jacobian
                double invJ11 =  J22 / detJ;
                double invJ12 = -J12 / detJ;
                double invJ21 = -J21 / detJ;
                double invJ22 =  J11 / detJ;

                // Derivatives w.r.t. (x, y)
                std::array<double, 4> dN_dx, dN_dy;
                for (int i = 0; i < 4; ++i) {
                    auto dN = shape_deriv(i, xi, eta);
                    dN_dx[i] = invJ11 * dN[0] + invJ12 * dN[1];
                    dN_dy[i] = invJ21 * dN[0] + invJ22 * dN[1];
                }

                // Thermal conductivity matrix: K_ij = k * (dNi/dx * dNj/dx + dNi/dy * dNj/dy) * detJ * t * w
                double factor = k * detJ * t * gw[gi] * gw[gj];
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        K[i][j] += factor * (dN_dx[i] * dN_dx[j] + dN_dy[i] * dN_dy[j]);
                    }
                }
            }
        }
        return K;
    }

    // Compute element heat flux: q = -k * grad(T)
    static std::array<double, 2> heat_flux(
        const std::array<Node, 4>& elem_nodes,
        const std::array<double, 4>& T_elem,
        double k) {

        // Evaluate at element center (xi=0, eta=0)
        double J11 = 0.0, J12 = 0.0, J21 = 0.0, J22 = 0.0;
        for (int i = 0; i < 4; ++i) {
            auto dN = shape_deriv(i, 0.0, 0.0);
            J11 += dN[0] * elem_nodes[i].x;
            J12 += dN[0] * elem_nodes[i].y;
            J21 += dN[1] * elem_nodes[i].x;
            J22 += dN[1] * elem_nodes[i].y;
        }
        double detJ = J11 * J22 - J12 * J21;
        double invJ11 =  J22 / detJ;
        double invJ12 = -J12 / detJ;
        double invJ21 = -J21 / detJ;
        double invJ22 =  J11 / detJ;

        double dT_dx = 0.0, dT_dy = 0.0;
        for (int i = 0; i < 4; ++i) {
            auto dN = shape_deriv(i, 0.0, 0.0);
            double dNdx = invJ11 * dN[0] + invJ12 * dN[1];
            double dNdy = invJ21 * dN[0] + invJ22 * dN[1];
            dT_dx += dNdx * T_elem[i];
            dT_dy += dNdy * T_elem[i];
        }

        return { -k * dT_dx, -k * dT_dy };
    }

    // DOF indices (1 DOF per node, just the node index)
    static std::array<int, 4> dof_indices(const std::array<int, 4>& elem) {
        return { elem[0], elem[1], elem[2], elem[3] };
    }
};

// ------------------------------------------------------------------
// Assemble global thermal conductivity matrix (COO format)
// 1 DOF per node: node i -> DOF i
// ------------------------------------------------------------------
inline COOMatrix assemble_thermal(
    const std::vector<Node>& nodes,
    const std::vector<std::array<int, 4>>& quad_elements,
    double k,
    double t) {

    int ndof = static_cast<int>(nodes.size());  // 1 DOF per node
    COOMatrix K(ndof, ndof);

    struct Entry {
        int row;
        int col;
        double val;
    };
#ifdef _OPENMP
    const int nt = std::max(1, omp_get_max_threads());
#else
    const int nt = 1;
#endif
    std::vector<std::vector<Entry>> bufs(static_cast<size_t>(nt));
    const size_t per_thread = quad_elements.size() * 16 / static_cast<size_t>(nt) + 16;
    for (auto& b : bufs) b.reserve(per_thread);

    #pragma omp parallel
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        auto& buf = bufs[static_cast<size_t>(tid)];

        #pragma omp for schedule(static) nowait
        for (int e = 0; e < static_cast<int>(quad_elements.size()); ++e) {
            const auto& elem = quad_elements[e];
            std::array<Node, 4> elem_nodes;
            for (int i = 0; i < 4; ++i) {
                elem_nodes[i] = nodes[elem[i]];
            }

            auto Ke = Q4ThermalElement::conductivity(elem_nodes, k, t);
            auto dof_idx = Q4ThermalElement::dof_indices(elem);

            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 4; ++j) {
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
                }
            }
        }
    }

    // Merge in thread order. With static element scheduling this preserves
    // element order for any thread count, so later CSR compression sums
    // duplicates deterministically.
    for (const auto& buf : bufs) {
        for (const auto& e : buf) {
            K.add(e.row, e.col, e.val);
        }
    }

    return K;
}

// ------------------------------------------------------------------
// Compute adaptive penalty from assembled thermal conductivity matrix
// Same approach as fea::solve: 1e4 * K_max
// ------------------------------------------------------------------
inline double compute_thermal_penalty(const COOMatrix& K) {
    double K_max = 0.0;
    for (size_t k = 0; k < K.val.size(); ++k) {
        if (K.row[k] == K.col[k]) {
            K_max = std::max(K_max, std::abs(K.val[k]));
        }
    }
    double penalty = K_max * 1e4;
    if (penalty < 1e8) penalty = 1e8;
    return penalty;
}

// ------------------------------------------------------------------
// Apply thermal Dirichlet BCs (penalty method, same as structural)
// ------------------------------------------------------------------
inline void apply_thermal_dirichlet(COOMatrix& K, std::vector<double>& f,
                                     const std::vector<ThermalDirichletBC>& bcs,
                                     double penalty = -1.0) {
    if (penalty < 0.0) penalty = compute_thermal_penalty(K);
    for (const auto& bc : bcs) {
        K.add(bc.node, bc.node, penalty);
        f[bc.node] += penalty * bc.value;
    }
}

// ------------------------------------------------------------------
// Compute heat flux at element centroids
// ------------------------------------------------------------------
inline void compute_heat_fluxes(
    const std::vector<Node>& nodes,
    const std::vector<std::array<int, 4>>& quad_elements,
    const std::vector<double>& T,
    double k,
    std::vector<double>& heat_flux_x,
    std::vector<double>& heat_flux_y) {

    int num_elem = static_cast<int>(quad_elements.size());
    heat_flux_x.resize(num_elem, 0.0);
    heat_flux_y.resize(num_elem, 0.0);

    for (int e = 0; e < num_elem; ++e) {
        const auto& elem = quad_elements[e];
        std::array<Node, 4> elem_nodes;
        std::array<double, 4> T_elem;
        for (int i = 0; i < 4; ++i) {
            elem_nodes[i] = nodes[elem[i]];
            T_elem[i] = T[elem[i]];
        }
        auto [qx, qy] = Q4ThermalElement::heat_flux(elem_nodes, T_elem, k);
        heat_flux_x[e] = qx;
        heat_flux_y[e] = qy;
    }
}

// ------------------------------------------------------------------
// Solve thermal problem
// ------------------------------------------------------------------
inline ThermalResult solve_thermal(
    const std::vector<Node>& nodes,
    const std::vector<std::array<int, 4>>& quad_elements,
    const Material& mat,
    double thickness,
    const std::vector<ThermalDirichletBC>& dirichlet_bcs,
    const std::vector<ThermalNeumannBC>& neumann_bcs,
    const std::vector<ThermalRobinBC>& robin_bcs,
    const std::vector<double>& heat_generation,  // volumetric heat source Q (W/m3) per element
    bool use_cg = true,
    double cg_tolerance = 1.0e-10,
    int cg_max_iter = 100000,
    LinearSolverType solver = LinearSolverType::AUTO) {

    ThermalResult result;
    auto t_start = std::chrono::high_resolution_clock::now();

    int ndof = static_cast<int>(nodes.size());

    // Assemble thermal conductivity matrix
    runtime::check_interrupt_now();
    auto K_coo = assemble_thermal(nodes, quad_elements, mat.k, thickness);
    runtime::check_interrupt_now();

    // Build RHS vector (heat flux + heat generation)
    std::vector<double> f(ndof, 0.0);

    // Apply Neumann BCs (prescribed heat flux)
    for (const auto& bc : neumann_bcs) {
        f[bc.node] += bc.value;
    }

    // Apply Robin BCs (convection): adds h*T_inf*L*t to RHS and h*L*t to diagonal
    for (const auto& bc : robin_bcs) {
        double L = bc.tributary_length;
        f[bc.node] += bc.h * bc.T_inf * L * thickness;
        K_coo.add(bc.node, bc.node, bc.h * L * thickness);
    }

    // Apply volumetric heat generation
    if (static_cast<int>(heat_generation.size()) == static_cast<int>(quad_elements.size())) {
        for (int e = 0; e < static_cast<int>(quad_elements.size()); ++e) {
            const auto& elem = quad_elements[e];
            std::array<Node, 4> elem_nodes;
            for (int i = 0; i < 4; ++i) {
                elem_nodes[i] = nodes[elem[i]];
            }

            // Integrate Q * N_i over element
            const double GP = 1.0 / std::sqrt(3.0);
            const double gp[2] = { -GP, GP };
            const double gw[2] = { 1.0, 1.0 };

            for (int gi = 0; gi < 2; ++gi) {
                for (int gj = 0; gj < 2; ++gj) {
                    double xi = gp[gi], eta = gp[gj];

                    // Jacobian
                    double J11 = 0.0, J12 = 0.0, J21 = 0.0, J22 = 0.0;
                    for (int i = 0; i < 4; ++i) {
                        auto dN = Q4ThermalElement::shape_deriv(i, xi, eta);
                        J11 += dN[0] * elem_nodes[i].x;
                        J12 += dN[0] * elem_nodes[i].y;
                        J21 += dN[1] * elem_nodes[i].x;
                        J22 += dN[1] * elem_nodes[i].y;
                    }
                    double detJ = J11 * J22 - J12 * J21;

                    double factor = heat_generation[e] * detJ * thickness * gw[gi] * gw[gj];
                    for (int i = 0; i < 4; ++i) {
                        double Ni = Q4ThermalElement::shape_func(i, xi, eta);
                        f[elem[i]] += factor * Ni;
                    }
                }
            }
        }
    }

    // Convert to CSR, then apply exact symmetric Dirichlet elimination so
    // verification residuals are measured on the solved free-DOF system
    // without penalty terms dominating the load norm.
    auto K_csr = K_coo.to_csr();
    std::vector<bool> constrained(static_cast<size_t>(ndof), false);
    std::vector<double> prescribed(static_cast<size_t>(ndof), 0.0);
    for (const auto& bc : dirichlet_bcs) {
        if (bc.node >= 0 && bc.node < ndof) {
            constrained[static_cast<size_t>(bc.node)] = true;
            prescribed[static_cast<size_t>(bc.node)] = bc.value;
        }
    }
    for (int i = 0; i < ndof; ++i) {
        if (constrained[static_cast<size_t>(i)]) {
            for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
                K_csr.values[k] = (K_csr.col_ind[k] == i) ? 1.0 : 0.0;
            }
            f[i] = prescribed[static_cast<size_t>(i)];
        } else {
            for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
                int j = K_csr.col_ind[k];
                if (j >= 0 && j < ndof && constrained[static_cast<size_t>(j)]) {
                    f[i] -= K_csr.values[k] * prescribed[static_cast<size_t>(j)];
                    K_csr.values[k] = 0.0;
                }
            }
        }
    }

    LinearSolverType chosen = solver;
    if (chosen == LinearSolverType::AUTO) {
        chosen = (use_cg && ndof > 500) ? LinearSolverType::CG
                                        : LinearSolverType::CHOLESKY_DENSE;
    }

    // Solve
    runtime::check_interrupt_now();
    std::vector<double> T;
    if (chosen == LinearSolverType::EIGEN_LDLT) {
        T = solve_eigen_ldlt(K_csr, f);
        result.cg_iterations = 0;
        result.cg_converged = true;
    } else if (chosen == LinearSolverType::CG) {
        CGSolver cg(cg_max_iter, cg_tolerance);
        auto cg_result = cg.solve(K_csr, f);
        T = cg_result.x;
        result.cg_iterations = cg_result.iterations;
        result.cg_converged = cg_result.converged;
    } else {
        auto K_dense = DenseMatrix::from_csr(K_csr);
        CholeskySolver cholesky;
        cholesky.factor(K_dense);
        T = cholesky.solve(f);
        result.cg_iterations = 0;
        result.cg_converged = true;
    }

    runtime::check_interrupt_now();
    result.temperature = T;
    result.K_thermal = K_csr;
    result.f_thermal = f;

    // Compute heat flux at element centroids
    compute_heat_fluxes(nodes, quad_elements, T, mat.k,
                        result.heat_flux_x, result.heat_flux_y);

    auto t_end = std::chrono::high_resolution_clock::now();
    result.solve_time_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    result.success = true;

    return result;
}

}  // namespace thermal
