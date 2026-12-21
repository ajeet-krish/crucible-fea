#pragma once
#include "fea_types.hpp"
#include "runtime.hpp"
#include "resource_estimate.hpp"
#include "solver_backend.hpp"
#include "elements.hpp"
#include "elements_3d.hpp"
#include "locking_mitigation.hpp"
#include "contact.hpp"
#include "sparse.hpp"
#include "solver.hpp"
#include "mesh.hpp"
#include "postprocess.hpp"
#include <vector>
#include <chrono>
#include <iostream>
#include <iomanip>

// ==========================================================================
// FEA SOLVER CORE -- Assembly, solve, post-process
// ==========================================================================

namespace fea {

// ------------------------------------------------------------------
// Assemble global stiffness matrix (COO format)
// ------------------------------------------------------------------
inline COOMatrix assemble(const Mesh& m, IntegrationType integration) {
    const int ndof = m.num_dofs();
    COOMatrix K(ndof, ndof);

    struct Triplet {
        int row;
        int col;
        double val;
    };

    // Estimate total appended entries so per-thread buffers allocate once.
    auto elem_entries = [](long long count, long long n) { return count * n * n; };
    const long long total_est =
        elem_entries(m.num_quads(), 8) + elem_entries(m.num_quad8s(), 16) +
        elem_entries(m.num_tris(), 6) + elem_entries(m.num_bars(), 4) +
        elem_entries(m.num_hexes(), 24) + elem_entries(m.num_tets(), 12) +
        elem_entries(m.num_tet10s(), 30) + 1024;

#ifdef _OPENMP
    const int nt = std::max(1, omp_get_max_threads());
#else
    const int nt = 1;
#endif
    std::vector<std::vector<Triplet>> bufs(static_cast<size_t>(nt));
    const size_t per_thread = static_cast<size_t>(total_est / nt + 1024);
    for (auto& b : bufs) b.reserve(per_thread);

    #pragma omp parallel
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        auto& buf = bufs[static_cast<size_t>(tid)];

        // Assemble Q4 elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_quads(); ++e) {
            const auto& elem = m.quad_elements[e];
            std::array<Node, 4> elem_nodes;
            for (int i = 0; i < 4; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
            }

            // Select Q4 element formulation based on integration type
            std::array<std::array<double, 8>, 8> Ke;
            if (integration == IntegrationType::SRI) {
                Ke = locking::Q4SRIElement::stiffness(elem_nodes, m.mat, m.plane);
            } else if (integration == IntegrationType::BBAR) {
                Ke = locking::Q4BBarElement::stiffness(elem_nodes, m.mat, m.plane);
            } else {
                Ke = elements::Q4Element::stiffness(elem_nodes, m.mat, m.plane);
            }
            auto dof_idx = elements::Q4Element::dof_indices(elem);

            for (int i = 0; i < 8; ++i) {
                for (int j = 0; j < 8; ++j) {
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
                }
            }
        }

        // Assemble Q8 elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_quad8s(); ++e) {
            const auto& elem = m.quad8_elements[e];
            std::vector<Node> elem_nodes(8);
            for (int i = 0; i < 8; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
            }

            auto Ke = elements::Q8Element::stiffness(elem_nodes, m.mat, m.plane);
            auto dof_idx = elements::Q8Element::dof_indices(elem);

            for (int i = 0; i < 16; ++i) {
                for (int j = 0; j < 16; ++j) {
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
                }
            }
        }

        // Assemble T3 elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_tris(); ++e) {
            const auto& elem = m.tri_elements[e];
            std::array<Node, 3> elem_nodes;
            for (int i = 0; i < 3; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
            }

            auto Ke = elements::T3Element::stiffness(elem_nodes, m.mat, m.plane);
            auto dof_idx = elements::T3Element::dof_indices(elem);

            for (int i = 0; i < 6; ++i) {
                for (int j = 0; j < 6; ++j) {
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
                }
            }
        }

        // Assemble bar elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_bars(); ++e) {
            const auto& bar = m.bar_elements[e];
            const auto& n1 = m.nodes[bar[0]];
            const auto& n2 = m.nodes[bar[1]];
            double A = m.bar_areas[e];

            auto Ke = elements::BarElement::stiffness(n1, n2, A, m.mat);
            auto dof_idx = elements::BarElement::dof_indices(bar[0], bar[1]);

            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 4; ++j) {
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
                }
            }
        }

        // Assemble H8 (hexahedron) elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_hexes(); ++e) {
            const auto& elem = m.hex_elements[e];
            std::array<Node, 8> elem_nodes;
            for (int i = 0; i < 8; ++i) elem_nodes[i] = m.nodes[elem[i]];

            auto Ke = elements::H8Element::stiffness(elem_nodes, m.mat);
            auto dof_idx = elements::H8Element::dof_indices(elem);

            for (int i = 0; i < 24; ++i)
                for (int j = 0; j < 24; ++j)
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
        }

        // Assemble T4 (tetrahedron) elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_tets(); ++e) {
            const auto& elem = m.tet_elements[e];
            std::array<Node, 4> elem_nodes;
            for (int i = 0; i < 4; ++i) elem_nodes[i] = m.nodes[elem[i]];

            auto Ke = elements::T4Element::stiffness(elem_nodes, m.mat);
            auto dof_idx = elements::T4Element::dof_indices(elem);

            for (int i = 0; i < 12; ++i)
                for (int j = 0; j < 12; ++j)
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
        }

        // Assemble T10 (quadratic tetrahedron) elements
        #pragma omp for nowait
        for (int e = 0; e < m.num_tet10s(); ++e) {
            const auto& elem = m.tet10_elements[e];
            std::array<Node, 10> elem_nodes;
            for (int i = 0; i < 10; ++i) elem_nodes[i] = m.nodes[elem[i]];

            const auto& mat_e = m.material_for_element(e);
            auto Ke = elements::T10Element::stiffness(elem_nodes, mat_e);
            auto dof_idx = elements::T10Element::dof_indices(elem);

            for (int i = 0; i < 30; ++i)
                for (int j = 0; j < 30; ++j)
                    buf.push_back({dof_idx[i], dof_idx[j], Ke[i][j]});
        }
    }

    // Merge per-thread buffers once. No critical section, no full per-thread
    // matrix metadata, and deterministic order by thread id.
    size_t total_entries = 0;
    for (const auto& b : bufs) total_entries += b.size();
    K.row.reserve(K.row.size() + total_entries);
    K.col.reserve(K.col.size() + total_entries);
    K.val.reserve(K.val.size() + total_entries);
    for (const auto& b : bufs) {
        for (const auto& t : b) {
            K.row.push_back(t.row);
            K.col.push_back(t.col);
            K.val.push_back(t.val);
        }
    }

    // Penalty tie / contact springs
    for (const auto& sp : m.springs) {
        if (sp.node_a < 0 || sp.node_a >= m.num_nodes() ||
            sp.node_b < 0 || sp.node_b >= m.num_nodes() || sp.k == 0.0) {
            continue;
        }
        if (sp.comp < 0) {
            for (int d = 0; d < m.effective_dim(); ++d) {
                int da = m.dof_index(sp.node_a, d);
                int db = m.dof_index(sp.node_b, d);
                K.add(da, da, sp.k);
                K.add(db, db, sp.k);
                K.add(da, db, -sp.k);
                K.add(db, da, -sp.k);
            }
        } else {
            int da = m.dof_index(sp.node_a, sp.comp);
            int db = m.dof_index(sp.node_b, sp.comp);
            K.add(da, da, sp.k);
            K.add(db, db, sp.k);
            K.add(da, db, -sp.k);
            K.add(db, da, -sp.k);
        }
    }

    // Multi-node tie constraints: 0.5 k (u_s - sum_i w_i u_mi)^2
    for (const auto& tc : m.tie_constraints) {
        if (tc.slave_node < 0 || tc.slave_node >= m.num_nodes() || tc.k == 0.0) continue;
        int c0 = 0, c1 = m.effective_dim();
        if (tc.comp >= 0) { c0 = tc.comp; c1 = tc.comp + 1; }
        for (int comp = c0; comp < c1; ++comp) {
            int ds = m.dof_index(tc.slave_node, comp);
            K.add(ds, ds, tc.k);
            for (size_t i = 0; i < tc.master_nodes.size(); ++i) {
                int mi = tc.master_nodes[i];
                if (mi < 0 || mi >= m.num_nodes()) continue;
                double wi = tc.weights[i];
                int dm = m.dof_index(mi, comp);
                K.add(ds, dm, -tc.k * wi);
                K.add(dm, ds, -tc.k * wi);
                for (size_t j = 0; j < tc.master_nodes.size(); ++j) {
                    int mj = tc.master_nodes[j];
                    if (mj < 0 || mj >= m.num_nodes()) continue;
                    double wj = tc.weights[j];
                    int dmj = m.dof_index(mj, comp);
                    K.add(dm, dmj, tc.k * wi * wj);
                }
            }
        }
    }

    return K;
}

inline COOMatrix assemble(const Mesh& m) {
    return assemble(m, IntegrationType::FULL);
}

// ------------------------------------------------------------------
// Compute penalty value from assembled stiffness matrix
// Must be called BEFORE adding penalty to the matrix
// ------------------------------------------------------------------
inline double compute_penalty(const COOMatrix& K) {
    double K_max = 0.0;
    for (size_t k = 0; k < K.val.size(); ++k) {
        if (K.row[k] == K.col[k]) {
            K_max = std::max(K_max, std::abs(K.val[k]));
        }
    }
    // 1e4 * K_max -- large enough to enforce BC, small enough to avoid conditioning issues
    double penalty = K_max * 1e4;
    if (penalty < 1e8) penalty = 1e8;
    return penalty;
}

// ------------------------------------------------------------------
// Apply penalty method for Dirichlet BCs to stiffness matrix
// ------------------------------------------------------------------
inline void apply_dirichlet_penalty(COOMatrix& K, const Mesh& m, double penalty) {
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        K.add(dof, dof, penalty);
    }
}

// ------------------------------------------------------------------
// Build RHS vector from Neumann BCs and thermal loads
// ------------------------------------------------------------------
inline std::vector<double> build_rhs(const Mesh& m) {
    std::vector<double> f(m.num_dofs(), 0.0);
    for (const auto& bc : m.neumann) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < static_cast<int>(f.size())) {
            f[dof] += bc.value;
        }
    }

    // Assemble thermal load if temperature field is defined
    if (m.temperature.size() == static_cast<size_t>(m.num_nodes()) && m.mat.alpha != 0.0) {
        // Q4 elements
        for (int e = 0; e < m.num_quads(); ++e) {
            const auto& elem = m.quad_elements[e];
            std::array<Node, 4> elem_nodes;
            std::array<double, 4> temps;
            for (int i = 0; i < 4; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
                temps[i] = m.temperature[elem[i]];
            }
            auto fe_th = elements::Q4Element::thermal_load(elem_nodes, m.mat, temps, m.T_ref, m.plane);
            auto dof_idx = elements::Q4Element::dof_indices(elem);
            for (int i = 0; i < 8; ++i) {
                f[dof_idx[i]] += fe_th[i];
            }
        }

        // T3 elements
        for (int e = 0; e < m.num_tris(); ++e) {
            const auto& elem = m.tri_elements[e];
            std::array<Node, 3> elem_nodes;
            std::array<double, 3> temps;
            for (int i = 0; i < 3; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
                temps[i] = m.temperature[elem[i]];
            }
            auto fe_th = elements::T3Element::thermal_load(elem_nodes, m.mat, temps, m.T_ref, m.plane);
            auto dof_idx = elements::T3Element::dof_indices(elem);
            for (int i = 0; i < 6; ++i) {
                f[dof_idx[i]] += fe_th[i];
            }
        }

        // T10 elements
        for (int e = 0; e < m.num_tet10s(); ++e) {
            const auto& elem = m.tet10_elements[e];
            std::array<Node, 10> elem_nodes;
            std::array<double, 10> temps;
            for (int i = 0; i < 10; ++i) {
                elem_nodes[i] = m.nodes[elem[i]];
                temps[i] = m.temperature[elem[i]];
            }
            const auto& mat_e = m.material_for_element(e);
            auto fe_th = elements::T10Element::thermal_load(elem_nodes, mat_e, temps, m.T_ref);
            auto dof_idx = elements::T10Element::dof_indices(elem);
            for (int i = 0; i < 30; ++i) {
                f[dof_idx[i]] += fe_th[i];
            }
        }
    }

    return f;
}

// ------------------------------------------------------------------
// Modify RHS for Dirichlet BCs (penalty method)
// f[dof] += penalty * prescribed_value
// ------------------------------------------------------------------
inline void modify_rhs_dirichlet(std::vector<double>& f, const Mesh& m, double penalty) {
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        f[dof] += penalty * bc.value;
    }
}

// ------------------------------------------------------------------
// Exact symmetric elimination (lifting) for Dirichlet BCs
// Zeroes constrained columns (lifting into RHS), zeroes constrained rows,
// and sets K(i, i) = 1.0, f[i] = prescribed[i].
// ------------------------------------------------------------------
inline void apply_dirichlet_elimination(
    CSRMatrix& K,
    std::vector<double>& f,
    const Mesh& m) {

    const int ndof = K.nrows;
    std::vector<bool> is_constrained(ndof, false);
    std::vector<double> prescribed(ndof, 0.0);

    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) {
            is_constrained[dof] = true;
            prescribed[dof] = bc.value;
        }
    }

    #pragma omp parallel for schedule(static) if(ndof >= 4096)
    for (int i = 0; i < ndof; ++i) {
        if (is_constrained[static_cast<size_t>(i)]) {
            for (int k = K.row_ptr[static_cast<size_t>(i)]; k < K.row_ptr[static_cast<size_t>(i + 1)]; ++k) {
                K.values[static_cast<size_t>(k)] = (K.col_ind[static_cast<size_t>(k)] == i) ? 1.0 : 0.0;
            }
            f[static_cast<size_t>(i)] = prescribed[static_cast<size_t>(i)];
        } else {
            for (int k = K.row_ptr[static_cast<size_t>(i)]; k < K.row_ptr[static_cast<size_t>(i + 1)]; ++k) {
                int j = K.col_ind[static_cast<size_t>(k)];
                if (is_constrained[static_cast<size_t>(j)]) {
                    f[static_cast<size_t>(i)] -= K.values[static_cast<size_t>(k)] * prescribed[static_cast<size_t>(j)];
                    K.values[static_cast<size_t>(k)] = 0.0;
                }
            }
        }
    }
}

// ------------------------------------------------------------------
// Re-entrant solver configuration
// ------------------------------------------------------------------
struct SolverConfig {
    LinearSolverType solver = LinearSolverType::AUTO;
    preconditioners::PreconditionerType prec = preconditioners::PreconditionerType::JACOBI;
    BCEnforcement bc_mode = BCEnforcement::ELIMINATION;
    IntegrationType integration = IntegrationType::FULL;
    std::string backend = "builtin";  // builtin or optional plugin backend name
    int cg_max_iter = 10000;
    double cg_tol = 1e-10;
    bool verbose = true;

    // Resource safety controls (0 = take value from profile)
    runtime::Profile profile = runtime::Profile::BALANCED;
    int threads = 0;
    int memory_budget_mb = 0;
    double wall_timeout_s = 0.0;
    bool force_budget = false;
    const runtime::CancellationToken* cancel_token = nullptr;
};

inline runtime::Budget resolve_budget(const SolverConfig& config) {
    runtime::Budget b = runtime::profile_budget(config.profile);
    if (config.threads > 0) b.threads = config.threads;
    if (config.memory_budget_mb > 0) b.memory_mb = config.memory_budget_mb;
    if (config.wall_timeout_s > 0.0) b.wall_timeout_s = config.wall_timeout_s;
    const int hw = runtime::hardware_threads();
    b.threads = std::max(1, std::min(b.threads, hw));
    b.memory_mb = std::max(64, b.memory_mb);
    return b;
}

// ------------------------------------------------------------------
// Full solve: assemble, apply BCs, solve
// ------------------------------------------------------------------
struct SolveResult {
    std::vector<double> displacement;
    std::vector<postprocess::ElementStress> stresses;
    CSRMatrix K_csr;
    std::vector<double> f;
    int cg_iterations = 0;
    double solve_time_ms = 0.0;
    bool cg_converged = false;
    preconditioners::PreconditionerType prec_used =
        preconditioners::PreconditionerType::JACOBI;
    LinearSolverType solver_used = LinearSolverType::AUTO;
    long long estimated_peak_mb = 0;
    long long estimated_dofs = 0;
    std::vector<double> reactions;  // K_orig * u - f_applied at constrained DOFs
    double assembly_time_ms = 0.0;
    double csr_time_ms = 0.0;
    double setup_time_ms = 0.0;
    double solve_only_time_ms = 0.0;
    double postprocess_time_ms = 0.0;
    std::string backend_used = "builtin";
};

// Shared auto preconditioner policy used by plan and solve.
// Measured on 3D T10: IC(0) needed 568 and 965 iterations at 56k and 217k DOF
// versus 1909 and 3126 for 3x3 block Jacobi, so the threshold is generous
// before falling back to block Jacobi.
inline preconditioners::PreconditionerType auto_select_preconditioner_for(
    int n, double nnz_per_row) {
    if (n < 500) return preconditioners::PreconditionerType::JACOBI;
    if (n < 5000 && nnz_per_row < 20.0) return preconditioners::PreconditionerType::SSOR;
    if (nnz_per_row < 100.0) return preconditioners::PreconditionerType::IC0;
    return preconditioners::PreconditionerType::BLOCK_JACOBI;
}

// Auto-select preconditioner based on matrix properties
inline preconditioners::PreconditionerType auto_select_preconditioner(
    const CSRMatrix& K) {

    int n = K.nrows;
    double nnz_per_row = static_cast<double>(K.values.size()) / n;
    return auto_select_preconditioner_for(n, nnz_per_row);
}

inline SolveResult solve(Mesh& m, const SolverConfig& config) {
    auto t_start = std::chrono::high_resolution_clock::now();

    // 0. Resolve resource budget and apply it for the duration of the solve.
    const runtime::Budget budget = resolve_budget(config);
    runtime::ScopedThreads thread_scope(budget.threads);
    const runtime::Deadline deadline(budget.wall_timeout_s);
    const long long budget_bytes = static_cast<long long>(budget.memory_mb) * 1024LL * 1024LL;
    const long long watch_bytes = config.force_budget ? 0LL : budget_bytes;
    runtime::ScopedControl control(config.cancel_token, &deadline, watch_bytes);

    // Preflight: estimate memory before any large allocation.
    const resources::Estimate est = resources::estimate_mesh(m);
    LinearSolverType planned = config.solver;
    if (planned == LinearSolverType::AUTO) {
        planned = resources::recommend_solver(est, has_eigen_backend(), budget_bytes);
    }
    const long long peak_bytes = est.peak_bytes(planned, budget.threads);
    if (!config.force_budget && peak_bytes > budget_bytes) {
        throw runtime::Interrupted(
            runtime::InterruptReason::MEMORY_BUDGET,
            "estimated peak memory " + std::to_string(peak_bytes / (1024LL * 1024LL)) +
            " MB (DOFs=" + std::to_string(est.dofs) +
            ", solver=" + resources::solver_name(planned) +
            ") exceeds memory budget " + std::to_string(budget.memory_mb) +
            " MB; lower the mesh size or raise the budget explicitly");
    }
    if (config.verbose) {
        std::cout << "Resource budget: threads=" << budget.threads
                  << ", memory=" << budget.memory_mb << " MB"
                  << ", timeout=" << budget.wall_timeout_s << " s"
                  << " (estimated peak " << (peak_bytes / (1024LL * 1024LL)) << " MB)" << std::endl;
    }
    runtime::check_interrupt_now();

    auto ms_between = [](std::chrono::high_resolution_clock::time_point a,
                         std::chrono::high_resolution_clock::time_point b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
    };

    // 1. Assemble
    if (config.verbose) std::cout << "Assembling global stiffness matrix..." << std::endl;
    auto K_coo = assemble(m, config.integration);
    runtime::check_interrupt_now();
    const auto t_after_assembly = std::chrono::high_resolution_clock::now();
    if (config.verbose) std::cout << "  COO entries: " << K_coo.val.size() << std::endl;

    // 2. Build RHS
    auto f = build_rhs(m);
    const std::vector<double> f_original = f;

    // 3. Apply Dirichlet BCs & convert to CSR
    CSRMatrix K_csr;
    if (config.bc_mode == BCEnforcement::PENALTY) {
        double penalty = compute_penalty(K_coo);
        COOMatrix K_penalty = K_coo;  // keep original K_coo for reaction recovery
        apply_dirichlet_penalty(K_penalty, m, penalty);
        K_csr = K_penalty.to_csr();
        modify_rhs_dirichlet(f, m, penalty);
    } else {
        K_csr = K_coo.to_csr();
        apply_dirichlet_elimination(K_csr, f, m);
    }
    runtime::check_interrupt_now();
    const auto t_after_csr = std::chrono::high_resolution_clock::now();
    if (config.verbose) std::cout << "  CSR non-zeros: " << K_csr.values.size() << std::endl;

    // 4. Solver chosen during preflight
    LinearSolverType chosen = planned;

    // 5. Solve
    std::vector<double> u;
    int cg_iters = 0;
    bool cg_conv = false;
    auto prec_type = config.prec;
    auto final_prec = prec_type;
    double setup_time_ms = 0.0;
    double solve_only_time_ms = 0.0;
    std::string backend_used = "builtin";

    if (!config.backend.empty() && config.backend != "builtin") {
        backend_used = config.backend;
        if (config.verbose) {
            std::cout << "Solving with optional backend " << config.backend << "..." << std::endl;
        }
        auto factor = solver_backend::create(config.backend);
        const auto ts = std::chrono::high_resolution_clock::now();
        factor->factor(K_csr);
        const auto tt = std::chrono::high_resolution_clock::now();
        runtime::check_interrupt_now();
        u = factor->solve(f);
        const auto te = std::chrono::high_resolution_clock::now();
        setup_time_ms = ms_between(ts, tt);
        solve_only_time_ms = ms_between(tt, te);
    } else if (chosen == LinearSolverType::EIGEN_LDLT) {
        if (config.verbose) std::cout << "Solving with Eigen SimplicialLDLT..." << std::endl;
        EigenLDLTFactor factor;
        const auto ts = std::chrono::high_resolution_clock::now();
        factor.factor(K_csr);
        const auto tt = std::chrono::high_resolution_clock::now();
        runtime::check_interrupt_now();
        u = factor.solve(f);
        const auto te = std::chrono::high_resolution_clock::now();
        setup_time_ms = ms_between(ts, tt);
        solve_only_time_ms = ms_between(tt, te);
    } else if (chosen == LinearSolverType::CG) {
        if (prec_type == preconditioners::PreconditionerType::JACOBI && m.num_dofs() > 5000) {
            prec_type = auto_select_preconditioner(K_csr);
            final_prec = prec_type;
            if (config.verbose) {
                std::cout << "  Auto-selected preconditioner: "
                          << preconditioners::preconditioner_name(prec_type) << std::endl;
            }
        }

        if (prec_type == preconditioners::PreconditionerType::IC0) {
            preconditioners::IncompleteCholesky M;
            const auto ts = std::chrono::high_resolution_clock::now();
            M.setup(K_csr);
            const auto tt = std::chrono::high_resolution_clock::now();
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto result = cg.solve(K_csr, f, M);
            const auto te = std::chrono::high_resolution_clock::now();
            setup_time_ms = ms_between(ts, tt);
            solve_only_time_ms = ms_between(tt, te);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
            final_prec = prec_type;
        } else if (prec_type == preconditioners::PreconditionerType::SSOR) {
            preconditioners::SSOR M(1.0);
            const auto ts = std::chrono::high_resolution_clock::now();
            M.setup(K_csr);
            const auto tt = std::chrono::high_resolution_clock::now();
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto result = cg.solve(K_csr, f, M);
            const auto te = std::chrono::high_resolution_clock::now();
            setup_time_ms = ms_between(ts, tt);
            solve_only_time_ms = ms_between(tt, te);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else if (prec_type == preconditioners::PreconditionerType::BLOCK_JACOBI) {
            preconditioners::BlockJacobi M(m.effective_dim());
            const auto ts = std::chrono::high_resolution_clock::now();
            M.setup(K_csr);
            const auto tt = std::chrono::high_resolution_clock::now();
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto result = cg.solve(K_csr, f, M);
            const auto te = std::chrono::high_resolution_clock::now();
            setup_time_ms = ms_between(ts, tt);
            solve_only_time_ms = ms_between(tt, te);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else if (prec_type == preconditioners::PreconditionerType::AMG) {
            preconditioners::AggregationAMG M;
            const auto ts = std::chrono::high_resolution_clock::now();
            M.setup(K_csr);
            const auto tt = std::chrono::high_resolution_clock::now();
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto result = cg.solve(K_csr, f, M);
            const auto te = std::chrono::high_resolution_clock::now();
            setup_time_ms = ms_between(ts, tt);
            solve_only_time_ms = ms_between(tt, te);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else {
            preconditioners::Jacobi M;
            const auto ts = std::chrono::high_resolution_clock::now();
            M.setup(K_csr);
            const auto tt = std::chrono::high_resolution_clock::now();
            CGSolver cg(config.cg_max_iter, config.cg_tol);
            auto result = cg.solve(K_csr, f, M);
            const auto te = std::chrono::high_resolution_clock::now();
            setup_time_ms = ms_between(ts, tt);
            solve_only_time_ms = ms_between(tt, te);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        }

        if (config.verbose) {
            std::cout << "  CG iterations: " << cg_iters
                      << (cg_conv ? " (converged)" : " (DID NOT converge)") << std::endl;
            std::cout << "  Preconditioner: " << preconditioners::preconditioner_name(final_prec) << std::endl;
        }
    } else {
        if (config.verbose) std::cout << "Solving with Cholesky..." << std::endl;
        const auto ts = std::chrono::high_resolution_clock::now();
        auto K_dense = DenseMatrix::from_csr(K_csr);
        CholeskySolver chol;
        chol.factor(K_dense);
        const auto tt = std::chrono::high_resolution_clock::now();
        runtime::check_interrupt_now();
        u = chol.solve(f);
        const auto te = std::chrono::high_resolution_clock::now();
        setup_time_ms = ms_between(ts, tt);
        solve_only_time_ms = ms_between(tt, te);
    }
    const auto t_after_solver = std::chrono::high_resolution_clock::now();

    // Reaction forces at constrained DOFs from original K and applied loads:
    // R_c = (K_orig * u)_c - f_applied_c.
    std::vector<double> reactions(static_cast<size_t>(m.num_dofs()), 0.0);
    std::vector<bool> constrained(static_cast<size_t>(m.num_dofs()), false);
    for (const auto& bc : m.dirichlet) {
        int d = m.dof_index(bc.node, bc.dof);
        if (d >= 0 && d < m.num_dofs()) constrained[static_cast<size_t>(d)] = true;
    }
    if (static_cast<int>(u.size()) == m.num_dofs()) {
        for (size_t k = 0; k < K_coo.val.size(); ++k) {
            const int r = K_coo.row[k];
            if (r >= 0 && r < m.num_dofs() && constrained[static_cast<size_t>(r)]) {
                const int c = K_coo.col[k];
                if (c >= 0 && c < m.num_dofs()) {
                    reactions[static_cast<size_t>(r)] += K_coo.val[k] * u[static_cast<size_t>(c)];
                }
            }
        }
        for (int i = 0; i < m.num_dofs(); ++i) {
            if (constrained[static_cast<size_t>(i)]) {
                reactions[static_cast<size_t>(i)] -= f_original[static_cast<size_t>(i)];
            }
        }
    }

    // 6. Post-process
    if (config.verbose) std::cout << "Computing stresses..." << std::endl;
    auto stresses = postprocess::compute_all_stresses(m, u);
    runtime::check_interrupt_now();

    auto t_end = std::chrono::high_resolution_clock::now();
    double solve_time = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    const double assembly_time_ms = ms_between(t_start, t_after_assembly);
    const double csr_time_ms = ms_between(t_after_assembly, t_after_csr);
    const double postprocess_time_ms = ms_between(t_after_solver, t_end);

    double max_disp = 0.0;
    const int dim = m.effective_dim();
    for (int i = 0; i < m.num_nodes(); ++i) {
        double ux = u[m.dof_index(i, 0)];
        double uy = u[m.dof_index(i, 1)];
        double uz = (dim == 3) ? u[m.dof_index(i, 2)] : 0.0;
        double d = std::sqrt(ux * ux + uy * uy + uz * uz);
        if (d > max_disp) max_disp = d;
    }

    double max_stress = 0.0;
    for (const auto& s : stresses) {
        if (s.von_mises > max_stress) max_stress = s.von_mises;
    }

    if (config.verbose) {
        std::cout << "  Max displacement: " << std::scientific << std::setprecision(4)
                  << max_disp << " m" << std::endl;
        std::cout << "  Max von Mises stress: " << max_stress << " Pa" << std::endl;
        std::cout << "  Solve time: " << std::fixed << std::setprecision(1)
                  << solve_time << " ms" << std::endl;
    }

    return { u, stresses, K_csr, f, cg_iters, solve_time, cg_conv, final_prec,
             chosen, peak_bytes / (1024LL * 1024LL), est.dofs, std::move(reactions),
             assembly_time_ms, csr_time_ms, setup_time_ms, solve_only_time_ms,
             postprocess_time_ms, backend_used };
}

inline SolveResult solve(Mesh& m, bool use_cg = false,
    preconditioners::PreconditionerType prec_type =
        preconditioners::PreconditionerType::JACOBI,
    IntegrationType integration = IntegrationType::FULL) {

    SolverConfig config;
    config.integration = integration;
    config.bc_mode = BCEnforcement::ELIMINATION;
    config.prec = prec_type;
    if (use_cg) {
        config.solver = LinearSolverType::CG;
    } else if (m.num_dofs() > 2000) {
        config.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    } else {
        config.solver = LinearSolverType::CHOLESKY_DENSE;
    }
    return solve(m, config);
}

// ------------------------------------------------------------------
// Solve with contact: assembles contact forces into RHS
// Uses penalty method for contact constraint enforcement
// ------------------------------------------------------------------
struct ContactSolveResult {
    SolveResult base_result;
    int contact_iterations;
    double max_penetration;
};

inline ContactSolveResult solve_with_contact(
    Mesh& m,
    const std::vector<int>& slave_nodes,
    const contact::ContactSurface& master,
    double contact_penalty = 1e6,
    bool use_cg = false,
    preconditioners::PreconditionerType prec_type =
        preconditioners::PreconditionerType::JACOBI) {

    auto t_start = std::chrono::high_resolution_clock::now();

    // Auto-switch to CG for large systems
    if (!use_cg && m.num_dofs() > 2000) {
        std::cout << "Auto-switching to CG (DOFs=" << m.num_dofs() << " > 2000)" << std::endl;
        use_cg = true;
    }

    // 1. Assemble
    std::cout << "Assembling global stiffness matrix..." << std::endl;
    auto K_coo = assemble(m);
    std::cout << "  COO entries: " << K_coo.val.size() << std::endl;

    // 2. Compute penalty BEFORE modifying matrix
    double penalty = compute_penalty(K_coo);

    // 3. Apply Dirichlet BCs (penalty method)
    apply_dirichlet_penalty(K_coo, m, penalty);

    // 4. Convert to CSR
    auto K_csr = K_coo.to_csr();
    std::cout << "  CSR non-zeros: " << K_csr.values.size() << std::endl;

    // 5. Build RHS
    auto f = build_rhs(m);

    // 6. Detect contact and assemble contact forces
    std::cout << "Detecting contact..." << std::endl;
    auto contact_result = contact::assemble_contact_forces(
        m.nodes, slave_nodes, master, m.num_dofs(), contact_penalty);

    // Add contact forces to RHS
    for (int i = 0; i < m.num_dofs(); ++i) {
        f[i] += contact_result.f_contact[i];
    }

    // Add contact diagonal stiffness to K
    // (This is needed for the penalty method to work correctly)
    for (const auto& [dof, val] : contact_result.K_diag_additions) {
        // We need to add to the CSR diagonal
        // Find the diagonal entry and add to it
        for (int k = K_csr.row_ptr[dof]; k < K_csr.row_ptr[dof + 1]; ++k) {
            if (K_csr.col_ind[k] == dof) {
                K_csr.values[k] += val;
                break;
            }
        }
    }

    modify_rhs_dirichlet(f, m, penalty);

    // 7. Solve
    std::vector<double> u;
    int cg_iters = 0;
    bool cg_conv = false;
    auto final_prec = prec_type;

    if (use_cg) {
        if (prec_type == preconditioners::PreconditionerType::JACOBI && m.num_dofs() > 5000) {
            prec_type = auto_select_preconditioner(K_csr);
        }

        if (prec_type == preconditioners::PreconditionerType::IC0) {
            preconditioners::IncompleteCholesky M;
            M.setup(K_csr);
            CGSolver cg(10000, 1e-10);
            auto result = cg.solve(K_csr, f, M);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
            final_prec = result.prec_type;
        } else if (prec_type == preconditioners::PreconditionerType::SSOR) {
            preconditioners::SSOR M(1.0);
            M.setup(K_csr);
            CGSolver cg(10000, 1e-10);
            auto result = cg.solve(K_csr, f, M);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else if (prec_type == preconditioners::PreconditionerType::BLOCK_JACOBI) {
            preconditioners::BlockJacobi M(2);
            M.setup(K_csr);
            CGSolver cg(10000, 1e-10);
            auto result = cg.solve(K_csr, f, M);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else if (prec_type == preconditioners::PreconditionerType::AMG) {
            preconditioners::AggregationAMG M;
            M.setup(K_csr);
            CGSolver cg(10000, 1e-10);
            auto result = cg.solve(K_csr, f, M);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        } else {
            preconditioners::Jacobi M;
            M.setup(K_csr);
            CGSolver cg(10000, 1e-10);
            auto result = cg.solve(K_csr, f, M);
            u = result.x;
            cg_iters = result.iterations;
            cg_conv = result.converged;
        }

        std::cout << "  CG iterations: " << cg_iters << std::endl;
    } else {
        std::cout << "Solving with Cholesky..." << std::endl;
        auto K_dense = DenseMatrix::from_csr(K_csr);
        CholeskySolver chol;
        chol.factor(K_dense);
        u = chol.solve(f);
    }

    // 8. Compute penetration
    double max_penetration = 0.0;
    for (int sn : slave_nodes) {
        double gap, nx, ny, xi;
        contact::find_nearest_segment(sn, m.nodes, master, gap, nx, ny, xi);
        // Apply displacement to get deformed position
        double deformed_x = m.nodes[sn].x + u[m.dof_index(sn, 0)];
        double deformed_y = m.nodes[sn].y + u[m.dof_index(sn, 1)];
        // Recompute gap with deformed configuration
        // (simplified: just check original gap + displacement in normal direction)
        double disp_normal = u[m.dof_index(sn, 0)] * nx + u[m.dof_index(sn, 1)] * ny;
        double final_gap = gap + disp_normal;
        if (final_gap < max_penetration) {
            max_penetration = final_gap;
        }
    }

    // 9. Post-process
    std::cout << "Computing stresses..." << std::endl;
    auto stresses = postprocess::compute_all_stresses(m, u);

    auto t_end = std::chrono::high_resolution_clock::now();
    double solve_time = std::chrono::duration<double, std::milli>(t_end - t_start).count();

    // Report
    double max_disp = 0.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        double ux = u[m.dof_index(i, 0)];
        double uy = u[m.dof_index(i, 1)];
        double uz = (m.effective_dim() == 3) ? u[m.dof_index(i, 2)] : 0.0;
        double d = std::sqrt(ux * ux + uy * uy + uz * uz);
        if (d > max_disp) max_disp = d;
    }

    double max_stress = 0.0;
    for (const auto& s : stresses) {
        if (s.von_mises > max_stress) max_stress = s.von_mises;
    }

    std::cout << "  Max displacement: " << std::scientific << std::setprecision(4)
              << max_disp << " m" << std::endl;
    std::cout << "  Max von Mises stress: " << max_stress << " Pa" << std::endl;
    std::cout << "  Max penetration: " << max_penetration << " m" << std::endl;
    std::cout << "  Solve time: " << std::fixed << std::setprecision(1)
              << solve_time << " ms" << std::endl;

    SolveResult base{ u, stresses, K_csr, f, cg_iters, solve_time, cg_conv, final_prec };
    return { base, 1, max_penetration };
}

struct ActiveSetContactConfig {
    double penalty = 1e8;
    int max_iter = 20;
    double penetration_tol = 1e-4;
    IntegrationType integration = IntegrationType::FULL;
};

struct ActiveSetContactResult {
    std::vector<double> displacement;
    std::vector<postprocess::ElementStress> stresses;
    int iterations = 0;
    bool converged = false;
    int active_pairs = 0;
    double max_penetration = 0.0;
    double linear_residual = 0.0;
    double solve_time_ms = 0.0;
};

// ------------------------------------------------------------------
// 2D Active-Set Frictionless Penalty Contact Solver (exact Dirichlet elimination)
// ------------------------------------------------------------------
inline ActiveSetContactResult solve_contact_active_set(
    const Mesh& m,
    const std::vector<int>& slave_nodes,
    const contact::ContactSurface& master,
    const ActiveSetContactConfig& cfg) {

    auto t0 = std::chrono::high_resolution_clock::now();
    const int ndof = m.num_dofs();
    auto K_base = assemble(m, cfg.integration);
    auto f_base = build_rhs(m);

    std::vector<bool> is_fixed(static_cast<size_t>(ndof), false);
    std::vector<double> fixed_val(static_cast<size_t>(ndof), 0.0);
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) {
            is_fixed[static_cast<size_t>(dof)] = true;
            fixed_val[static_cast<size_t>(dof)] = bc.value;
        }
    }

    std::vector<double> u(static_cast<size_t>(ndof), 0.0);
    std::vector<bool> prev_active(slave_nodes.size(), false);
    ActiveSetContactResult out;

    for (int iter = 0; iter < cfg.max_iter; ++iter) {
        out.iterations = iter + 1;
        std::vector<Node> def_nodes = m.nodes;
        for (int i = 0; i < m.num_nodes(); ++i) {
            def_nodes[i].x += u[m.dof_index(i, 0)];
            def_nodes[i].y += u[m.dof_index(i, 1)];
        }

        COOMatrix K_coo = K_base;
        std::vector<double> f = f_base;
        std::vector<bool> cur_active(slave_nodes.size(), false);
        int active_cnt = 0;

        for (size_t s_idx = 0; s_idx < slave_nodes.size(); ++s_idx) {
            int sn = slave_nodes[s_idx];
            if (sn < 0 || sn >= m.num_nodes()) continue;
            double gap_cur = 0.0, nx = 0.0, ny = 0.0, xi = 0.0;
            int seg = contact::find_nearest_segment(sn, def_nodes, master, gap_cur, nx, ny, xi);
            if (seg >= 0 && gap_cur < 0.0) {
                cur_active[s_idx] = true;
                ++active_cnt;
                double gap0 = 0.0, nx0 = 0.0, ny0 = 0.0, xi0 = 0.0;
                contact::compute_gap(
                    m.nodes[sn].x, m.nodes[sn].y,
                    m.nodes[master.segments[seg].node0].x, m.nodes[master.segments[seg].node0].y,
                    m.nodes[master.segments[seg].node1].x, m.nodes[master.segments[seg].node1].y,
                    nx0, ny0, xi0);
                gap0 = contact::compute_gap(
                    m.nodes[sn].x, m.nodes[sn].y,
                    m.nodes[master.segments[seg].node0].x, m.nodes[master.segments[seg].node0].y,
                    m.nodes[master.segments[seg].node1].x, m.nodes[master.segments[seg].node1].y,
                    nx0, ny0, xi0);
                int dx = m.dof_index(sn, 0);
                int dy = m.dof_index(sn, 1);
                K_coo.add(dx, dx, cfg.penalty * nx * nx);
                K_coo.add(dx, dy, cfg.penalty * nx * ny);
                K_coo.add(dy, dx, cfg.penalty * ny * nx);
                K_coo.add(dy, dy, cfg.penalty * ny * ny);
                f[dx] += -cfg.penalty * gap0 * nx;
                f[dy] += -cfg.penalty * gap0 * ny;
            }
        }
        out.active_pairs = active_cnt;
        if (active_cnt == 0) {
            const double k_stab = std::max(1.0, 1e-6 * m.mat.E * m.mat.t);
            for (int sn : slave_nodes) {
                if (sn < 0 || sn >= m.num_nodes()) continue;
                int dy = m.dof_index(sn, 1);
                if (!is_fixed[static_cast<size_t>(dy)]) K_coo.add(dy, dy, k_stab);
            }
        }
        for (int i = 0; i < ndof; ++i) {
            if (is_fixed[static_cast<size_t>(i)]) K_coo.add(i, i, 1.0);
        }

        CSRMatrix K_sys = K_coo.to_csr();
        for (int i = 0; i < ndof; ++i) {
            if (is_fixed[static_cast<size_t>(i)]) {
                for (int k = K_sys.row_ptr[i]; k < K_sys.row_ptr[i + 1]; ++k) {
                    K_sys.values[k] = (K_sys.col_ind[k] == i) ? 1.0 : 0.0;
                }
                f[i] = fixed_val[static_cast<size_t>(i)];
            } else {
                for (int k = K_sys.row_ptr[i]; k < K_sys.row_ptr[i + 1]; ++k) {
                    int c = K_sys.col_ind[k];
                    if (is_fixed[static_cast<size_t>(c)]) {
                        f[i] -= K_sys.values[k] * fixed_val[static_cast<size_t>(c)];
                        K_sys.values[k] = 0.0;
                    }
                }
            }
        }

        std::vector<double> u_new;
        if (has_eigen_backend()) {
            EigenLDLTFactor fac;
            fac.factor(K_sys);
            u_new = fac.solve(f);
        } else {
            auto Kd = DenseMatrix::from_csr(K_sys);
            CholeskySolver chol;
            chol.factor(Kd);
            u_new = chol.solve(f);
        }

        double du2 = 0.0, u2 = 0.0;
        for (int i = 0; i < ndof; ++i) {
            double d = u_new[i] - u[i];
            du2 += d * d;
            u2 += u_new[i] * u_new[i];
        }
        u = std::move(u_new);

        auto Ku = K_sys * u;
        double r2 = 0.0, f2 = 0.0;
        for (int i = 0; i < ndof; ++i) {
            double r = Ku[i] - f[i];
            r2 += r * r;
            f2 += f[i] * f[i];
        }
        out.linear_residual = std::sqrt(r2) / std::max(std::sqrt(f2), 1e-300);

        const double rel_du = std::sqrt(du2) / std::max(std::sqrt(u2), 1e-12);
        if (iter >= 1 && cur_active == prev_active && rel_du < 1e-8) {
            out.converged = true;
            break;
        }
        prev_active = std::move(cur_active);
    }

    // Final penetration evaluation on deformed coordinates
    double max_pen = 0.0;
    std::vector<Node> final_nodes = m.nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        final_nodes[i].x += u[m.dof_index(i, 0)];
        final_nodes[i].y += u[m.dof_index(i, 1)];
    }
    for (int sn : slave_nodes) {
        if (sn < 0 || sn >= m.num_nodes()) continue;
        double gap = 0.0, nx = 0.0, ny = 0.0, xi = 0.0;
        int seg = contact::find_nearest_segment(sn, final_nodes, master, gap, nx, ny, xi);
        if (seg >= 0 && gap < 0.0) {
            max_pen = std::max(max_pen, std::abs(gap));
        }
    }
    out.max_penetration = max_pen;
    out.stresses = postprocess::compute_all_stresses(m, u);
    out.displacement = std::move(u);
    auto t1 = std::chrono::high_resolution_clock::now();
    out.solve_time_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return out;
}

// ------------------------------------------------------------------
// Energy balance check: 0.5 * u^T * K * u == 0.5 * u^T * f
// ------------------------------------------------------------------
inline double compute_strain_energy(const CSRMatrix& K, const std::vector<double>& u) {
    auto Ku = K * u;
    double energy = 0.0;
    for (size_t i = 0; i < u.size(); ++i) {
        energy += u[i] * Ku[i];
    }
    return 0.5 * energy;
}

inline double compute_work_done(const std::vector<double>& f, const std::vector<double>& u) {
    double work = 0.0;
    for (size_t i = 0; i < u.size(); ++i) {
        work += f[i] * u[i];
    }
    return 0.5 * work;
}

}  // namespace fea
