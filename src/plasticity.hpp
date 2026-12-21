#pragma once
#include "fea.hpp"
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>

namespace plasticity {

struct ReturnMapResult {
    std::array<double, 6> stress{};
    std::array<double, 6> strain_p{};
    double eq_plastic_strain = 0.0;
    double von_mises = 0.0;
    bool yielded = false;
    std::array<std::array<double, 6>, 6> D_ep{};
};

// ------------------------------------------------------------------
// Exact 3D J2 Von Mises Radial Return Mapping with Isotropic Linear Hardening
// Voigt order: [xx, yy, zz, xy, yz, xz] (engineering shear strain gamma = 2*eps)
// ------------------------------------------------------------------
inline ReturnMapResult return_map_j2_3d(
    const std::array<double, 6>& strain_total,
    const std::array<double, 6>& strain_p_old,
    double eq_p_old,
    double E,
    double nu,
    double sigma_y0,
    double H) {

    ReturnMapResult res;
    const double G = E / (2.0 * (1.0 + nu));
    const double K_bulk = E / (3.0 * (1.0 - 2.0 * nu));
    const double lambda = K_bulk - (2.0 / 3.0) * G;

    // Elastic trial strain: eps_e_tr = eps_total - eps_p_old
    std::array<double, 6> ee;
    for (int i = 0; i < 6; ++i) ee[i] = strain_total[i] - strain_p_old[i];

    double tr_ee = ee[0] + ee[1] + ee[2];
    double p_tr = K_bulk * tr_ee;

    // Deviatoric trial stress (tensor form in Voigt slots: [xx, yy, zz, xy, yz, xz])
    std::array<double, 6> s_tr;
    s_tr[0] = 2.0 * G * (ee[0] - tr_ee / 3.0);
    s_tr[1] = 2.0 * G * (ee[1] - tr_ee / 3.0);
    s_tr[2] = 2.0 * G * (ee[2] - tr_ee / 3.0);
    s_tr[3] = G * ee[3];
    s_tr[4] = G * ee[4];
    s_tr[5] = G * ee[5];

    double s_norm2 = s_tr[0]*s_tr[0] + s_tr[1]*s_tr[1] + s_tr[2]*s_tr[2]
                   + 2.0 * (s_tr[3]*s_tr[3] + s_tr[4]*s_tr[4] + s_tr[5]*s_tr[5]);
    double vm_tr = std::sqrt(1.5 * s_norm2);
    double sy_cur = sigma_y0 + H * eq_p_old;

    // Elastic stiffness tensor D_el
    std::array<std::array<double, 6>, 6> D_el{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) D_el[i][j] = lambda;
        D_el[i][i] += 2.0 * G;
    }
    D_el[3][3] = G;
    D_el[4][4] = G;
    D_el[5][5] = G;

    if (vm_tr <= sy_cur + 1e-12) {
        res.stress[0] = s_tr[0] + p_tr;
        res.stress[1] = s_tr[1] + p_tr;
        res.stress[2] = s_tr[2] + p_tr;
        res.stress[3] = s_tr[3];
        res.stress[4] = s_tr[4];
        res.stress[5] = s_tr[5];
        res.strain_p = strain_p_old;
        res.eq_plastic_strain = eq_p_old;
        res.von_mises = vm_tr;
        res.yielded = false;
        res.D_ep = D_el;
        return res;
    }

    // Radial return increment
    double d_gamma = (vm_tr - sy_cur) / (3.0 * G + H);
    res.yielded = true;
    res.eq_plastic_strain = eq_p_old + d_gamma;

    double scale = 1.0 - (3.0 * G * d_gamma) / vm_tr;
    std::array<double, 6> s_new;
    for (int i = 0; i < 6; ++i) s_new[i] = scale * s_tr[i];

    res.stress[0] = s_new[0] + p_tr;
    res.stress[1] = s_new[1] + p_tr;
    res.stress[2] = s_new[2] + p_tr;
    res.stress[3] = s_new[3];
    res.stress[4] = s_new[4];
    res.stress[5] = s_new[5];

    // Unit flow normal n_i = sqrt(3/2) * s_tr / vm_tr
    double fac = 1.5 * d_gamma / vm_tr;
    res.strain_p[0] = strain_p_old[0] + fac * s_tr[0];
    res.strain_p[1] = strain_p_old[1] + fac * s_tr[1];
    res.strain_p[2] = strain_p_old[2] + fac * s_tr[2];
    res.strain_p[3] = strain_p_old[3] + 2.0 * fac * s_tr[3];
    res.strain_p[4] = strain_p_old[4] + 2.0 * fac * s_tr[4];
    res.strain_p[5] = strain_p_old[5] + 2.0 * fac * s_tr[5];

    res.von_mises = sigma_y0 + H * res.eq_plastic_strain;

    // Consistent elastoplastic tangent modulus D_ep (Simo & Taylor 1985)
    double beta = 1.0 - (3.0 * G * d_gamma) / vm_tr;
    double gamma_bar = 3.0 * G * (1.0 / (1.0 + H / (3.0 * G)) - (1.0 - beta));
    std::array<double, 6> n_hat;
    double s_norm = std::sqrt(s_norm2);
    for (int i = 0; i < 6; ++i) n_hat[i] = s_tr[i] / s_norm;

    // D_ep = K (1 x 1) + 2 G beta (I_dev) - 2 G gamma_bar (n_hat x n_hat)
    double G_eff = G * beta;
    double lam_eff = K_bulk - (2.0 / 3.0) * G_eff;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) res.D_ep[i][j] = lam_eff;
        res.D_ep[i][i] += 2.0 * G_eff;
    }
    res.D_ep[3][3] = G_eff;
    res.D_ep[4][4] = G_eff;
    res.D_ep[5][5] = G_eff;

    double corr = 2.0 * G * ((3.0 * G) / (3.0 * G + H) - (1.0 - beta));
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            res.D_ep[i][j] -= corr * n_hat[i] * n_hat[j];
        }
    }
    return res;
}

struct PlasticityConfig {
    int load_steps = 5;
    int max_nr_iter = 25;
    double tol = 1e-6;
    bool modified_nr = false;
    std::vector<double> elem_sigma_y0;
    std::vector<double> elem_hardening_H;
};

struct PlasticityResult {
    std::vector<double> displacement;
    std::vector<double> elem_eq_plastic_strain;
    std::vector<double> elem_von_mises;
    double max_eq_plastic_strain = 0.0;
    double max_von_mises = 0.0;
    int total_nr_iters = 0;
    double final_residual = 0.0;
    bool converged = false;
};

// ------------------------------------------------------------------
// Incremental Newton-Raphson 3D T10 J2 Elasto-Plastic Solver
// Supports mechanical loads and optional mesh.temperature thermal strain
// ------------------------------------------------------------------
inline PlasticityResult solve_elastoplastic_t10(
    const Mesh& m,
    const std::vector<double>& f_ext,
    const PlasticityConfig& cfg) {

    const int ndof = m.num_dofs();
    const int ne = m.num_tet10s();
    const int ngp = 4;

    const double a = (5.0 - std::sqrt(5.0)) / 20.0;
    const double b = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = { {a, a, a}, {b, a, a}, {a, b, a}, {a, a, b} };
    const double wq = 1.0 / 24.0;

    // Precompute shape derivs and quadrature weights per element
    struct GPData {
        std::array<std::array<double, 3>, 10> dNdx{};
        double weight = 0.0;
        double dT = 0.0;
    };
    std::vector<std::array<GPData, 4>> elem_gp(ne);
    std::vector<std::array<int, 30>> elem_dofs(ne);

    for (int e = 0; e < ne; ++e) {
        const auto& elem = m.tet10_elements[e];
        elem_dofs[e] = elements::T10Element::dof_indices(elem);
        std::array<Node, 10> en;
        for (int i = 0; i < 10; ++i) en[i] = m.nodes[elem[i]];

        for (int q = 0; q < ngp; ++q) {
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

            for (int i = 0; i < 10; ++i) {
                for (int c = 0; c < 3; ++c) {
                    elem_gp[e][q].dNdx[i][c] =
                        invJ[c][0] * dN_nat[i][0] + invJ[c][1] * dN_nat[i][1] + invJ[c][2] * dN_nat[i][2];
                }
            }
            elem_gp[e][q].weight = wq * detJ;

            if (m.temperature.size() == static_cast<size_t>(m.num_nodes())) {
                double Tg = 0.0;
                for (int i = 0; i < 10; ++i) Tg += N[i] * m.temperature[elem[i]];
                elem_gp[e][q].dT = Tg - m.T_ref;
            }
        }
    }

    // State per Gauss point
    std::vector<std::array<std::array<double, 6>, 4>> gp_eps_p(ne);
    std::vector<std::array<double, 4>> gp_eq_p(ne);

    std::vector<bool> is_fixed(ndof, false);
    std::vector<double> prescribed(ndof, 0.0);
    for (const auto& bc : m.dirichlet) {
        int dof = m.dof_index(bc.node, bc.dof);
        if (dof >= 0 && dof < ndof) {
            is_fixed[dof] = true;
            prescribed[dof] = bc.value;
        }
    }

    PlasticityResult result;
    result.displacement.assign(ndof, 0.0);
    result.elem_eq_plastic_strain.assign(ne, 0.0);
    result.elem_von_mises.assign(ne, 0.0);

    std::vector<double> u(ndof, 0.0);
    bool use_eigen = has_eigen_backend();
    EigenLDLTFactor cached_factor;
    bool has_cached_factor = false;

    for (int step = 1; step <= cfg.load_steps; ++step) {
        double frac = static_cast<double>(step) / cfg.load_steps;
        std::vector<double> f_target(ndof, 0.0);
        for (int i = 0; i < ndof; ++i) f_target[i] = frac * f_ext[i];
        for (int i = 0; i < ndof; ++i) {
            if (is_fixed[i]) u[i] = frac * prescribed[i];
        }

        // Committed state snapshots at start of load step
        auto gp_eps_p_commit = gp_eps_p;
        auto gp_eq_p_commit = gp_eq_p;

        bool step_conv = false;
        for (int it = 0; it < cfg.max_nr_iter; ++it) {
            result.total_nr_iters++;
            std::vector<double> f_int(ndof, 0.0);
            COOMatrix Kt_coo(ndof, ndof);

            for (int e = 0; e < ne; ++e) {
                const auto& mat_e = m.material_for_element(e);
                double sy0 = (e < static_cast<int>(cfg.elem_sigma_y0.size())) ? cfg.elem_sigma_y0[e] : 1e18;
                double H = (e < static_cast<int>(cfg.elem_hardening_H.size())) ? cfg.elem_hardening_H[e] : 0.0;
                const auto& dofs = elem_dofs[e];

                std::array<double, 30> fe_int{};
                std::array<std::array<double, 30>, 30> Ke_t{};

                for (int q = 0; q < ngp; ++q) {
                    const auto& gpd = elem_gp[e][q];
                    if (gpd.weight <= 0.0) continue;

                    std::array<double, 6> eps_tot{};
                    for (int i = 0; i < 10; ++i) {
                        double ux = u[dofs[3 * i]], uy = u[dofs[3 * i + 1]], uz = u[dofs[3 * i + 2]];
                        eps_tot[0] += gpd.dNdx[i][0] * ux;
                        eps_tot[1] += gpd.dNdx[i][1] * uy;
                        eps_tot[2] += gpd.dNdx[i][2] * uz;
                        eps_tot[3] += gpd.dNdx[i][1] * ux + gpd.dNdx[i][0] * uy;
                        eps_tot[4] += gpd.dNdx[i][2] * uy + gpd.dNdx[i][1] * uz;
                        eps_tot[5] += gpd.dNdx[i][2] * ux + gpd.dNdx[i][0] * uz;
                    }
                    double eth = mat_e.alpha * frac * gpd.dT;
                    eps_tot[0] -= eth;
                    eps_tot[1] -= eth;
                    eps_tot[2] -= eth;

                    auto rm = return_map_j2_3d(
                        eps_tot, gp_eps_p_commit[e][q], gp_eq_p_commit[e][q],
                        mat_e.E, mat_e.nu, sy0, H);

                    gp_eps_p[e][q] = rm.strain_p;
                    gp_eq_p[e][q] = rm.eq_plastic_strain;

                    // Assemble B^T * sigma * w and B^T * D_ep * B * w
                    double B[6][30]{};
                    for (int i = 0; i < 10; ++i) {
                        int c = 3 * i;
                        B[0][c]     = gpd.dNdx[i][0];
                        B[1][c + 1] = gpd.dNdx[i][1];
                        B[2][c + 2] = gpd.dNdx[i][2];
                        B[3][c]     = gpd.dNdx[i][1]; B[3][c + 1] = gpd.dNdx[i][0];
                        B[4][c + 1] = gpd.dNdx[i][2]; B[4][c + 2] = gpd.dNdx[i][1];
                        B[5][c]     = gpd.dNdx[i][2]; B[5][c + 2] = gpd.dNdx[i][0];
                    }

                    for (int a_i = 0; a_i < 30; ++a_i) {
                        double fs = 0.0;
                        for (int r = 0; r < 6; ++r) fs += B[r][a_i] * rm.stress[r];
                        fe_int[a_i] += fs * gpd.weight;
                    }

                    for (int r = 0; r < 6; ++r) {
                        for (int b_i = 0; b_i < 30; ++b_i) {
                            double DB = 0.0;
                            for (int c = 0; c < 6; ++c) DB += rm.D_ep[r][c] * B[c][b_i];
                            double wDB = DB * gpd.weight;
                            for (int a_i = 0; a_i < 30; ++a_i) {
                                Ke_t[a_i][b_i] += B[r][a_i] * wDB;
                            }
                        }
                    }
                }

                for (int i = 0; i < 30; ++i) {
                    f_int[dofs[i]] += fe_int[i];
                    for (int j = 0; j < 30; ++j) {
                        if (std::abs(Ke_t[i][j]) > 0.0) Kt_coo.add(dofs[i], dofs[j], Ke_t[i][j]);
                    }
                }
            }

            std::vector<double> res_vec(ndof, 0.0);
            double r_norm = 0.0, f_norm = 0.0;
            for (int i = 0; i < ndof; ++i) {
                if (!is_fixed[i]) {
                    res_vec[i] = f_target[i] - f_int[i];
                    r_norm += res_vec[i] * res_vec[i];
                    f_norm += f_target[i] * f_target[i];
                }
            }
            r_norm = std::sqrt(r_norm);
            f_norm = std::max(std::sqrt(f_norm), 1.0);
            result.final_residual = r_norm / f_norm;

            if (it > 0 && result.final_residual < cfg.tol) {
                step_conv = true;
                break;
            }

            auto Kt_csr = Kt_coo.to_csr();
            for (int i = 0; i < ndof; ++i) {
                if (is_fixed[i]) {
                    for (int k = Kt_csr.row_ptr[i]; k < Kt_csr.row_ptr[i + 1]; ++k) {
                        Kt_csr.values[k] = (Kt_csr.col_ind[k] == i) ? 1.0 : 0.0;
                    }
                    res_vec[i] = 0.0;
                } else {
                    for (int k = Kt_csr.row_ptr[i]; k < Kt_csr.row_ptr[i + 1]; ++k) {
                        if (is_fixed[Kt_csr.col_ind[k]]) Kt_csr.values[k] = 0.0;
                    }
                }
            }

            std::vector<double> du;
            if (use_eigen) {
                if (cfg.modified_nr && has_cached_factor) {
                    du = cached_factor.solve(res_vec);
                } else {
                    cached_factor.factor(Kt_csr);
                    has_cached_factor = true;
                    du = cached_factor.solve(res_vec);
                }
            } else {
                preconditioners::Jacobi M;
                M.setup(Kt_csr);
                CGSolver cg(5000, 1e-10);
                du = cg.solve(Kt_csr, res_vec, M).x;
            }

            double du_norm = 0.0;
            for (int i = 0; i < ndof; ++i) {
                u[i] += du[i];
                du_norm += du[i] * du[i];
            }
            if (std::sqrt(du_norm) < 1e-11 && r_norm / f_norm < cfg.tol * 10.0) {
                step_conv = true;
                break;
            }
        }
        result.converged = step_conv;
    }

    result.displacement = u;
    for (int e = 0; e < ne; ++e) {
        const auto& mat_e = m.material_for_element(e);
        double sy0 = (e < static_cast<int>(cfg.elem_sigma_y0.size())) ? cfg.elem_sigma_y0[e] : 1e18;
        double H = (e < static_cast<int>(cfg.elem_hardening_H.size())) ? cfg.elem_hardening_H[e] : 0.0;
        double avg_ep = 0.0, avg_vm = 0.0;
        const auto& dofs = elem_dofs[e];
        for (int q = 0; q < ngp; ++q) {
            avg_ep += gp_eq_p[e][q] / ngp;
            // Recompute final stress for reporting
            std::array<double, 6> eps_tot{};
            const auto& gpd = elem_gp[e][q];
            for (int i = 0; i < 10; ++i) {
                double ux = u[dofs[3 * i]], uy = u[dofs[3 * i + 1]], uz = u[dofs[3 * i + 2]];
                eps_tot[0] += gpd.dNdx[i][0] * ux;
                eps_tot[1] += gpd.dNdx[i][1] * uy;
                eps_tot[2] += gpd.dNdx[i][2] * uz;
                eps_tot[3] += gpd.dNdx[i][1] * ux + gpd.dNdx[i][0] * uy;
                eps_tot[4] += gpd.dNdx[i][2] * uy + gpd.dNdx[i][1] * uz;
                eps_tot[5] += gpd.dNdx[i][2] * ux + gpd.dNdx[i][0] * uz;
            }
            double eth = mat_e.alpha * gpd.dT;
            eps_tot[0] -= eth; eps_tot[1] -= eth; eps_tot[2] -= eth;
            auto rm = return_map_j2_3d(eps_tot, gp_eps_p[e][q], gp_eq_p[e][q], mat_e.E, mat_e.nu, sy0, H);
            avg_vm += rm.von_mises / ngp;
        }
        result.elem_eq_plastic_strain[e] = avg_ep;
        result.elem_von_mises[e] = avg_vm;
        result.max_eq_plastic_strain = std::max(result.max_eq_plastic_strain, avg_ep);
        result.max_von_mises = std::max(result.max_von_mises, avg_vm);
    }
    return result;
}

}  // namespace plasticity
