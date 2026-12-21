#pragma once
#include "fea_types.hpp"
#include "elements_3d.hpp"
#include <array>
#include <vector>
#include <functional>
#include <cmath>

// ==========================================================================
// 3D CONSISTENT LOADS -- Surface pressure/traction (T3 & T6 faces) + body force
// ==========================================================================

namespace loads_3d {

// 6-point Dunavant Gauss quadrature on reference triangle (u >= 0, v >= 0, u+v <= 1)
// Weights sum to 0.5 (area of reference triangle). Exact up to degree 4.
struct TriGauss6 {
    static constexpr int NGP = 6;
    static void points(double u[6], double v[6], double w[6]) {
        constexpr double a1 = 0.091576213509771;
        constexpr double b1 = 0.816847572980459;
        constexpr double w1 = 0.109951743655322 * 0.5;
        constexpr double a2 = 0.445948490915965;
        constexpr double b2 = 0.108103018168070;
        constexpr double w2 = 0.223381589678011 * 0.5;
        u[0] = a1; v[0] = a1; w[0] = w1;
        u[1] = b1; v[1] = a1; w[1] = w1;
        u[2] = a1; v[2] = b1; w[2] = w1;
        u[3] = a2; v[3] = a2; w[3] = w2;
        u[4] = b2; v[4] = a2; w[4] = w2;
        u[5] = a2; v[5] = b2; w[5] = w2;
    }
};

// 6-node quadratic triangle (T6) shape functions (Gmsh type 9 / VTK type 22)
// Corners: 0:(0,0), 1:(1,0), 2:(0,1); Mid-edges: 3:(0-1), 4:(1-2), 5:(2-0)
struct T6Face {
    static void shape_funcs(double u, double v, double N[6]) {
        double L1 = 1.0 - u - v;
        double L2 = u;
        double L3 = v;
        N[0] = L1 * (2.0 * L1 - 1.0);
        N[1] = L2 * (2.0 * L2 - 1.0);
        N[2] = L3 * (2.0 * L3 - 1.0);
        N[3] = 4.0 * L1 * L2;
        N[4] = 4.0 * L2 * L3;
        N[5] = 4.0 * L3 * L1;
    }

    static void shape_derivs(double u, double v, double dNdu[6], double dNdv[6]) {
        double L1 = 1.0 - u - v;
        double L2 = u;
        double L3 = v;
        dNdu[0] = -(4.0 * L1 - 1.0);  dNdv[0] = -(4.0 * L1 - 1.0);
        dNdu[1] =  (4.0 * L2 - 1.0);  dNdv[1] = 0.0;
        dNdu[2] = 0.0;                dNdv[2] =  (4.0 * L3 - 1.0);
        dNdu[3] = 4.0 * (L1 - L2);    dNdv[3] = -4.0 * L2;
        dNdu[4] = 4.0 * L3;           dNdv[4] = 4.0 * L2;
        dNdu[5] = -4.0 * L3;          dNdv[5] = 4.0 * (L1 - L3);
    }
};

// Evaluate surface geometry at (u, v) for either 3-node (T3) or 6-node (T6) face
inline void eval_face_geometry(
    const Mesh& m,
    const std::vector<int>& face,
    double u, double v,
    std::vector<double>& N_out,
    Node& pos_out,
    std::array<double, 3>& unit_normal,
    double& area_jac)
{
    const int nfn = static_cast<int>(face.size());
    N_out.resize(nfn);
    std::array<double, 3> tu{0.0, 0.0, 0.0};
    std::array<double, 3> tv{0.0, 0.0, 0.0};
    pos_out = {0.0, 0.0, 0.0};

    if (nfn == 6) {
        double N[6], dNdu[6], dNdv[6];
        T6Face::shape_funcs(u, v, N);
        T6Face::shape_derivs(u, v, dNdu, dNdv);
        for (int i = 0; i < 6; ++i) {
            N_out[i] = N[i];
            const auto& p = m.nodes[face[i]];
            pos_out.x += N[i] * p.x;
            pos_out.y += N[i] * p.y;
            pos_out.z += N[i] * p.z;
            tu[0] += dNdu[i] * p.x; tu[1] += dNdu[i] * p.y; tu[2] += dNdu[i] * p.z;
            tv[0] += dNdv[i] * p.x; tv[1] += dNdv[i] * p.y; tv[2] += dNdv[i] * p.z;
        }
    } else if (nfn == 3) {
        double N[3] = { 1.0 - u - v, u, v };
        double dNdu[3] = { -1.0, 1.0, 0.0 };
        double dNdv[3] = { -1.0, 0.0, 1.0 };
        for (int i = 0; i < 3; ++i) {
            N_out[i] = N[i];
            const auto& p = m.nodes[face[i]];
            pos_out.x += N[i] * p.x;
            pos_out.y += N[i] * p.y;
            pos_out.z += N[i] * p.z;
            tu[0] += dNdu[i] * p.x; tu[1] += dNdu[i] * p.y; tu[2] += dNdu[i] * p.z;
            tv[0] += dNdv[i] * p.x; tv[1] += dNdv[i] * p.y; tv[2] += dNdv[i] * p.z;
        }
    } else {
        throw std::runtime_error("loads_3d: unsupported face node count (expected 3 or 6)");
    }

    // Cross product c = tu x tv
    double cx = tu[1] * tv[2] - tu[2] * tv[1];
    double cy = tu[2] * tv[0] - tu[0] * tv[2];
    double cz = tu[0] * tv[1] - tu[1] * tv[0];
    area_jac = std::sqrt(cx * cx + cy * cy + cz * cz);
    if (area_jac > 1e-18) {
        unit_normal = { cx / area_jac, cy / area_jac, cz / area_jac };
    } else {
        unit_normal = { 0.0, 0.0, 0.0 };
    }
}

// Apply spatially varying normal pressure p(pos, unit_normal) over T3/T6 faces.
// If inward_normal is true, force acts in -unit_normal direction (assuming outward CCW face).
inline void apply_surface_pressure(
    Mesh& m,
    const std::vector<std::vector<int>>& faces,
    const std::function<double(const Node&, const std::array<double, 3>&)>& pressure_fn,
    bool inward_normal = true)
{
    double gu[6], gv[6], gw[6];
    TriGauss6::points(gu, gv, gw);
    double sign = inward_normal ? -1.0 : 1.0;

    for (const auto& face : faces) {
        const int nfn = static_cast<int>(face.size());
        std::vector<std::array<double, 3>> nodal_f(nfn, {0.0, 0.0, 0.0});
        std::vector<double> N;

        for (int g = 0; g < TriGauss6::NGP; ++g) {
            Node pos;
            std::array<double, 3> n_hat;
            double j_area = 0.0;
            eval_face_geometry(m, face, gu[g], gv[g], N, pos, n_hat, j_area);
            double p = pressure_fn(pos, n_hat);
            double factor = p * sign * j_area * gw[g];

            for (int i = 0; i < nfn; ++i) {
                nodal_f[i][0] += N[i] * n_hat[0] * factor;
                nodal_f[i][1] += N[i] * n_hat[1] * factor;
                nodal_f[i][2] += N[i] * n_hat[2] * factor;
            }
        }

        for (int i = 0; i < nfn; ++i) {
            for (int d = 0; d < 3; ++d) {
                if (std::abs(nodal_f[i][d]) > 0.0) {
                    m.neumann.push_back({ face[i], d, nodal_f[i][d] });
                }
            }
        }
    }
}

// Constant scalar normal pressure overload
inline void apply_surface_pressure(
    Mesh& m,
    const std::vector<std::vector<int>>& faces,
    double pressure,
    bool inward_normal = true)
{
    apply_surface_pressure(
        m, faces,
        [pressure](const Node&, const std::array<double, 3>&) { return pressure; },
        inward_normal);
}

// Spatially varying vector surface traction (Pa) integrated over T3/T6 faces
inline void apply_surface_traction(
    Mesh& m,
    const std::vector<std::vector<int>>& faces,
    const std::function<std::array<double, 3>(const Node&)>& traction_fn)
{
    double gu[6], gv[6], gw[6];
    TriGauss6::points(gu, gv, gw);

    for (const auto& face : faces) {
        const int nfn = static_cast<int>(face.size());
        std::vector<std::array<double, 3>> nodal_f(nfn, {0.0, 0.0, 0.0});
        std::vector<double> N;

        for (int g = 0; g < TriGauss6::NGP; ++g) {
            Node pos;
            std::array<double, 3> n_hat;
            double j_area = 0.0;
            eval_face_geometry(m, face, gu[g], gv[g], N, pos, n_hat, j_area);
            std::array<double, 3> traction = traction_fn(pos);
            double w_area = j_area * gw[g];
            for (int i = 0; i < nfn; ++i) {
                nodal_f[i][0] += N[i] * traction[0] * w_area;
                nodal_f[i][1] += N[i] * traction[1] * w_area;
                nodal_f[i][2] += N[i] * traction[2] * w_area;
            }
        }

        for (int i = 0; i < nfn; ++i) {
            for (int d = 0; d < 3; ++d) {
                if (std::abs(nodal_f[i][d]) > 0.0) {
                    m.neumann.push_back({ face[i], d, nodal_f[i][d] });
                }
            }
        }
    }
}

// Uniform vector surface traction (Pa) integrated over T3/T6 faces
inline void apply_surface_traction(
    Mesh& m,
    const std::vector<std::vector<int>>& faces,
    const std::array<double, 3>& traction)
{
    apply_surface_traction(
        m, faces,
        [traction](const Node&) { return traction; });
}

// Consistent volumetric body force f_b = integral(rho * N_i * accel(pos) * dV)
inline void apply_body_force(
    Mesh& m,
    const std::function<std::array<double, 3>(const Node&)>& accel_fn)
{
    // T10 elements (4-point Hammer/Keast rule)
    const double alpha = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const double beta  = (5.0 - std::sqrt(5.0)) / 20.0;
    const double gp[4][3] = {
        { beta,  beta,  beta  },
        { alpha, beta,  beta  },
        { beta,  alpha, beta  },
        { beta,  beta,  alpha }
    };
    const double gw = 1.0 / 24.0;

    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& elem = m.tet10_elements[e];
        std::array<Node, 10> elem_nodes;
        for (int i = 0; i < 10; ++i) elem_nodes[i] = m.nodes[elem[i]];
        double rho = m.material_for_element(e).rho;

        std::array<std::array<double, 3>, 10> nodal_f{};
        for (int g = 0; g < 4; ++g) {
            auto J = elements::T10Element::jacobian(elem_nodes, gp[g][0], gp[g][1], gp[g][2]);
            double detJ = std::abs(elements::T10Element::det3(J));
            std::array<double, 10> N{};
            elements::T10Element::shape_funcs(gp[g][0], gp[g][1], gp[g][2], N);

            Node pos{0.0, 0.0, 0.0};
            for (int i = 0; i < 10; ++i) {
                pos.x += N[i] * elem_nodes[i].x;
                pos.y += N[i] * elem_nodes[i].y;
                pos.z += N[i] * elem_nodes[i].z;
            }
            auto accel = accel_fn(pos);
            double w = rho * detJ * gw;
            for (int i = 0; i < 10; ++i) {
                for (int d = 0; d < 3; ++d) {
                    nodal_f[i][d] += N[i] * accel[d] * w;
                }
            }
        }

        for (int i = 0; i < 10; ++i) {
            for (int d = 0; d < 3; ++d) {
                if (std::abs(nodal_f[i][d]) > 0.0) {
                    m.neumann.push_back({ elem[i], d, nodal_f[i][d] });
                }
            }
        }
    }

    // T4 elements
    for (int e = 0; e < m.num_tets(); ++e) {
        const auto& elem = m.tet_elements[e];
        std::array<Node, 4> elem_nodes;
        Node centroid{0.0, 0.0, 0.0};
        for (int i = 0; i < 4; ++i) {
            elem_nodes[i] = m.nodes[elem[i]];
            centroid.x += 0.25 * elem_nodes[i].x;
            centroid.y += 0.25 * elem_nodes[i].y;
            centroid.z += 0.25 * elem_nodes[i].z;
        }
        double vol = elements::T4Element::volume(elem_nodes);
        double rho = m.material_for_element(e).rho;
        auto accel = accel_fn(centroid);
        for (int i = 0; i < 4; ++i) {
            for (int d = 0; d < 3; ++d) {
                double fval = 0.25 * rho * vol * accel[d];
                if (std::abs(fval) > 0.0) {
                    m.neumann.push_back({ elem[i], d, fval });
                }
            }
        }
    }
}

// Constant-acceleration volumetric body force overload
inline void apply_body_force(
    Mesh& m,
    const std::array<double, 3>& accel)
{
    apply_body_force(m, [accel](const Node&) { return accel; });
}

}  // namespace loads_3d
