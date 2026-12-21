#pragma once
#include "registry.hpp"
#include "verification.hpp"
#include "convergence_analysis.hpp"
#include "fea.hpp"
#include "dynamics.hpp"
#include "thermal.hpp"
#include "buckling.hpp"
#include "plasticity.hpp"
#include "nonlinear.hpp"
#include "mesh.hpp"
#include "hash.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// ==========================================================================
// V&V PACKS AND BENCHMARK LIBRARY -- validated scope and code verification
// ==========================================================================

namespace vv {

inline const std::vector<std::string>& static_benchmark_ids() {
    static const std::vector<std::string> v = {
        "static_q4_patch_constant_strain",
        "static_t10_cantilever_bending",
        "static_nafems_le1_elliptic_membrane",
        "static_reaction_balance",
        "convergence_gci_synthetic"};
    return v;
}
inline const std::vector<std::string>& modal_benchmark_ids() {
    static const std::vector<std::string> v = {"modal_q4_slender_cantilever"};
    return v;
}
inline const std::vector<std::string>& thermal_benchmark_ids() {
    static const std::vector<std::string> v = {"thermal_q4_linear_gradient"};
    return v;
}
inline const std::vector<std::string>& thermoelastic_benchmark_ids() {
    static const std::vector<std::string> v = {"thermoelastic_q4_constrained_bar"};
    return v;
}
inline const std::vector<std::string>& buckling_benchmark_ids() {
    static const std::vector<std::string> v = {"buckling_q4_euler_column"};
    return v;
}
inline const std::vector<std::string>& plasticity_benchmark_ids() {
    static const std::vector<std::string> v = {"plasticity_t10_uniaxial_yield"};
    return v;
}
inline const std::vector<std::string>& contact_benchmark_ids() {
    static const std::vector<std::string> v = {"contact_q4_rigid_stop"};
    return v;
}
inline const std::vector<std::string>& nonlinear_benchmark_ids() {
    static const std::vector<std::string> v = {"nonlinear_q4_large_deflection_cantilever"};
    return v;
}

inline json::Value string_array_json(const std::vector<std::string>& v) {
    json::Value a = json::Value::array();
    for (const auto& s : v) a.push(json::Value::string(s));
    return a;
}

inline json::Value pack_scope(const std::string& pack) {
    json::Value s = json::Value::object();
    if (pack == "vv-static-v2") {
        s.set("analysis", json::Value::string("static"));
        s.set("elements", string_array_json({"Q4", "Q8", "T3", "T4", "H8", "T10", "bar"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force", "pressure", "traction"}));
        s.set("checks", string_array_json(registry::static_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("solver_paths", string_array_json({"cholesky", "eigen", "cg:jacobi", "cg:ssor", "cg:ic0", "cg:block"}));
        s.set("limits", string_array_json({
            "linear elastic isotropic small deformation",
            "SI units only",
            "no mesh convergence unless a separate convergence study is run",
            "no nonlinear, contact, transient or thermal stress effects"}));
        return s;
    }
    if (pack == "vv-modal-v3") {
        s.set("analysis", json::Value::string("modal"));
        s.set("elements", string_array_json({"Q4", "T4", "T10"}));
        s.set("boundary_conditions", string_array_json({"constraint"}));
        s.set("checks", string_array_json(registry::modal_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("solver_paths", string_array_json({
            "direct_shift_invert_subspace",
            "iterative_shift_invert_subspace_cg_ic0_or_ssor"}));
        s.set("limits", string_array_json({
            "linear elastic undamped free vibration",
            "consistent mass matrix",
            "no pre-stress, damping or forced response",
            "SI units only in validated benchmarks",
            "validated modal benchmark to 110,565 total DOF (110,271 free) T10 5-mode cantilever balanced profile using iterative shift-invert subspace with IC(0) CG; larger models require plan memory budget approval and remain unvalidated"}));
        return s;
    }
    if (pack == "vv-thermal-v1") {
        s.set("analysis", json::Value::string("thermal"));
        s.set("elements", string_array_json({"Q4 (2D)", "T10 (3D)"}));
        s.set("boundary_conditions", string_array_json({"temperature", "heat_flux", "surface_flux", "convection"}));
        s.set("checks", string_array_json(registry::thermal_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("solver_paths", string_array_json({"cholesky", "eigen", "cg:jacobi", "cg:ssor"}));
        s.set("limits", string_array_json({
            "steady-state isotropic conduction",
            "no transient, phase change or temperature-dependent conductivity",
            "SI units only"}));
        return s;
    }
    if (pack == "vv-thermoelastic-v1") {
        s.set("analysis", json::Value::string("thermoelastic"));
        s.set("elements", string_array_json({"Q4 (2D)", "T10 (3D)"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force", "pressure", "traction", "temperature", "heat_flux", "surface_flux", "convection"}));
        s.set("checks", string_array_json(registry::thermoelastic_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("limits", string_array_json({"one-way steady thermal to linear elastic", "SI units only"}));
        return s;
    }
    if (pack == "vv-buckling-v1") {
        s.set("analysis", json::Value::string("buckling"));
        s.set("elements", string_array_json({"Q4 (2D)", "T10 (3D)"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force", "pressure", "traction"}));
        s.set("checks", string_array_json(registry::buckling_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("limits", string_array_json({"linearized bifurcation buckling", "no geometric imperfections or post-buckling"}));
        return s;
    }
    if (pack == "vv-plasticity-v1") {
        s.set("analysis", json::Value::string("plasticity"));
        s.set("elements", string_array_json({"T10 (3D)"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force", "pressure", "traction"}));
        s.set("checks", string_array_json(registry::plasticity_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("limits", string_array_json({"small-strain J2 isotropic hardening"}));
        return s;
    }
    if (pack == "vv-contact-v1") {
        s.set("analysis", json::Value::string("contact"));
        s.set("elements", string_array_json({"Q4 (2D)"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force", "contact_pair"}));
        s.set("checks", string_array_json(registry::contact_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("limits", string_array_json({"2D frictionless node-to-surface penalty contact"}));
        return s;
    }
    if (pack == "vv-nonlinear-v1") {
        s.set("analysis", json::Value::string("nonlinear"));
        s.set("elements", string_array_json({"Q4 (2D)"}));
        s.set("boundary_conditions", string_array_json({"constraint", "force"}));
        s.set("checks", string_array_json(registry::nonlinear_checks()));
        s.set("units", json::Value::string("SI"));
        s.set("limits", string_array_json({"2D Total Lagrangian geometric nonlinearity"}));
        return s;
    }
    return json::Value::null();
}

inline json::Value packs_json() {
    json::Value out = json::Value::object();
    struct Pack { const char* id; const char* analysis; const std::vector<std::string>* ids; };
    const Pack packs[] = {
        {"vv-static-v2", "static", &static_benchmark_ids()},
        {"vv-modal-v3", "modal", &modal_benchmark_ids()},
        {"vv-thermal-v1", "thermal", &thermal_benchmark_ids()},
        {"vv-thermoelastic-v1", "thermoelastic", &thermoelastic_benchmark_ids()},
        {"vv-buckling-v1", "buckling", &buckling_benchmark_ids()},
        {"vv-plasticity-v1", "plasticity", &plasticity_benchmark_ids()},
        {"vv-contact-v1", "contact", &contact_benchmark_ids()},
        {"vv-nonlinear-v1", "nonlinear", &nonlinear_benchmark_ids()},
    };
    for (const auto& p : packs) {
        json::Value o = json::Value::object();
        o.set("analysis", json::Value::string(p.analysis));
        o.set("scope", pack_scope(p.id));
        o.set("benchmark_ids", string_array_json(*p.ids));
        out.set(p.id, std::move(o));
    }
    return out;
}

inline const std::vector<std::string>& benchmarks_for_pack(const std::string& pack) {
    if (pack == "vv-static-v2") return static_benchmark_ids();
    if (pack == "vv-modal-v3") return modal_benchmark_ids();
    if (pack == "vv-thermal-v1") return thermal_benchmark_ids();
    if (pack == "vv-thermoelastic-v1") return thermoelastic_benchmark_ids();
    if (pack == "vv-buckling-v1") return buckling_benchmark_ids();
    if (pack == "vv-plasticity-v1") return plasticity_benchmark_ids();
    if (pack == "vv-contact-v1") return contact_benchmark_ids();
    if (pack == "vv-nonlinear-v1") return nonlinear_benchmark_ids();
    static const std::vector<std::string> empty;
    return empty;
}

inline json::Value benchmarks_json() {
    json::Value a = json::Value::array();
    auto add = [&](const char* id, const char* analysis, const char* description,
                   const char* reference, double tolerance) {
        json::Value o = json::Value::object();
        o.set("id", json::Value::string(id));
        o.set("analysis", json::Value::string(analysis));
        o.set("description", json::Value::string(description));
        o.set("reference", json::Value::string(reference));
        o.set("tolerance", json::Value::number(tolerance));
        o.set("tolerance_definition", json::Value::string("relative or absolute as stated in reference"));
        a.push(std::move(o));
    };
    add("static_q4_patch_constant_strain", "static",
        "Q4 four-element patch under constant uniaxial strain recovers constant sigma_xx",
        "sigma_xx = E * strain within 5 percent on every element", 0.05);
    add("modal_q4_slender_cantilever", "modal",
        "Slender cantilever Q4 first natural frequency agrees with Euler-Bernoulli beam theory",
        "f1 within 10 percent of Euler-Bernoulli beta1L=1.87510407", 0.10);
    add("thermal_q4_linear_gradient", "thermal",
        "Q4 2D steady conduction recovers a linear temperature field between fixed temperatures",
        "max absolute nodal temperature error <= 1e-4 K", 1e-4);
    add("static_reaction_balance", "static",
        "Static cantilever support reactions balance the total applied load",
        "relative reaction balance error <= 1e-6", 1e-6);
    add("convergence_gci_synthetic", "static",
        "GCI function recovers known order and Richardson value from an analytic h^2 sequence",
        "max absolute error in order, Richardson value and relative GCI <= 1e-4", 1e-4);
    return a;
}

inline json::Value case_result(const char* id, const char* analysis, bool passed,
                               const char* metric, double measured, double reference,
                               double tolerance, const char* tolerance_kind) {
    json::Value o = json::Value::object();
    o.set("id", json::Value::string(id));
    o.set("analysis", json::Value::string(analysis));
    o.set("passed", json::Value::boolean(passed));
    o.set("metric", json::Value::string(metric));
    o.set("measured", json::Value::number(measured));
    o.set("reference", json::Value::number(reference));
    o.set("tolerance", json::Value::number(tolerance));
    o.set("tolerance_kind", json::Value::string(tolerance_kind));
    return o;
}

inline json::Value run_static_q4_patch() {
    Mesh m;
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    m.dim = 2;
    m.nodes = {
        {0.0, 0.0}, {0.5, 0.0}, {1.0, 0.0},
        {0.0, 0.5}, {0.5, 0.5}, {1.0, 0.5},
        {0.0, 1.0}, {0.5, 1.0}, {1.0, 1.0}
    };
    m.quad_elements = {{0, 1, 4, 3}, {1, 2, 5, 4}, {3, 4, 7, 6}, {4, 5, 8, 7}};
    m.dirichlet = {{0, 0, 0.0}, {0, 1, 0.0}, {3, 0, 0.0}, {3, 1, 0.0}, {6, 0, 0.0}, {6, 1, 0.0}};
    const double strain = 0.001;
    m.dirichlet.push_back({2, 0, strain});
    m.dirichlet.push_back({5, 0, strain});
    m.dirichlet.push_back({8, 0, strain});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.integration = IntegrationType::FULL;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    auto res = fea::solve(m, cfg);
    const double expected = m.mat.E * strain;
    double max_rel = 0.0;
    for (const auto& s : res.stresses) {
        max_rel = std::max(max_rel, std::abs(s.sigma_xx - expected) / std::abs(expected));
    }
    return case_result("static_q4_patch_constant_strain", "static", max_rel <= 0.05,
                       "max_relative_sigma_xx_error", max_rel, 0.0, 0.05, "relative_to_E_times_strain");
}

inline json::Value run_thermal_q4_linear_gradient() {
    auto m = mesh::generate_structured_quad(1.0, 0.5, 8, 2);
    Material mat = Material::steel();
    mat.k = 45.0;
    const double T_hot = 373.15, T_cold = 293.15;
    std::vector<thermal::ThermalDirichletBC> d;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) d.push_back({i, T_hot});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-10) d.push_back({i, T_cold});
    }
    auto r = thermal::solve_thermal(m.nodes, m.quad_elements, mat, mat.t, d, {}, {}, {},
                                     false, 1e-10, 100000, LinearSolverType::CHOLESKY_DENSE);
    double max_err = 0.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        double exact = T_hot + (T_cold - T_hot) * m.nodes[i].x;
        max_err = std::max(max_err, std::abs(r.temperature[i] - exact));
    }
    return case_result("thermal_q4_linear_gradient", "thermal", max_err <= 1e-4,
                       "max_abs_temperature_error_K", max_err, 0.0, 1e-4, "absolute_K");
}

inline json::Value run_modal_q4_slender_cantilever() {
    const double L = 1.0, H = 0.05, t = 0.01;
    auto m = mesh::generate_structured_quad(L, H, 20, 2);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    auto K = fea::assemble(m, IntegrationType::SRI).to_csr();
    dynamics::ModalResult md;
    {
        std::ostringstream sink;
        std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
        try {
            md = dynamics::modal_analysis(m, K, 4, 80, 1e-8);
        } catch (...) {
            std::cout.rdbuf(old);
            throw;
        }
        std::cout.rdbuf(old);
    }
    double I = t * H * H * H / 12.0;
    double A = t * H;
    const double pi = std::acos(-1.0);
    const double beta1L = 1.87510407;
    const double f1_exact = (beta1L * beta1L / (2.0 * pi * L * L)) *
                            std::sqrt(m.mat.E * I / (m.mat.rho * A));
    double rel_err = 0.0;
    if (!md.frequencies_hz.empty() && f1_exact > 0.0) {
        rel_err = std::abs(md.frequencies_hz[0] - f1_exact) / f1_exact;
    } else {
        rel_err = 1.0;
    }
    return case_result("modal_q4_slender_cantilever", "modal", rel_err <= 0.10 &&
                       !md.frequencies_hz.empty() && md.max_eigen_residual < 1e-3,
                       "relative_first_frequency_error", rel_err, 0.0, 0.10,
                       "relative_to_Euler_Bernoulli");
}

inline json::Value run_static_reaction_balance() {
    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;
    job::Job j;
    j.name = "reaction_benchmark";
    j.analysis = "static";
    job::BCSpec fixed_bc;
    fixed_bc.type = "constraint";
    fixed_bc.field = "job.boundary_conditions[0]";
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            fixed_bc.nodes.push_back(i);
        }
    }
    j.bcs.push_back(fixed_bc);
    int tip = 2 * 9 + 8;  // top-right node: y row 2, x column 8
    m.neumann.push_back({tip, 1, -100.0});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    auto res = fea::solve(m, cfg);
    verify::ThresholdRequest tr;
    auto bundle = verify::verify_static(j, m, res, res.solver_used, tr);
    double measured = 1.0;
    bool passed = false;
    for (const auto& c : bundle.checks) {
        if (c.id == "reaction_balance") {
            measured = c.value;
            passed = (c.status == "pass");
        }
    }
    return case_result("static_reaction_balance", "static", passed,
                       "relative_reaction_balance_error", measured, 0.0,
                       verify::EQUILIBRIUM_TOL, "relative");
}

inline json::Value run_convergence_gci_synthetic() {
    auto r = convergence_study::compute(50.0, 4.0, 14.0, 2.0, 5.0, 1.0, 1.25);
    double err = std::max({std::abs(r.observed_order - 2.0),
                           std::abs(r.richardson_value - 2.0),
                           std::abs(r.gci_fine_relative - 0.75)});
    bool passed = r.valid && r.monotonic && err <= 1e-4;
    return case_result("convergence_gci_synthetic", "static", passed,
                       "max_gci_function_error", err, 0.0, 1e-4, "absolute");
}

inline json::Value run_thermoelastic_q4_constrained_bar() {
    auto m = mesh::generate_structured_quad(1.0, 0.2, 8, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;
    m.T_ref = 300.0;
    const double dT = 100.0;
    m.temperature.assign(static_cast<size_t>(m.num_nodes()), m.T_ref + dT);
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12 || std::abs(m.nodes[i].x - 1.0) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
        }
        if (std::abs(m.nodes[i].y) < 1e-12) {
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    auto res = fea::solve(m, cfg);
    const double expected_sxx = -m.mat.E * m.mat.alpha * dT;
    double max_rel = 0.0;
    for (const auto& s : res.stresses) {
        max_rel = std::max(max_rel, std::abs(s.sigma_xx - expected_sxx) / std::abs(expected_sxx));
    }
    return case_result("thermoelastic_q4_constrained_bar", "thermoelastic", max_rel <= 1e-3,
                       "relative_axial_thermal_stress_error", max_rel, 0.0, 1e-3, "relative");
}

inline json::Value run_buckling_q4_euler_column() {
    const double L = 2.0, H = 0.1, t = 0.02;
    auto m = mesh::generate_structured_quad(L, H, 20, 4);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    const double P_ref = 1000.0;
    std::vector<int> tip;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-12) tip.push_back(i);
    }
    for (int nid : tip) m.neumann.push_back({nid, 0, -P_ref / static_cast<double>(tip.size())});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.integration = IntegrationType::SRI;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    auto stat = fea::solve(m, cfg);
    auto bres = buckling::linear_buckling(m, stat.displacement, 2, 100, 1e-7, IntegrationType::SRI);
    const double pi = std::acos(-1.0);
    const double I = t * H * H * H / 12.0;
    const double pcr_exact = (pi * pi * m.mat.E * I) / (4.0 * L * L);
    const double pcr_fem = bres.load_factors.empty() ? 0.0 : bres.load_factors[0] * P_ref;
    const double rel_err = (pcr_exact > 0.0) ? std::abs(pcr_fem - pcr_exact) / pcr_exact : 1.0;
    return case_result("buckling_q4_euler_column", "buckling",
                       bres.converged && !bres.load_factors.empty() && rel_err <= 0.10,
                       "relative_critical_load_error", rel_err, 0.0, 0.10, "relative_to_Euler");
}

inline json::Value run_plasticity_t10_uniaxial_yield() {
    Mesh m;
    m.dim = 3;
    m.mat = Material::steel();
    m.mat.E = 200.0e9;
    m.mat.nu = 0.3;
    m.mat.sigma_y = 250.0e6;
    m.mat.hardening_h = 10.0e9;
    // Unit cube split into 5 T4s converted to T10
    const double coords[8][3] = {
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
    };
    for (int i = 0; i < 8; ++i) m.nodes.push_back({coords[i][0], coords[i][1], coords[i][2]});
    const int tets[5][4] = {
        {0,1,3,4}, {1,2,3,6}, {1,4,5,6}, {3,4,6,7}, {1,3,4,6}
    };
    std::map<std::pair<int,int>, int> edge_mid;
    auto get_mid = [&](int a, int b) -> int {
        auto key = std::make_pair(std::min(a, b), std::max(a, b));
        auto it = edge_mid.find(key);
        if (it != edge_mid.end()) return it->second;
        int id = static_cast<int>(m.nodes.size());
        m.nodes.push_back({0.5*(m.nodes[a].x+m.nodes[b].x), 0.5*(m.nodes[a].y+m.nodes[b].y), 0.5*(m.nodes[a].z+m.nodes[b].z)});
        edge_mid[key] = id;
        return id;
    };
    for (int e = 0; e < 5; ++e) {
        std::array<int, 10> t10{};
        for (int i = 0; i < 4; ++i) t10[i] = tets[e][i];
        t10[4] = get_mid(t10[0], t10[1]);
        t10[5] = get_mid(t10[1], t10[2]);
        t10[6] = get_mid(t10[2], t10[0]);
        t10[7] = get_mid(t10[0], t10[3]);
        t10[8] = get_mid(t10[1], t10[3]);
        t10[9] = get_mid(t10[2], t10[3]);
        m.tet10_elements.push_back(t10);
    }
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-12) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].z) < 1e-12) m.dirichlet.push_back({i, 2, 0.0});
    }
    std::vector<double> f_ext(static_cast<size_t>(m.num_dofs()), 0.0);
    std::vector<int> top_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].z - 1.0) < 1e-12) top_nodes.push_back(i);
    }
    const double total_fz = 320.0e6; // exceeds 250 MPa yield on 1 m^2 face
    for (int nid : top_nodes) f_ext[static_cast<size_t>(m.dof_index(nid, 2))] = total_fz / static_cast<double>(top_nodes.size());
    plasticity::PlasticityConfig pcfg;
    pcfg.load_steps = 5;
    pcfg.max_nr_iter = 25;
    pcfg.tol = 1e-6;
    pcfg.elem_sigma_y0.assign(m.tet10_elements.size(), m.mat.sigma_y);
    pcfg.elem_hardening_H.assign(m.tet10_elements.size(), m.mat.hardening_h);
    auto pres = plasticity::solve_elastoplastic_t10(m, f_ext, pcfg);
    bool passed = pres.converged && pres.max_eq_plastic_strain > 0.0 && pres.max_von_mises >= m.mat.sigma_y;
    return case_result("plasticity_t10_uniaxial_yield", "plasticity", passed,
                       "max_eq_plastic_strain", pres.max_eq_plastic_strain, 0.0, 1.0, "positive_yield");
}

inline json::Value run_contact_q4_rigid_stop() {
    auto m = mesh::generate_structured_quad(1.0, 0.5, 4, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;
    // Shift block up by +0.001 m so bottom starts above y=0 stop
    for (auto& nd : m.nodes) nd.y += 0.001;
    // Fix top x at x=0 to prevent rigid x-drift
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
    }
    // Push top edge downward
    std::vector<int> top_nodes, bot_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].y - 0.501) < 1e-12) top_nodes.push_back(i);
        if (std::abs(m.nodes[i].y - 0.001) < 1e-12) bot_nodes.push_back(i);
    }
    for (int nid : top_nodes) m.neumann.push_back({nid, 1, -1.0e6 / static_cast<double>(top_nodes.size())});
    // Rigid stop at y=0 (node indices appended after block nodes, fixed in x and y)
    int m0 = static_cast<int>(m.nodes.size());
    m.nodes.push_back({-0.5, 0.0, 0.0});
    int m1 = static_cast<int>(m.nodes.size());
    m.nodes.push_back({1.5, 0.0, 0.0});
    m.dirichlet.push_back({m0, 0, 0.0});
    m.dirichlet.push_back({m0, 1, 0.0});
    m.dirichlet.push_back({m1, 0, 0.0});
    m.dirichlet.push_back({m1, 1, 0.0});
    contact::ContactSurface master;
    master.add_segment(m0, m1);
    fea::ActiveSetContactConfig ccfg;
    ccfg.penalty = 1e10;
    ccfg.max_iter = 20;
    ccfg.penetration_tol = 1e-4;
    auto cres = fea::solve_contact_active_set(m, bot_nodes, master, ccfg);
    bool passed = cres.converged && cres.active_pairs > 0 && cres.max_penetration <= ccfg.penetration_tol;
    return case_result("contact_q4_rigid_stop", "contact", passed,
                       "max_penetration_m", cres.max_penetration, 0.0, ccfg.penetration_tol, "m");
}

inline json::Value run_static_t10_cantilever_bending() {
    // 3D T10 cantilever beam: L = 0.4 m, b = 0.04 m, h = 0.04 m, P = -1000 N tip shear
    const double L = 0.4, b = 0.04, h = 0.04, P = -1000.0;
    const int nx = 6, ny = 2, nz = 2;
    Mesh m;
    m.dim = 3;
    m.mat = Material::steel();
    m.mat.E = 200.0e9;
    m.mat.nu = 0.3;

    auto corner_id = [&](int ix, int iy, int iz) {
        return (iz * (ny + 1) + iy) * (nx + 1) + ix;
    };
    for (int iz = 0; iz <= nz; ++iz) {
        for (int iy = 0; iy <= ny; ++iy) {
            for (int ix = 0; ix <= nx; ++ix) {
                m.nodes.push_back({
                    L * ix / nx,
                    h * iy / ny,
                    b * iz / nz
                });
            }
        }
    }
    std::map<std::pair<int, int>, int> edge_mid;
    auto get_mid = [&](int a, int b_id) -> int {
        auto key = std::make_pair(std::min(a, b_id), std::max(a, b_id));
        auto it = edge_mid.find(key);
        if (it != edge_mid.end()) return it->second;
        int id = static_cast<int>(m.nodes.size());
        m.nodes.push_back({
            0.5 * (m.nodes[a].x + m.nodes[b_id].x),
            0.5 * (m.nodes[a].y + m.nodes[b_id].y),
            0.5 * (m.nodes[a].z + m.nodes[b_id].z)
        });
        edge_mid[key] = id;
        return id;
    };
    const int tets[5][4] = {
        {0, 1, 3, 4}, {1, 2, 3, 6}, {1, 4, 5, 6}, {3, 4, 6, 7}, {1, 3, 4, 6}
    };
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int hex[8] = {
                    corner_id(ix, iy, iz),
                    corner_id(ix + 1, iy, iz),
                    corner_id(ix + 1, iy + 1, iz),
                    corner_id(ix, iy + 1, iz),
                    corner_id(ix, iy, iz + 1),
                    corner_id(ix + 1, iy, iz + 1),
                    corner_id(ix + 1, iy + 1, iz + 1),
                    corner_id(ix, iy + 1, iz + 1)
                };
                for (int e = 0; e < 5; ++e) {
                    std::array<int, 10> t10{};
                    for (int k = 0; k < 4; ++k) t10[k] = hex[tets[e][k]];
                    t10[4] = get_mid(t10[0], t10[1]);
                    t10[5] = get_mid(t10[1], t10[2]);
                    t10[6] = get_mid(t10[2], t10[0]);
                    t10[7] = get_mid(t10[0], t10[3]);
                    t10[8] = get_mid(t10[1], t10[3]);
                    t10[9] = get_mid(t10[2], t10[3]);
                    m.tet10_elements.push_back(t10);
                }
            }
        }
    }

    std::vector<int> tip_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        } else if (std::abs(m.nodes[i].x - L) < 1e-12) {
            tip_nodes.push_back(i);
        }
    }
    for (int nid : tip_nodes) {
        m.neumann.push_back({nid, 1, P / static_cast<double>(tip_nodes.size())});
    }

    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::AUTO;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);
    double sum_uy = 0.0;
    for (int nid : tip_nodes) sum_uy += res.displacement[static_cast<size_t>(3 * nid + 1)];
    const double w_num = sum_uy / static_cast<double>(tip_nodes.size());

    const double I = b * h * h * h / 12.0;
    const double A = b * h;
    const double G = m.mat.E / (2.0 * (1.0 + m.mat.nu));
    const double kappa = 5.0 / 6.0;
    const double w_ref = P * L * L * L / (3.0 * m.mat.E * I) + P * L / (kappa * G * A);
    const double rel_err = std::abs(w_num - w_ref) / std::abs(w_ref);
    const double tol = 0.05;
    bool passed = !res.displacement.empty() && rel_err <= tol;
    return case_result("static_t10_cantilever_bending", "static", passed,
                       "relative_tip_deflection_error", rel_err, 0.0, tol,
                       "relative_to_Timoshenko");
}

inline json::Value run_static_nafems_le1_elliptic_membrane() {
    // NAFEMS LE1 quarter-symmetry elliptic membrane in plane stress
    // Inner ellipse: a1 = 2.0 m, b1 = 1.0 m; Outer ellipse: a2 = 3.25 m, b2 = 2.75 m
    // Uniform outward normal pressure p = 10 MPa on outer ellipse; ref sigma_yy at (2.0, 0.0) = 92.7 MPa
    const double a1 = 2.0, b1 = 1.0, a2 = 3.25, b2 = 2.75, t = 0.1, p_out = 10.0e6;
    const int nu_div = 18, nv_div = 36;
    const double pi_half = 0.5 * std::acos(-1.0);

    Mesh m;
    m.dim = 2;
    m.plane = PlaneType::STRESS;
    m.mat = Material{210.0e9, 0.3, 7800.0, t};

    const int n_u = 2 * nu_div + 1;
    const int n_v = 2 * nv_div + 1;
    std::vector<std::vector<int>> nid(static_cast<size_t>(n_u), std::vector<int>(static_cast<size_t>(n_v), -1));
    for (int iu = 0; iu < n_u; ++iu) {
        const double u = static_cast<double>(iu) / (2 * nu_div);
        const double au = a1 + u * (a2 - a1);
        const double bu = b1 + u * (b2 - b1);
        for (int iv = 0; iv < n_v; ++iv) {
            if ((iu % 2 == 1) && (iv % 2 == 1)) continue;  // Q8 has no center node
            const double v = pi_half * static_cast<double>(iv) / (2 * nv_div);
            const int id = static_cast<int>(m.nodes.size());
            m.nodes.push_back({au * std::cos(v), bu * std::sin(v), 0.0});
            nid[static_cast<size_t>(iu)][static_cast<size_t>(iv)] = id;
        }
    }

    for (int eu = 0; eu < nu_div; ++eu) {
        const int u0 = 2 * eu, u1 = u0 + 1, u2 = u0 + 2;
        for (int ev = 0; ev < nv_div; ++ev) {
            const int v0 = 2 * ev, v1 = v0 + 1, v2 = v0 + 2;
            m.quad8_elements.push_back({
                nid[u0][v0], nid[u2][v0], nid[u2][v2], nid[u0][v2],
                nid[u1][v0], nid[u2][v1], nid[u1][v2], nid[u0][v1]
            });
        }
    }

    // Symmetry BCs: y=0 (iv=0) -> u_y=0; x=0 (iv=2*nv_div) -> u_x=0
    for (int iu = 0; iu < n_u; ++iu) {
        m.dirichlet.push_back({nid[static_cast<size_t>(iu)][0], 1, 0.0});
        m.dirichlet.push_back({nid[static_cast<size_t>(iu)][static_cast<size_t>(2 * nv_div)], 0, 0.0});
    }

    // Consistent 3-point Gauss outward pressure on outer ellipse (iu = 2*nu_div)
    const double gp3[3] = {-std::sqrt(3.0 / 5.0), 0.0, std::sqrt(3.0 / 5.0)};
    const double gw3[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    for (int ev = 0; ev < nv_div; ++ev) {
        const int ids[3] = {
            nid[static_cast<size_t>(2 * nu_div)][static_cast<size_t>(2 * ev)],
            nid[static_cast<size_t>(2 * nu_div)][static_cast<size_t>(2 * ev + 2)],
            nid[static_cast<size_t>(2 * nu_div)][static_cast<size_t>(2 * ev + 1)]
        };
        for (int g = 0; g < 3; ++g) {
            const double xi = gp3[g];
            const double N[3] = {0.5 * xi * (xi - 1.0), 0.5 * xi * (xi + 1.0), 1.0 - xi * xi};
            const double dN[3] = {xi - 0.5, xi + 0.5, -2.0 * xi};
            double dxdxi = 0.0, dydxi = 0.0;
            for (int k = 0; k < 3; ++k) {
                dxdxi += dN[k] * m.nodes[static_cast<size_t>(ids[k])].x;
                dydxi += dN[k] * m.nodes[static_cast<size_t>(ids[k])].y;
            }
            // As v increases from 0 to pi/2, outward normal * ds = (dy/dxi, -dx/dxi) * dxi
            const double fx_seg = p_out * t * dydxi * gw3[g];
            const double fy_seg = p_out * t * (-dxdxi) * gw3[g];
            for (int k = 0; k < 3; ++k) {
                m.neumann.push_back({ids[k], 0, N[k] * fx_seg});
                m.neumann.push_back({ids[k], 1, N[k] * fy_seg});
            }
        }
    }

    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::AUTO;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);
    // Element 0 is at (u in [0, 1/nu_div], v in [0, pi/(2*nv_div)]); extrapolate or read centroid near (2.0, 0.0)
    const double syy_0 = res.stresses[0].sigma_yy;
    const double syy_1 = res.stresses[static_cast<size_t>(nv_div)].sigma_yy;
    // Linear radial extrapolation from centroids at u=0.5/nu_div and u=1.5/nu_div to u=0 (x=2.0, y=0.0)
    const double syy_D = 1.5 * syy_0 - 0.5 * syy_1;
    const double ref_syy = 92.7e6;
    const double rel_err = std::abs(syy_D - ref_syy) / ref_syy;
    const double tol = 0.05;
    bool passed = !res.displacement.empty() && rel_err <= tol;
    return case_result("static_nafems_le1_elliptic_membrane", "static", passed,
                       "relative_sigma_yy_error_at_D", rel_err, 0.0, tol,
                       "relative_to_NAFEMS_LE1");
}

inline json::Value run_nonlinear_q4_large_deflection_cantilever() {
    const double L = 1.0, H = 0.05;
    Mesh m = mesh::generate_structured_quad(L, H, 20, 2);
    m.mat = Material{200.0e9, 0.3, 7800.0, 0.01};
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    std::vector<int> tip_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-12) tip_nodes.push_back(i);
    }
    const double P = -5000.0;
    std::vector<double> f_ext(static_cast<size_t>(m.num_dofs()), 0.0);
    for (int nid : tip_nodes) {
        const double fy = P / static_cast<double>(tip_nodes.size());
        m.neumann.push_back({nid, 1, fy});
        f_ext[static_cast<size_t>(m.dof_index(nid, 1))] = fy;
    }

    fea::SolverConfig lcfg;
    lcfg.solver = LinearSolverType::AUTO;
    lcfg.verbose = false;
    auto lres = fea::solve(m, lcfg);

    nonlinear::NewtonRaphsonConfig ncfg;
    ncfg.load_steps = 5;
    ncfg.max_iterations = 25;
    ncfg.relative_tolerance = 1e-6;
    ncfg.initial_load_fraction = 0.2;
    ncfg.verbose = false;
    auto nres = nonlinear::newton_raphson(m, f_ext, ncfg);

    double w_lin = 0.0, w_nl = 0.0;
    for (int nid : tip_nodes) {
        w_lin += std::abs(lres.displacement[static_cast<size_t>(m.dof_index(nid, 1))]);
        w_nl += std::abs(nres.displacement[static_cast<size_t>(m.dof_index(nid, 1))]);
    }
    w_lin /= static_cast<double>(tip_nodes.size());
    w_nl /= static_cast<double>(tip_nodes.size());
    const double ratio = (w_lin > 1e-30) ? (w_nl / w_lin) : 0.0;
    bool passed = nres.converged && w_nl > 0.0 && w_nl < w_lin;
    return case_result("nonlinear_q4_large_deflection_cantilever", "nonlinear", passed,
                       "nonlinear_to_linear_deflection_ratio", ratio, 0.0, 1.0,
                       "strictly_less_than_1_geometric_stiffening");
}

inline json::Value run_benchmark(const std::string& id) {
    if (id == "static_q4_patch_constant_strain") return run_static_q4_patch();
    if (id == "static_t10_cantilever_bending") return run_static_t10_cantilever_bending();
    if (id == "static_nafems_le1_elliptic_membrane") return run_static_nafems_le1_elliptic_membrane();
    if (id == "modal_q4_slender_cantilever") return run_modal_q4_slender_cantilever();
    if (id == "thermal_q4_linear_gradient") return run_thermal_q4_linear_gradient();
    if (id == "static_reaction_balance") return run_static_reaction_balance();
    if (id == "convergence_gci_synthetic") return run_convergence_gci_synthetic();
    if (id == "thermoelastic_q4_constrained_bar") return run_thermoelastic_q4_constrained_bar();
    if (id == "buckling_q4_euler_column") return run_buckling_q4_euler_column();
    if (id == "plasticity_t10_uniaxial_yield") return run_plasticity_t10_uniaxial_yield();
    if (id == "contact_q4_rigid_stop") return run_contact_q4_rigid_stop();
    if (id == "nonlinear_q4_large_deflection_cantilever") return run_nonlinear_q4_large_deflection_cantilever();
    json::Value o = json::Value::object();
    o.set("id", json::Value::string(id));
    o.set("passed", json::Value::boolean(false));
    o.set("error", json::Value::string("unknown benchmark id"));
    return o;
}

inline json::Value run_all_benchmarks() {
    json::Value cases = json::Value::array();
    int passed = 0, failed = 0;
    for (const char* id : {"static_q4_patch_constant_strain",
                           "static_t10_cantilever_bending",
                           "static_nafems_le1_elliptic_membrane",
                           "modal_q4_slender_cantilever",
                           "thermal_q4_linear_gradient",
                           "static_reaction_balance",
                           "convergence_gci_synthetic",
                           "thermoelastic_q4_constrained_bar",
                           "buckling_q4_euler_column",
                           "plasticity_t10_uniaxial_yield",
                           "contact_q4_rigid_stop",
                           "nonlinear_q4_large_deflection_cantilever"}) {
        json::Value c = run_benchmark(id);
        if (c.contains("passed") && c.at("passed").is_bool() && c.at("passed").as_bool()) ++passed;
        else ++failed;
        cases.push(std::move(c));
    }
    json::Value out = json::Value::object();
    out.set("status", json::Value::string(failed == 0 ? "ok" : "error"));
    out.set("total", json::Value::number(passed + failed));
    out.set("passed", json::Value::number(passed));
    out.set("failed", json::Value::number(failed));
    out.set("cases", std::move(cases));
    return out;
}

inline json::Value manifest_json(const verify::Bundle& bundle, const std::string& fields_hash) {
    json::Value m = json::Value::object();
    m.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
    m.set("pack", json::Value::string(bundle.vv_pack));
    m.set("analysis", json::Value::string(bundle.analysis));
    m.set("maturity", json::Value::string(bundle.maturity));
    m.set("verdict", json::Value::string(bundle.verdict));
    m.set("pack_scope", pack_scope(bundle.vv_pack));
    json::Value checks = json::Value::array();
    for (const auto& c : bundle.checks) {
        json::Value x = json::Value::object();
        x.set("id", json::Value::string(c.id));
        x.set("status", json::Value::string(c.status));
        x.set("value", c.value_valid ? json::Value::number(c.value) : json::Value::null());
        x.set("threshold", json::Value::number(c.threshold));
        checks.push(std::move(x));
    }
    m.set("checks", std::move(checks));
    m.set("benchmark_ids", string_array_json(benchmarks_for_pack(bundle.vv_pack)));
    m.set("fields_hash", json::Value::string(fields_hash));
    m.set("artifacts", json::Value::array());
    return m;
}

inline void write_manifest(const std::filesystem::path& dir, const verify::Bundle& bundle,
                           const std::string& fields_hash) {
    json::Value m = manifest_json(bundle, fields_hash);
    json::Value arts = json::Value::array();
    for (const char* rel : {"result.json", "verification.json", "report.md", "report.html",
                            "logs/solver.log"}) {
        const std::filesystem::path p = dir / rel;
        if (!std::filesystem::exists(p)) continue;
        std::string h;
        if (!hashutil::sha256_file(p.string(), h)) continue;
        json::Value a = json::Value::object();
        a.set("file", json::Value::string(rel));
        a.set("sha256", json::Value::string("sha256:" + h));
        a.set("bytes", json::Value::number(static_cast<double>(std::filesystem::file_size(p))));
        arts.push(std::move(a));
    }
    m.set("artifacts", std::move(arts));
    std::ofstream f(dir / "vv_manifest.json");
    if (f) f << m.dump(true) << "\n";
}

}  // namespace vv
