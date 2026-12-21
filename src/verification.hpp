#pragma once
#include "job.hpp"
#include "registry.hpp"
#include "json.hpp"
#include "hash.hpp"
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

// ==========================================================================
// VERIFICATION -- fail-closed mandatory checks and verdicts
// ==========================================================================

namespace verify {

inline constexpr double RESIDUAL_TOL_DIRECT = 1e-8;
inline constexpr double RESIDUAL_TOL_CG = 1e-7;
inline constexpr double EQUILIBRIUM_TOL = 1e-6;
inline constexpr double ENERGY_TOL = 1e-6;
inline constexpr double EIGEN_RESIDUAL_TOL = 1e-3;

struct Caveat {
    std::string id;
    std::string cause;
    std::string remedy;
};

struct Check {
    std::string id;
    std::string description;
    std::string definition;
    std::string metric;
    double value = 0.0;
    bool value_valid = true;
    double threshold = 0.0;
    std::string comparison;  // "<=", ">=", "=="
    std::string unit;
    std::string status = "fail";  // pass, fail
    std::string consequence;
    std::string remedy;
    std::string evidence = "verification.json";

    json::Value to_json() const {
        json::Value o = json::Value::object();
        o.set("id", json::Value::string(id));
        o.set("description", json::Value::string(description));
        o.set("definition", json::Value::string(definition));
        o.set("metric", json::Value::string(metric));
        o.set("value", value_valid ? json::Value::number(value) : json::Value::null());
        o.set("threshold", json::Value::number(threshold));
        o.set("comparison", json::Value::string(comparison));
        o.set("unit", json::Value::string(unit));
        o.set("status", json::Value::string(status));
        o.set("consequence", json::Value::string(consequence));
        o.set("remedy", json::Value::string(remedy));
        o.set("evidence", json::Value::string(evidence));
        return o;
    }
};

struct Bundle {
    std::string analysis;
    std::string maturity = "stable";
    std::string vv_pack;
    std::vector<Check> checks;
    std::vector<Caveat> caveats;
    std::vector<std::string> not_checked;
    std::vector<std::string> prohibited_conclusions;
    json::Value boundary_evidence = json::Value::array();
    json::Value overrides = json::Value::object();
    std::string verdict = "failed";

    bool mandatory_failed() const {
        for (const auto& c : checks)
            if (c.status != "pass") return true;
        return checks.empty();
    }
    void finalize() {
        if (mandatory_failed()) verdict = "failed";
        else if (!caveats.empty()) verdict = "usable_with_caveats";
        else verdict = "verified";
    }
    json::Value to_json() const {
        json::Value o = json::Value::object();
        o.set("analysis", json::Value::string(analysis));
        o.set("maturity", json::Value::string(maturity));
        o.set("vv_pack", json::Value::string(vv_pack));
        o.set("verdict", json::Value::string(verdict));
        o.set("policy", [&] {
            json::Value p = json::Value::object();
            p.set("solver_owned", json::Value::boolean(true));
            p.set("user_may_loosen", json::Value::boolean(false));
            p.set("user_may_tighten", json::Value::boolean(true));
            p.set("fail_closed", json::Value::boolean(true));
            return p;
        }());
        json::Value arr = json::Value::array();
        for (const auto& c : checks) arr.push(c.to_json());
        o.set("checks", std::move(arr));
        json::Value cv = json::Value::array();
        for (const auto& c : caveats) {
            json::Value x = json::Value::object();
            x.set("id", json::Value::string(c.id));
            x.set("cause", json::Value::string(c.cause));
            x.set("remedy", json::Value::string(c.remedy));
            cv.push(std::move(x));
        }
        o.set("caveats", std::move(cv));
        o.set("not_checked", [&] {
            json::Value a = json::Value::array();
            for (const auto& s : not_checked) a.push(json::Value::string(s));
            return a;
        }());
        o.set("prohibited_conclusions", [&] {
            json::Value a = json::Value::array();
            for (const auto& s : prohibited_conclusions) a.push(json::Value::string(s));
            return a;
        }());
        o.set("boundary_evidence", boundary_evidence);
        o.set("threshold_overrides", overrides);
        return o;
    }
};

inline bool compare(double value, const std::string& cmp, double threshold) {
    if (!std::isfinite(value)) return false;
    if (cmp == "<=") return value <= threshold;
    if (cmp == ">=") return value >= threshold;
    if (cmp == "==") return value == threshold;
    return false;
}

inline Check make_check(const std::string& id, const std::string& description,
                        const std::string& definition, const std::string& metric,
                        double value, double threshold, const std::string& comparison,
                        const std::string& unit, const std::string& consequence,
                        const std::string& remedy) {
    Check c;
    c.id = id;
    c.description = description;
    c.definition = definition;
    c.metric = metric;
    c.value = value;
    c.value_valid = std::isfinite(value);
    c.threshold = threshold;
    c.comparison = comparison;
    c.unit = unit;
    c.status = (c.value_valid && compare(value, comparison, threshold)) ? "pass" : "fail";
    c.consequence = consequence;
    c.remedy = remedy;
    return c;
}

inline double norm2(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

inline double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size() && i < b.size(); ++i) s += a[i] * b[i];
    return s;
}

struct LinearMetrics {
    double residual_relative = 0.0;
    double equilibrium_relative = 0.0;
    double energy_relative = 0.0;
    bool finite = true;
};

// Compute residual, free-DOF equilibrium residual and energy balance on the
// matrix/RHS actually solved (after BC enforcement).
inline LinearMetrics linear_metrics(const CSRMatrix& K, const std::vector<double>& f,
                                    const std::vector<double>& u,
                                    const std::vector<bool>& constrained_dof) {
    LinearMetrics m;
    const int n = K.nrows;
    if (static_cast<int>(u.size()) != n || static_cast<int>(f.size()) != n) {
        m.finite = false;
        return m;
    }
    std::vector<double> Ku;
    K.multiply(u, Ku);
    double r2 = 0.0, f2 = 0.0, rfree2 = 0.0, ffree2 = 0.0;
    int free_count = 0;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(u[static_cast<size_t>(i)]) || !std::isfinite(f[static_cast<size_t>(i)]) ||
            !std::isfinite(Ku[static_cast<size_t>(i)])) {
            m.finite = false;
            return m;
        }
        const double ri = Ku[static_cast<size_t>(i)] - f[static_cast<size_t>(i)];
        r2 += ri * ri;
        f2 += f[static_cast<size_t>(i)] * f[static_cast<size_t>(i)];
        if (i < static_cast<int>(constrained_dof.size()) && !constrained_dof[static_cast<size_t>(i)]) {
            rfree2 += ri * ri;
            ffree2 += f[static_cast<size_t>(i)] * f[static_cast<size_t>(i)];
            ++free_count;
        }
    }
    const double rn = std::sqrt(r2), fn = std::sqrt(f2);
    m.residual_relative = (fn > 1e-300) ? (rn / fn) : (rn > 1e-300 ? 1.0 : 0.0);
    if (free_count == 0) {
        m.equilibrium_relative = 0.0;
    } else {
        const double rf = std::sqrt(rfree2), ff = std::sqrt(ffree2);
        m.equilibrium_relative = (ff > 1e-300) ? (rf / ff) : (rf > 1e-300 ? 1.0 : 0.0);
    }
    const double uKu = dot(u, Ku);
    const double uf = dot(u, f);
    const double e1 = 0.5 * uKu;
    const double e2 = 0.5 * uf;
    const double denom = std::max(std::abs(e1), std::abs(e2));
    m.energy_relative = (denom > 1e-300) ? (std::abs(e1 - e2) / denom) : 0.0;
    return m;
}

struct MeshValidity {
    long long invalid_elements = 0;
    double min_jacobian_ratio = 1.0;
    double min_measure = 0.0;
    bool all_nodes_finite = true;
    bool connectivity_valid = true;
    std::string first_issue;
};

inline MeshValidity mesh_validity(const Mesh& m) {
    MeshValidity v;
    v.min_measure = 1e300;
    for (const auto& n : m.nodes) {
        if (!std::isfinite(n.x) || !std::isfinite(n.y) || !std::isfinite(n.z)) {
            v.all_nodes_finite = false;
            v.first_issue = "non-finite node coordinate";
            break;
        }
    }
    auto check_idx = [&](int id) {
        if (id < 0 || id >= m.num_nodes()) {
            v.connectivity_valid = false;
            if (v.first_issue.empty()) v.first_issue = "connectivity references out-of-range node";
            return false;
        }
        return true;
    };

    for (int e = 0; e < m.num_quads(); ++e) {
        const auto& el = m.quad_elements[e];
        bool ok = true;
        std::array<Node, 4> nodes;
        for (int i = 0; i < 4; ++i) { ok = ok && check_idx(el[i]); nodes[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        auto q = mesh::compute_q4_quality(nodes);
        if (!ok || !std::isfinite(q.jacobian_ratio) || q.jacobian_ratio <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid Q4 element " + std::to_string(e);
        }
        if (std::isfinite(q.jacobian_ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, q.jacobian_ratio);
        if (std::isfinite(q.area)) v.min_measure = std::min(v.min_measure, std::abs(q.area));
    }
    for (int e = 0; e < m.num_quad8s(); ++e) {
        const auto& el = m.quad8_elements[e];
        std::array<Node, 4> corners;
        bool ok = true;
        for (int i = 0; i < 4; ++i) { ok = ok && check_idx(el[i]); corners[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        auto q = mesh::compute_q4_quality(corners);
        bool mid_ok = true;
        for (int i = 4; i < 8; ++i) {
            check_idx(el[i]);
            const auto& n = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))];
            mid_ok = mid_ok && std::isfinite(n.x) && std::isfinite(n.y);
        }
        if (!ok || !mid_ok || !std::isfinite(q.jacobian_ratio) || q.jacobian_ratio <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid Q8 element " + std::to_string(e);
        }
        if (std::isfinite(q.jacobian_ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, q.jacobian_ratio);
    }
    for (int e = 0; e < m.num_tris(); ++e) {
        const auto& el = m.tri_elements[e];
        std::array<Node, 3> nodes;
        bool ok = true;
        for (int i = 0; i < 3; ++i) { ok = ok && check_idx(el[i]); nodes[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        auto q = mesh::compute_t3_quality(nodes);
        if (!ok || !std::isfinite(q.jacobian_ratio) || q.jacobian_ratio <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid T3 element " + std::to_string(e);
        }
        if (std::isfinite(q.jacobian_ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, q.jacobian_ratio);
    }
    for (int e = 0; e < m.num_bars(); ++e) {
        const auto& b = m.bar_elements[e];
        bool ok = check_idx(b[0]) && check_idx(b[1]);
        double len = 0.0;
        if (ok) {
            const auto& a = m.nodes[b[0]]; const auto& c = m.nodes[b[1]];
            len = std::sqrt((a.x - c.x) * (a.x - c.x) + (a.y - c.y) * (a.y - c.y) + (a.z - c.z) * (a.z - c.z));
            ok = std::isfinite(len) && len > 0.0;
        }
        if (!ok) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid bar element " + std::to_string(e);
        }
    }
    for (int e = 0; e < m.num_hexes(); ++e) {
        const auto& el = m.hex_elements[e];
        std::array<Node, 8> nodes;
        bool ok = true;
        for (int i = 0; i < 8; ++i) { ok = ok && check_idx(el[i]); nodes[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        auto q = mesh::compute_h8_quality(nodes);
        if (!ok || !std::isfinite(q.jacobian_ratio) || q.jacobian_ratio <= 0.0 || !std::isfinite(q.area) || q.area <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid H8 element " + std::to_string(e);
        }
        if (std::isfinite(q.jacobian_ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, q.jacobian_ratio);
        if (std::isfinite(q.area)) v.min_measure = std::min(v.min_measure, std::abs(q.area));
    }
    for (int e = 0; e < m.num_tets(); ++e) {
        const auto& el = m.tet_elements[e];
        std::array<Node, 4> nodes;
        bool ok = true;
        for (int i = 0; i < 4; ++i) { ok = ok && check_idx(el[i]); nodes[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        auto q = mesh::compute_t4_quality(nodes);
        if (!ok || !std::isfinite(q.jacobian_ratio) || q.jacobian_ratio <= 0.0 || !std::isfinite(q.area) || q.area <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid T4 element " + std::to_string(e);
        }
        if (std::isfinite(q.jacobian_ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, q.jacobian_ratio);
        if (std::isfinite(q.area)) v.min_measure = std::min(v.min_measure, std::abs(q.area));
    }
    for (int e = 0; e < m.num_tet10s(); ++e) {
        const auto& el = m.tet10_elements[e];
        std::array<Node, 10> nodes;
        bool ok = true;
        for (int i = 0; i < 10; ++i) { ok = ok && check_idx(el[i]); nodes[i] = m.nodes[std::max(0, std::min(m.num_nodes() - 1, el[i]))]; }
        double jmin = 0.0, jmax = 0.0;
        bool det_ok = ok;
        if (ok) {
            const double a = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
            const double bb = (5.0 - std::sqrt(5.0)) / 20.0;
            const double pts[4][3] = {{bb, bb, bb}, {a, bb, bb}, {bb, a, bb}, {bb, bb, a}};
            jmin = 1e300; jmax = -1e300;
            for (int g = 0; g < 4; ++g) {
                try {
                    auto J = elements::T10Element::jacobian(nodes, pts[g][0], pts[g][1], pts[g][2]);
                    double det = elements::T10Element::det3(J);
                    if (!std::isfinite(det)) { det_ok = false; break; }
                    jmin = std::min(jmin, det);
                    jmax = std::max(jmax, det);
                } catch (...) {
                    det_ok = false;
                    break;
                }
            }
        }
        const double ratio = (det_ok && jmax > 1e-30) ? (jmin / jmax) : 0.0;
        if (!det_ok || !std::isfinite(ratio) || jmin <= 0.0 || ratio <= 0.0) {
            ++v.invalid_elements;
            if (v.first_issue.empty()) v.first_issue = "invalid T10 element " + std::to_string(e);
        }
        if (std::isfinite(ratio)) v.min_jacobian_ratio = std::min(v.min_jacobian_ratio, ratio);
        if (det_ok && std::isfinite(jmax)) v.min_measure = std::min(v.min_measure, std::abs(jmax) / 6.0);
    }
    if (!v.all_nodes_finite || !v.connectivity_valid) ++v.invalid_elements;
    return v;
}

inline json::Value boundary_evidence_json(const job::Job& j, const Mesh& m, long long& total_targets,
                                          bool& all_resolved) {
    json::Value arr = json::Value::array();
    total_targets = 0;
    all_resolved = true;
    for (size_t bi = 0; bi < j.bcs.size(); ++bi) {
        const auto& bc = j.bcs[bi];
        json::Value e = json::Value::object();
        e.set("index", json::Value::number(static_cast<double>(bi)));
        e.set("type", json::Value::string(bc.type));
        std::string selector;
        if (bc.all) selector = "all";
        else if (!bc.set_name.empty()) selector = "set:" + bc.set_name;
        else selector = "nodes:" + std::to_string(bc.nodes.size());
        e.set("selector", json::Value::string(selector));
        long long count = 0;
        bool surface = (bc.type == "pressure" || bc.type == "traction" ||
                        bc.type == "surface_flux" || bc.type == "convection");
        if (surface) {
            auto it = m.surface_sets.find(bc.set_name);
            count = (it != m.surface_sets.end()) ? static_cast<long long>(it->second.size()) : 0;
            long long distinct = 0;
            if (it != m.surface_sets.end()) {
                std::vector<int> ids;
                for (const auto& f : it->second) for (int id : f) ids.push_back(id);
                std::sort(ids.begin(), ids.end());
                ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
                distinct = static_cast<long long>(ids.size());
            }
            e.set("faces", json::Value::number(static_cast<double>(count)));
            e.set("nodes", json::Value::number(static_cast<double>(distinct)));
        } else {
            if (bc.all) count = m.num_nodes();
            else if (!bc.nodes.empty()) count = static_cast<long long>(bc.nodes.size());
            else {
                auto it = m.node_sets.find(bc.set_name);
                count = (it != m.node_sets.end()) ? static_cast<long long>(it->second.size()) : 0;
            }
            e.set("nodes", json::Value::number(static_cast<double>(count)));
        }
        e.set("resolved", json::Value::boolean(count > 0));
        if (count <= 0) all_resolved = false;
        total_targets += count;
        arr.push(std::move(e));
    }
    return arr;
}

struct ThresholdRequest {
    bool has_residual = false;
    double residual = 0.0;
    bool has_equilibrium = false;
    double equilibrium = 0.0;
    bool has_energy = false;
    double energy = 0.0;
};

inline double requested_or_default(bool has, double requested, double def, const std::string& field) {
    if (!has) return def;
    auto fmt = [](double v) {
        char b[64];
        std::snprintf(b, sizeof(b), "%.6g", v);
        return std::string(b);
    };
    if (!(requested > 0.0))
        job::fail(4, "validation_error", field, "verification threshold must be positive");
    if (requested > def)
        job::fail(4, "validation_error", field,
                  "verification threshold " + fmt(requested) +
                      " would loosen the solver-owned threshold " + fmt(def),
                  "thresholds may only be tightened (<= " + fmt(def) +
                      "); omit the field to use the default");
    return requested;
}

inline void add_common_checks(Bundle& b, const job::Job& j, const Mesh& m,
                              bool finite_ok, long long nonfinite_count) {
    MeshValidity mv = mesh_validity(m);
    b.checks.push_back(make_check(
        "mesh_validity",
        "Mesh elements and nodes are valid and finite",
        "invalid_element_count counts elements with non-positive or non-finite Jacobian, "
        "degenerate measure, invalid connectivity or non-finite coordinates. Must be zero.",
        "invalid_element_count", static_cast<double>(mv.invalid_elements), 0.0, "==", "elements",
        "The model contains invalid or degenerate geometry; results are meaningless",
        "Repair or remesh the flagged elements (run inspect and inspect quality metrics), then rerun"));
    // Store mesh quality evidence on the bundle as extra JSON later via bundle_check_details.
    (void)mv;

    long long targets = 0;
    bool all_resolved = false;
    b.boundary_evidence = boundary_evidence_json(j, m, targets, all_resolved);
    b.checks.push_back(make_check(
        "boundary_resolution",
        "Every boundary condition selected the intended nodes or faces",
        "resolved_boundary_targets is the total number of nodes (or faces for surface conditions) "
        "matched by all boundary condition selectors. Must be at least 1 and every condition must resolve.",
        "resolved_boundary_targets", static_cast<double>(targets), 1.0, ">=", "targets",
        "A load or constraint did not attach to the model; the solve does not represent the intended problem",
        "Fix the selector set name or node list shown in boundary_evidence and rerun validate"));
    if (!all_resolved) b.checks.back().status = "fail";

    b.checks.push_back(make_check(
        "finite_values",
        "All displacement, stress, frequency and temperature results are finite",
        "nonfinite_value_count counts NaN or infinite values in the engineering result fields. Must be zero.",
        "nonfinite_value_count", static_cast<double>(nonfinite_count), 0.0, "==", "values",
        "The solution contains NaN or infinity; no engineering conclusion is valid",
        "Check mesh validity, material values, constraints and solver options, then rerun"));
    if (!finite_ok) b.checks.back().status = "fail";
}

inline Bundle verify_static(const job::Job& j, const Mesh& m, const fea::SolveResult& res,
                            LinearSolverType solver_used, const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "static";
    b.vv_pack = "vv-static-v2";
    const bool is_cg = (solver_used == LinearSolverType::CG);
    const double res_def = is_cg ? RESIDUAL_TOL_CG : RESIDUAL_TOL_DIRECT;
    const double res_tol = requested_or_default(tr.has_residual, tr.residual, res_def,
                                                 "job.verification.residual_tolerance");
    const double eq_tol = requested_or_default(tr.has_equilibrium, tr.equilibrium, EQUILIBRIUM_TOL,
                                               "job.verification.equilibrium_tolerance");
    const double en_tol = requested_or_default(tr.has_energy, tr.energy, ENERGY_TOL,
                                               "job.verification.energy_tolerance");
    auto echo_override = [&](const char* key, double requested, double def) {
        json::Value o = json::Value::object();
        o.set("requested", json::Value::number(requested));
        o.set("solver_default", json::Value::number(def));
        b.overrides.set(key, std::move(o));
    };
    if (tr.has_residual) echo_override("residual_tolerance", res_tol, res_def);
    if (tr.has_equilibrium) echo_override("equilibrium_tolerance", eq_tol, EQUILIBRIUM_TOL);
    if (tr.has_energy) echo_override("energy_tolerance", en_tol, ENERGY_TOL);

    std::vector<bool> constrained(static_cast<size_t>(m.num_dofs()), false);
    for (const auto& bc : m.dirichlet) {
        int d = m.dof_index(bc.node, bc.dof);
        if (d >= 0 && d < m.num_dofs()) constrained[static_cast<size_t>(d)] = true;
    }

    bool finite_ok = true;
    long long nonfinite = 0;
    for (double v : res.displacement) if (!std::isfinite(v)) ++nonfinite;
    for (const auto& s : res.stresses) {
        const double vals[9] = {s.sigma_xx, s.sigma_yy, s.sigma_zz, s.sigma_xy, s.sigma_yz,
                                s.sigma_xz, s.von_mises, s.sigma_1, s.sigma_2};
        for (double v : vals) if (!std::isfinite(v)) ++nonfinite;
        if (!std::isfinite(s.sigma_3)) ++nonfinite;
    }
    const LinearMetrics lm = linear_metrics(res.K_csr, res.f, res.displacement, constrained);
    if (!lm.finite) {
        finite_ok = false;
        if (nonfinite == 0) nonfinite = 1;
    }
    if (nonfinite > 0) finite_ok = false;

    add_common_checks(b, j, m, finite_ok, nonfinite);

    b.checks.push_back(make_check(
        "linear_residual",
        "Solved displacements satisfy the linear system to solver tolerance",
        "relative_residual = ||K u - f||_2 / ||f||_2 on the matrix and right-hand side actually solved "
        "after boundary conditions. A value near 1e-10 means the linear equations are satisfied to "
        "roughly ten significant figures; the threshold is solver-owned.",
        "relative_residual", lm.residual_relative, res_tol, "<=", "1",
        "The reported displacements do not solve the intended equations; stresses and reactions are unreliable",
        "Use a direct solver (eigen/cholesky), tighten cg_tol, or switch preconditioner, then rerun"));
    b.checks.push_back(make_check(
        "equilibrium",
        "Free nodes are in force equilibrium with the applied loads",
        "relative_equilibrium_residual = ||(K u - f)_free||_2 / ||f_free||_2, computed only on unconstrained "
        "degrees of freedom. It measures how well internal forces balance external loads away from supports.",
        "relative_equilibrium_residual", lm.equilibrium_relative, eq_tol, "<=", "1",
        "Internal forces do not balance applied loads at free nodes; the stress field is not in equilibrium",
        "Refine or repair the mesh, check load application, and rerun with a direct solver if needed"));

    // Global reaction balance: sum of support reactions plus total applied load
    // must vanish in every translational direction.
    double applied_sum[3] = {0.0, 0.0, 0.0};
    double reaction_sum[3] = {0.0, 0.0, 0.0};
    const int dim_check = m.effective_dim();
    for (const auto& bc : m.neumann) {
        if (bc.dof >= 0 && bc.dof < dim_check) applied_sum[bc.dof] += bc.value;
    }
    bool reactions_available = (static_cast<int>(res.reactions.size()) == m.num_dofs());
    if (reactions_available) {
        for (int i = 0; i < m.num_nodes(); ++i) {
            for (int d = 0; d < dim_check; ++d) {
                reaction_sum[d] += res.reactions[static_cast<size_t>(m.dof_index(i, d))];
            }
        }
    }
    double balance_sq = 0.0, a_sq = 0.0, r_sq = 0.0;
    for (int d = 0; d < dim_check; ++d) {
        const double bal = applied_sum[d] + reaction_sum[d];
        balance_sq += bal * bal;
        a_sq += applied_sum[d] * applied_sum[d];
        r_sq += reaction_sum[d] * reaction_sum[d];
    }
    const double balance_norm = std::sqrt(balance_sq);
    const double scale_norm = std::max(std::sqrt(a_sq), std::sqrt(r_sq));
    const double reaction_rel = (scale_norm > 1e-300)
                                    ? balance_norm / scale_norm
                                    : (balance_norm > 1e-300 ? 1.0 : 0.0);
    Check rb = make_check(
        "reaction_balance",
        "Support reactions balance the total applied load",
        "relative_reaction_balance_error = ||sum(R_support) + sum(f_applied)||_2 / "
        "max(||sum(R_support)||_2, ||sum(f_applied)||_2) over translational components. "
        "Reactions are recovered from the original assembled stiffness at constrained DOFs.",
        "relative_reaction_balance_error", reaction_rel, EQUILIBRIUM_TOL, "<=", "1",
        "Global force balance is violated; the solution or load path is inconsistent",
        "Check constraints, applied loads and solver convergence, then rerun");
    if (!reactions_available) rb.status = "fail";
    b.checks.push_back(rb);

    b.checks.push_back(make_check(
        "energy_balance",
        "Strain energy equals external work for the linear solution",
        "relative_energy_error = |0.5 u^T K u - 0.5 u^T f| / max(|0.5 u^T K u|, |0.5 u^T f|). "
        "For a converged linear elastic solution the two energies agree; a large gap signals an inconsistent solve.",
        "relative_energy_error", lm.energy_relative, en_tol, "<=", "1",
        "The solution violates work-energy balance; displacement and stress results cannot be trusted",
        "Check constraints, loads and solver convergence, then rerun with a direct solver if needed"));

    long long invalid_stresses = 0;
    for (const auto& s : res.stresses) {
        const double scale = std::max({1.0, std::abs(s.sigma_1), std::abs(s.sigma_2), std::abs(s.sigma_3)});
        const double tol = 1e-9 * scale;
        if (!std::isfinite(s.von_mises) || s.von_mises < -tol) ++invalid_stresses;
        if (!std::isfinite(s.sigma_1) || !std::isfinite(s.sigma_2) || !std::isfinite(s.sigma_3)) {
            ++invalid_stresses;
        } else if (dim_check == 2) {
            if (s.sigma_1 + tol < s.sigma_2) ++invalid_stresses;
        } else {
            if (s.sigma_1 + tol < s.sigma_2 || s.sigma_2 + tol < s.sigma_3) ++invalid_stresses;
        }
    }
    b.checks.push_back(make_check(
        "stress_sanity",
        "Recovered stresses are finite and internally consistent",
        "invalid_stress_count counts elements with non-finite principal stresses or von Mises, "
        "negative von Mises, or principal stresses out of descending order (sigma_1 >= sigma_2 >= sigma_3 in 3D; "
        "sigma_1 >= sigma_2 in 2D).",
        "invalid_stress_count", static_cast<double>(invalid_stresses), 0.0, "==", "elements",
        "Stress recovery produced invalid values; strength conclusions are unreliable",
        "Check element quality, material values and postprocessing, then rerun"));
    Check conv = make_check(
        "solver_convergence",
        "Linear solver reported convergence within its iteration limit",
        "cg_iterations is the iteration count (0 for direct solvers); CG must set its converged flag and "
        "stay within cg_max_iter. Direct solvers pass when factorization and back-substitution return without error.",
        "linear_solver_iterations", static_cast<double>(res.cg_iterations),
        static_cast<double>(j.cg_max_iter), "<=", "iterations",
        "An unconverged iterative solve can return a plausible but inaccurate displacement field",
        "Increase cg_max_iter, use a stronger preconditioner, or select the eigen direct solver");
    if (is_cg && !res.cg_converged) conv.status = "fail";
    b.checks.push_back(conv);

    const MeshValidity mv = mesh_validity(m);
    if (mv.invalid_elements == 0 && mv.min_jacobian_ratio < 0.05) {
        b.caveats.push_back({"mesh_quality_low",
            "minimum Jacobian ratio " + std::to_string(mv.min_jacobian_ratio) +
                " is below 0.05; distorted elements can reduce stress accuracy",
            "Refine or repair elements near distorted regions and rerun; inspect quality metrics first"});
    }
    if (is_cg && res.cg_iterations > j.cg_max_iter / 2) {
        b.caveats.push_back({"slow_iterative_convergence",
            "CG used " + std::to_string(res.cg_iterations) + " of " + std::to_string(j.cg_max_iter) +
                " allowed iterations; residual growth or near-singularity is possible",
            "Try preconditioner ssor, ic0 or block, or use the eigen solver; confirm residual before relying on results"});
    }
    double applied = 0.0;
    for (const auto& bc : m.neumann) applied += std::abs(bc.value);
    double max_d = 0.0;
    for (double v : res.displacement) max_d = std::max(max_d, std::abs(v));
    if (applied == 0.0) {
        b.caveats.push_back({"no_load",
            "no nodal or surface load was applied; the displacement and stress response is zero",
            "Add a force, pressure or traction if a response is intended; an all-zero response is only meaningful for a prescribed-displacement study"});
    } else if (max_d == 0.0) {
        b.caveats.push_back({"zero_displacement_with_load",
            "applied loads are nonzero but the displacement solution is exactly zero; the load path may be fully reacted at supports",
            "Review constraints and load direction; a zero response is valid only if loads are intentionally reacted locally"});
    }

    b.not_checked = {
        "mesh convergence or discretization error unless a separate convergence study is run",
        "material nonlinearity, plasticity, creep, buckling, contact or large deformation",
        "fatigue life, fracture, residual stress or environmental degradation",
        "temperature-dependent properties, anisotropy or composite layups",
        "dynamic, impact or vibration effects"
    };
    b.prohibited_conclusions = {
        "Do not claim fitness for service, certification, or design adequacy beyond the stated linear static assumptions.",
        "Do not extrapolate stresses or displacements beyond the linear elastic, small-deformation regime.",
        "Do not present results as verified when the verdict is failed; failed runs carry no verified claim.",
        "Do not treat this descriptive analysis as proof of meeting acceptance criteria unless criteria were separately evaluated."
    };
    b.finalize();
    return b;
}

inline Bundle verify_modal(const job::Job& j, const Mesh& m,
                           const std::vector<double>& frequencies_hz,
                           const std::vector<std::vector<double>>& mode_shapes,
                           int requested_modes, int subspace_iterations,
                           bool subspace_converged, double max_eigen_residual,
                           bool eigen_residual_available, const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "modal";
    b.vv_pack = "vv-modal-v3";
    const double eigen_tol = requested_or_default(tr.has_residual, tr.residual, EIGEN_RESIDUAL_TOL,
                                                   "job.verification.residual_tolerance");
    if (tr.has_residual) {
        json::Value o = json::Value::object();
        o.set("requested", json::Value::number(eigen_tol));
        o.set("solver_default", json::Value::number(EIGEN_RESIDUAL_TOL));
        b.overrides.set("residual_tolerance", std::move(o));
    }

    bool finite_ok = true;
    long long nonfinite = 0;
    for (double f : frequencies_hz) if (!std::isfinite(f)) ++nonfinite;
    for (const auto& shape : mode_shapes)
        for (double v : shape) if (!std::isfinite(v)) ++nonfinite;
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    const int found = static_cast<int>(frequencies_hz.size());
    Check mc = make_check(
        "mode_count",
        "At least one finite natural mode was found",
        "frequencies_found is the number of modes returned by subspace iteration; it must be at least 1 "
        "and no more than requested. Fewer modes than requested is reported as a caveat.",
        "modes_found", static_cast<double>(found), 1.0, ">=", "modes",
        "No usable natural frequency was extracted; the modal model is not solved",
        "Check constraints, mass/material properties and modal_modes; rerun with more subspace vectors if needed");
    if (found < 1 || found > requested_modes) mc.status = "fail";
    b.checks.push_back(mc);

    int near_zero_modes = 0;
    double fmax = 0.0;
    for (double f : frequencies_hz) fmax = std::max(fmax, std::abs(f));
    for (double f : frequencies_hz) {
        if (fmax <= 0.0 || std::abs(f) <= 1e-5 * fmax) ++near_zero_modes;
    }
    b.checks.push_back(make_check(
        "rigid_body_modes",
        "No requested mode is a rigid-body or near-zero frequency mode",
        "near_zero_frequency_modes counts returned modes with |f| <= 1e-5 * max(|f|) "
        "(or all modes when the maximum is zero). Any such mode indicates insufficient "
        "constraints or a free mechanism; frequency ratios are unit independent.",
        "near_zero_frequency_modes", static_cast<double>(near_zero_modes), 0.0, "==", "modes",
        "The model has a rigid-body or mechanism mode; natural frequencies are not physical",
        "Add constraints to remove rigid-body motion, check disconnected parts, and rerun modal analysis"));

    Check sc = make_check(
        "subspace_convergence",
        "Subspace iteration converged within its iteration limit",
        "subspace_converged is true when the lowest requested eigenvalues stabilize within "
        "subspace_iterations <= 100.",
        "subspace_iterations", static_cast<double>(subspace_iterations), 100.0, "<=", "iterations",
        "The modal eigensolver stopped before frequencies converged",
        "Increase the subspace iteration limit or refine the model, then rerun");
    if (!subspace_converged) sc.status = "fail";
    b.checks.push_back(sc);

    Check er = make_check(
        "eigen_residual",
        "Reported frequencies and mode shapes satisfy the generalized eigenproblem",
        "max_eigen_residual is the largest over modes of ||K phi - omega^2 M phi||_2 / "
        "max(||K phi||_2, omega^2 ||M phi||_2, 1e-300) on the full model. Values near 1e-8 mean the "
        "mode shape and frequency pair accurately satisfies K phi = omega^2 M phi.",
        "max_eigen_residual", max_eigen_residual, eigen_tol, "<=", "1",
        "Mode shapes or frequencies do not satisfy the eigenvalue equation; natural frequencies are unreliable",
        "Increase subspace iterations or tolerance, refine the mesh, or use a direct eigensolve; then rerun");
    if (!eigen_residual_available || !std::isfinite(max_eigen_residual)) er.status = "fail";
    b.checks.push_back(er);

    const MeshValidity mv = mesh_validity(m);
    if (mv.invalid_elements == 0 && mv.min_jacobian_ratio < 0.05) {
        b.caveats.push_back({"mesh_quality_low",
            "minimum Jacobian ratio " + std::to_string(mv.min_jacobian_ratio) +
                " is below 0.05; distorted elements can shift natural frequencies",
            "Refine or repair elements near distorted regions and rerun"});
    }
    if (found < requested_modes) {
        b.caveats.push_back({"fewer_modes_found",
            "requested " + std::to_string(requested_modes) + " modes but extracted " +
                std::to_string(found) + " with numerical accuracy",
            "Request a smaller modal_modes count close to the number of modes of interest, or refine the model"});
    }
    if (found == 0) b.finalize();
    b.not_checked = {
        "damping, forced vibration response, random or shock loading",
        "nonlinear modal behavior, contact or pre-stress stiffening",
        "fatigue or high-cycle life from mode shapes",
        "mesh convergence of frequencies unless a separate study is run"
    };
    b.prohibited_conclusions = {
        "Do not claim resonance safety without comparing excitation frequencies and damping.",
        "Do not use mode shape amplitudes as physical displacements; shapes are normalized eigenvectors.",
        "Do not present results as verified when the verdict is failed."
    };
    b.finalize();
    return b;
}

inline Bundle verify_thermal(const job::Job& j, const Mesh& m,
                             const std::vector<double>& temperature,
                             double residual_relative, bool residual_available,
                             double equilibrium_relative, double energy_relative,
                             bool cg_used, bool cg_converged, int cg_iterations, int cg_max_iter,
                             const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "thermal";
    b.vv_pack = "vv-thermal-v1";
    const double res_def = cg_used ? RESIDUAL_TOL_CG : RESIDUAL_TOL_DIRECT;
    const double res_tol = requested_or_default(tr.has_residual, tr.residual, res_def,
                                                 "job.verification.residual_tolerance");
    const double eq_tol = requested_or_default(tr.has_equilibrium, tr.equilibrium, EQUILIBRIUM_TOL,
                                               "job.verification.equilibrium_tolerance");
    const double en_tol = requested_or_default(tr.has_energy, tr.energy, ENERGY_TOL,
                                               "job.verification.energy_tolerance");
    auto echo_override = [&](const char* key, double requested, double def) {
        json::Value o = json::Value::object();
        o.set("requested", json::Value::number(requested));
        o.set("solver_default", json::Value::number(def));
        b.overrides.set(key, std::move(o));
    };
    if (tr.has_residual) echo_override("residual_tolerance", res_tol, res_def);
    if (tr.has_equilibrium) echo_override("equilibrium_tolerance", eq_tol, EQUILIBRIUM_TOL);
    if (tr.has_energy) echo_override("energy_tolerance", en_tol, ENERGY_TOL);

    bool finite_ok = true;
    long long nonfinite = 0;
    for (double T : temperature) if (!std::isfinite(T)) ++nonfinite;
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    Check lr = make_check(
        "linear_residual",
        "Solved temperatures satisfy the thermal linear system to solver tolerance",
        "relative_residual = ||K T - f||_2 / ||f||_2 on the conductivity matrix and heat load vector "
        "after boundary conditions. A value near 1e-10 means nodal heat balance is satisfied closely.",
        "relative_residual", residual_relative, res_tol, "<=", "1",
        "Nodal temperatures do not satisfy heat balance; temperatures and heat fluxes are unreliable",
        "Use the eigen direct solver, tighten cg_tol or switch preconditioner, then rerun");
    if (!residual_available || !std::isfinite(residual_relative)) lr.status = "fail";
    b.checks.push_back(lr);

    Check eq = make_check(
        "equilibrium",
        "Free nodes are in thermal equilibrium with applied heat loads",
        "relative_equilibrium_residual = ||(K T - f)_free||_2 / ||f_free||_2 on unconstrained temperature "
        "degrees of freedom; measures heat balance at nodes without prescribed temperature.",
        "relative_equilibrium_residual", equilibrium_relative, eq_tol, "<=", "1",
        "Heat flow does not balance at free nodes; the temperature field is not in equilibrium",
        "Check boundary conditions and solver convergence, refine the mesh if needed, then rerun");
    if (!residual_available || !std::isfinite(equilibrium_relative)) eq.status = "fail";
    b.checks.push_back(eq);

    Check en = make_check(
        "energy_balance",
        "Thermal energy balance holds for the linear conduction solution",
        "relative_energy_error = |0.5 T^T K T - 0.5 T^T f| / max(|0.5 T^T K T|, |0.5 T^T f|). "
        "For a converged steady conduction solution the quadratic heat terms agree.",
        "relative_energy_error", energy_relative, en_tol, "<=", "1",
        "The temperature solution violates the quadratic energy identity; results cannot be trusted",
        "Check boundary conditions and solver convergence, then rerun with a direct solver if needed");
    if (!residual_available || !std::isfinite(energy_relative)) en.status = "fail";
    b.checks.push_back(en);

    Check conv = make_check(
        "solver_convergence",
        "Thermal solver reported convergence within its iteration limit",
        "cg_iterations is the iteration count (0 for direct solves); an iterative solve must set its "
        "converged flag and stay within cg_max_iter.",
        "linear_solver_iterations", static_cast<double>(cg_iterations),
        static_cast<double>(cg_max_iter), "<=", "iterations",
        "An unconverged thermal solve can return plausible but inaccurate temperatures",
        "Increase cg_max_iter, use the eigen direct solver, or adjust the mesh; then rerun");
    if (cg_used && !cg_converged) conv.status = "fail";
    b.checks.push_back(conv);

    const MeshValidity mv = mesh_validity(m);
    if (mv.invalid_elements == 0 && mv.min_jacobian_ratio < 0.05) {
        b.caveats.push_back({"mesh_quality_low",
            "minimum Jacobian ratio " + std::to_string(mv.min_jacobian_ratio) +
                " is below 0.05; distorted elements can bias heat flux",
            "Refine or repair elements near distorted regions and rerun"});
    }
    if (cg_used && cg_iterations > cg_max_iter / 2) {
        b.caveats.push_back({"slow_iterative_convergence",
            "iterative thermal solve used " + std::to_string(cg_iterations) + " of " +
                std::to_string(cg_max_iter) + " allowed iterations",
            "Use the eigen direct solver or increase cg_max_iter; confirm residual before relying on results"});
    }
    b.not_checked = {
        "transient heating or cooling unless a transient driver is used",
        "surface radiation unless explicitly supplied; phase change and temperature-dependent conductivity",
        "thermal expansion stresses, structural adequacy or creep",
        "mesh convergence of peak temperature and flux unless a separate study is run"
    };
    b.prohibited_conclusions = {
        "Do not claim structural integrity or thermal stress safety from temperatures alone.",
        "Do not treat a steady conduction result as valid for transient or radiation-dominated operation.",
        "Do not present results as verified when the verdict is failed."
    };
    b.finalize();
    return b;
}

inline Bundle verify_thermoelastic(const job::Job& j, const Mesh& m,
                                   const std::vector<double>& temperature,
                                   double thermal_residual, bool thermal_ok,
                                   const fea::SolveResult& res,
                                   LinearSolverType solver_used,
                                   const ThresholdRequest& tr) {
    Bundle b = verify_static(j, m, res, solver_used, tr);
    b.analysis = "thermoelastic";
    b.vv_pack = "vv-thermoelastic-v1";
    b.checks.erase(
        std::remove_if(b.checks.begin(), b.checks.end(),
                       [](const Check& c) { return c.id == "reaction_balance"; }),
        b.checks.end());
    b.caveats.erase(
        std::remove_if(b.caveats.begin(), b.caveats.end(),
                       [](const Caveat& c) { return c.id == "no_load"; }),
        b.caveats.end());
    bool t_fin = true;
    for (double t : temperature) {
        if (!std::isfinite(t)) { t_fin = false; break; }
    }
    if (!t_fin || !thermal_ok || !std::isfinite(thermal_residual) || thermal_residual > RESIDUAL_TOL_CG) {
        for (auto& c : b.checks) {
            if (c.id == "finite_values" && !t_fin) c.status = "fail";
            if (c.id == "linear_residual" && (!thermal_ok || thermal_residual > RESIDUAL_TOL_CG)) {
                c.status = "fail";
                c.value = thermal_residual;
            }
        }
    }
    b.finalize();
    return b;
}

inline Bundle verify_buckling(const job::Job& j, const Mesh& m,
                              const std::vector<double>& load_factors,
                              const std::vector<std::vector<double>>& mode_shapes,
                              int requested_modes, int iterations,
                              bool converged, double max_buckling_res,
                              double static_residual, const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "buckling";
    b.vv_pack = "vv-buckling-v1";
    const double eigen_tol = requested_or_default(tr.has_residual, tr.residual, EIGEN_RESIDUAL_TOL,
                                                   "job.verification.residual_tolerance");
    bool finite_ok = std::isfinite(static_residual);
    long long nonfinite = finite_ok ? 0 : 1;
    for (double lf : load_factors) if (!std::isfinite(lf)) ++nonfinite;
    for (const auto& ms : mode_shapes)
        for (double v : ms) if (!std::isfinite(v)) ++nonfinite;
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    Check lr = make_check(
        "linear_residual",
        "Reference static pre-stress solve satisfies linear equilibrium",
        "relative_residual = ||K u_ref - f||_2 / ||f||_2 for the reference load state",
        "static_relative_residual", static_residual, RESIDUAL_TOL_DIRECT, "<=", "1",
        "Reference pre-stress state is inaccurate; buckling factors are unreliable",
        "Check constraints, loads, and mesh quality, then rerun");
    if (!std::isfinite(static_residual) || static_residual > RESIDUAL_TOL_DIRECT) lr.status = "fail";
    b.checks.push_back(lr);

    const int found = static_cast<int>(load_factors.size());
    Check mc = make_check(
        "mode_count",
        "At least one positive critical buckling load factor was found",
        "load_factors_found counts positive buckling eigenvalues",
        "modes_found", static_cast<double>(found), 1.0, ">=", "modes",
        "No positive critical buckling mode was extracted",
        "Verify compressive loading direction and constraints, then rerun");
    if (found < 1 || found > requested_modes) mc.status = "fail";
    b.checks.push_back(mc);

    Check sc = make_check(
        "subspace_convergence",
        "Buckling subspace iteration converged within its iteration limit",
        "subspace_converged is true when critical load factors stabilize within max_iter",
        "subspace_iterations", static_cast<double>(iterations), 120.0, "<=", "iterations",
        "Buckling eigensolver did not converge",
        "Refine mesh or reduce buckling_modes, then rerun");
    if (!converged) sc.status = "fail";
    b.checks.push_back(sc);

    Check er = make_check(
        "eigen_residual",
        "Buckling modes satisfy K phi = lambda (-K_sigma) phi",
        "max_buckling_residual = max ||K phi - lambda N phi||_2 / max(||K phi||_2, |lambda| ||N phi||_2)",
        "max_eigen_residual", max_buckling_res, eigen_tol, "<=", "1",
        "Buckling mode shapes do not satisfy the generalized eigenproblem",
        "Increase iterations or refine the mesh, then rerun");
    if (!std::isfinite(max_buckling_res) || max_buckling_res > eigen_tol) er.status = "fail";
    b.checks.push_back(er);

    b.not_checked = {
        "geometric imperfections, post-buckling collapse, or material plasticity",
        "mesh convergence of critical load factors unless a separate study is run"
    };
    b.prohibited_conclusions = {
        "Do not equate linear bifurcation load factor with real knockdown-corrected collapse load.",
        "Do not present results as verified when the verdict is failed."
    };
    b.finalize();
    return b;
}

inline Bundle verify_plasticity(const job::Job& j, const Mesh& m,
                                const std::vector<double>& displacement,
                                const std::vector<double>& elem_vm,
                                const std::vector<double>& elem_ep,
                                int total_nr_iters, bool converged,
                                double nr_residual, double nr_tol,
                                const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "plasticity";
    b.vv_pack = "vv-plasticity-v1";
    const double r_tol = requested_or_default(tr.has_residual, tr.residual, std::max(nr_tol * 10.0, 1e-5),
                                              "job.verification.residual_tolerance");
    bool finite_ok = std::isfinite(nr_residual);
    long long nonfinite = finite_ok ? 0 : 1;
    for (double v : displacement) if (!std::isfinite(v)) ++nonfinite;
    for (double v : elem_vm) if (!std::isfinite(v)) ++nonfinite;
    for (double v : elem_ep) if (!std::isfinite(v)) ++nonfinite;
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    Check sc = make_check(
        "solver_convergence",
        "Incremental Newton-Raphson plasticity solver converged",
        "converged is true when every load step satisfies the Newton-Raphson equilibrium tolerance",
        "total_nr_iterations", static_cast<double>(total_nr_iters),
        static_cast<double>(j.load_steps * j.max_nr_iter), "<=", "iterations",
        "Newton-Raphson failed to converge within max_nr_iter",
        "Increase load_steps, max_nr_iter, or hardening_h, then rerun");
    if (!converged) sc.status = "fail";
    b.checks.push_back(sc);

    Check lr = make_check(
        "linear_residual",
        "Final Newton-Raphson internal force residual is within tolerance",
        "nr_residual = ||f_ext - f_int||_2 / ||f_ext||_2 at the final load step",
        "nr_relative_residual", nr_residual, r_tol, "<=", "1",
        "Internal stresses do not equilibrate external loads at the final step",
        "Increase load_steps or max_nr_iter and rerun");
    if (!std::isfinite(nr_residual) || nr_residual > r_tol) lr.status = "fail";
    b.checks.push_back(lr);

    long long bad_stress = 0;
    for (size_t i = 0; i < elem_vm.size(); ++i) {
        if (!std::isfinite(elem_vm[i]) || elem_vm[i] < -1e-6 ||
            (i < elem_ep.size() && (!std::isfinite(elem_ep[i]) || elem_ep[i] < -1e-12))) {
            ++bad_stress;
        }
    }
    b.checks.push_back(make_check(
        "stress_sanity",
        "Recovered Von Mises stresses and plastic strains are non-negative and finite",
        "invalid_stress_elements counts elements with negative or non-finite stress or plastic strain",
        "invalid_stress_elements", static_cast<double>(bad_stress), 0.0, "==", "elements",
        "Invalid stress or plastic strain state detected",
        "Check material sigma_y, hardening_h, and mesh quality"));

    b.not_checked = {
        "large-strain geometric nonlinearity, kinematic hardening, or cyclic ratcheting",
        "mesh convergence of peak plastic strain unless a separate study is run"
    };
    b.prohibited_conclusions = {
        "Do not claim ductile rupture or fatigue life from small-strain J2 equivalent plastic strain alone.",
        "Do not present results as verified when the verdict is failed."
    };
    b.finalize();
    return b;
}

inline Bundle verify_nonlinear(const job::Job& j, const Mesh& m,
                               const std::vector<double>& displacement,
                               const std::vector<postprocess::ElementStress>& stresses,
                               int iterations, bool converged,
                               double final_residual_norm) {
    Bundle b;
    b.analysis = "nonlinear";
    b.vv_pack = "vv-nonlinear-v1";
    bool finite_ok = std::isfinite(final_residual_norm);
    long long nonfinite = finite_ok ? 0 : 1;
    for (double v : displacement) if (!std::isfinite(v)) ++nonfinite;
    for (const auto& s : stresses) {
        if (!std::isfinite(s.von_mises)) ++nonfinite;
    }
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    Check sc = make_check(
        "solver_convergence",
        "Total Lagrangian Newton-Raphson solver converged",
        "converged is true when all load steps satisfy equilibrium tolerance",
        "newton_iterations", static_cast<double>(iterations),
        static_cast<double>(j.load_steps * j.max_nr_iter), "<=", "iterations",
        "Newton-Raphson failed to converge within max_nr_iter",
        "Increase load_steps or max_nr_iter, then rerun");
    if (!converged) sc.status = "fail";
    b.checks.push_back(sc);

    double max_vm = 0.0;
    for (const auto& s : stresses) max_vm = std::max(max_vm, s.von_mises);
    const double E = std::max(m.mat.E, 1.0);
    Check st = make_check(
        "stress_sanity",
        "Nonlinear von Mises stress is finite and bounded by 10*E",
        "Extreme stress above 10*E indicates mesh distortion or bad load",
        "max_von_mises_pa", max_vm, 10.0 * E, "<=", "Pa",
        "Maximum von Mises stress exceeds 10*E",
        "Check load magnitude, units, and constraints");
    if (!std::isfinite(max_vm) || max_vm > 10.0 * E) st.status = "fail";
    b.checks.push_back(st);
    return b;
}

inline Bundle verify_contact(const job::Job& j, const Mesh& m,
                             const std::vector<double>& displacement,
                             int iterations, bool converged,
                             double linear_res, double max_penetration,
                             double penetration_tol, const ThresholdRequest& tr) {
    Bundle b;
    b.analysis = "contact";
    b.vv_pack = "vv-contact-v1";
    const double r_tol = requested_or_default(tr.has_residual, tr.residual, RESIDUAL_TOL_DIRECT,
                                              "job.verification.residual_tolerance");
    bool finite_ok = std::isfinite(linear_res) && std::isfinite(max_penetration);
    long long nonfinite = finite_ok ? 0 : 1;
    for (double v : displacement) if (!std::isfinite(v)) ++nonfinite;
    if (nonfinite > 0) finite_ok = false;
    add_common_checks(b, j, m, finite_ok, nonfinite);

    Check sc = make_check(
        "solver_convergence",
        "Active-set contact iteration converged",
        "converged is true when the active contact set stabilizes and displacement update vanishes",
        "contact_iterations", static_cast<double>(iterations),
        static_cast<double>(j.contact_max_iter), "<=", "iterations",
        "Active-set contact loop did not stabilize",
        "Increase contact_max_iter or adjust contact_penalty, then rerun");
    if (!converged) sc.status = "fail";
    b.checks.push_back(sc);

    Check lr = make_check(
        "linear_residual",
        "Final contact-augmented linear system satisfies equilibrium",
        "relative_residual = ||K_c u - f_c||_2 / ||f_c||_2",
        "relative_residual", linear_res, r_tol, "<=", "1",
        "Contact linear system residual exceeds tolerance",
        "Check constraints, contact_penalty conditioning, and mesh quality");
    if (!std::isfinite(linear_res) || linear_res > r_tol) lr.status = "fail";
    b.checks.push_back(lr);

    Check pb = make_check(
        "penetration_bound",
        "Residual slave penetration into master surface is within tolerance",
        "max_penetration_m is the largest residual overlap across slave nodes after active-set convergence",
        "max_penetration_m", max_penetration, penetration_tol, "<=", "m",
        "Slave nodes penetrate the master surface beyond tolerance",
        "Increase contact_penalty (for example 10x) and rerun");
    if (!std::isfinite(max_penetration) || max_penetration > penetration_tol) pb.status = "fail";
    b.checks.push_back(pb);

    b.not_checked = {
        "tangential Coulomb friction, large-sliding contact, or 3D surface-to-surface contact",
        "mesh convergence of contact pressure unless a separate study is run"
    };
    b.prohibited_conclusions = {
        "Do not infer frictional stick-slip behavior from frictionless normal contact.",
        "Do not present results as verified when the verdict is failed."
    };
    b.finalize();
    return b;
}

}  // namespace verify
