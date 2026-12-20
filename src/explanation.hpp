#pragma once
#include "job.hpp"
#include "verification.hpp"
#include "acceptance.hpp"
#include "registry.hpp"
#include "json.hpp"
#include "hash.hpp"
#include "png.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// ==========================================================================
// EXPLANATION CONTRACT + MARKDOWN / SELF-CONTAINED HTML REPORT
// ==========================================================================

namespace explain {

namespace fs = std::filesystem;

inline std::string sha_prefixed(const std::string& hex) {
    return hex.empty() ? "" : ("sha256:" + hex);
}

inline std::string val_text(double v) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.6g", v);
    return b;
}

inline std::string fmt_e(double v) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.6E", v);
    return b;
}

inline std::string html_escape(const std::string& s) {
    std::string o;
    for (char c : s) {
        switch (c) {
            case '&': o += "&amp;"; break;
            case '<': o += "&lt;"; break;
            case '>': o += "&gt;"; break;
            case '"': o += "&quot;"; break;
            default: o.push_back(c);
        }
    }
    return o;
}

inline std::string md_cell(const std::string& s) {
    std::string o;
    for (char c : s) {
        if (c == '|') o += "\\|";
        else if (c == '\n') o.push_back(' ');
        else o.push_back(c);
    }
    return o;
}

inline const json::Value* findp(const json::Value& v, const char* key) {
    return v.is_object() ? v.find(key) : nullptr;
}

inline std::string get_str(const json::Value& v, const char* key, const std::string& def = "") {
    const json::Value* p = findp(v, key);
    return (p && p->is_string()) ? p->as_string() : def;
}

inline const std::vector<json::Value>& get_arr(const json::Value& v, const char* key) {
    static const std::vector<json::Value> empty;
    const json::Value* p = findp(v, key);
    return (p && p->is_array()) ? p->items() : empty;
}

inline std::string get_num_str(const json::Value& v, const char* key) {
    const json::Value* p = findp(v, key);
    if (!p || !p->is_number()) return "NA";
    return fmt_e(p->as_double());
}

inline json::Value build_reproducibility(const job::Job& j, const Mesh& m,
                                         const std::string& executable_path,
                                         const std::string& command_line,
                                         const verify::Bundle& bundle,
                                         const std::string& field_hash,
                                         const runtime::Budget& budget) {
    json::Value o = json::Value::object();
    std::string jh, mh;
    bool jok = hashutil::sha256_file(j.path.string(), jh);
    bool mok = hashutil::sha256_file(j.mesh_path.string(), mh);
    o.set("job_file", json::Value::string(j.path.string()));
    o.set("job_sha256", json::Value::string(sha_prefixed(jok ? jh : "unreadable")));
    o.set("mesh_file", json::Value::string(j.mesh_path.string()));
    o.set("mesh_sha256", json::Value::string(sha_prefixed(mok ? mh : "unreadable")));
    const std::string job_rel = j.path.lexically_relative(j.output_dir).generic_string();
    const std::string mesh_rel = j.mesh_path.lexically_relative(j.output_dir).generic_string();
    if (!job_rel.empty()) o.set("job_file_relative", json::Value::string(job_rel));
    if (!mesh_rel.empty()) o.set("mesh_file_relative", json::Value::string(mesh_rel));
    o.set("fields_hash", json::Value::string(field_hash));
    json::Value mat = json::Value::object();
    mat.set("E", json::Value::number(j.material.E));
    mat.set("nu", json::Value::number(j.material.nu));
    mat.set("rho", json::Value::number(j.material.rho));
    mat.set("thickness", json::Value::number(j.material.t));
    mat.set("alpha", json::Value::number(j.material.alpha));
    mat.set("k", json::Value::number(j.material.k));
    mat.set("cp", json::Value::number(j.material.cp));
    mat.set("sha256", json::Value::string(hashutil::sha256_string(mat.dump(false))));
    o.set("material", std::move(mat));
    o.set("unit_system", json::Value::string(j.units_declared));
    o.set("unit_conversion_to_si", [&] {
        json::Value u = json::Value::object();
        u.set("length", json::Value::number(j.unit_length_scale));
        u.set("force", json::Value::number(j.unit_force_scale));
        u.set("stress", json::Value::number(j.unit_stress_scale));
        u.set("density", json::Value::number(j.unit_density_scale));
        return u;
    }());
    if (j.non_si_units()) {
        json::Value om = json::Value::object();
        om.set("E", json::Value::number(j.original_material.E));
        om.set("nu", json::Value::number(j.original_material.nu));
        om.set("rho", json::Value::number(j.original_material.rho));
        om.set("thickness", json::Value::number(j.original_material.t));
        o.set("original_material", std::move(om));
    }
    o.set("material_library_version", json::Value::string("none (inline job material)"));
    o.set("vv_pack", json::Value::string(bundle.vv_pack));
    o.set("cli_version", json::Value::string(registry::CLI_VERSION));
    o.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
    o.set("build_id", json::Value::string("crucible " + std::string(registry::CLI_VERSION) +
                                          " / C++20 / " + executable_path));
    o.set("command", json::Value::string(command_line));
    o.set("platform", json::Value::string(
#ifdef __APPLE__
        "macOS (darwin)"
#elif defined(__linux__)
        "Linux"
#else
        "unknown"
#endif
    ));
    o.set("hardware_threads", json::Value::number(runtime::hardware_threads()));
    o.set("resources", [&] {
        json::Value r = json::Value::object();
        r.set("profile", json::Value::string(runtime::profile_name(budget.profile)));
        r.set("threads", json::Value::number(budget.threads));
        r.set("memory_budget_mb", json::Value::number(budget.memory_mb));
        r.set("timeout_s", json::Value::number(budget.wall_timeout_s));
        return r;
    }());
    o.set("seeds", json::Value::string("not applicable (deterministic direct/iterative linear solves)"));
    o.set("determinism_note", json::Value::string(
        "Engineering values and fields_hash are deterministic for the same job, mesh, build and platform; "
        "timings, PIDs and timestamps are excluded. Fields hash is SHA-256 over IEEE-754 little-endian doubles."));
    o.set("mesh_loader_warnings", [&] {
        json::Value a = json::Value::array();
        for (const auto& w : m.loader_warnings) a.push(json::Value::string(w));
        return a;
    }());
    return o;
}

inline json::Value build_explanation(const job::Job& j, const Mesh& m,
                                     const std::string& run_name,
                                     const json::Value& results,
                                     const verify::Bundle& bundle,
                                     const json::Value& plots_json,
                                     const json::Value& reproducibility,
                                     const std::string& output_dir,
                                     const json::Value& solver_json) {
    json::Value ex = json::Value::object();

    // 1. Intent
    json::Value intent = json::Value::object();
    std::string scope;
    if (j.analysis == "static") {
        scope = "linear static elastic structural response: displacements and stresses under the supplied constraints and loads";
    } else if (j.analysis == "modal") {
        scope = "free vibration modal response: natural frequencies and mode shapes for the constrained model";
    } else {
        scope = "steady-state heat conduction: temperature field and heat flux for the supplied thermal boundary conditions";
    }
    intent.set("question", json::Value::string(
        "What is the " + scope + " of model '" + j.name + "'? " +
        (j.has_acceptance
             ? "Evaluate the result against the supplied acceptance criteria."
             : "No acceptance criteria were supplied, so this run is descriptive.")));
    intent.set("analysis", json::Value::string(j.analysis));
    intent.set("model", json::Value::string(j.mesh_path.string()));
    intent.set("descriptive", json::Value::boolean(!j.has_acceptance));
    intent.set("scope", json::Value::string(scope));
    ex.set("intent", std::move(intent));

    // 2. Inputs (original and SI units; schema v1 requires SI)
    json::Value inputs = json::Value::object();
    inputs.set("mesh_file", json::Value::string(j.mesh_path.string()));
    json::Value mesh_s = json::Value::object();
    mesh_s.set("nodes", json::Value::number(m.num_nodes()));
    mesh_s.set("elements", json::Value::number(static_cast<double>(
                   m.num_quads() + m.num_quad8s() + m.num_tris() + m.num_bars() +
                   m.num_hexes() + m.num_tets() + m.num_tet10s())));
    mesh_s.set("dimension", json::Value::number(m.effective_dim()));
    mesh_s.set("dofs", json::Value::number(m.num_dofs()));
    mesh_s.set("element_summary", json::Value::string(job::element_summary(m)));
    inputs.set("mesh", std::move(mesh_s));
    auto mat_json = [&](const Material& mat) {
        json::Value x = json::Value::object();
        x.set("E_Pa", json::Value::number(mat.E));
        x.set("nu", json::Value::number(mat.nu));
        x.set("rho_kg_m3", json::Value::number(mat.rho));
        x.set("thickness_m", json::Value::number(mat.t));
        x.set("alpha_1_K", json::Value::number(mat.alpha));
        x.set("k_W_mK", json::Value::number(mat.k));
        x.set("cp_J_kgK", json::Value::number(mat.cp));
        return x;
    };
    auto mat_raw_json = [&](const Material& mat) {
        json::Value x = json::Value::object();
        x.set("E", json::Value::number(mat.E));
        x.set("nu", json::Value::number(mat.nu));
        x.set("rho", json::Value::number(mat.rho));
        x.set("thickness", json::Value::number(mat.t));
        x.set("alpha", json::Value::number(mat.alpha));
        x.set("k", json::Value::number(mat.k));
        x.set("cp", json::Value::number(mat.cp));
        return x;
    };
    json::Value mat_in = json::Value::object();
    mat_in.set("source", json::Value::string("inline in job file '" + j.path.string() + "'"));
    mat_in.set("original_units", json::Value::string(j.units_declared));
    mat_in.set("si_values", mat_json(j.material));
    mat_in.set("original_values", mat_raw_json(j.non_si_units() ? j.original_material : j.material));
    mat_in.set("conversion", json::Value::string(
        j.non_si_units()
            ? "converted from mm-t-s to SI: length x1e-3, stress x1e6, density x1e12, force N unchanged"
            : "none; SI inputs"));
    inputs.set("material", std::move(mat_in));
    if (!j.volume_materials.empty()) {
        json::Value vm = json::Value::object();
        json::Value vmo = json::Value::object();
        for (size_t k = 0; k < j.volume_materials.size(); ++k) {
            const auto& kv = j.volume_materials[k];
            vm.set(kv.first, mat_json(kv.second));
            if (j.non_si_units() && k < j.original_volume_materials.size()) {
                vmo.set(kv.first, mat_raw_json(j.original_volume_materials[k].second));
            }
        }
        inputs.set("volume_materials_si", std::move(vm));
        if (j.non_si_units()) inputs.set("volume_materials_original", std::move(vmo));
    }
    json::Value bcs = json::Value::array();
    for (size_t i = 0; i < j.bcs.size(); ++i) {
        const auto& bc = j.bcs[i];
        json::Value b = json::Value::object();
        b.set("index", json::Value::number(static_cast<double>(i)));
        b.set("type", json::Value::string(bc.type));
        if (!bc.set_name.empty()) b.set("set", json::Value::string(bc.set_name));
        if (bc.all) b.set("all", json::Value::boolean(true));
        if (!bc.nodes.empty()) {
            json::Value na = json::Value::array();
            for (int n : bc.nodes) na.push(json::Value::number(n));
            b.set("nodes", std::move(na));
        }
        if (!bc.components.empty()) {
            json::Value ca = json::Value::array();
            for (double c : bc.components) ca.push(json::Value::number(c));
            b.set("components", std::move(ca));
        }
        if (bc.has_value) b.set("value", json::Value::number(bc.value));
        if (bc.value_converted) b.set("original_value", json::Value::number(bc.original_value));
        if (bc.components_converted) {
            json::Value oca = json::Value::array();
            for (double c : bc.original_components) oca.push(json::Value::number(c));
            b.set("original_components", std::move(oca));
        }
        if (bc.h > 0.0) b.set("h", json::Value::number(bc.h));
        if (bc.T_inf != 0.0) b.set("T_inf", json::Value::number(bc.T_inf));
        bcs.push(std::move(b));
    }
    inputs.set("boundary_conditions", std::move(bcs));
    inputs.set("boundary_evidence", bundle.boundary_evidence);
    inputs.set("input_source", json::Value::string("job file '" + j.path.string() + "'"));
    ex.set("inputs", std::move(inputs));

    // Units
    json::Value units = json::Value::object();
    const bool converted = j.non_si_units();
    units.set("declared", json::Value::string(j.units_declared));
    units.set("canonical", json::Value::string(j.unit_system));
    units.set("conversion_applied", json::Value::boolean(converted));
    units.set("length", json::Value::string(converted ? "mm" : "m"));
    units.set("force", json::Value::string("N"));
    units.set("stress", json::Value::string(converted ? "MPa" : "Pa"));
    units.set("density", json::Value::string(converted ? "t/mm3" : "kg/m3"));
    units.set("temperature", json::Value::string("K"));
    json::Value factors = json::Value::object();
    factors.set("length_to_m", json::Value::number(j.unit_length_scale));
    factors.set("force_to_N", json::Value::number(j.unit_force_scale));
    factors.set("stress_to_Pa", json::Value::number(j.unit_stress_scale));
    factors.set("density_to_kg_m3", json::Value::number(j.unit_density_scale));
    units.set("factors_to_si", std::move(factors));
    units.set("note", json::Value::string(
        converted
            ? "Inputs were declared in mm-t-s (mm, tonne, s, N, MPa, t/mm3) and converted to SI "
              "for solving; original and converted values are recorded in inputs, provenance and "
              "boundary conditions. Output keys encode SI units (_m, _pa, _k, _hz)."
            : "Inputs are SI; original and SI values are identical. Output keys encode SI units "
              "(_m, _pa, _k, _hz)."));
    ex.set("units", std::move(units));

    // Assumptions
    json::Value assumptions = json::Value::array();
    auto add_a = [&](const std::string& s) { assumptions.push(json::Value::string(s)); };
    if (j.analysis == "static") {
        add_a("Linear elastic, isotropic material response with small strains and small rotations.");
        add_a("Material properties are constant with temperature and time; no initial or residual stress is included.");
        if (m.effective_dim() == 2) {
            add_a(j.plane == PlaneType::STRESS
                      ? "2D model uses plane stress formulation with the declared out-of-plane thickness."
                      : "2D model uses plane strain formulation with the declared out-of-plane thickness.");
        } else {
            add_a("3D continuum model uses the element formulations present in the mesh.");
        }
        add_a("Boundary conditions and loads are idealised as stated in the job; rigid body motions are removed by the constraints.");
        add_a("Steady static loading; inertia, damping, contact and nonlinear effects are neglected.");
    } else if (j.analysis == "modal") {
        add_a("Linear elastic, isotropic material with constant properties and a consistent mass matrix.");
        add_a("Free undamped vibration about the constrained equilibrium; no pre-stress, damping or excitation is included.");
        add_a("Eigenvectors are normalised; mode shape amplitudes are not physical displacements.");
        if (m.effective_dim() == 2) add_a("2D model uses the declared plane stress or plane strain formulation.");
    } else {
        add_a("Steady-state heat conduction governed by Fourier's law with isotropic, constant thermal conductivity.");
        add_a("No transient heat storage, phase change or temperature-dependent properties are included.");
        if (j.analysis == "thermal") {
            add_a("Heat generation, if any, is uniform per element as declared; surface conditions follow the job.");
        }
    }
    ex.set("assumptions", std::move(assumptions));

    // Method and execution
    json::Value method = json::Value::object();
    json::Value steps = json::Value::array();
    auto add_step = [&](const std::string& s) { steps.push(json::Value::string(s)); };
    add_step("Read job JSON, resolve paths relative to the job file and validate schema, capabilities and mesh references.");
    add_step("Load mesh '" + j.mesh_path.string() + "' with " + std::to_string(m.num_nodes()) +
             " nodes and " + std::to_string(static_cast<long long>(
                 m.num_quads() + m.num_quad8s() + m.num_tris() + m.num_bars() +
                 m.num_hexes() + m.num_tets() + m.num_tet10s())) + " supported elements (" +
             job::element_summary(m) + ").");
    add_step("Assign material properties, resolve every boundary condition selector to nodes or faces, and record the resolved counts.");
    add_step("Assemble the global system in COO format with deterministic per-thread entry buffers, convert to CSR, and apply boundary conditions.");
    add_step("Solve the linear system with the selected backend and preconditioner under the configured thread, memory and time budget.");
    if (j.analysis == "static") add_step("Recover element stresses and principal stresses from the displacement solution.");
    if (j.analysis == "modal") add_step("Solve the generalized eigenproblem by direct or iterative shift-invert subspace iteration and normalise mode shapes.");
    if (j.analysis == "thermal") add_step("Recover heat flux from nodal temperatures and material conductivity.");
    add_step("Run the mandatory solver-owned verification checks, compute deterministic field hash, render standard plots and explain the result.");
    method.set("steps", std::move(steps));
    method.set("solver", solver_json);
    method.set("implementation", json::Value::string("CrucibleFEA C++20 header-only solver kernel"));
    method.set("verification_policy", json::Value::string(
        "Mandatory checks are solver-owned and fail closed; a failed check yields status error and exit code 8 with no verified verdict."));
    ex.set("method", std::move(method));

    // Results
    json::Value res = json::Value::object();
    std::string summary = "Results for " + j.name + " (" + j.analysis + "): ";
    bool first = true;
    if (results.is_object()) {
        for (const auto& kv : results.obj_val) {
            if (kv.second.is_number()) {
                if (!first) summary += "; ";
                first = false;
                summary += kv.first + " = " + fmt_e(kv.second.as_double());
            }
        }
    }
    if (summary.size() > 4 && summary.substr(summary.size() - 2) == ": ") summary += "no scalar result values";
    res.set("summary", json::Value::string(summary));
    res.set("values", results);
    if (const json::Value* ext = findp(results, "extremes")) res.set("extremes", *ext);
    ex.set("results", std::move(res));

    // Verification
    json::Value ver = bundle.to_json();
    json::Value vsum = json::Value::object();
    vsum.set("verdict", json::Value::string(bundle.verdict));
    vsum.set("vv_pack", json::Value::string(bundle.vv_pack));
    vsum.set("maturity", json::Value::string(bundle.maturity));
    vsum.set("checks", ver.at("checks"));
    vsum.set("caveats", ver.at("caveats"));
    vsum.set("boundary_evidence", ver.at("boundary_evidence"));
    vsum.set("evidence_file", json::Value::string("verification.json"));
    vsum.set("residual_definition", json::Value::string(
        "relative_residual = ||K u - f||_2 / ||f||_2 on the matrix and RHS actually solved after boundary conditions; "
        "equilibrium uses only unconstrained DOFs; energy error compares 0.5 u^T K u with 0.5 u^T f. "
        "Values near 1e-10 mean equations are satisfied to about ten significant figures."));
    ex.set("verification", std::move(vsum));

    // Not checked / prohibited conclusions
    json::Value not_checked = json::Value::array();
    for (const auto& s : bundle.not_checked) not_checked.push(json::Value::string(s));
    ex.set("not_checked", std::move(not_checked));
    json::Value prohibited = json::Value::array();
    for (const auto& s : bundle.prohibited_conclusions) prohibited.push(json::Value::string(s));
    ex.set("prohibited_conclusions", std::move(prohibited));

    // Acceptance
    ex.set("acceptance", acceptance::evaluate(j, results, bundle.verdict));

    // Caveats
    json::Value cav = json::Value::array();
    for (const auto& c : bundle.caveats) {
        json::Value x = json::Value::object();
        x.set("id", json::Value::string(c.id));
        x.set("cause", json::Value::string(c.cause));
        x.set("remedy", json::Value::string(c.remedy));
        cav.push(std::move(x));
    }
    ex.set("caveats", std::move(cav));

    // Sensitivity untested
    json::Value sens = json::Value::array();
    for (const auto& s : bundle.not_checked) sens.push(json::Value::string(s));
    ex.set("sensitivity_untested", std::move(sens));

    // Next steps
    json::Value next = json::Value::array();
    auto add_next = [&](const std::string& action, const std::string& reason,
                        const std::string& cmd, const std::string& expected) {
        json::Value n = json::Value::object();
        n.set("action", json::Value::string(action));
        n.set("reason", json::Value::string(reason));
        n.set("command", json::Value::string(cmd));
        n.set("expected_outcome", json::Value::string(expected));
        next.push(std::move(n));
    };
    if (bundle.verdict == "failed") {
        std::string failed_ids;
        for (const auto& c : bundle.checks) {
            if (c.status != "pass") {
                if (!failed_ids.empty()) failed_ids += ", ";
                failed_ids += c.id;
            }
        }
        add_next("Fix the failing mandatory checks and rerun",
                 "Mandatory check(s) failed: " + failed_ids + "; no verified claim is permitted",
                 "inspect result.json verification.checks, apply the listed remedy, then run: crucible run " +
                     j.path.string(),
                 "a new run directory with verdict verified or usable_with_caveats");
    }
    for (const auto& c : bundle.caveats) {
        add_next("Address caveat " + c.id, c.cause,
                 c.remedy + "; then rerun: crucible run " + j.path.string() + " --out <new_output_dir>",
                 "caveat removed or verdict remains usable_with_caveats with a documented reason");
    }
    add_next("Review the report and verification evidence before communicating results",
             "The verdict, mandatory check table and captioned plots are the evidence a reviewer needs",
             "crucible report " + output_dir + " (supported)",
             "report.md and report.html regenerated from result.json alone with the same verdict");
    add_next("Archive the run directory and reproduction manifest",
             "Job and mesh hashes, resources, platform and fields_hash allow audit and deterministic rerun",
             "crucible result " + output_dir + " --summary (supported)",
             "the same engineering values and fields_hash on a reproducible rerun");
    add_next("State explicit acceptance limits before using the result for a design decision",
             "This run has no acceptance criteria and never implies adequacy; criteria and the check command are planned P1 capabilities",
             "record limits in the project review (planned P1: job acceptance_criteria with crucible check)",
             "a pass, fail or unknown acceptance outcome with measured margin once P1 ships");
    if (j.analysis == "static" || j.analysis == "thermal") {
        add_next("Assess mesh sensitivity if peak values govern the design",
                 "Discretization error is not quantified in a single-mesh run; convergence study is a planned P1 capability",
                 "refine the mesh, update mesh path in a copy of the job, and run: crucible run <new_job> --out <new_output_dir>",
                 "quantified peak value change between meshes and a convergence verdict");
    }
    ex.set("next_steps", std::move(next));

    // Plots manifest summary
    json::Value pl = json::Value::object();
    pl.set("generated", findp(plots_json, "generated") ? plots_json.at("generated") : json::Value::array());
    pl.set("recommended", findp(plots_json, "recommended") ? plots_json.at("recommended") : json::Value::array());
    pl.set("standard_set", json::Value::string(
        j.analysis == "static" ? "mesh view, deformed shape, stress contours, principal stress vectors, boundary and load symbols"
        : (j.analysis == "modal" ? "mesh view, mode shapes with frequencies, boundary conditions"
                                 : "mesh view, temperature contour, heat flux vectors, thermal boundary conditions")));
    ex.set("plots", std::move(pl));

    // Reproduction
    json::Value rep = json::Value::object();
    rep.set("job_sha256", findp(reproducibility, "job_sha256") ? reproducibility.at("job_sha256") : json::Value::string(""));
    rep.set("mesh_sha256", findp(reproducibility, "mesh_sha256") ? reproducibility.at("mesh_sha256") : json::Value::string(""));
    rep.set("fields_hash", findp(reproducibility, "fields_hash") ? reproducibility.at("fields_hash") : json::Value::string(""));
    rep.set("build_id", findp(reproducibility, "build_id") ? reproducibility.at("build_id") : json::Value::string(""));
    rep.set("command", findp(reproducibility, "command") ? reproducibility.at("command") : json::Value::string(""));
    rep.set("note", json::Value::string(
        "Rerun from the same job, mesh, build and resources. Drift is flagged if the job or mesh hash changes. "
        "Timings are excluded from the deterministic hash."));
    ex.set("reproduction", std::move(rep));

    return ex;
}

// ---------------- Markdown + HTML report ----------------
inline std::string status_badge_html(const std::string& status) {
    return std::string("<span class=\"badge ") +
           (status == "pass" ? "ok" : (status == "fail" ? "fail" : "warn")) + "\">" +
           html_escape(status) + "</span>";
}

inline std::string render_markdown(const json::Value& result, const json::Value& drift,
                                   const std::string& run_dir) {
    std::ostringstream m;
    const std::string name = get_str(result, "name", "run");
    const std::string analysis = get_str(result, "analysis", "");
    const std::string status = get_str(result, "status", "error");
    const std::string verdict = get_str(result, "verdict", "failed");
    const std::string maturity = get_str(result, "maturity", "unknown");
    const std::string vv = get_str(result, "vv_pack", "");
    const json::Value* ex = findp(result, "explanation");
    if (!ex) ex = &result;

    m << "# CrucibleFEA report: " << name << " (" << analysis << ")\n\n";
    if (status != "ok" || verdict == "failed") {
        m << "> **FAILED RUN. No verified claim is permitted. Do not use these values as validated results.**\n\n";
    }
    m << "**Verdict: " << verdict << "** | Status: " << status << " | Maturity: " << maturity
      << " | V&V pack: " << vv << "\n\n";
    const json::Value* dr = findp(drift, "drift_detected");
    if (dr && dr->is_bool() && dr->as_bool()) {
        m << "> **DRIFT DETECTED: current job or mesh no longer matches the provenance manifest.** "
          << get_str(drift, "message", "") << "\n\n";
    }
    // Intent
    const json::Value* intent = findp(*ex, "intent");
    if (intent && intent->is_object()) {
        m << "## Intent\n\n" << get_str(*intent, "question", "") << "\n\n";
        m << "- Analysis: " << get_str(*intent, "analysis", "") << "\n";
        m << "- Model: `" << get_str(*intent, "model", "") << "`\n";
        m << "- Descriptive: " << (findp(*intent, "descriptive") && intent->at("descriptive").as_bool() ? "yes" : "no") << "\n\n";
    }
    // Inputs / units
    const json::Value* inputs = findp(*ex, "inputs");
    if (inputs && inputs->is_object()) {
        m << "## Inputs\n\n";
        const json::Value* mesh = findp(*inputs, "mesh");
        if (mesh) {
            m << "- Mesh: `" << get_str(*inputs, "mesh_file", "") << "` (" << get_num_str(*mesh, "nodes")
              << " nodes, " << get_num_str(*mesh, "elements") << " elements, " << get_num_str(*mesh, "dofs")
              << " DOFs, " << get_str(*mesh, "element_summary", "") << ")\n";
        }
        const json::Value* mat = findp(*inputs, "material");
        if (mat) {
            const json::Value* si = findp(*mat, "si_values");
            if (si) {
                m << "- Material (SI, source " << get_str(*mat, "source", "") << "): E = "
                  << get_num_str(*si, "E_Pa") << " Pa, nu = " << get_num_str(*si, "nu")
                  << ", rho = " << get_num_str(*si, "rho_kg_m3") << " kg/m3, thickness = "
                  << get_num_str(*si, "thickness_m") << " m, k = " << get_num_str(*si, "k_W_mK")
                  << " W/mK\n";
            }
            m << "- Units: declared " << get_str(*mat, "original_units", "SI")
              << "; conversion: " << get_str(*mat, "conversion", "") << "\n";
        }
        m << "\n| # | Type | Selector | Nodes | Faces | Resolved |\n|---|---|---|---|---|---|\n";
        for (const auto& be : get_arr(*inputs, "boundary_evidence")) {
            m << "| " << get_num_str(be, "index") << " | " << get_str(be, "type") << " | "
              << md_cell(get_str(be, "selector")) << " | " << get_num_str(be, "nodes")
              << " | " << (findp(be, "faces") ? get_num_str(be, "faces") : "-")
              << " | " << (findp(be, "resolved") && be.at("resolved").as_bool() ? "yes" : "no") << " |\n";
        }
        m << "\n";
    }
    const json::Value* units = findp(*ex, "units");
    if (units && units->is_object()) {
        m << "## Units\n\nDeclared: " << get_str(*units, "declared", "SI")
          << "; original: " << get_str(*units, "original", "SI")
          << "; conversion applied: " << ((findp(*units, "conversion_applied") && units->at("conversion_applied").as_bool()) ? "yes" : "no")
          << ". " << get_str(*units, "note", "") << "\n\n";
    }
    // Assumptions
    m << "## Assumptions\n\n";
    for (const auto& s : get_arr(*ex, "assumptions")) m << "- " << s.as_string() << "\n";
    m << "\n";
    // Method
    const json::Value* method = findp(*ex, "method");
    if (method && method->is_object()) {
        m << "## Method and execution\n\n";
        for (const auto& s : get_arr(*method, "steps")) m << "1. " << s.as_string() << "\n";
        const json::Value* so = findp(*method, "solver");
        if (so && so->is_object()) {
            m << "\nSolver: requested " << get_str(*so, "requested", "") << ", used " << get_str(*so, "used", "")
              << ", preconditioner " << get_str(*so, "preconditioner", "") << ", iterations "
              << get_num_str(*so, "iterations") << ", converged "
              << ((findp(*so, "converged") && so->at("converged").as_bool()) ? "yes" : "no") << ".\n";
        }
        m << "\n" << get_str(*method, "verification_policy", "") << "\n\n";
    }
    // Results
    const json::Value* results = findp(*ex, "results");
    if (results && results->is_object()) {
        m << "## Results\n\n" << get_str(*results, "summary", "") << "\n\n";
        const json::Value* vals = findp(*results, "values");
        if (vals && vals->is_object()) {
            m << "| Quantity | Value |\n|---|---|\n";
            for (const auto& kv : vals->obj_val) {
                if (kv.second.is_number()) m << "| " << md_cell(kv.first) << " | " << fmt_e(kv.second.as_double()) << " |\n";
            }
            m << "\n";
        }
        if (const json::Value* ext = findp(*results, "extremes")) {
            if (ext->is_object()) {
                m << "Extreme value locations:\n\n";
                for (const auto& kv : ext->obj_val) {
                    m << "- " << md_cell(kv.first) << ": " << get_num_str(kv.second, "value");
                    const std::string loc = get_str(kv.second, "location", "");
                    if (!loc.empty()) m << " at " << md_cell(loc);
                    m << "\n";
                }
                m << "\n";
            }
        }
    }
    // Verification
    const json::Value* ver = findp(result, "verification");
    if (!ver) ver = findp(*ex, "verification");
    if (ver && ver->is_object()) {
        m << "## Verification\n\n**Verdict: " << get_str(*ver, "verdict", verdict) << "** (V&V pack "
          << get_str(*ver, "vv_pack", vv) << ", evidence `verification.json`)\n\n";
        if (const json::Value* rd = findp(*ver, "residual_definition"))
            m << rd->as_string() << "\n\n";
        m << "| Check | Meaning | Value | Threshold | Status | Consequence of failure | Remedy | Evidence |\n"
          << "|---|---|---|---|---|---|---|---|\n";
        for (const auto& c : get_arr(*ver, "checks")) {
            m << "| " << get_str(c, "id") << " | " << md_cell(get_str(c, "description"))
              << " | " << (findp(c, "value") && c.at("value").is_number() ? fmt_e(c.at("value").as_double()) : "NA")
              << " | " << get_str(c, "comparison") << " " << get_num_str(c, "threshold")
              << " | " << get_str(c, "status") << " | " << md_cell(get_str(c, "consequence"))
              << " | " << md_cell(get_str(c, "remedy")) << " | " << get_str(c, "evidence") << " |\n";
        }
        m << "\n";
        for (const auto& c : get_arr(*ver, "checks")) {
            m << "- **" << get_str(c, "id") << "** (" << get_str(c, "status") << "): "
              << get_str(c, "definition", get_str(c, "description")) << "\n";
        }
        m << "\n";
    }
    // Acceptance
    const json::Value* acc = findp(*ex, "acceptance");
    if (acc && acc->is_object()) {
        m << "## Acceptance outcome\n\n**" << get_str(*acc, "status", "descriptive") << "**: "
          << get_str(*acc, "message", "") << "\n\n";
    }
    // Caveats
    m << "## Caveats\n\n";
    if (ex->is_object() && ex->contains("caveats")) {
        const auto& cv = ex->at("caveats").items();
        if (cv.empty()) m << "- None. All mandatory checks passed with no non-mandatory caveats.\n";
        for (const auto& c : cv)
            m << "- **" << get_str(c, "id") << "**: " << get_str(c, "cause") << " Remedy: "
              << get_str(c, "remedy") << "\n";
    } else {
        m << "- None.\n";
    }
    m << "\n";
    // Plots
    const json::Value* plt = findp(result, "plots");
    if (!plt) plt = findp(*ex, "plots");
    if (plt && plt->is_object()) {
        m << "## Plots\n\n";
        if (status != "ok" || verdict == "failed") {
            m << "This run failed verification. Plots are intentionally not generated so no unlabelled valid-looking "
                 "graphic can be mistaken for a verified result.\n\n";
        } else {
            for (const auto& g : get_arr(*plt, "generated")) {
                const std::string file = get_str(g, "file");
                const std::string caption = get_str(g, "caption", get_str(g, "title", ""));
                m << "### " << get_str(g, "title", "") << "\n\n";
                if (fs::exists(fs::path(run_dir) / file)) {
                    m << "![" << md_cell(get_str(g, "title", "")) << "](" << file << ")\n\n";
                } else {
                    m << "**Missing plot file: `" << file << "`**\n\n";
                }
                m << caption << "\n\n";
                m << "- Units: " << get_str(g, "units", "") << " | Min: " << get_num_str(g, "min")
                  << " | Max: " << get_num_str(g, "max") << " | Deformation scale: "
                  << get_num_str(g, "deformation_scale") << " | Source field: "
                  << get_str(g, "source_field", "") << " | Run: " << get_str(g, "run_name", "") << "\n\n";
            }
            for (const auto& r : get_arr(*plt, "recommended")) {
                m << "- Recommended but not generated: **" << get_str(r, "title", "") << "** ("
                  << get_str(r, "id", "") << "). Reason: " << get_str(r, "reason", "")
                  << ". Data file: " << (get_str(r, "data_file", "").empty() ? "not available" : "`" + get_str(r, "data_file", "") + "`") << "\n";
            }
            if (!get_arr(*plt, "recommended").empty()) m << "\n";
        }
    }
    // Not checked / prohibited
    m << "## Not checked\n\n";
    for (const auto& s : get_arr(*ex, "not_checked")) m << "- " << s.as_string() << "\n";
    m << "\n## Prohibited conclusions\n\n";
    for (const auto& s : get_arr(*ex, "prohibited_conclusions")) m << "- " << s.as_string() << "\n";
    m << "\n## Sensitivity untested\n\n";
    for (const auto& s : get_arr(*ex, "sensitivity_untested")) m << "- " << s.as_string() << "\n";
    m << "\n";
    // Next steps
    m << "## Next steps\n\n| Action | Reason | Command or request | Expected outcome |\n|---|---|---|---|\n";
    for (const auto& n : get_arr(*ex, "next_steps")) {
        m << "| " << md_cell(get_str(n, "action")) << " | " << md_cell(get_str(n, "reason")) << " | `"
          << md_cell(get_str(n, "command")) << "` | " << md_cell(get_str(n, "expected_outcome")) << " |\n";
    }
    m << "\n";
    // Provenance
    const json::Value* rep = findp(result, "reproducibility");
    m << "## Provenance and reproduction\n\n";
    if (rep && rep->is_object()) {
        m << "- Job: `" << get_str(*rep, "job_file", "") << "` (" << get_str(*rep, "job_sha256", "") << ")\n";
        m << "- Mesh: `" << get_str(*rep, "mesh_file", "") << "` (" << get_str(*rep, "mesh_sha256", "") << ")\n";
        m << "- Deterministic field hash: `" << get_str(*rep, "fields_hash", "") << "`\n";
        m << "- CLI/schema: " << get_str(*rep, "cli_version", "") << " / schema v" << get_num_str(*rep, "schema_version") << "\n";
        m << "- V&V pack: " << get_str(*rep, "vv_pack", "") << " | Build: " << get_str(*rep, "build_id", "") << "\n";
        m << "- Platform: " << get_str(*rep, "platform", "") << " | Command: `" << get_str(*rep, "command", "") << "`\n";
        const json::Value* rr = findp(*rep, "resources");
        if (rr) {
            m << "- Resources: profile " << get_str(*rr, "profile", "") << ", threads " << get_num_str(*rr, "threads")
              << ", memory budget " << get_num_str(*rr, "memory_budget_mb") << " MB, timeout "
              << get_num_str(*rr, "timeout_s") << " s\n";
        }
        m << "- Determinism: " << get_str(*rep, "determinism_note", "") << "\n";
        if (dr) m << "- Drift status: " << get_str(drift, "message", "current job and mesh match the manifest") << "\n";
        m << "\n";
    }
    return m.str();
}

inline std::string render_html(const json::Value& result, const json::Value& drift,
                               const std::string& run_dir) {
    const std::string name = get_str(result, "name", "run");
    const std::string analysis = get_str(result, "analysis", "");
    const std::string status = get_str(result, "status", "error");
    const std::string verdict = get_str(result, "verdict", "failed");
    const std::string maturity = get_str(result, "maturity", "unknown");
    const std::string vv = get_str(result, "vv_pack", "");
    const json::Value* ex = findp(result, "explanation");
    if (!ex) ex = &result;

    std::ostringstream h;
    h << "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\n"
      << "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
      << "<title>CrucibleFEA report: " << html_escape(name) << "</title>\n"
      << "<style>\n"
      << "body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif;"
         "max-width:1000px;margin:2rem auto;padding:0 1.25rem;color:#17202a;line-height:1.5;background:#fbfcfd}\n"
      << "h1{font-size:1.65rem;border-bottom:2px solid #d9e0e8;padding-bottom:.4rem}\n"
      << "h2{font-size:1.25rem;margin-top:2rem;color:#1d3557}\n"
      << "h3{font-size:1.05rem;margin-top:1.5rem}\n"
      << "table{border-collapse:collapse;width:100%;font-size:.88rem;margin:.7rem 0}\n"
      << "th,td{border:1px solid #cfd8e3;padding:.35rem .45rem;text-align:left;vertical-align:top}\n"
      << "th{background:#eef2f7}\n"
      << "code{background:#eef2f7;padding:.08rem .25rem;border-radius:3px;font-size:.88em;word-break:break-all}\n"
      << ".banner{padding:.85rem 1rem;border-radius:6px;margin:1rem 0;font-weight:600}\n"
      << ".failed{background:#fde8e8;border:1px solid #e05252;color:#8a1111}\n"
      << ".drift{background:#fff4d6;border:1px solid #d99a11;color:#7a4b00}\n"
      << ".verdict{display:inline-block;padding:.18rem .55rem;border-radius:999px;font-weight:700;background:#e8f5ec;color:#136c34}\n"
      << ".verdict.failed{background:#fde8e8;color:#8a1111}.verdict.usable_with_caveats{background:#fff4d6;color:#7a4b00}\n"
      << ".badge{padding:.1rem .4rem;border-radius:4px;font-weight:700;font-size:.8rem}\n"
      << ".badge.ok{background:#e8f5ec;color:#136c34}.badge.fail{background:#fde8e8;color:#8a1111}.badge.warn{background:#fff4d6;color:#7a4b00}\n"
      << "figure{margin:1.2rem 0;padding:.7rem;border:1px solid #d9e0e8;border-radius:6px;background:#fff}\n"
      << "figure img{max-width:100%;height:auto;display:block}\n"
      << "figcaption{font-size:.86rem;color:#4a5563;margin-top:.4rem}\n"
      << "</style></head><body>\n";

    h << "<h1>CrucibleFEA report: " << html_escape(name) << " (" << html_escape(analysis) << ")</h1>\n";
    if (status != "ok" || verdict == "failed") {
        h << "<div class=\"banner failed\">FAILED RUN. No verified claim is permitted. Do not use these values as validated results.</div>\n";
    }
    h << "<p><span class=\"verdict " << html_escape(verdict) << "\">Verdict: " << html_escape(verdict)
      << "</span> &nbsp; Status: <strong>" << html_escape(status) << "</strong> &nbsp; Maturity: "
      << html_escape(maturity) << " &nbsp; V&amp;V pack: " << html_escape(vv) << "</p>\n";
    const json::Value* dr = findp(drift, "drift_detected");
    if (dr && dr->is_bool() && dr->as_bool()) {
        h << "<div class=\"banner drift\">DRIFT DETECTED: current job or mesh no longer matches the provenance manifest. "
          << html_escape(get_str(drift, "message", "")) << "</div>\n";
    }
    // Intent
    if (const json::Value* intent = findp(*ex, "intent")) {
        h << "<h2>Intent</h2><p>" << html_escape(get_str(*intent, "question", "")) << "</p>\n";
        h << "<p><strong>Analysis:</strong> " << html_escape(get_str(*intent, "analysis", ""))
          << " &nbsp; <strong>Model:</strong> <code>" << html_escape(get_str(*intent, "model", "")) << "</code></p>\n";
    }
    // Inputs
    if (const json::Value* inputs = findp(*ex, "inputs")) {
        h << "<h2>Inputs</h2>\n";
        if (const json::Value* mesh = findp(*inputs, "mesh")) {
            h << "<p><strong>Mesh:</strong> <code>" << html_escape(get_str(*inputs, "mesh_file", "")) << "</code> ("
              << html_escape(get_num_str(*mesh, "nodes")) << " nodes, " << html_escape(get_num_str(*mesh, "elements"))
              << " elements, " << html_escape(get_num_str(*mesh, "dofs")) << " DOFs; "
              << html_escape(get_str(*mesh, "element_summary", "")) << ")</p>\n";
        }
        if (const json::Value* mat = findp(*inputs, "material")) {
            const json::Value* si = findp(*mat, "si_values");
            h << "<p><strong>Material</strong> (source " << html_escape(get_str(*mat, "source", "")) << "): ";
            if (si) {
                h << "E = " << html_escape(get_num_str(*si, "E_Pa")) << " Pa, nu = " << html_escape(get_num_str(*si, "nu"))
                  << ", rho = " << html_escape(get_num_str(*si, "rho_kg_m3")) << " kg/m3, thickness = "
                  << html_escape(get_num_str(*si, "thickness_m")) << " m, k = " << html_escape(get_num_str(*si, "k_W_mK")) << " W/mK";
            }
            h << ". Units: " << html_escape(get_str(*mat, "original_units", "SI")) << "; "
              << html_escape(get_str(*mat, "conversion", "")) << "</p>\n";
        }
        h << "<table><thead><tr><th>#</th><th>Type</th><th>Selector</th><th>Nodes</th><th>Faces</th><th>Resolved</th></tr></thead><tbody>\n";
        for (const auto& be : get_arr(*inputs, "boundary_evidence")) {
            h << "<tr><td>" << html_escape(get_num_str(be, "index")) << "</td><td>" << html_escape(get_str(be, "type"))
              << "</td><td>" << html_escape(get_str(be, "selector")) << "</td><td>" << html_escape(get_num_str(be, "nodes"))
              << "</td><td>" << (findp(be, "faces") ? html_escape(get_num_str(be, "faces")) : "-") << "</td><td>"
              << ((findp(be, "resolved") && be.at("resolved").as_bool()) ? "yes" : "no") << "</td></tr>\n";
        }
        h << "</tbody></table>\n";
    }
    if (const json::Value* units = findp(*ex, "units")) {
        h << "<h2>Units</h2><p>Declared: " << html_escape(get_str(*units, "declared", "SI"))
          << "; original: " << html_escape(get_str(*units, "original", "SI"))
          << "; conversion applied: " << ((findp(*units, "conversion_applied") && units->at("conversion_applied").as_bool()) ? "yes" : "no")
          << ". " << html_escape(get_str(*units, "note", "")) << "</p>\n";
    }
    // Assumptions
    h << "<h2>Assumptions</h2><ul>\n";
    for (const auto& s : get_arr(*ex, "assumptions")) h << "<li>" << html_escape(s.as_string()) << "</li>\n";
    h << "</ul>\n";
    // Method
    if (const json::Value* method = findp(*ex, "method")) {
        h << "<h2>Method and execution</h2><ol>\n";
        for (const auto& s : get_arr(*method, "steps")) h << "<li>" << html_escape(s.as_string()) << "</li>\n";
        h << "</ol>\n";
        if (const json::Value* so = findp(*method, "solver")) {
            h << "<p><strong>Solver:</strong> requested " << html_escape(get_str(*so, "requested", ""))
              << ", used " << html_escape(get_str(*so, "used", "")) << ", preconditioner "
              << html_escape(get_str(*so, "preconditioner", "")) << ", iterations "
              << html_escape(get_num_str(*so, "iterations")) << ", converged "
              << ((findp(*so, "converged") && so->at("converged").as_bool()) ? "yes" : "no") << "</p>\n";
        }
        h << "<p>" << html_escape(get_str(*method, "verification_policy", "")) << "</p>\n";
    }
    // Results
    if (const json::Value* results = findp(*ex, "results")) {
        h << "<h2>Results</h2><p>" << html_escape(get_str(*results, "summary", "")) << "</p>\n";
        if (const json::Value* vals = findp(*results, "values")) {
            h << "<table><thead><tr><th>Quantity</th><th>Value</th></tr></thead><tbody>\n";
            for (const auto& kv : vals->obj_val) {
                if (kv.second.is_number())
                    h << "<tr><td>" << html_escape(kv.first) << "</td><td>" << html_escape(fmt_e(kv.second.as_double())) << "</td></tr>\n";
            }
            h << "</tbody></table>\n";
        }
        if (const json::Value* ext = findp(*results, "extremes")) {
            if (ext->is_object()) {
                h << "<h3>Extreme value locations</h3><ul>\n";
                for (const auto& kv : ext->obj_val) {
                    h << "<li><strong>" << html_escape(kv.first) << "</strong>: " << html_escape(get_num_str(kv.second, "value"));
                    const std::string loc = get_str(kv.second, "location", "");
                    if (!loc.empty()) h << " at " << html_escape(loc);
                    h << "</li>\n";
                }
                h << "</ul>\n";
            }
        }
    }
    // Verification
    const json::Value* ver = findp(result, "verification");
    if (!ver) ver = findp(*ex, "verification");
    if (ver && ver->is_object()) {
        h << "<h2>Verification</h2><p><strong>Verdict: " << html_escape(get_str(*ver, "verdict", verdict))
          << "</strong> (V&amp;V pack " << html_escape(get_str(*ver, "vv_pack", vv)) << ", evidence <code>verification.json</code>)</p>\n";
        if (const json::Value* rd = findp(*ver, "residual_definition"))
            h << "<p>" << html_escape(rd->as_string()) << "</p>\n";
        h << "<table><thead><tr><th>Check</th><th>Meaning</th><th>Value</th><th>Threshold</th><th>Status</th>"
             "<th>Consequence of failure</th><th>Remedy</th><th>Evidence</th></tr></thead><tbody>\n";
        for (const auto& c : get_arr(*ver, "checks")) {
            h << "<tr><td><code>" << html_escape(get_str(c, "id")) << "</code></td><td>" << html_escape(get_str(c, "description"))
              << "</td><td>" << (findp(c, "value") && c.at("value").is_number() ? html_escape(fmt_e(c.at("value").as_double())) : "NA")
              << "</td><td>" << html_escape(get_str(c, "comparison")) << " " << html_escape(get_num_str(c, "threshold"))
              << "</td><td>" << status_badge_html(get_str(c, "status")) << "</td><td>" << html_escape(get_str(c, "consequence"))
              << "</td><td>" << html_escape(get_str(c, "remedy")) << "</td><td>" << html_escape(get_str(c, "evidence")) << "</td></tr>\n";
        }
        h << "</tbody></table>\n<ul>\n";
        for (const auto& c : get_arr(*ver, "checks")) {
            h << "<li><strong>" << html_escape(get_str(c, "id")) << "</strong> (" << html_escape(get_str(c, "status"))
              << "): " << html_escape(get_str(c, "definition", get_str(c, "description"))) << "</li>\n";
        }
        h << "</ul>\n";
    }
    if (const json::Value* acc = findp(*ex, "acceptance")) {
        h << "<h2>Acceptance outcome</h2><p><strong>" << html_escape(get_str(*acc, "status", "descriptive"))
          << "</strong>: " << html_escape(get_str(*acc, "message", "")) << "</p>\n";
    }
    h << "<h2>Caveats</h2>\n";
    if (ex->is_object() && ex->contains("caveats") && ex->at("caveats").is_array() && !ex->at("caveats").items().empty()) {
        h << "<ul>\n";
        for (const auto& c : ex->at("caveats").items()) {
            h << "<li><strong>" << html_escape(get_str(c, "id")) << "</strong>: " << html_escape(get_str(c, "cause"))
              << " <em>Remedy:</em> " << html_escape(get_str(c, "remedy")) << "</li>\n";
        }
        h << "</ul>\n";
    } else {
        h << "<p>None. All mandatory checks passed with no non-mandatory caveats.</p>\n";
    }
    // Plots
    const json::Value* plt = findp(result, "plots");
    if (!plt) plt = findp(*ex, "plots");
    if (plt && plt->is_object()) {
        h << "<h2>Plots</h2>\n";
        if (status != "ok" || verdict == "failed") {
            h << "<p>This run failed verification. Plots are intentionally not generated so no unlabelled valid-looking graphic can be mistaken for a verified result.</p>\n";
        } else {
            for (const auto& g : get_arr(*plt, "generated")) {
                const std::string file = get_str(g, "file");
                const fs::path full = fs::path(run_dir) / file;
                h << "<figure>\n";
                if (fs::exists(full)) {
                    const std::string b64 = png::base64_file(full.string());
                    h << "<img alt=\"" << html_escape(get_str(g, "title", "")) << "\" src=\"data:image/png;base64,"
                      << b64 << "\">\n";
                } else {
                    h << "<p><strong>Missing plot file: <code>" << html_escape(file) << "</code></strong></p>\n";
                }
                h << "<figcaption><strong>" << html_escape(get_str(g, "title", "")) << ".</strong> "
                  << html_escape(get_str(g, "caption", "")) << "<br>Units: " << html_escape(get_str(g, "units", ""))
                  << " | Min: " << html_escape(get_num_str(g, "min")) << " | Max: " << html_escape(get_num_str(g, "max"))
                  << " | Deformation scale: " << html_escape(get_num_str(g, "deformation_scale"))
                  << " | Source field: " << html_escape(get_str(g, "source_field", ""))
                  << " | Run: " << html_escape(get_str(g, "run_name", "")) << "</figcaption>\n</figure>\n";
            }
            const auto& rec = get_arr(*plt, "recommended");
            if (!rec.empty()) {
                h << "<h3>Recommended plots not generated</h3><ul>\n";
                for (const auto& r : rec) {
                    h << "<li><strong>" << html_escape(get_str(r, "title", "")) << "</strong> ("
                      << html_escape(get_str(r, "id", "")) << "): " << html_escape(get_str(r, "reason", ""))
                      << ". Data file: " << (get_str(r, "data_file", "").empty() ? "not available"
                                             : "<code>" + html_escape(get_str(r, "data_file", "")) + "</code>") << "</li>\n";
                }
                h << "</ul>\n";
            }
        }
    }
    auto bullet_section = [&](const char* title, const char* key) {
        h << "<h2>" << title << "</h2><ul>\n";
        for (const auto& s : get_arr(*ex, key)) h << "<li>" << html_escape(s.as_string()) << "</li>\n";
        h << "</ul>\n";
    };
    bullet_section("Not checked", "not_checked");
    bullet_section("Prohibited conclusions", "prohibited_conclusions");
    bullet_section("Sensitivity untested", "sensitivity_untested");
    h << "<h2>Next steps</h2><table><thead><tr><th>Action</th><th>Reason</th><th>Command or request</th><th>Expected outcome</th></tr></thead><tbody>\n";
    for (const auto& n : get_arr(*ex, "next_steps")) {
        h << "<tr><td>" << html_escape(get_str(n, "action")) << "</td><td>" << html_escape(get_str(n, "reason"))
          << "</td><td><code>" << html_escape(get_str(n, "command")) << "</code></td><td>"
          << html_escape(get_str(n, "expected_outcome")) << "</td></tr>\n";
    }
    h << "</tbody></table>\n";
    const json::Value* rep = findp(result, "reproducibility");
    h << "<h2>Provenance and reproduction</h2>\n";
    if (rep && rep->is_object()) {
        h << "<ul>\n";
        h << "<li>Job: <code>" << html_escape(get_str(*rep, "job_file", "")) << "</code> (" << html_escape(get_str(*rep, "job_sha256", "")) << ")</li>\n";
        h << "<li>Mesh: <code>" << html_escape(get_str(*rep, "mesh_file", "")) << "</code> (" << html_escape(get_str(*rep, "mesh_sha256", "")) << ")</li>\n";
        h << "<li>Deterministic field hash: <code>" << html_escape(get_str(*rep, "fields_hash", "")) << "</code></li>\n";
        h << "<li>CLI/schema: " << html_escape(get_str(*rep, "cli_version", "")) << " / schema v" << html_escape(get_num_str(*rep, "schema_version")) << "</li>\n";
        h << "<li>V&amp;V pack: " << html_escape(get_str(*rep, "vv_pack", "")) << " | Build: " << html_escape(get_str(*rep, "build_id", "")) << "</li>\n";
        h << "<li>Platform: " << html_escape(get_str(*rep, "platform", "")) << " | Command: <code>" << html_escape(get_str(*rep, "command", "")) << "</code></li>\n";
        if (const json::Value* rr = findp(*rep, "resources")) {
            h << "<li>Resources: profile " << html_escape(get_str(*rr, "profile", "")) << ", threads " << html_escape(get_num_str(*rr, "threads"))
              << ", memory budget " << html_escape(get_num_str(*rr, "memory_budget_mb")) << " MB, timeout "
              << html_escape(get_num_str(*rr, "timeout_s")) << " s</li>\n";
        }
        h << "<li>Determinism: " << html_escape(get_str(*rep, "determinism_note", "")) << "</li>\n";
        if (dr) h << "<li>Drift status: " << html_escape(get_str(drift, "message", "current job and mesh match the manifest")) << "</li>\n";
        h << "</ul>\n";
    }
    h << "</body></html>\n";
    return h.str();
}

}  // namespace explain
