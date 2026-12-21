#pragma once
#include "json.hpp"
#include "runtime.hpp"
#include <stdexcept>
#include <string>
#include <vector>

// ==========================================================================
// CAPABILITY REGISTRY -- single source of truth for commands, analyses,
// maturity, checks, plots, penalties and MCP tool schemas
// ==========================================================================

namespace registry {

inline constexpr int SCHEMA_VERSION = 1;
inline constexpr const char* CLI_VERSION = "1.0.0";
inline constexpr const char* CONTRACT = "crucible-job-v1";
inline constexpr const char* JOB_SCHEMA = "schema/job-v1.schema.json";
inline constexpr const char* RESULT_SCHEMA = "schema/result-v1.schema.json";
inline constexpr const char* CONVERGENCE_SCHEMA = "schema/convergence-v1.schema.json";
inline constexpr const char* EXCHANGE_SCHEMA = "schema/fsi-cht-exchange-v1.schema.json";

struct AnalysisCapability {
    std::string id;
    std::string title;
    std::string maturity;        // stable, experimental, planned
    bool callable = false;
    bool requires_opt_in = false;
    std::string vv_pack;         // e.g. vv-static-v1
    std::vector<std::string> checks;
    std::vector<std::string> plots;
    std::vector<std::string> metrics;
    std::vector<std::string> explanation_sections;
    std::string not_supported_reason;
};

struct CommandCapability {
    std::string name;
    std::string summary;
    std::vector<std::string> positionals;  // required positional names
    std::vector<std::string> flags;        // flag names with leading --
    bool mcp_exposed = true;
};

inline const std::vector<std::string>& maturity_levels() {
    static const std::vector<std::string> v = {
        "stable: full verification, explanation, plots, report and V&V pack",
        "experimental: explicit opt-in required; labelled in verdict and report",
        "planned: declared only; rejected with a not-supported error"
    };
    return v;
}

inline const std::vector<std::string>& explanation_sections() {
    static const std::vector<std::string> v = {
        "intent", "inputs", "units", "assumptions", "method", "results",
        "verification", "not_checked", "prohibited_conclusions", "acceptance",
        "next_steps", "plots", "reproduction", "caveats", "sensitivity_untested"
    };
    return v;
}

inline const std::vector<std::string>& static_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "linear_residual", "equilibrium", "reaction_balance", "energy_balance",
        "stress_sanity", "solver_convergence"
    };
    return v;
}
inline const std::vector<std::string>& modal_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "mode_count", "rigid_body_modes", "subspace_convergence", "eigen_residual"
    };
    return v;
}
inline const std::vector<std::string>& thermal_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "linear_residual", "energy_balance", "solver_convergence"
    };
    return v;
}
inline const std::vector<std::string>& thermoelastic_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "linear_residual", "equilibrium", "energy_balance",
        "stress_sanity", "solver_convergence"
    };
    return v;
}
inline const std::vector<std::string>& buckling_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "linear_residual", "mode_count", "subspace_convergence", "eigen_residual"
    };
    return v;
}
inline const std::vector<std::string>& plasticity_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "solver_convergence", "linear_residual", "stress_sanity"
    };
    return v;
}
inline const std::vector<std::string>& contact_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "solver_convergence", "linear_residual", "penetration_bound"
    };
    return v;
}
inline const std::vector<std::string>& nonlinear_checks() {
    static const std::vector<std::string> v = {
        "boundary_resolution", "mesh_validity", "finite_values",
        "solver_convergence", "stress_sanity"
    };
    return v;
}

inline const std::vector<std::string>& static_plots() {
    static const std::vector<std::string> v = {
        "mesh_view", "deformed_shape", "stress_von_mises", "stress_sigma_xx",
        "stress_sigma_yy", "stress_sigma_zz", "stress_sigma_xy",
        "principal_stress_vectors", "boundary_loads"
    };
    return v;
}
inline const std::vector<std::string>& modal_plots() {
    static const std::vector<std::string> v = {
        "mesh_view", "boundary_loads", "mode_shapes"
    };
    return v;
}
inline const std::vector<std::string>& thermal_plots() {
    static const std::vector<std::string> v = {
        "mesh_view", "temperature_contour", "heat_flux_vectors", "boundary_loads"
    };
    return v;
}

inline const std::vector<AnalysisCapability>& analyses() {
    static const std::vector<AnalysisCapability> v = {
        {"static", "Linear static structural analysis (2D and 3D)", "stable", true, false,
         "vv-static-v2", static_checks(), static_plots(),
         {"max_displacement_m", "max_von_mises_pa"},
         explanation_sections(), ""},
        {"modal", "Linear modal analysis (natural frequencies and mode shapes)", "stable", true, false,
         "vv-modal-v3", modal_checks(), modal_plots(),
         {"min_frequency_hz", "frequencies_hz"},
         explanation_sections(), ""},
        {"thermal", "Steady-state heat conduction (2D Q4 and 3D T10)", "stable", true, false,
         "vv-thermal-v1", thermal_checks(), thermal_plots(),
         {"min_temperature_k", "max_temperature_k"},
         explanation_sections(), ""},
        {"thermoelastic", "Sequential steady thermal-stress analysis (2D Q4 and 3D T10)", "stable", true, false,
         "vv-thermoelastic-v1", thermoelastic_checks(),
         {"mesh_view", "temperature_contour", "deformed_shape", "stress_von_mises", "boundary_loads"},
         {"min_temperature_k", "max_temperature_k", "max_displacement_m", "max_von_mises_pa"},
         explanation_sections(), ""},
        {"buckling", "Linearized eigenvalue buckling (2D Q4 and 3D T10)", "stable", true, false,
         "vv-buckling-v1", buckling_checks(),
         {"mesh_view", "boundary_loads", "deformed_shape"},
         {"critical_load_factor", "load_factors"},
         explanation_sections(), ""},
        {"plasticity", "3D T10 J2 elastoplasticity with linear isotropic hardening", "stable", true, false,
         "vv-plasticity-v1", plasticity_checks(),
         {"mesh_view", "deformed_shape", "stress_von_mises", "boundary_loads"},
         {"max_displacement_m", "max_von_mises_pa", "max_eq_plastic_strain"},
         explanation_sections(), ""},
        {"contact", "2D Q4 active-set frictionless penalty contact", "stable", true, false,
         "vv-contact-v1", contact_checks(),
         {"mesh_view", "deformed_shape", "stress_von_mises", "boundary_loads"},
         {"max_displacement_m", "max_von_mises_pa", "max_penetration_m", "active_contact_pairs"},
         explanation_sections(), ""},
        {"nonlinear", "2D Q4 Total Lagrangian geometrically nonlinear statics", "stable", true, false,
         "vv-nonlinear-v1", nonlinear_checks(),
         {"mesh_view", "deformed_shape", "stress_von_mises", "boundary_loads"},
         {"max_displacement_m", "max_von_mises_pa", "newton_iterations"},
         explanation_sections(), ""},
        {"dynamics_transient", "Newmark-beta transient dynamics", "planned", false, false, "",
         {}, {}, {}, {}, "not exposed through the job contract; use a project driver"},
        {"nonlinear", "Geometric and material nonlinear analysis", "planned", false, false, "",
         {}, {}, {}, {}, "not exposed through the job contract; use a project driver"},
        {"adaptive_refinement", "ZZ error estimation and adaptive h-refinement", "planned", false, false, "",
         {}, {}, {}, {}, "not exposed through the job contract; use a project driver"},
        {"progress_events", "Progress events and pollable status file", "planned", false, false, "",
         {}, {}, {}, {}, "planned P1 capability"},
        {"cad_meshing", "Solver-orchestrated Gmsh meshing from STEP", "planned", false, false, "",
         {}, {}, {}, {}, "architecturally enabled, not implemented"},
        {"material_library", "Curated material library with provenance", "planned", false, false, "",
         {}, {}, {}, {}, "architecturally enabled, not implemented"},
        {"sweeps_optimization", "Parameter sweeps and goal-seeking optimization", "planned", false, false, "",
         {}, {}, {}, {}, "architecturally enabled, not implemented"},
        {"fatigue_creep_composites", "Fatigue, creep and composite materials", "planned", false, false, "",
         {}, {}, {}, {}, "architecturally enabled, not implemented"}
    };
    return v;
}

inline const std::vector<CommandCapability>& commands() {
    static const std::vector<CommandCapability> v = {
        {"version", "CLI and schema versions", {}, {}, true},
        {"capabilities", "Capability registry, profiles, exit and error codes", {}, {"--all", "--section", "--pretty"}, true},
        {"inspect", "Inspect a mesh: counts, bounds, element types, physical sets; --scaffold adds a starter job template", {"mesh"}, {"--scaffold", "--pretty"}, true},
        {"validate", "Validate a job against schema, mesh and capability registry", {"job"},
         {"--out", "--overwrite", "--force-budget", "--experimental", "--profile", "--threads", "--memory-mb", "--timeout-s", "--pretty"}, true},
        {"plan", "Estimate cost, solver and budget verdict", {"job"},
         {"--out", "--overwrite", "--force-budget", "--experimental", "--profile", "--threads", "--memory-mb", "--timeout-s", "--pretty"}, true},
        {"run", "Run a job with verification, explanation, plots and report", {"job"},
         {"--approve", "--out", "--overwrite", "--force-budget", "--experimental", "--profile", "--threads", "--memory-mb", "--timeout-s", "--summary", "--pretty"}, true},
        {"result", "Read a result manifest and flag provenance drift", {"run"},
         {"--summary", "--pretty"}, true},
        {"show", "Query live status or completed run summary", {"run"},
         {"--summary", "--pretty"}, false},
        {"doctor", "Inspect host threads, backends, and external tools", {},
         {"--pretty"}, false},
        {"geometry", "Inspect CAD/mesh geometry via external anvil mesher", {"subcommand"},
         {"--pretty"}, false},
        {"mesh", "Generate meshes from CAD specs via external anvil mesher", {"subcommand"},
         {"--approve", "--out", "--force", "--pretty"}, false},
        {"help", "Machine-readable command flags and summary", {"command"},
         {"--json", "--pretty"}, false},
        {"check", "Evaluate acceptance criteria from a run result", {"run"}, {"--pretty"}, false},
        {"convergence", "Run a convergence study and GCI over a job manifest", {"manifest"},
         {"--pretty"}, false},
        {"report", "Render Markdown and self-contained HTML from result.json", {"run"},
         {"--pretty"}, true},
        {"export-surface", "Export solid surface fields to fsi-cht-exchange-v1", {"run"},
         {"--set", "--out", "--pretty"}, false},
        {"status", "Read pollable run status JSON for a run directory or output_dir", {"run"},
         {"--pretty"}, false},
        {"vv", "List validated scope packs and benchmarks or run built-in V&V benchmarks", {},
         {"--run", "--pretty"}, false},
        {"batch", "Run multiple job processes under shared thread and memory budgets", {"manifest"}, {"--pretty"}, false},
        {"sweep", "Alias for batch under sim-contract-v2", {"manifest"}, {"--pretty"}, false},
        {"mcp", "Run the generated stdio MCP wrapper over the same contract", {}, {}, false},
        {"list", "List built-in benchmark drivers", {}, {}, false},
        {"bench", "Run a built-in benchmark driver", {"name"}, {}, false}
    };
    return v;
}

inline const std::vector<std::string>& error_codes() {
    static const std::vector<std::string> v = {
        "usage_error", "schema_error", "validation_error", "resource_error",
        "verification_failed", "solver_error", "io_error", "output_exists",
        "mesh_error", "internal_error", "not_supported", "cancelled", "timeout",
        "memory_budget_exceeded", "drift_detected",
        "approval_required", "approval_mismatch", "dependency_missing"
    };
    return v;
}

inline const AnalysisCapability* find_analysis(const std::string& id) {
    for (const auto& a : analyses())
        if (a.id == id) return &a;
    return nullptr;
}

inline bool is_stable(const std::string& id) {
    const auto* a = find_analysis(id);
    return a && a->callable && a->maturity == "stable";
}

// Basic syntactic validation; completeness is checked by tests and by
// validate_registry() at startup of `capabilities` and `mcp`.
inline std::vector<std::string> registry_issues() {
    std::vector<std::string> issues;
    for (const auto& a : analyses()) {
        if (a.maturity != "stable" && a.maturity != "experimental" && a.maturity != "planned")
            issues.push_back("analysis '" + a.id + "' has unknown maturity '" + a.maturity + "'");
        if (a.maturity == "planned" && a.callable)
            issues.push_back("planned analysis '" + a.id + "' must not be callable");
        if (a.maturity == "experimental" && a.callable && !a.requires_opt_in)
            issues.push_back("experimental analysis '" + a.id + "' must require opt-in");
        if (a.callable) {
            if (a.vv_pack.empty()) issues.push_back("callable analysis '" + a.id + "' needs a vv_pack");
            if (a.checks.empty()) issues.push_back("callable analysis '" + a.id + "' needs checks");
            if (a.plots.empty()) issues.push_back("callable analysis '" + a.id + "' needs plots");
            if (a.metrics.empty()) issues.push_back("callable analysis '" + a.id + "' needs metrics");
            if (a.explanation_sections.size() != explanation_sections().size())
                issues.push_back("callable analysis '" + a.id + "' needs all explanation sections");
            if (a.maturity == "planned" && a.not_supported_reason.empty())
                issues.push_back("planned analysis '" + a.id + "' needs a not_supported reason");
        }
    }
    if (commands().empty()) issues.push_back("registry has no commands");
    return issues;
}

inline void validate_registry() {
    auto issues = registry_issues();
    if (!issues.empty()) {
        std::string msg = "capability registry is incomplete:";
        for (const auto& i : issues) msg += " " + i + ";";
        throw std::runtime_error(msg);
    }
}

inline json::Value string_array(const std::vector<std::string>& v) {
    json::Value a = json::Value::array();
    for (const auto& s : v) a.push(json::Value::string(s));
    return a;
}

inline json::Value command_input_schema(const CommandCapability& c) {
    json::Value schema = json::Value::object();
    schema.set("type", json::Value::string("object"));
    json::Value props = json::Value::object();
    json::Value req = json::Value::array();
    for (const auto& p : c.positionals) {
        json::Value pv = json::Value::object();
        pv.set("type", json::Value::string("string"));
        pv.set("description", json::Value::string("Path for " + p));
        props.set(p, std::move(pv));
        req.push(json::Value::string(p));
    }
    for (const auto& f : c.flags) {
        const std::string key = (f.size() > 2 && f[0] == '-' && f[1] == '-') ? f.substr(2) : f;
        json::Value fv = json::Value::object();
        std::string type = "boolean";
        if (key == "out" || key == "profile") type = "string";
        else if (key == "threads" || key == "memory-mb") type = "integer";
        else if (key == "timeout-s") type = "number";
        fv.set("type", json::Value::string(type));
        fv.set("description", json::Value::string("CLI flag " + f));
        props.set(key, std::move(fv));
    }
    schema.set("properties", std::move(props));
    schema.set("required", std::move(req));
    schema.set("additionalProperties", json::Value::boolean(false));
    return schema;
}

inline json::Value capabilities_json(bool has_eigen, int hardware_threads, bool compact = false) {
    json::Value out = json::Value::object();
    out.set("name", json::Value::string("crucible"));
    out.set("version", json::Value::string(CLI_VERSION));
    out.set("schema_version", json::Value::number(SCHEMA_VERSION));
    out.set("contract", json::Value::string(CONTRACT));
    out.set("registry_valid", json::Value::boolean(registry_issues().empty()));

    json::Value cmds = json::Value::array();
    for (const auto& c : commands()) {
        json::Value cj = json::Value::object();
        cj.set("name", json::Value::string(c.name));
        cj.set("summary", json::Value::string(c.summary));
        if (!compact) {
            cj.set("positionals", string_array(c.positionals));
            cj.set("flags", string_array(c.flags));
        }
        cj.set("mcp_exposed", json::Value::boolean(c.mcp_exposed));
        cmds.push(std::move(cj));
    }
    out.set("commands", std::move(cmds));

    json::Value an = json::Value::array();
    json::Value planned_ids = json::Value::array();
    for (const auto& a : analyses()) {
        if (compact && !a.callable) {
            planned_ids.push(json::Value::string(a.id));
            continue;
        }
        json::Value aj = json::Value::object();
        aj.set("id", json::Value::string(a.id));
        aj.set("title", json::Value::string(a.title));
        aj.set("maturity", json::Value::string(a.maturity));
        aj.set("callable", json::Value::boolean(a.callable));
        aj.set("requires_opt_in", json::Value::boolean(a.requires_opt_in));
        aj.set("vv_pack", json::Value::string(a.vv_pack));
        aj.set("checks", string_array(a.checks));
        if (!compact) {
            aj.set("plots", string_array(a.plots));
            aj.set("explanation_sections", string_array(a.explanation_sections));
        }
        aj.set("metrics", string_array(a.metrics));
        if (!a.not_supported_reason.empty())
            aj.set("not_supported", json::Value::string(a.not_supported_reason));
        an.push(std::move(aj));
    }
    out.set("analyses", std::move(an));
    if (compact) out.set("planned_analysis_ids", std::move(planned_ids));
    out.set("maturity_levels", string_array(maturity_levels()));

    json::Value solvers = json::Value::array();
    for (const char* s : {"auto", "cholesky", "eigen", "cg"}) solvers.push(json::Value::string(s));
    out.set("solvers", std::move(solvers));
    json::Value precs = json::Value::array();
    for (const char* p : {"jacobi", "ssor", "ic0", "block", "amg"}) precs.push(json::Value::string(p));
    out.set("preconditioners", std::move(precs));

    json::Value profiles = json::Value::object();
    for (runtime::Profile pr : {runtime::Profile::ECO, runtime::Profile::BALANCED,
                                runtime::Profile::MAX}) {
        auto b = runtime::profile_budget(pr);
        json::Value pv = json::Value::object();
        pv.set("threads", json::Value::number(b.threads));
        pv.set("memory_mb", json::Value::number(b.memory_mb));
        pv.set("timeout_s", json::Value::number(b.wall_timeout_s));
        profiles.set(runtime::profile_name(pr), std::move(pv));
    }
    out.set("profiles", std::move(profiles));

    json::Value batch_def = json::Value::object();
    batch_def.set("threads", json::Value::number(runtime::profile_budget(runtime::Profile::BALANCED).threads));
    batch_def.set("memory_mb", json::Value::number(8192));
    out.set("batch_defaults", std::move(batch_def));

    json::Value mesh_formats = json::Value::object();
    mesh_formats.set(".msh", json::Value::string("Gmsh ASCII v4.x: T3 (2D), T4, H8, T10"));
    mesh_formats.set(".json", json::Value::string("2D quad mesh JSON (nodes, elements, quad_elements)"));
    out.set("mesh_formats", std::move(mesh_formats));
    out.set("units", json::Value::string("SI"));
    out.set("declared_units", json::Value::string(
        "SI, mm-t-s (static and modal; mm, tonne, s, N, MPa, t/mm3 with SI conversion audit trail); "
        "thermal requires SI"));

    json::Value exits = json::Value::object();
    exits.set("0", json::Value::string("ok"));
    exits.set("1", json::Value::string("batch completed with one or more failed jobs"));
    exits.set("2", json::Value::string("usage_error"));
    exits.set("3", json::Value::string("schema_error"));
    exits.set("4", json::Value::string("validation_error"));
    exits.set("5", json::Value::string("resource_error"));
    exits.set("6", json::Value::string("solver_error"));
    exits.set("7", json::Value::string("io_error"));
    exits.set("8", json::Value::string("verification_failed"));
    out.set("exit_codes", std::move(exits));
    out.set("error_codes", string_array(error_codes()));

    out.set("backends", json::Value::object());
    out.set("backends", [&] {
        json::Value b = json::Value::object();
        b.set("eigen", json::Value::boolean(has_eigen));
        b.set("openmp", json::Value::boolean(hardware_threads > 1));
        return b;
    }());
    json::Value hw = json::Value::object();
    hw.set("threads", json::Value::number(hardware_threads));
    out.set("hardware", std::move(hw));
    out.set("docs", json::Value::string("docs/agent-usage.md"));
    json::Value schemas = json::Value::array();
    schemas.push(json::Value::string(JOB_SCHEMA));
    schemas.push(json::Value::string(RESULT_SCHEMA));
    schemas.push(json::Value::string(CONVERGENCE_SCHEMA));
    if (!compact) schemas.push(json::Value::string(EXCHANGE_SCHEMA));
    out.set("schemas", std::move(schemas));
    out.set("output_contract", json::Value::string(
        "runs/<name>/result.json plus field files, plots and report; atomic directory publish; "
        "stdout is compact JSON, solver logs go to logs/solver.log"));

    // Policy metadata for verification and maturity.
    out.set("verdicts", [&] {
        json::Value v = json::Value::object();
        v.set("verified", json::Value::string("all mandatory checks passed with no caveats"));
        v.set("usable_with_caveats", json::Value::string("all mandatory checks passed; non-mandatory caveats apply"));
        v.set("failed", json::Value::string("a mandatory check failed or could not be evaluated; no verified claim"));
        return v;
    }());
    out.set("verification_policy", json::Value::string(
        "mandatory checks and thresholds are solver-owned and cannot be loosened; "
        "a failed mandatory check exits 8 with error code verification_failed and no verified verdict"));
    out.set("determinism", json::Value::string(
        "engineering values and fields_hash are deterministic for the same job, mesh, build and platform; "
        "timings are excluded"));
    if (!compact) {
        out.set("tool_schemas", [&] {
            json::Value schemas_obj = json::Value::object();
            for (const auto& c : commands()) {
                if (!c.mcp_exposed) continue;
                json::Value tool = json::Value::object();
                tool.set("description", json::Value::string(c.summary));
                tool.set("input_schema", command_input_schema(c));
                schemas_obj.set(c.name, std::move(tool));
            }
            return schemas_obj;
        }());
    }
    return out;
}

}  // namespace registry
