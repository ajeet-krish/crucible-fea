#pragma once
#include "fea.hpp"
#include "registry.hpp"
#include "gmsh_io.hpp"
#include "loads_3d.hpp"
#include "dynamics.hpp"
#include "thermal.hpp"
#include "thermal_3d.hpp"
#include "surface_exchange.hpp"
#include "vtk_export.hpp"
#include "json.hpp"
#include "hash.hpp"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <tuple>
#include <unordered_set>
#include <sstream>
#include <string>
#include <vector>

// ==========================================================================
// JOB CONTRACT -- schema v1, validation, inspection, planning, execution
// ==========================================================================

namespace job {

inline constexpr int SCHEMA_VERSION = 1;
inline constexpr const char* CLI_VERSION = "1.0.0";

struct NextCommand {
    std::string cmd;
    std::string why;
};

struct JobFailure {
    std::string code;      // schema_error, validation_error, resource_error, io_error, solver_error
    std::string message;
    std::string field;
    std::string hint;
    int exit_code = 4;
    std::vector<NextCommand> next;
};

struct JobException : std::runtime_error {
    JobFailure failure;
    explicit JobException(JobFailure f)
        : std::runtime_error(f.message), failure(std::move(f)) {}
};

[[noreturn]] inline void fail(int exit_code, const std::string& code,
                              const std::string& field, const std::string& message,
                              const std::string& hint = "",
                              std::vector<NextCommand> next = {}) {
    JobFailure f;
    f.code = code;
    f.message = message;
    f.field = field;
    f.hint = hint;
    f.exit_code = exit_code;
    f.next = std::move(next);
    throw JobException(f);
}

inline json::Value error_json(const JobFailure& f) {
    json::Value out = json::Value::object();
    out.set("status", json::Value::string("error"));
    json::Value err = json::Value::object();
    err.set("code", json::Value::string(f.code));
    err.set("message", json::Value::string(f.message));
    if (!f.field.empty()) err.set("field", json::Value::string(f.field));
    if (!f.hint.empty()) err.set("hint", json::Value::string(f.hint));
    err.set("exit_code", json::Value::number(f.exit_code));
    if (!f.next.empty()) {
        json::Value nx = json::Value::array();
        for (const auto& item : f.next) {
            json::Value o = json::Value::object();
            o.set("cmd", json::Value::string(item.cmd));
            o.set("why", json::Value::string(item.why));
            nx.push(std::move(o));
        }
        err.set("next", std::move(nx));
    }
    out.set("error", std::move(err));
    return out;
}

inline std::string list_keys(const std::vector<std::string>& keys, size_t limit = 12) {
    std::vector<std::string> sorted = keys;
    std::sort(sorted.begin(), sorted.end());
    std::string s;
    for (size_t i = 0; i < sorted.size() && i < limit; ++i) {
        if (i > 0) s += ", ";
        s += sorted[i];
    }
    if (sorted.size() > limit) s += ", ...";
    return s;
}

inline std::string allowed_hint(std::initializer_list<const char*> allowed) {
    return "allowed values: " + list_keys(std::vector<std::string>(allowed.begin(), allowed.end()));
}

template <typename Map>
inline std::string map_keys_hint(const Map& m) {
    std::vector<std::string> keys;
    for (const auto& kv : m) keys.push_back(kv.first);
    if (keys.empty()) return "mesh has no physical groups of that kind";
    return "available: " + list_keys(keys, 20);
}

inline void check_object(const json::Value& v, const std::string& field) {
    if (!v.is_object())
        fail(3, "schema_error", field, "'" + field + "' must be a JSON object");
}

inline void check_allowed(const json::Value& obj, const std::string& field,
                          std::initializer_list<const char*> allowed) {
    for (const auto& kv : obj.obj_val) {
        bool ok = false;
        for (const char* a : allowed) {
            if (kv.first == a) { ok = true; break; }
        }
        if (!ok) {
            fail(3, "schema_error", field + "." + kv.first,
                 "unknown property '" + kv.first + "' in '" + field + "'",
                 "allowed properties: " +
                     list_keys(std::vector<std::string>(allowed.begin(), allowed.end())));
        }
    }
}

inline void check_allowed(const json::Value& obj, const std::string& field,
                          const std::vector<std::string>& allowed) {
    for (const auto& kv : obj.obj_val) {
        bool ok = false;
        for (const auto& a : allowed) {
            if (kv.first == a) { ok = true; break; }
        }
        if (!ok) {
            fail(3, "schema_error", field + "." + kv.first,
                 "unknown property '" + kv.first + "' in '" + field + "'",
                 "allowed properties: " + list_keys(allowed));
        }
    }
}

inline const std::vector<std::string>& allowed_job_keys() {
    static const std::vector<std::string> v = {
        "schema_version", "name", "description", "mesh", "units", "analysis",
        "material", "volume_materials", "plane", "integration", "bc", "solver",
        "solver_backend", "preconditioner", "cg_max_iter", "cg_tol", "modal_modes",
        "modal_shift_hz", "heat_source", "t_ref", "buckling_modes",
        "load_steps", "max_nr_iter", "nr_tol", "contact_penalty", "contact_max_iter",
        "boundary_conditions", "resources", "output_dir", "overwrite",
        "vtk", "experimental", "verification", "acceptance_criteria"};
    return v;
}

inline const std::vector<std::string>& allowed_material_keys() {
    static const std::vector<std::string> v = {
        "E", "nu", "rho", "thickness", "alpha", "k", "cp", "sigma_y", "hardening_h"};
    return v;
}

inline const std::vector<std::string>& allowed_bc_keys() {
    static const std::vector<std::string> v = {
        "type", "set", "nodes", "master_nodes", "all", "dofs", "value", "components", "h", "T_inf",
        "exchange_file", "exchange_scale", "exchange_max_distance_m"};
    return v;
}

inline const std::vector<std::string>& allowed_resources_keys() {
    static const std::vector<std::string> v = {
        "profile", "threads", "memory_mb", "timeout_s", "force"};
    return v;
}

inline const std::vector<std::string>& allowed_verification_keys() {
    static const std::vector<std::string> v = {
        "residual_tolerance", "equilibrium_tolerance", "energy_tolerance"};
    return v;
}

inline std::string req_string(const json::Value& obj, const std::string& key,
                              const std::string& field) {
    const json::Value* v = obj.find(key);
    if (!v) fail(3, "schema_error", field + "." + key, "missing required property '" + key + "'");
    if (!v->is_string())
        fail(3, "schema_error", field + "." + key, "'" + key + "' must be a string");
    return v->as_string();
}

inline std::string opt_string(const json::Value& obj, const std::string& key,
                              const std::string& field, const std::string& def = "") {
    const json::Value* v = obj.find(key);
    if (!v) return def;
    if (!v->is_string())
        fail(3, "schema_error", field + "." + key, "'" + key + "' must be a string");
    return v->as_string();
}

inline double opt_number(const json::Value& obj, const std::string& key,
                         const std::string& field, double def, bool required = false) {
    const json::Value* v = obj.find(key);
    if (!v) {
        if (required)
            fail(3, "schema_error", field + "." + key, "missing required number '" + key + "'");
        return def;
    }
    if (!v->is_number())
        fail(3, "schema_error", field + "." + key, "'" + key + "' must be a number");
    return v->as_double();
}

inline long long opt_int(const json::Value& obj, const std::string& key,
                         const std::string& field, long long def, bool required = false) {
    const json::Value* v = obj.find(key);
    if (!v) {
        if (required)
            fail(3, "schema_error", field + "." + key, "missing required integer '" + key + "'");
        return def;
    }
    if (!v->is_number() || std::floor(v->as_double()) != v->as_double())
        fail(3, "schema_error", field + "." + key, "'" + key + "' must be an integer");
    return static_cast<long long>(v->as_double());
}

inline bool opt_bool(const json::Value& obj, const std::string& key,
                     const std::string& field, bool def) {
    const json::Value* v = obj.find(key);
    if (!v) return def;
    if (!v->is_bool())
        fail(3, "schema_error", field + "." + key, "'" + key + "' must be true or false");
    return v->as_bool();
}

inline std::vector<double> number_array(const json::Value& v, const std::string& field) {
    if (!v.is_array())
        fail(3, "schema_error", field, "'" + field + "' must be an array of numbers");
    std::vector<double> out;
    for (size_t i = 0; i < v.arr_val.size(); ++i) {
        if (!v.arr_val[i].is_number())
            fail(3, "schema_error", field + "[" + std::to_string(i) + "]",
                 "array entries must be numbers");
        out.push_back(v.arr_val[i].as_double());
    }
    return out;
}

inline std::vector<int> int_array(const json::Value& v, const std::string& field) {
    if (!v.is_array())
        fail(3, "schema_error", field, "'" + field + "' must be an array of integers");
    std::vector<int> out;
    for (size_t i = 0; i < v.arr_val.size(); ++i) {
        const auto& e = v.arr_val[i];
        if (!e.is_number() || std::floor(e.as_double()) != e.as_double())
            fail(3, "schema_error", field + "[" + std::to_string(i) + "]",
                 "array entries must be integers");
        out.push_back(static_cast<int>(e.as_double()));
    }
    return out;
}

struct AcceptanceLimit {
    std::string id;
    std::string metric;
    std::string op;
    double value = 0.0;
    std::string field;
};

struct BCSpec {
    std::string type;
    std::string set_name;
    std::vector<int> nodes;
    std::vector<int> master_nodes;
    bool all = false;
    std::vector<int> dofs;
    bool has_dofs = false;
    double value = 0.0;
    bool has_value = false;
    std::vector<double> components;
    double h = 0.0;
    double T_inf = 0.0;
    std::string field;
    bool value_converted = false;
    double original_value = 0.0;
    bool components_converted = false;
    std::vector<double> original_components;
    std::string exchange_file;
    std::string resolved_exchange_file;
    std::string exchange_hash;
    std::string exchange_source_solver;
    std::string exchange_surface_name;
    double exchange_scale = 1.0;
    double exchange_max_distance_m = 0.05;
};

struct Job {
    std::filesystem::path path;
    std::filesystem::path dir;
    std::filesystem::path mesh_path;
    std::filesystem::path output_dir;
    std::string name;
    int schema_version = SCHEMA_VERSION;
    std::string analysis;
    std::string mesh_format;
    std::string mesh_arg;

    Material material;
    std::vector<std::pair<std::string, Material>> volume_materials;
    PlaneType plane = PlaneType::STRESS;
    IntegrationType integration = IntegrationType::FULL;
    BCEnforcement bc_mode = BCEnforcement::ELIMINATION;
    LinearSolverType solver = LinearSolverType::AUTO;
    std::string solver_backend = "builtin";
    preconditioners::PreconditionerType prec = preconditioners::PreconditionerType::JACOBI;
    int cg_max_iter = 10000;
    double cg_tol = 1e-10;
    int modal_modes = 10;
    double modal_shift_hz = 0.0;
    double heat_source = 0.0;
    double t_ref = 293.15;
    int buckling_modes = 5;
    int load_steps = 5;
    int max_nr_iter = 25;
    double nr_tol = 1e-6;
    double contact_penalty = 1e8;
    int contact_max_iter = 20;
    bool vtk = true;
    bool overwrite = false;
    bool experimental = false;

    bool has_residual_tol = false;
    double residual_tol = 0.0;
    bool has_equilibrium_tol = false;
    double equilibrium_tol = 0.0;
    bool has_energy_tol = false;
    double energy_tol = 0.0;

    runtime::Profile profile = runtime::Profile::BALANCED;
    int threads = 0;
    int memory_budget_mb = 0;
    double wall_timeout_s = 0.0;
    bool force_budget = false;

    std::vector<BCSpec> bcs;
    std::vector<std::string> warnings;

    bool has_acceptance = false;
    std::string acceptance_source;
    std::vector<AcceptanceLimit> acceptance_limits;

    std::string units_declared = "SI";   // as supplied in the job
    std::string unit_system = "SI";      // canonical: SI or mm-t-s
    double unit_length_scale = 1.0;      // user unit to m
    double unit_force_scale = 1.0;       // user unit to N
    double unit_stress_scale = 1.0;      // user unit to Pa
    double unit_density_scale = 1.0;     // user unit to kg/m3
    Material original_material;
    std::vector<std::pair<std::string, Material>> original_volume_materials;

    bool non_si_units() const { return unit_system != "SI"; }
};

inline Material parse_material(const json::Value& obj, const std::string& field,
                               const Material& base) {
    check_object(obj, field);
    check_allowed(obj, field, allowed_material_keys());
    Material m = base;
    if (obj.contains("E")) m.E = opt_number(obj, "E", field, m.E, true);
    if (obj.contains("nu")) m.nu = opt_number(obj, "nu", field, m.nu, true);
    if (obj.contains("rho")) m.rho = opt_number(obj, "rho", field, m.rho);
    if (obj.contains("thickness")) m.t = opt_number(obj, "thickness", field, m.t);
    if (obj.contains("alpha")) m.alpha = opt_number(obj, "alpha", field, m.alpha);
    if (obj.contains("k")) m.k = opt_number(obj, "k", field, m.k);
    if (obj.contains("cp")) m.cp = opt_number(obj, "cp", field, m.cp);
    if (obj.contains("sigma_y")) m.sigma_y = opt_number(obj, "sigma_y", field, m.sigma_y);
    if (obj.contains("hardening_h")) m.hardening_h = opt_number(obj, "hardening_h", field, m.hardening_h);
    return m;
}

inline std::string file_extension_lower(const std::filesystem::path& p) {
    std::string e = p.extension().string();
    std::transform(e.begin(), e.end(), e.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return e;
}

inline Job load_job(const std::string& job_path) {
    namespace fs = std::filesystem;
    Job j;
    std::error_code ec;
    fs::path raw(job_path);
    fs::path abs = fs::absolute(raw, ec);
    if (ec) abs = raw;
    j.path = abs.lexically_normal();
    j.dir = j.path.parent_path();

    if (!fs::exists(j.path)) {
        fail(7, "io_error", "job", "job file not found: " + j.path.string(),
             "pass a path to a schema v1 job JSON file");
    }

    json::Value root;
    try {
        root = json::Value::parse_file(j.path.string());
    } catch (const json::ParseError& e) {
        fail(3, "schema_error", "job", std::string("invalid JSON: ") + e.what(),
             "fix the JSON syntax at the reported line and column");
    } catch (const std::exception& e) {
        fail(7, "io_error", "job", e.what());
    }
    if (!root.is_object()) {
        fail(3, "schema_error", "job", "job JSON must be an object",
             "see schema/job-v1.schema.json");
    }
    check_allowed(root, "job", allowed_job_keys());

    const long long sv = opt_int(root, "schema_version", "job", 0, true);
    if (sv != SCHEMA_VERSION) {
        fail(3, "schema_error", "job.schema_version",
             "unsupported schema_version " + std::to_string(sv),
             "this CLI supports schema_version " + std::to_string(SCHEMA_VERSION));
    }

    j.name = req_string(root, "name", "job");
    if (j.name.empty() || j.name.find('/') != std::string::npos ||
        j.name.find('\\') != std::string::npos || j.name == "." || j.name == "..") {
        fail(3, "schema_error", "job.name",
             "name must be a non-empty file-name-safe string (no path separators)",
             "use letters, digits, dots, underscores or hyphens");
    }

    j.mesh_arg = req_string(root, "mesh", "job");
    if (j.mesh_arg.empty())
        fail(3, "schema_error", "job.mesh", "mesh path must not be empty");
    fs::path mesh_raw(j.mesh_arg);
    j.mesh_path = (mesh_raw.is_absolute() ? mesh_raw : (j.dir / mesh_raw)).lexically_normal();
    j.mesh_format = file_extension_lower(j.mesh_path);

    const std::string units = req_string(root, "units", "job");
    std::string units_l = units;
    std::transform(units_l.begin(), units_l.end(), units_l.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    j.units_declared = units;
    if (units_l == "si") {
        j.unit_system = "SI";
        j.unit_length_scale = 1.0;
        j.unit_force_scale = 1.0;
        j.unit_stress_scale = 1.0;
        j.unit_density_scale = 1.0;
    } else if (units_l == "mm-t-s") {
        j.unit_system = "mm-t-s";
        j.unit_length_scale = 1.0e-3;   // mm -> m
        j.unit_force_scale = 1.0;       // N = t*mm/s^2 -> N numerically equal
        j.unit_stress_scale = 1.0e6;    // MPa -> Pa
        j.unit_density_scale = 1.0e12;  // t/mm3 -> kg/m3
    } else {
        fail(3, "schema_error", "job.units",
             "unsupported units '" + units + "'",
             "use \"SI\" (m, kg, s, N, Pa, K) or \"mm-t-s\" "
             "(mm, tonne, s, N, MPa, t/mm3; static and modal only)");
    }

    j.analysis = req_string(root, "analysis", "job");
    const registry::AnalysisCapability* cap = registry::find_analysis(j.analysis);
    if (!cap) {
        fail(4, "validation_error", "job.analysis",
             "unsupported analysis '" + j.analysis + "'",
             "supported analyses: static, modal, thermal; run capabilities for the full registry");
    }
    if (!cap->callable) {
        fail(4, "not_supported", "job.analysis",
             "analysis '" + j.analysis + "' is registered as " + cap->maturity +
                 " and is not supported by this contract",
             cap->not_supported_reason.empty() ? "use a callable analysis from capabilities" :
                                                  cap->not_supported_reason);
    }
    if (j.non_si_units() && (j.analysis == "thermal" || j.analysis == "thermoelastic")) {
        fail(4, "validation_error", "job.units",
             "unit system '" + units + "' is not supported for " + j.analysis + " analysis",
             "convert thermal geometry and properties to SI (m, kg, s, W, Pa, K) "
             "and set \"units\": \"SI\"; mm-t-s supports static, modal and buckling only");
    }

    const json::Value* mat = root.find("material");
    if (!mat) {
        fail(3, "schema_error", "job.material", "missing required property 'material'",
             "provide at least E and nu for structural analyses, or k/thickness for thermal");
    }
    j.material = parse_material(*mat, "job.material", Material::steel());
    j.original_material = j.material;
    if (j.non_si_units()) {
        for (const char* key : {"E", "nu", "rho", "thickness"}) {
            if (!mat->contains(key)) {
                fail(3, "schema_error", std::string("job.material.") + key,
                     std::string("declared units '") + units + "' require explicit '" + key + "'",
                     "supply E (MPa), nu, rho (t/mm3) and thickness (mm) explicitly so conversion is unambiguous");
            }
        }
        j.material.E = j.original_material.E * j.unit_stress_scale;
        j.material.rho = j.original_material.rho * j.unit_density_scale;
        j.material.t = j.original_material.t * j.unit_length_scale;
        j.material.sigma_y = j.original_material.sigma_y * j.unit_stress_scale;
        j.material.hardening_h = j.original_material.hardening_h * j.unit_stress_scale;
    }
    if (j.analysis == "static" || j.analysis == "modal" || j.analysis == "buckling" ||
        j.analysis == "plasticity" || j.analysis == "contact" || j.analysis == "nonlinear") {
        if (!mat->contains("E") || !mat->contains("nu")) {
            fail(3, "schema_error", "job.material",
                 "structural analyses require 'E' (Pa) and 'nu'",
                 "add \"E\" and \"nu\" to material");
        }
        if (j.material.E <= 0.0)
            fail(4, "validation_error", "job.material.E", "E must be positive (Pa)");
        if (!(j.material.nu > -1.0 && j.material.nu < 0.5))
            fail(4, "validation_error", "job.material.nu", "nu must be between -1 and 0.5");
        if (j.material.rho <= 0.0)
            fail(4, "validation_error", "job.material.rho", "rho must be positive (kg/m3)");
        if (j.analysis == "plasticity" && j.material.sigma_y <= 0.0)
            fail(4, "validation_error", "job.material.sigma_y", "sigma_y must be positive (Pa)");
        if (j.analysis == "plasticity" && j.material.hardening_h < 0.0)
            fail(4, "validation_error", "job.material.hardening_h", "hardening_h must be >= 0");
    } else if (j.analysis == "thermal") {
        if (!mat->contains("k"))
            fail(3, "schema_error", "job.material", "thermal analysis requires 'k' (W/mK)");
        if (!mat->contains("thickness"))
            fail(3, "schema_error", "job.material",
                 "thermal analysis requires 'thickness' (m, 2D) or a positive placeholder for 3D");
        if (j.material.k <= 0.0)
            fail(4, "validation_error", "job.material.k", "k must be positive (W/mK)");
        if (j.material.t <= 0.0)
            fail(4, "validation_error", "job.material.thickness", "thickness must be positive (m)");
    } else if (j.analysis == "thermoelastic") {
        if (!mat->contains("E") || !mat->contains("nu") || !mat->contains("k") || !mat->contains("alpha")) {
            fail(3, "schema_error", "job.material",
                 "thermoelastic analysis requires 'E', 'nu', 'k' (W/mK) and 'alpha' (1/K)");
        }
        if (j.material.E <= 0.0)
            fail(4, "validation_error", "job.material.E", "E must be positive (Pa)");
        if (!(j.material.nu > -1.0 && j.material.nu < 0.5))
            fail(4, "validation_error", "job.material.nu", "nu must be between -1 and 0.5");
        if (j.material.k <= 0.0)
            fail(4, "validation_error", "job.material.k", "k must be positive (W/mK)");
        if (j.material.alpha <= 0.0)
            fail(4, "validation_error", "job.material.alpha", "alpha must be positive (1/K)");
    }

    const json::Value* vm = root.find("volume_materials");
    if (vm) {
        check_object(*vm, "job.volume_materials");
        for (const auto& kv : vm->obj_val) {
            const std::string f = "job.volume_materials." + kv.first;
            Material m = parse_material(kv.second, f, Material::steel());
            const json::Value& mo = kv.second;
            if ((j.analysis == "static" || j.analysis == "modal") &&
                (!mo.contains("E") || !mo.contains("nu")))
                fail(3, "schema_error", f, "material override requires 'E' and 'nu'");
            if (j.analysis == "thermal" && !mo.contains("k"))
                fail(3, "schema_error", f, "thermal material override requires 'k'");
            j.original_volume_materials.emplace_back(kv.first, m);
            if (j.non_si_units()) {
                for (const char* key : {"E", "nu", "rho", "thickness"}) {
                    if (!mo.contains(key)) {
                        fail(3, "schema_error", f + "." + key,
                             std::string("declared units '") + units + "' require explicit '" + key + "'",
                             "supply E (MPa), nu, rho (t/mm3) and thickness (mm) explicitly so conversion is unambiguous");
                    }
                }
                m.E = m.E * j.unit_stress_scale;
                m.rho = m.rho * j.unit_density_scale;
                m.t = m.t * j.unit_length_scale;
            }
            j.volume_materials.emplace_back(kv.first, m);
        }
    }

    const std::string plane_s = opt_string(root, "plane", "job", "stress");
    if (plane_s == "stress") j.plane = PlaneType::STRESS;
    else if (plane_s == "strain") j.plane = PlaneType::STRAIN;
    else fail(3, "schema_error", "job.plane", "unknown plane '" + plane_s + "'",
              allowed_hint({"stress", "strain"}));

    const std::string integ_s = opt_string(root, "integration", "job", "full");
    if (integ_s == "full") j.integration = IntegrationType::FULL;
    else if (integ_s == "sri") j.integration = IntegrationType::SRI;
    else if (integ_s == "bbar") j.integration = IntegrationType::BBAR;
    else fail(3, "schema_error", "job.integration", "unknown integration '" + integ_s + "'",
              allowed_hint({"full", "sri", "bbar"}));

    const std::string bc_s = opt_string(root, "bc", "job", "elim");
    if (bc_s == "elim") j.bc_mode = BCEnforcement::ELIMINATION;
    else if (bc_s == "penalty") j.bc_mode = BCEnforcement::PENALTY;
    else fail(3, "schema_error", "job.bc", "unknown bc '" + bc_s + "'",
              allowed_hint({"elim", "penalty"}));

    const std::string solver_s = opt_string(root, "solver", "job", "auto");
    if (solver_s == "auto") j.solver = LinearSolverType::AUTO;
    else if (solver_s == "cholesky") j.solver = LinearSolverType::CHOLESKY_DENSE;
    else if (solver_s == "eigen") j.solver = LinearSolverType::EIGEN_LDLT;
    else if (solver_s == "cg") j.solver = LinearSolverType::CG;
    else fail(3, "schema_error", "job.solver", "unknown solver '" + solver_s + "'",
              allowed_hint({"auto", "cholesky", "eigen", "cg"}));

    j.solver_backend = opt_string(root, "solver_backend", "job", "builtin");
    if (j.solver_backend != "builtin") {
        if (j.analysis != "static") {
            fail(4, "validation_error", "job.solver_backend",
                 "solver_backend '" + j.solver_backend + "' is supported for static analysis only",
                 "omit solver_backend or use builtin for " + j.analysis + " analysis");
        }
        if (!solver_backend::available(j.solver_backend)) {
            std::vector<std::string> avail = {"builtin"};
            for (const auto& info : solver_backend::list()) avail.push_back(info.name);
            fail(4, "validation_error", "job.solver_backend",
                 "solver backend '" + j.solver_backend + "' is not available in this build",
                 "available backends: " + list_keys(avail));
        }
    }

    const std::string prec_s = opt_string(root, "preconditioner", "job", "jacobi");
    if (prec_s == "jacobi") j.prec = preconditioners::PreconditionerType::JACOBI;
    else if (prec_s == "ssor") j.prec = preconditioners::PreconditionerType::SSOR;
    else if (prec_s == "ic0") j.prec = preconditioners::PreconditionerType::IC0;
    else if (prec_s == "block") j.prec = preconditioners::PreconditionerType::BLOCK_JACOBI;
    else if (prec_s == "amg") j.prec = preconditioners::PreconditionerType::AMG;
    else fail(3, "schema_error", "job.preconditioner", "unknown preconditioner '" + prec_s + "'",
              allowed_hint({"jacobi", "ssor", "ic0", "block", "amg"}));

    j.cg_max_iter = static_cast<int>(opt_int(root, "cg_max_iter", "job", 10000));
    if (j.cg_max_iter <= 0)
        fail(3, "schema_error", "job.cg_max_iter", "cg_max_iter must be positive");
    j.cg_tol = opt_number(root, "cg_tol", "job", 1e-10);
    if (j.cg_tol <= 0.0)
        fail(3, "schema_error", "job.cg_tol", "cg_tol must be positive");
    j.modal_modes = static_cast<int>(opt_int(root, "modal_modes", "job", 10));
    if (j.modal_modes <= 0 || j.modal_modes > 1000)
        fail(3, "schema_error", "job.modal_modes", "modal_modes must be in 1..1000");
    j.modal_shift_hz = opt_number(root, "modal_shift_hz", "job", 0.0);
    if (!std::isfinite(j.modal_shift_hz) || j.modal_shift_hz < 0.0)
        fail(3, "schema_error", "job.modal_shift_hz",
             "modal_shift_hz must be finite and non-negative",
             "omit it or use a shift below the lowest natural frequency; default 0 is safe");
    j.heat_source = opt_number(root, "heat_source", "job", 0.0);
    j.t_ref = opt_number(root, "t_ref", "job", 293.15);
    if (!std::isfinite(j.t_ref))
        fail(3, "schema_error", "job.t_ref", "t_ref must be finite");
    j.buckling_modes = static_cast<int>(opt_int(root, "buckling_modes", "job", 5));
    if (j.buckling_modes <= 0 || j.buckling_modes > 100)
        fail(3, "schema_error", "job.buckling_modes", "buckling_modes must be in 1..100");
    j.load_steps = static_cast<int>(opt_int(root, "load_steps", "job", 5));
    if (j.load_steps <= 0 || j.load_steps > 200)
        fail(3, "schema_error", "job.load_steps", "load_steps must be in 1..200");
    j.max_nr_iter = static_cast<int>(opt_int(root, "max_nr_iter", "job", 25));
    if (j.max_nr_iter <= 0 || j.max_nr_iter > 200)
        fail(3, "schema_error", "job.max_nr_iter", "max_nr_iter must be in 1..200");
    j.nr_tol = opt_number(root, "nr_tol", "job", 1e-6);
    if (!std::isfinite(j.nr_tol) || j.nr_tol <= 0.0)
        fail(3, "schema_error", "job.nr_tol", "nr_tol must be positive");
    j.contact_penalty = opt_number(root, "contact_penalty", "job", 1e8);
    if (!std::isfinite(j.contact_penalty) || j.contact_penalty <= 0.0)
        fail(3, "schema_error", "job.contact_penalty", "contact_penalty must be positive");
    j.contact_max_iter = static_cast<int>(opt_int(root, "contact_max_iter", "job", 20));
    if (j.contact_max_iter <= 0 || j.contact_max_iter > 100)
        fail(3, "schema_error", "job.contact_max_iter", "contact_max_iter must be in 1..100");

    j.vtk = opt_bool(root, "vtk", "job", true);
    j.overwrite = opt_bool(root, "overwrite", "job", false);
    j.experimental = opt_bool(root, "experimental", "job", false);

    if (const json::Value* ver = root.find("verification")) {
        check_object(*ver, "job.verification");
        check_allowed(*ver, "job.verification", allowed_verification_keys());
        if (ver->contains("residual_tolerance")) {
            j.has_residual_tol = true;
            j.residual_tol = opt_number(*ver, "residual_tolerance", "job.verification", 0.0, true);
            if (!(j.residual_tol > 0.0))
                fail(4, "validation_error", "job.verification.residual_tolerance",
                     "residual_tolerance must be positive");
        }
        if (ver->contains("equilibrium_tolerance")) {
            j.has_equilibrium_tol = true;
            j.equilibrium_tol = opt_number(*ver, "equilibrium_tolerance", "job.verification", 0.0, true);
            if (!(j.equilibrium_tol > 0.0))
                fail(4, "validation_error", "job.verification.equilibrium_tolerance",
                     "equilibrium_tolerance must be positive");
        }
        if (ver->contains("energy_tolerance")) {
            j.has_energy_tol = true;
            j.energy_tol = opt_number(*ver, "energy_tolerance", "job.verification", 0.0, true);
            if (!(j.energy_tol > 0.0))
                fail(4, "validation_error", "job.verification.energy_tolerance",
                     "energy_tolerance must be positive");
        }
    }

    std::string out_arg = opt_string(root, "output_dir", "job", "");
    if (out_arg.empty()) out_arg = "runs/" + j.name;
    fs::path out_raw(out_arg);
    j.output_dir = (out_raw.is_absolute() ? out_raw : (j.dir / out_raw)).lexically_normal();

    if (const json::Value* ac = root.find("acceptance_criteria")) {
        check_object(*ac, "job.acceptance_criteria");
        check_allowed(*ac, "job.acceptance_criteria", {"source", "limits"});
        j.has_acceptance = true;
        j.acceptance_source = opt_string(*ac, "source", "job.acceptance_criteria",
                                         "job acceptance_criteria");
        const json::Value* limits = ac->find("limits");
        if (!limits || !limits->is_array() || limits->arr_val.empty()) {
            fail(3, "schema_error", "job.acceptance_criteria.limits",
                 "acceptance_criteria.limits must be a non-empty array");
        }
        for (size_t i = 0; i < limits->arr_val.size(); ++i) {
            const std::string f = "job.acceptance_criteria.limits[" + std::to_string(i) + "]";
            const json::Value& lim = limits->arr_val[i];
            check_object(lim, f);
            check_allowed(lim, f, {"id", "metric", "op", "value"});
            AcceptanceLimit al;
            al.field = f;
            al.metric = req_string(lim, "metric", f);
            al.op = req_string(lim, "op", f);
            if (al.op != "<=" && al.op != ">=" && al.op != "<" && al.op != ">") {
                fail(3, "schema_error", f + ".op", "unknown acceptance operator '" + al.op + "'",
                     allowed_hint({"<=", ">=", "<", ">"}));
            }
            al.value = opt_number(lim, "value", f, 0.0, true);
            al.id = opt_string(lim, "id", f, al.metric + "_" + std::to_string(i));
            if (!std::isfinite(al.value)) {
                fail(3, "schema_error", f + ".value", "acceptance limit must be finite");
            }
            j.acceptance_limits.push_back(std::move(al));
        }
    }

    const json::Value* res = root.find("resources");
    if (res) {
        check_object(*res, "job.resources");
        check_allowed(*res, "job.resources", allowed_resources_keys());
        const std::string p = opt_string(*res, "profile", "job.resources", "balanced");
        if (!runtime::parse_profile(p, j.profile))
            fail(3, "schema_error", "job.resources.profile", "unknown profile '" + p + "'",
                 allowed_hint({"eco", "balanced", "max"}));
        j.threads = static_cast<int>(opt_int(*res, "threads", "job.resources", 0));
        if (j.threads < 0 || j.threads > 1024)
            fail(3, "schema_error", "job.resources.threads", "threads must be 0 (profile default) or 1..1024");
        j.memory_budget_mb = static_cast<int>(opt_int(*res, "memory_mb", "job.resources", 0));
        if (j.memory_budget_mb != 0 && j.memory_budget_mb < 64)
            fail(3, "schema_error", "job.resources.memory_mb", "memory_mb must be 0 or at least 64");
        j.wall_timeout_s = opt_number(*res, "timeout_s", "job.resources", 0.0);
        if (j.wall_timeout_s < 0.0)
            fail(3, "schema_error", "job.resources.timeout_s", "timeout_s must be > 0");
        j.force_budget = opt_bool(*res, "force", "job.resources", false);
    }

    const json::Value* bcs = root.find("boundary_conditions");
    if (bcs) {
        if (!bcs->is_array())
            fail(3, "schema_error", "job.boundary_conditions",
                 "boundary_conditions must be an array");
        for (size_t i = 0; i < bcs->arr_val.size(); ++i) {
            const std::string field = "job.boundary_conditions[" + std::to_string(i) + "]";
            const json::Value& b = bcs->arr_val[i];
            check_object(b, field);
            check_allowed(b, field, allowed_bc_keys());
            BCSpec spec;
            spec.field = field;
            spec.type = req_string(b, "type", field);
            const int type_count = (spec.type == "constraint") + (spec.type == "force") +
                                   (spec.type == "pressure") + (spec.type == "traction") +
                                   (spec.type == "temperature") + (spec.type == "heat_flux") +
                                   (spec.type == "surface_flux") + (spec.type == "convection") +
                                   (spec.type == "contact_pair");
            if (type_count == 0) {
                fail(3, "schema_error", field + ".type",
                     "unknown boundary condition type '" + spec.type + "'",
                     allowed_hint({"constraint", "force", "pressure", "traction", "temperature",
                                   "heat_flux", "surface_flux", "convection", "contact_pair"}));
            }
            spec.set_name = opt_string(b, "set", field, "");
            spec.all = opt_bool(b, "all", field, false);
            if (const json::Value* mn = b.find("master_nodes")) {
                if (!mn->is_array() || mn->arr_val.size() < 2)
                    fail(3, "schema_error", field + ".master_nodes", "master_nodes must be an array of at least 2 node indices");
                for (size_t k = 0; k < mn->arr_val.size(); ++k) {
                    const auto& item = mn->arr_val[k];
                    if (!item.is_number())
                        fail(3, "schema_error", field + ".master_nodes", "master_nodes entries must be integers");
                    spec.master_nodes.push_back(static_cast<int>(item.as_int()));
                }
            }
            const json::Value* nv = b.find("nodes");
            if (nv) spec.nodes = int_array(*nv, field + ".nodes");
            int selectors = (!spec.set_name.empty()) + (!spec.nodes.empty()) + (spec.all ? 1 : 0);
            if (selectors == 0) {
                fail(3, "schema_error", field,
                     "boundary condition needs a selector: \"set\", \"nodes\", or \"all\": true");
            }
            if (selectors > 1) {
                fail(3, "schema_error", field,
                     "use exactly one selector: \"set\", \"nodes\", or \"all\": true");
            }
            if (b.find("dofs")) {
                spec.dofs = int_array(b.at("dofs"), field + ".dofs");
                spec.has_dofs = true;
            }
            if (b.find("value")) {
                const json::Value& vv = b.at("value");
                if (vv.is_number()) {
                    spec.value = vv.as_double();
                    spec.has_value = true;
                } else if (vv.is_array()) {
                    spec.components = number_array(vv, field + ".value");
                } else {
                    fail(3, "schema_error", field + ".value",
                         "'value' must be a number or an array of numbers");
                }
            }
            if (b.find("components")) {
                if (!spec.components.empty())
                    fail(3, "schema_error", field,
                         "use either 'value' as an array or 'components', not both");
                spec.components = number_array(b.at("components"), field + ".components");
            }
            spec.h = opt_number(b, "h", field, 0.0);
            spec.exchange_file = opt_string(b, "exchange_file", field, "");
            spec.exchange_scale = opt_number(b, "exchange_scale", field, 1.0);
            spec.exchange_max_distance_m = opt_number(b, "exchange_max_distance_m", field, 0.05);
            if (!spec.exchange_file.empty()) {
                fs::path ex_raw(spec.exchange_file);
                fs::path ex_resolved = (ex_raw.is_absolute() ? ex_raw : (j.dir / ex_raw)).lexically_normal();
                spec.resolved_exchange_file = ex_resolved.string();
                try {
                    auto bundle = surface_exchange::load_bundle(spec.resolved_exchange_file);
                    spec.exchange_hash = bundle.computed_hash;
                    spec.exchange_source_solver = bundle.source_solver;
                    spec.exchange_surface_name = bundle.surface_name;
                } catch (...) {
                    // Deferred to validate_job for structured error reporting.
                }
            }
            if (spec.type == "convection" && !b.find("T_inf") && spec.exchange_file.empty()) {
                fail(3, "schema_error", field + ".T_inf",
                     "convection boundary condition requires 'T_inf' (K) or 'exchange_file'",
                     "add \"T_inf\" or \"exchange_file\" to the boundary condition");
            }
            spec.T_inf = opt_number(b, "T_inf", field, 0.0);
            if (j.non_si_units()) {
                if (spec.type == "constraint") {
                    spec.original_value = spec.value;
                    spec.value_converted = true;
                    spec.value *= j.unit_length_scale;
                } else if (spec.type == "pressure") {
                    spec.original_value = spec.value;
                    spec.value_converted = true;
                    spec.value *= j.unit_stress_scale;
                } else if (spec.type == "traction") {
                    if (!spec.components.empty()) {
                        spec.original_components = spec.components;
                        spec.components_converted = true;
                        for (double& c : spec.components) c *= j.unit_stress_scale;
                    }
                }
            }
            j.bcs.push_back(std::move(spec));
        }
    }

    return j;
}

// ------------------------------------------------------------------
// Mesh loading
// ------------------------------------------------------------------
inline Mesh load_mesh(const Job& j) {
    namespace fs = std::filesystem;
    if (!fs::exists(j.mesh_path)) {
        fail(7, "io_error", "job.mesh", "mesh file not found: " + j.mesh_path.string(),
             "mesh paths in job JSON are resolved relative to the job file directory");
    }
    try {
        Mesh m;
        if (j.mesh_format == ".msh") m = gmsh_io::load_msh(j.mesh_path.string());
        else if (j.mesh_format == ".json") m = mesh::load_json(j.mesh_path.string());
        else {
            fail(4, "validation_error", "job.mesh",
                 "unsupported mesh format '" + j.mesh_format + "'",
                 "supported extensions: .msh (Gmsh ASCII v4.x) and .json (2D quad mesh)");
        }
        if (j.unit_length_scale != 1.0) {
            for (auto& n : m.nodes) {
                n.x *= j.unit_length_scale;
                n.y *= j.unit_length_scale;
                n.z *= j.unit_length_scale;
            }
        }
        return m;
    } catch (const JobException&) {
        throw;
    } catch (const std::exception& e) {
        fail(4, "mesh_error", "job.mesh",
             "failed to load mesh '" + j.mesh_path.string() + "': " + e.what(),
             "supported formats: Gmsh ASCII v4.1 .msh (T3, T4, H8, T10) and 2D quad .json");
    }
}

inline std::string element_summary(const Mesh& m) {
    std::vector<std::string> parts;
    auto add = [&](const char* name, int n) {
        if (n > 0) parts.push_back(std::string(name) + "=" + std::to_string(n));
    };
    add("Q4", m.num_quads());
    add("Q8", m.num_quad8s());
    add("T3", m.num_tris());
    add("Bar", m.num_bars());
    add("T4", m.num_tets());
    add("H8", m.num_hexes());
    add("T10", m.num_tet10s());
    if (parts.empty()) return "none (no supported elements found)";
    std::string s;
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i) s += ", ";
        s += parts[i];
    }
    return s;
}

inline long long element_count(const Mesh& m) {
    return static_cast<long long>(m.num_quads()) + m.num_quad8s() + m.num_tris() +
           m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
}

inline json::Value mesh_info_json(const Mesh& m, const Job* j = nullptr) {
    json::Value info = json::Value::object();
    if (j) {
        info.set("path", json::Value::string(j->mesh_path.string()));
        info.set("format", json::Value::string(j->mesh_format.empty() ? "unknown" : j->mesh_format));
    }
    info.set("dimension", json::Value::number(m.effective_dim()));
    info.set("nodes", json::Value::number(m.num_nodes()));

    long long elems = static_cast<long long>(m.num_quads()) + m.num_quad8s() +
                      m.num_tris() + m.num_bars() + m.num_hexes() +
                      m.num_tets() + m.num_tet10s();
    info.set("elements", json::Value::number(static_cast<double>(elems)));
    info.set("dofs", json::Value::number(m.num_dofs()));

    json::Value by_type = json::Value::object();
    if (m.num_quads() > 0) by_type.set("Q4", json::Value::number(m.num_quads()));
    if (m.num_quad8s() > 0) by_type.set("Q8", json::Value::number(m.num_quad8s()));
    if (m.num_tris() > 0) by_type.set("T3", json::Value::number(m.num_tris()));
    if (m.num_bars() > 0) by_type.set("Bar", json::Value::number(m.num_bars()));
    if (m.num_tets() > 0) by_type.set("T4", json::Value::number(m.num_tets()));
    if (m.num_hexes() > 0) by_type.set("H8", json::Value::number(m.num_hexes()));
    if (m.num_tet10s() > 0) by_type.set("T10", json::Value::number(m.num_tet10s()));
    info.set("elements_by_type", std::move(by_type));

    if (m.num_nodes() > 0) {
        double xmin = m.nodes[0].x, xmax = m.nodes[0].x;
        double ymin = m.nodes[0].y, ymax = m.nodes[0].y;
        double zmin = m.nodes[0].z, zmax = m.nodes[0].z;
        for (const auto& n : m.nodes) {
            xmin = std::min(xmin, n.x); xmax = std::max(xmax, n.x);
            ymin = std::min(ymin, n.y); ymax = std::max(ymax, n.y);
            zmin = std::min(zmin, n.z); zmax = std::max(zmax, n.z);
        }
        json::Value bmin = json::Value::array();
        bmin.push(json::Value::number(xmin));
        bmin.push(json::Value::number(ymin));
        bmin.push(json::Value::number(zmin));
        json::Value bmax = json::Value::array();
        bmax.push(json::Value::number(xmax));
        bmax.push(json::Value::number(ymax));
        bmax.push(json::Value::number(zmax));
        json::Value box = json::Value::object();
        box.set("min", std::move(bmin));
        box.set("max", std::move(bmax));
        info.set("bounding_box", std::move(box));
    }

    auto set_counts = [](const auto& map) {
        json::Value out = json::Value::object();
        for (const auto& kv : map) {
            out.set(kv.first, json::Value::number(static_cast<double>(kv.second.size())));
        }
        return out;
    };
    json::Value sets = json::Value::object();
    sets.set("node_sets", set_counts(m.node_sets));
    sets.set("surface_sets", set_counts(m.surface_sets));
    sets.set("volume_sets", set_counts(m.volume_sets));
    info.set("physical_sets", std::move(sets));
    if (!m.skipped_element_counts.empty()) {
        json::Value sk = json::Value::object();
        for (const auto& kv : m.skipped_element_counts)
            sk.set("type_" + std::to_string(kv.first), json::Value::number(static_cast<double>(kv.second)));
        info.set("skipped_elements", std::move(sk));
    }
    if (!m.loader_warnings.empty()) {
        json::Value lw = json::Value::array();
        for (const auto& w : m.loader_warnings) lw.push(json::Value::string(w));
        info.set("loader_warnings", std::move(lw));
    }
    return info;
}

inline std::vector<std::string> sorted_string_keys(const auto& map) {
    std::vector<std::string> keys;
    keys.reserve(map.size());
    for (const auto& kv : map) keys.push_back(kv.first);
    std::sort(keys.begin(), keys.end());
    return keys;
}

inline std::vector<std::string> scaffold_analysis_options(const Mesh& m) {
    std::vector<std::string> opts;
    const long long supported =
        static_cast<long long>(m.num_quads()) + m.num_quad8s() + m.num_tris() +
        m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
    if (supported == 0) return opts;
    opts.push_back("static");
    const bool has_modal_mass = m.num_quads() > 0 || m.num_tets() > 0 || m.num_tet10s() > 0;
    const bool modal_unsupported = m.num_quad8s() > 0 || m.num_tris() > 0 ||
                                   m.num_bars() > 0 || m.num_hexes() > 0;
    if (has_modal_mass && !modal_unsupported) opts.push_back("modal");
    if (m.effective_dim() == 2) {
        const long long other = static_cast<long long>(m.num_quad8s()) + m.num_tris() +
                                m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
        if (m.num_quads() > 0 && other == 0) opts.push_back("thermal");
    } else {
        const long long other = static_cast<long long>(m.num_quads()) + m.num_quad8s() +
                                m.num_tris() + m.num_bars() + m.num_hexes() + m.num_tets();
        if (m.num_tet10s() > 0 && other == 0) opts.push_back("thermal");
    }
    return opts;
}

inline json::Value build_scaffold(const Mesh& m, const std::filesystem::path& mesh_abs) {
    json::Value sc = json::Value::object();
    std::vector<std::string> options = scaffold_analysis_options(m);
    json::Value opts = json::Value::array();
    for (const auto& o : options) opts.push(json::Value::string(o));
    sc.set("analysis_options", std::move(opts));

    const int dim = m.effective_dim();
    const int n = m.num_nodes();
    std::vector<std::string> node_sets = sorted_string_keys(m.node_sets);
    std::vector<std::string> surface_sets = sorted_string_keys(m.surface_sets);
    std::vector<std::string> volume_sets = sorted_string_keys(m.volume_sets);

    json::Value sets = json::Value::object();
    auto array_of = [](const std::vector<std::string>& keys) {
        json::Value a = json::Value::array();
        for (const auto& k : keys) a.push(json::Value::string(k));
        return a;
    };
    sets.set("node", array_of(node_sets));
    sets.set("surface", array_of(surface_sets));
    sets.set("volume", array_of(volume_sets));
    sc.set("selectors", std::move(sets));

    if (options.empty() || n == 0) {
        sc.set("note", json::Value::string(
            "no supported elements; scaffold template is omitted"));
        return sc;
    }

    // Extreme-node fallback selectors for meshes without physical groups.
    int fixed_node = 0;
    int load_node = 0;
    for (int i = 1; i < n; ++i) {
        const auto& a = m.nodes[static_cast<size_t>(i)];
        const auto& f = m.nodes[static_cast<size_t>(fixed_node)];
        if (std::tie(a.x, a.y, a.z) < std::tie(f.x, f.y, f.z)) fixed_node = i;
        const auto& l = m.nodes[static_cast<size_t>(load_node)];
        if (std::tie(a.x, a.y, a.z) > std::tie(l.x, l.y, l.z)) load_node = i;
    }

    auto components_json = [&]() {
        json::Value c = json::Value::array();
        c.push(json::Value::number(0.0));
        c.push(json::Value::number(-1000.0));
        if (dim == 3) c.push(json::Value::number(0.0));
        return c;
    };

    json::Value template_job = json::Value::object();
    template_job.set("schema_version", json::Value::number(SCHEMA_VERSION));
    std::string stem = mesh_abs.stem().string();
    if (stem.empty()) stem = "job";
    template_job.set("name", json::Value::string(stem + "_static"));
    template_job.set("mesh", json::Value::string(mesh_abs.string()));
    template_job.set("units", json::Value::string("SI"));
    template_job.set("analysis", json::Value::string("static"));

    json::Value material = json::Value::object();
    material.set("E", json::Value::number(2.0e11));
    material.set("nu", json::Value::number(0.3));
    material.set("rho", json::Value::number(7800.0));
    material.set("thickness", json::Value::number(0.01));
    template_job.set("material", std::move(material));

    json::Value bcs = json::Value::array();
    json::Value constraint = json::Value::object();
    constraint.set("type", json::Value::string("constraint"));
    if (!node_sets.empty()) {
        constraint.set("set", json::Value::string(node_sets.front()));
    } else {
        json::Value ids = json::Value::array();
        ids.push(json::Value::number(fixed_node));
        constraint.set("nodes", std::move(ids));
    }
    bcs.push(std::move(constraint));

    json::Value force = json::Value::object();
    force.set("type", json::Value::string("force"));
    bool have_force_selector = false;
    if (node_sets.size() >= 2) {
        force.set("set", json::Value::string(node_sets[1]));
        have_force_selector = true;
    } else if (node_sets.size() == 1) {
        // Prefer an explicit node outside the single constraint set.
        std::unordered_set<int> constrained;
        auto it = m.node_sets.find(node_sets.front());
        if (it != m.node_sets.end()) {
            for (int id : it->second) constrained.insert(id);
        }
        int pick = -1;
        for (int i = n - 1; i >= 0; --i) {
            if (!constrained.count(i)) { pick = i; break; }
        }
        if (pick >= 0) {
            json::Value ids = json::Value::array();
            ids.push(json::Value::number(pick));
            force.set("nodes", std::move(ids));
            have_force_selector = true;
        } else {
            force.set("set", json::Value::string(node_sets.front()));
            have_force_selector = true;
        }
    } else {
        int pick = (load_node != fixed_node) ? load_node : (n > 1 ? (fixed_node + 1) % n : 0);
        json::Value ids = json::Value::array();
        ids.push(json::Value::number(pick));
        force.set("nodes", std::move(ids));
        have_force_selector = true;
    }
    if (have_force_selector) {
        force.set("components", components_json());
        bcs.push(std::move(force));
    }
    template_job.set("boundary_conditions", std::move(bcs));

    json::Value resources = json::Value::object();
    resources.set("profile", json::Value::string("balanced"));
    template_job.set("resources", std::move(resources));
    template_job.set("vtk", json::Value::boolean(false));
    sc.set("job_template", std::move(template_job));
    sc.set("note", json::Value::string(
        "replace placeholder material and loads; template uses static with discovered selectors; "
        "change analysis and boundary_conditions for modal or thermal"));
    return sc;
}

inline json::Value inspect(const std::string& mesh_path, bool scaffold = false) {
    namespace fs = std::filesystem;
    fs::path raw(mesh_path);
    fs::path abs = fs::absolute(raw).lexically_normal();
    if (!fs::exists(abs)) {
        fail(7, "io_error", "mesh", "mesh file not found: " + abs.string());
    }
    const std::string ext = file_extension_lower(abs);
    Mesh m;
    try {
        if (ext == ".msh") m = gmsh_io::load_msh(abs.string());
        else if (ext == ".json") m = mesh::load_json(abs.string());
        else fail(4, "validation_error", "mesh", "unsupported mesh format '" + ext + "'",
                  "supported extensions: .msh and .json");
    } catch (const JobException&) {
        throw;
    } catch (const std::exception& e) {
        fail(4, "mesh_error", "mesh", std::string("failed to load mesh: ") + e.what());
    }
    json::Value out = json::Value::object();
    out.set("status", json::Value::string("ok"));
    out.set("schema_version", json::Value::number(SCHEMA_VERSION));
    Job fake;
    fake.mesh_path = abs;
    fake.mesh_format = ext;
    out.set("mesh", mesh_info_json(m, &fake));
    json::Value warnings = json::Value::array();
    if (static_cast<long long>(m.num_quads()) + m.num_quad8s() + m.num_tris() +
            m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s() == 0) {
        warnings.push(json::Value::string(
            "no supported elements found; supported .msh elements: T3 (2D), T4, H8, T10"));
    }
    if (m.node_sets.empty() && m.surface_sets.empty() && m.volume_sets.empty()) {
        warnings.push(json::Value::string(
            "mesh has no physical group names; use explicit nodes arrays or add physical groups in Gmsh"));
    }
    for (const auto& w : m.loader_warnings) warnings.push(json::Value::string(w));
    out.set("warnings", std::move(warnings));
    if (scaffold) out.set("scaffold", build_scaffold(m, abs));
    return out;
}

// ------------------------------------------------------------------
// Selector resolution and BC validation
// ------------------------------------------------------------------
inline std::vector<int> node_ids_for(const Job& j, const Mesh& m, const BCSpec& bc) {
    const int n = m.num_nodes();
    if (bc.all) {
        std::vector<int> ids(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) ids[static_cast<size_t>(i)] = i;
        return ids;
    }
    if (!bc.nodes.empty()) {
        for (int id : bc.nodes) {
            if (id < 0 || id >= n) {
                fail(4, "validation_error", bc.field + ".nodes",
                     "node id " + std::to_string(id) + " is out of range",
                     "mesh has nodes 0.." + std::to_string(std::max(0, n - 1)));
            }
        }
        return bc.nodes;
    }
    auto it = m.node_sets.find(bc.set_name);
    if (it == m.node_sets.end()) {
        fail(4, "validation_error", bc.field + ".set",
             "unknown node set '" + bc.set_name + "' in " + bc.type + " boundary condition",
             map_keys_hint(m.node_sets));
    }
    if (it->second.empty()) {
        fail(4, "validation_error", bc.field + ".set",
             "node set '" + bc.set_name + "' is empty");
    }
    return it->second;
}

inline const std::vector<std::vector<int>>& faces_for(const Mesh& m, const BCSpec& bc) {
    auto it = m.surface_sets.find(bc.set_name);
    if (it == m.surface_sets.end()) {
        fail(4, "validation_error", bc.field + ".set",
             "unknown surface set '" + bc.set_name + "' in " + bc.type + " boundary condition",
             map_keys_hint(m.surface_sets));
    }
    if (it->second.empty()) {
        fail(4, "validation_error", bc.field + ".set",
             "surface set '" + bc.set_name + "' is empty");
    }
    for (size_t k = 0; k < it->second.size(); ++k) {
        const size_t nf = it->second[k].size();
        if (nf != 3 && nf != 6) {
            fail(4, "validation_error", bc.field + ".set",
                 "surface '" + bc.set_name + "' has faces with " + std::to_string(nf) +
                     " nodes; only triangular faces (3 or 6 nodes) are supported",
                 "use a T4/T10 mesh with triangular boundary faces");
        }
        for (int id : it->second[k]) {
            if (id < 0 || id >= m.num_nodes()) {
                fail(4, "validation_error", bc.field + ".set",
                     "surface set references an out-of-range node");
            }
        }
    }
    return it->second;
}

inline void validate_job(const Job& j, const Mesh& m) {
    const int dim = m.effective_dim();
    const long long total_elems =
        static_cast<long long>(m.num_quads()) + m.num_quad8s() + m.num_tris() +
        m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
    if (const auto* cap = registry::find_analysis(j.analysis)) {
        if (cap->requires_opt_in && !j.experimental) {
            fail(4, "validation_error", "job.experimental",
                 "analysis '" + j.analysis + "' is experimental and requires explicit opt-in",
                 "set \"experimental\": true in the job or pass --experimental on the CLI");
        }
    }
    if (!m.skipped_element_counts.empty() || !m.loader_warnings.empty()) {
        std::string detail;
        for (const auto& kv : m.skipped_element_counts) {
            if (!detail.empty()) detail += "; ";
            detail += "Gmsh type " + std::to_string(kv.first) + ": " + std::to_string(kv.second) + " elements";
        }
        if (!m.loader_warnings.empty()) {
            if (!detail.empty()) detail += "; ";
            for (size_t i = 0; i < m.loader_warnings.size(); ++i) {
                if (i) detail += "; ";
                detail += m.loader_warnings[i];
            }
        }
        fail(4, "validation_error", "job.mesh",
             "mesh contains unsupported or skipped elements: " + detail,
             "stable analyses fail closed when any part of the model is skipped; "
             "supported .msh elements: T3 (2D), T4, H8, T10; supported .json: 2D quads, quad8, tris, hex, tets");
    }
    if (m.num_nodes() == 0 || total_elems == 0) {
        fail(4, "validation_error", "job.mesh",
             "mesh has no supported elements (" + element_summary(m) + ")",
             "supported .msh elements: T3 (2D, no volume), T4, H8, T10; "
             "supported .json: 2D quads");
    }

    if (!j.volume_materials.empty()) {
        if (m.num_tet10s() == 0) {
            fail(4, "validation_error", "job.volume_materials",
                 "volume_materials requires a T10 mesh in schema v1");
        }
        for (const auto& kv : j.volume_materials) {
            if (m.volume_sets.find(kv.first) == m.volume_sets.end()) {
                fail(4, "validation_error", "job.volume_materials." + kv.first,
                     "unknown volume set '" + kv.first + "'",
                     map_keys_hint(m.volume_sets));
            }
        }
    }

    if (j.analysis == "static") {
        if (dim != 2 && dim != 3) {
            fail(4, "validation_error", "job.analysis", "static analysis requires a 2D or 3D mesh");
        }
    } else if (j.analysis == "modal") {
        if (j.has_equilibrium_tol || j.has_energy_tol) {
            fail(4, "validation_error", "job.verification",
                 "equilibrium_tolerance and energy_tolerance are not applicable to modal analysis",
                 "only residual_tolerance (eigenproblem residual) may be tightened for modal jobs");
        }
        const bool has_supported_mass = m.num_quads() > 0 || m.num_tets() > 0 || m.num_tet10s() > 0;
        const bool has_unsupported = m.num_quad8s() > 0 || m.num_tris() > 0 ||
                                     m.num_bars() > 0 || m.num_hexes() > 0;
        if (!has_supported_mass || has_unsupported) {
            fail(4, "validation_error", "job.analysis",
                 "modal analysis supports Q4, T4 and T10 elements only; found " +
                     element_summary(m),
                 "remesh with Q4/T4/T10 or use a static job");
        }
    } else if (j.analysis == "thermal" || j.analysis == "thermoelastic" || j.analysis == "buckling") {
        if (dim == 2) {
            const long long other = static_cast<long long>(m.num_quad8s()) + m.num_tris() +
                                    m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
            if (m.num_quads() == 0 || other != 0) {
                fail(4, "validation_error", "job.analysis",
                     "2D " + j.analysis + " analysis supports Q4 meshes only; found " + element_summary(m),
                     "use a 2D Q4 mesh or a 3D T10 mesh");
            }
        } else {
            const long long other = static_cast<long long>(m.num_quads()) + m.num_quad8s() +
                                    m.num_tris() + m.num_bars() + m.num_hexes() + m.num_tets();
            if (m.num_tet10s() == 0 || other != 0) {
                fail(4, "validation_error", "job.analysis",
                     "3D " + j.analysis + " analysis supports T10 meshes only; found " + element_summary(m),
                     "use a T10 tetrahedral mesh");
            }
        }
    } else if (j.analysis == "plasticity") {
        const long long other = static_cast<long long>(m.num_quads()) + m.num_quad8s() +
                                m.num_tris() + m.num_bars() + m.num_hexes() + m.num_tets();
        if (dim != 3 || m.num_tet10s() == 0 || other != 0) {
            fail(4, "validation_error", "job.analysis",
                 "plasticity analysis supports 3D T10 meshes only; found " + element_summary(m),
                 "use a 3D T10 tetrahedral mesh");
        }
    } else if (j.analysis == "contact" || j.analysis == "nonlinear") {
        const long long other = static_cast<long long>(m.num_quad8s()) + m.num_tris() +
                                m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
        if (dim != 2 || m.num_quads() == 0 || other != 0) {
            fail(4, "validation_error", "job.analysis",
                 j.analysis + " analysis supports 2D Q4 meshes only; found " + element_summary(m),
                 "use a 2D Q4 quad mesh");
        }
    }

    int constraint_count = 0;
    int load_count = 0;
    int contact_pair_count = 0;
    int dirichlet_or_robin_count = 0;
    for (const auto& bc : j.bcs) {
        const std::string& t = bc.type;
        const bool structural_ok = (t == "constraint" || t == "force" || t == "pressure" ||
                                    t == "traction");
        const bool thermal_ok = (t == "temperature" || t == "heat_flux" ||
                                 t == "surface_flux" || t == "convection");
        if (j.analysis == "thermal" && !thermal_ok) {
            fail(4, "validation_error", bc.field + ".type",
                 "boundary condition '" + t + "' is not valid for thermal analysis",
                 allowed_hint({"temperature", "heat_flux", "surface_flux", "convection"}));
        }
        if ((j.analysis == "static" || j.analysis == "modal" || j.analysis == "buckling" ||
             j.analysis == "plasticity" || j.analysis == "nonlinear") && !structural_ok) {
            fail(4, "validation_error", bc.field + ".type",
                 "boundary condition '" + t + "' is not valid for " + j.analysis + " analysis",
                 allowed_hint({"constraint", "force", "pressure", "traction"}));
        }
        if (j.analysis == "contact" && !structural_ok && t != "contact_pair") {
            fail(4, "validation_error", bc.field + ".type",
                 "boundary condition '" + t + "' is not valid for contact analysis",
                 allowed_hint({"constraint", "force", "contact_pair"}));
        }
        if (t == "contact_pair") {
            ++contact_pair_count;
            if (bc.master_nodes.size() < 2) {
                fail(4, "validation_error", bc.field + ".master_nodes",
                     "contact_pair requires master_nodes with at least 2 ordered node indices");
            }
            for (int mn : bc.master_nodes) {
                if (mn < 0 || mn >= m.num_nodes()) {
                    fail(4, "validation_error", bc.field + ".master_nodes",
                         "master node index out of range: " + std::to_string(mn));
                }
            }
        }
        if (j.analysis == "thermoelastic" && !structural_ok && !thermal_ok) {
            fail(4, "validation_error", bc.field + ".type",
                 "boundary condition '" + t + "' is not valid for thermoelastic analysis",
                 allowed_hint({"constraint", "force", "pressure", "traction", "temperature", "heat_flux", "surface_flux", "convection"}));
        }
        if (j.analysis == "modal" && t != "constraint") {
            fail(4, "validation_error", bc.field + ".type",
                 "modal analysis supports constraint boundary conditions only",
                 "remove loads or run a static job");
        }
        if (t == "force" || t == "pressure" || t == "traction") ++load_count;

        if (t == "pressure" || t == "traction" || t == "surface_flux" || t == "convection") {
            if (dim != 3) {
                fail(4, "validation_error", bc.field,
                     "'" + t + "' requires a 3D mesh with triangular surface faces",
                     "for 2D use force (static) or temperature/heat_flux (thermal)");
            }
            if (bc.set_name.empty()) {
                fail(3, "schema_error", bc.field + ".set",
                     "'" + t + "' requires a \"set\" naming a surface physical group",
                     map_keys_hint(m.surface_sets));
            }
            (void)faces_for(m, bc);
        } else {
            (void)node_ids_for(j, m, bc);
        }

        if (!bc.exchange_file.empty()) {
            const bool supported_ex =
                (t == "pressure" || t == "traction" || t == "temperature" ||
                 t == "heat_flux" || t == "surface_flux" || t == "convection");
            if (!supported_ex) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange_file is not supported for boundary condition type '" + t + "'",
                     "use exchange_file on pressure, traction, temperature, heat_flux, surface_flux, or convection");
            }
            if (j.unit_system != "SI") {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange_file requires job.units == \"SI\"",
                     "set \"units\": \"SI\" when importing fsi-cht-exchange-v1 bundles");
            }
            if (!std::isfinite(bc.exchange_scale)) {
                fail(3, "schema_error", bc.field + ".exchange_scale",
                     "exchange_scale must be finite");
            }
            if (!(bc.exchange_max_distance_m > 0.0) || !std::isfinite(bc.exchange_max_distance_m)) {
                fail(3, "schema_error", bc.field + ".exchange_max_distance_m",
                     "exchange_max_distance_m must be > 0");
            }
            surface_exchange::ExchangeBundle bundle;
            try {
                bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
            } catch (const std::exception& e) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     std::string("invalid exchange bundle: ") + e.what(),
                     "ensure the path points to a valid fsi-cht-exchange-v1 manifest.json or directory");
            }
            if (t == "pressure" && bundle.pressure_pa.empty()) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange bundle does not contain fields.pressure_pa required for pressure BC");
            } else if (t == "traction" && bundle.traction_pa.empty()) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange bundle does not contain fields.traction_pa required for traction BC");
            } else if (t == "temperature" && bundle.temperature_k.empty()) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange bundle does not contain fields.temperature_k required for temperature BC");
            } else if ((t == "heat_flux" || t == "surface_flux") && bundle.heat_flux_w_m2.empty()) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange bundle does not contain fields.heat_flux_w_m2 required for flux BC");
            } else if (t == "convection" && (bundle.htc_w_m2k.empty() || bundle.t_ref_k.empty())) {
                fail(4, "validation_error", bc.field + ".exchange_file",
                     "exchange bundle must contain both fields.htc_w_m2k and fields.t_ref_k for convection BC");
            }
            std::vector<Node> target_pts;
            if (t == "pressure" || t == "traction" || t == "surface_flux" || t == "convection") {
                const auto& faces = faces_for(m, bc);
                target_pts.reserve(faces.size());
                for (const auto& f : faces) target_pts.push_back(surface_exchange::face_centroid(m, f));
            } else {
                auto ids = node_ids_for(j, m, bc);
                target_pts.reserve(ids.size());
                for (int nid : ids) target_pts.push_back(m.nodes[static_cast<size_t>(nid)]);
            }
            auto stats = surface_exchange::measure_mapping_to_points(bundle, target_pts);
            if (stats.max_dist_m > bc.exchange_max_distance_m) {
                fail(4, "validation_error", bc.field + ".exchange_max_distance_m",
                     "exchange surface mapping distance (" + std::to_string(stats.max_dist_m) +
                         " m) exceeds exchange_max_distance_m (" +
                         std::to_string(bc.exchange_max_distance_m) + " m)",
                     "check mesh alignment/units or increase exchange_max_distance_m if intentional");
            }
        }

        if (t == "constraint") {
            ++constraint_count;
            if (bc.has_dofs) {
                if (bc.dofs.empty()) {
                    fail(3, "schema_error", bc.field + ".dofs", "dofs must not be empty");
                }
                for (int d : bc.dofs) {
                    if (d < 0 || d >= dim) {
                        fail(4, "validation_error", bc.field + ".dofs",
                             "dof index " + std::to_string(d) + " is invalid for a " +
                                 std::to_string(dim) + "D mesh",
                             "use indices 0.." + std::to_string(dim - 1));
                    }
                }
            }
            if (bc.components.size() || bc.h != 0.0 || bc.T_inf != 0.0) {
                fail(3, "schema_error", bc.field,
                     "constraint accepts only set/nodes/all, dofs and value");
            }
        } else if (t == "force") {
            if (bc.components.empty()) {
                fail(3, "schema_error", bc.field + ".components",
                     "force requires 'components' with one entry per dimension");
            }
            if (bc.components.size() != static_cast<size_t>(dim)) {
                fail(4, "validation_error", bc.field + ".components",
                     "a " + std::to_string(dim) + "D mesh needs " + std::to_string(dim) +
                         " force components; got " + std::to_string(bc.components.size()),
                     "components are per-node nodal forces in N");
            }
            if (bc.has_dofs) {
                fail(3, "schema_error", bc.field,
                     "force uses 'components', not 'dofs' plus 'value'");
            }
        } else if (t == "pressure") {
            if (!bc.has_value && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".value",
                     "pressure requires a numeric 'value' (Pa) or 'exchange_file'");
            }
        } else if (t == "traction") {
            if (bc.components.size() != 3 && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".value",
                     "traction requires a 3-entry vector (Pa) or 'exchange_file'");
            }
        } else if (t == "temperature") {
            ++dirichlet_or_robin_count;
            if (!bc.has_value && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".value",
                     "temperature requires a numeric 'value' (K) or 'exchange_file'");
            }
        } else if (t == "heat_flux") {
            if (!bc.has_value && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".value",
                     "heat_flux requires a numeric 'value' (W, nodal) or 'exchange_file'");
            }
            if (dim != 2) {
                fail(4, "validation_error", bc.field,
                     "heat_flux is a 2D nodal boundary condition",
                     "use surface_flux (W/m2) on a 3D surface set");
            }
        } else if (t == "surface_flux") {
            if (!bc.has_value && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".value",
                     "surface_flux requires a numeric 'value' (W/m2, positive = into domain) or 'exchange_file'");
            }
        } else if (t == "convection") {
            ++dirichlet_or_robin_count;
            if (bc.h <= 0.0 && bc.exchange_file.empty()) {
                fail(3, "schema_error", bc.field + ".h",
                     "convection requires 'h' > 0 (W/m2K) or 'exchange_file'");
            }
        }
    }

    if (j.has_acceptance) {
        std::vector<std::string> allowed_metrics;
        if (j.analysis == "static") {
            allowed_metrics = {"max_displacement_m", "max_von_mises_pa"};
        } else if (j.analysis == "modal") {
            allowed_metrics = {"min_frequency_hz", "max_frequency_hz"};
        } else if (j.analysis == "thermoelastic") {
            allowed_metrics = {"min_temperature_k", "max_temperature_k", "max_displacement_m", "max_von_mises_pa"};
        } else if (j.analysis == "buckling") {
            allowed_metrics = {"critical_load_factor"};
        } else if (j.analysis == "plasticity") {
            allowed_metrics = {"max_displacement_m", "max_von_mises_pa", "max_eq_plastic_strain"};
        } else if (j.analysis == "contact") {
            allowed_metrics = {"max_displacement_m", "max_von_mises_pa", "max_penetration_m"};
        } else if (j.analysis == "nonlinear") {
            allowed_metrics = {"max_displacement_m", "max_von_mises_pa"};
        } else {
            allowed_metrics = {"min_temperature_k", "max_temperature_k"};
        }
        for (const auto& lim : j.acceptance_limits) {
            bool ok = false;
            for (const auto& m : allowed_metrics) if (lim.metric == m) ok = true;
            if (!ok) {
                fail(4, "validation_error", lim.field + ".metric",
                     "metric '" + lim.metric + "' is not available for " + j.analysis + " analysis",
                     "allowed metrics: " + list_keys(allowed_metrics));
            }
        }
    }

    if (j.analysis == "static" || j.analysis == "modal" || j.analysis == "thermoelastic" ||
        j.analysis == "buckling" || j.analysis == "plasticity" || j.analysis == "contact" ||
        j.analysis == "nonlinear") {
        if (constraint_count == 0) {
            fail(4, "validation_error", "job.boundary_conditions",
                 j.analysis + " analysis requires at least one constraint",
                 "add {\"type\":\"constraint\",\"set\":\"...\"} or explicit nodes");
        }
        if ((j.analysis == "buckling" || j.analysis == "plasticity" || j.analysis == "contact" ||
             j.analysis == "nonlinear") && load_count == 0) {
            fail(4, "validation_error", "job.boundary_conditions",
                 j.analysis + " analysis requires at least one structural load",
                 "add a force, pressure, or traction boundary condition");
        }
        if (j.analysis == "contact" && contact_pair_count == 0) {
            fail(4, "validation_error", "job.boundary_conditions",
                 "contact analysis requires at least one contact_pair boundary condition",
                 "add {\"type\":\"contact_pair\",\"nodes\":[...],\"master_nodes\":[...]}");
        }
        if (j.analysis == "thermoelastic" && dirichlet_or_robin_count == 0) {
            fail(4, "validation_error", "job.boundary_conditions",
                 "thermoelastic analysis requires at least one temperature or convection boundary condition",
                 "add a temperature or convection boundary condition");
        }
        std::vector<bool> constrained(static_cast<size_t>(m.num_dofs()), false);
        long long constrained_dofs = 0;
        for (const auto& bc : j.bcs) {
            if (bc.type != "constraint") continue;
            const std::vector<int> ids = node_ids_for(j, m, bc);
            std::vector<int> dofs;
            if (bc.has_dofs) dofs = bc.dofs;
            else for (int d = 0; d < dim; ++d) dofs.push_back(d);
            for (int nid : ids) {
                for (int d : dofs) {
                    int idx = m.dof_index(nid, d);
                    if (idx >= 0 && idx < m.num_dofs() && !constrained[static_cast<size_t>(idx)]) {
                        constrained[static_cast<size_t>(idx)] = true;
                        ++constrained_dofs;
                    }
                }
            }
        }
        if (constrained_dofs >= m.num_dofs()) {
            fail(4, "validation_error", "job.boundary_conditions",
                 "all degrees of freedom are constrained; the model has no free degrees of freedom",
                 "release at least one component or use a smaller constraint set so an elastic response can form; "
                 "a fully constrained model would return a zero-displacement result with no verified structural response");
        }
        if (j.analysis == "modal") return;
    } else if (j.analysis == "thermal") {
        if (dirichlet_or_robin_count == 0) {
            fail(4, "validation_error", "job.boundary_conditions",
                 "thermal analysis requires at least one temperature or convection boundary condition",
                 "add a temperature constraint on a node set");
        }
        std::vector<bool> fixed_node(static_cast<size_t>(m.num_nodes()), false);
        long long fixed_count = 0;
        for (const auto& bc : j.bcs) {
            if (bc.type != "temperature") continue;
            const std::vector<int> ids = node_ids_for(j, m, bc);
            for (int nid : ids) {
                if (nid >= 0 && nid < m.num_nodes() && !fixed_node[static_cast<size_t>(nid)]) {
                    fixed_node[static_cast<size_t>(nid)] = true;
                    ++fixed_count;
                }
            }
        }
        if (fixed_count >= m.num_nodes()) {
            fail(4, "validation_error", "job.boundary_conditions",
                 "all nodes have prescribed temperature; the thermal model has no free degrees of freedom",
                 "leave at least one interior or surface node free, or model the response with a different boundary condition");
        }
    }
}

// Apply material and mechanical BCs to mesh (static/modal).
inline void apply_to_mesh(const Job& j, Mesh& m) {
    m.mat = j.material;
    m.plane = j.plane;
    if (!j.volume_materials.empty()) {
        for (const auto& kv : j.volume_materials) {
            if (kv.first == "__all__" || kv.first.empty()) continue;
            m.assign_volume_material(kv.first, kv.second);
        }
    }
    if (j.analysis == "thermal") return;

    for (const auto& bc : j.bcs) {
        if (bc.type == "constraint") {
            std::vector<int> ids = node_ids_for(j, m, bc);
            int dim = m.effective_dim();
            std::vector<int> dofs = bc.has_dofs ? bc.dofs : std::vector<int>();
            if (!bc.has_dofs) {
                for (int d = 0; d < dim; ++d) dofs.push_back(d);
            }
            for (int nid : ids) {
                for (int d : dofs) {
                    m.dirichlet.push_back({nid, d, bc.value});
                }
            }
        } else if (bc.type == "force") {
            if (j.analysis == "modal") continue;
            std::vector<int> ids = node_ids_for(j, m, bc);
            const int dim = m.effective_dim();
            for (int nid : ids) {
                for (int d = 0; d < dim; ++d) {
                    if (bc.components[static_cast<size_t>(d)] != 0.0) {
                        m.neumann.push_back({nid, d, bc.components[static_cast<size_t>(d)]});
                    }
                }
            }
        } else if (bc.type == "pressure") {
            const auto& faces = faces_for(m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                const double scale = bc.exchange_scale;
                loads_3d::apply_surface_pressure(
                    m, faces,
                    [bundle, scale](const Node& pos, const std::array<double, 3>&) {
                        return scale * surface_exchange::sample_scalar(bundle, bundle.pressure_pa, pos).value;
                    },
                    true);
            } else {
                loads_3d::apply_surface_pressure(m, faces, bc.value, true);
            }
        } else if (bc.type == "traction") {
            const auto& faces = faces_for(m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                const double scale = bc.exchange_scale;
                loads_3d::apply_surface_traction(
                    m, faces,
                    [bundle, scale](const Node& pos) {
                        auto t = surface_exchange::sample_vec3(bundle, bundle.traction_pa, pos).value;
                        return std::array<double, 3>{t[0] * scale, t[1] * scale, t[2] * scale};
                    });
            } else {
                std::array<double, 3> tr = {bc.components[0], bc.components[1], bc.components[2]};
                loads_3d::apply_surface_traction(m, faces, tr);
            }
        }
    }
}

struct ThermalBCs {
    std::vector<thermal::ThermalDirichletBC> dirichlet;
    std::vector<thermal::ThermalNeumannBC> neumann_2d;
    std::vector<thermal_3d::Thermal3DSurfaceFlux> flux_3d;
    std::vector<thermal_3d::Thermal3DConvection> convection_3d;
};

inline ThermalBCs resolve_thermal_bcs(const Job& j, const Mesh& m) {
    ThermalBCs out;
    for (const auto& bc : j.bcs) {
        if (bc.type == "temperature") {
            std::vector<int> ids = node_ids_for(j, m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                for (int nid : ids) {
                    const double val = surface_exchange::sample_scalar(
                        bundle, bundle.temperature_k, m.nodes[static_cast<size_t>(nid)]).value;
                    out.dirichlet.push_back({nid, val * bc.exchange_scale});
                }
            } else {
                for (int nid : ids) out.dirichlet.push_back({nid, bc.value});
            }
        } else if (bc.type == "heat_flux") {
            std::vector<int> ids = node_ids_for(j, m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                for (int nid : ids) {
                    const double val = surface_exchange::sample_scalar(
                        bundle, bundle.heat_flux_w_m2, m.nodes[static_cast<size_t>(nid)]).value;
                    out.neumann_2d.push_back({nid, val * bc.exchange_scale});
                }
            } else {
                for (int nid : ids) out.neumann_2d.push_back({nid, bc.value});
            }
        } else if (bc.type == "surface_flux") {
            thermal_3d::Thermal3DSurfaceFlux f;
            f.faces = faces_for(m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                f.face_q_n.reserve(f.faces.size());
                for (const auto& face : f.faces) {
                    Node c = surface_exchange::face_centroid(m, face);
                    f.face_q_n.push_back(
                        bc.exchange_scale *
                        surface_exchange::sample_scalar(bundle, bundle.heat_flux_w_m2, c).value);
                }
            } else {
                f.q_n = bc.value;
            }
            out.flux_3d.push_back(std::move(f));
        } else if (bc.type == "convection") {
            thermal_3d::Thermal3DConvection c;
            c.faces = faces_for(m, bc);
            if (!bc.resolved_exchange_file.empty()) {
                auto bundle = surface_exchange::load_bundle(bc.resolved_exchange_file);
                c.face_h.reserve(c.faces.size());
                c.face_T_inf.reserve(c.faces.size());
                for (const auto& face : c.faces) {
                    Node ctr = surface_exchange::face_centroid(m, face);
                    c.face_h.push_back(
                        bc.exchange_scale *
                        surface_exchange::sample_scalar(bundle, bundle.htc_w_m2k, ctr).value);
                    c.face_T_inf.push_back(
                        surface_exchange::sample_scalar(bundle, bundle.t_ref_k, ctr).value);
                }
            } else {
                c.h = bc.h;
                c.T_inf = bc.T_inf;
            }
            out.convection_3d.push_back(std::move(c));
        }
    }
    return out;
}

// ------------------------------------------------------------------
// Planning
// ------------------------------------------------------------------
inline fea::SolverConfig solver_config_for(const Job& j) {
    fea::SolverConfig cfg;
    cfg.solver = j.solver;
    cfg.backend = j.solver_backend;
    cfg.prec = j.prec;
    cfg.bc_mode = j.bc_mode;
    cfg.integration = j.integration;
    cfg.cg_max_iter = j.cg_max_iter;
    cfg.cg_tol = j.cg_tol;
    cfg.verbose = false;
    cfg.profile = j.profile;
    cfg.threads = j.threads;
    cfg.memory_budget_mb = j.memory_budget_mb;
    cfg.wall_timeout_s = j.wall_timeout_s;
    cfg.force_budget = j.force_budget;
    return cfg;
}

struct Plan {
    resources::Estimate est;
    runtime::Budget budget;
    LinearSolverType solver = LinearSolverType::AUTO;  // for static/modal
    preconditioners::PreconditionerType prec = preconditioners::PreconditionerType::JACOBI;
    long long peak_bytes = 0;
    bool fits = false;
    bool allowed = false;
    std::string verdict;
    std::string explain;
    bool has_eigen = false;
};

inline Plan plan_job(const Job& j, const Mesh& m) {
    Plan p;
    p.est = (j.analysis == "thermal") ? resources::estimate_thermal_mesh(m)
                                      : resources::estimate_mesh(m);
    p.budget = fea::resolve_budget(solver_config_for(j));
    p.has_eigen = has_eigen_backend();
    const long long budget_bytes =
        static_cast<long long>(p.budget.memory_mb) * 1024LL * 1024LL;

    if (j.analysis == "thermal") {
        if (m.effective_dim() == 3) {
            if (j.solver == LinearSolverType::AUTO) {
                p.solver = (p.has_eigen &&
                            p.est.peak_bytes(LinearSolverType::EIGEN_LDLT) <= budget_bytes)
                               ? LinearSolverType::EIGEN_LDLT
                               : LinearSolverType::CG;
            } else {
                p.solver = j.solver;
            }
            p.prec = preconditioners::PreconditionerType::SSOR;
        } else {
            if (j.solver != LinearSolverType::AUTO) {
                p.solver = j.solver;
            } else {
                p.solver = (m.num_nodes() > 500) ? LinearSolverType::CG
                                                 : LinearSolverType::CHOLESKY_DENSE;
            }
            p.prec = preconditioners::PreconditionerType::JACOBI;
        }
    } else if (j.analysis == "modal") {
        if (j.solver == LinearSolverType::AUTO) {
            if (p.has_eigen &&
                p.est.peak_bytes(LinearSolverType::EIGEN_LDLT, p.budget.threads) <= budget_bytes) {
                p.solver = LinearSolverType::EIGEN_LDLT;
            } else if (m.num_dofs() <= 1500) {
                p.solver = LinearSolverType::CHOLESKY_DENSE;
            } else {
                p.solver = LinearSolverType::CG;
            }
        } else {
            p.solver = j.solver;
        }
        p.prec = j.prec;
        if (p.solver == LinearSolverType::CG &&
            p.prec == preconditioners::PreconditionerType::JACOBI &&
            m.num_dofs() > 5000) {
            const double nnz_per_row =
                (p.est.dofs > 0) ? static_cast<double>(p.est.nnz_est) /
                                       static_cast<double>(p.est.dofs)
                                 : 0.0;
            p.prec = fea::auto_select_preconditioner_for(static_cast<int>(p.est.dofs),
                                                         nnz_per_row);
        }
    } else {
        p.solver = (j.solver == LinearSolverType::AUTO)
                       ? resources::recommend_solver(p.est, p.has_eigen, budget_bytes)
                       : j.solver;
        p.prec = j.prec;
        if (p.solver == LinearSolverType::CG &&
            p.prec == preconditioners::PreconditionerType::JACOBI &&
            m.num_dofs() > 5000) {
            const double nnz_per_row =
                (p.est.dofs > 0) ? static_cast<double>(p.est.nnz_est) /
                                       static_cast<double>(p.est.dofs)
                                 : 0.0;
            p.prec = fea::auto_select_preconditioner_for(static_cast<int>(p.est.dofs),
                                                         nnz_per_row);
        }
        if (j.solver_backend != "builtin") {
            // Direct plugin backends use the direct factor memory estimate.
            p.solver = LinearSolverType::EIGEN_LDLT;
        }
    }

    p.peak_bytes = p.est.peak_bytes(p.solver, p.budget.threads);
    p.fits = p.peak_bytes <= budget_bytes;
    p.allowed = p.fits || j.force_budget;
    if (p.fits) {
        p.verdict = "fits";
    } else if (j.force_budget) {
        p.verdict = "over_budget_forced";
        p.explain = "estimated peak exceeds memory budget; proceeding because force is true";
    } else {
        p.verdict = "over_budget";
        p.explain = "estimated peak " + std::to_string(p.peak_bytes / (1024 * 1024)) +
                    " MB exceeds memory budget " + std::to_string(p.budget.memory_mb) + " MB";
    }
    return p;
}

inline std::string compute_plan_hash(const Job& j, const Mesh& m, const Plan& p) {
    std::string job_sha = j.name;
    if (std::filesystem::exists(j.path)) hashutil::sha256_file(j.path.string(), job_sha);
    std::string mesh_sha = std::to_string(m.num_nodes()) + ":" + std::to_string(p.est.elements);
    if (!j.mesh_path.empty() && std::filesystem::exists(j.mesh_path))
        hashutil::sha256_file(j.mesh_path.string(), mesh_sha);
    std::string out_norm = j.output_dir.lexically_normal().string();
    json::Value canon = json::Value::object();
    canon.set("schema_version", json::Value::number(SCHEMA_VERSION));
    canon.set("job_sha256", json::Value::string(job_sha));
    canon.set("mesh_sha256", json::Value::string(mesh_sha));
    canon.set("analysis", json::Value::string(j.analysis));
    canon.set("units", json::Value::string(j.unit_system));
    canon.set("solver", json::Value::string(resources::solver_name(p.solver)));
    canon.set("solver_backend", json::Value::string(j.solver_backend));
    canon.set("output_dir", json::Value::string(out_norm));
    canon.set("overwrite", json::Value::boolean(j.overwrite));
    canon.set("force_budget", json::Value::boolean(j.force_budget));
    canon.set("profile", json::Value::string(runtime::profile_name(p.budget.profile)));
    canon.set("threads", json::Value::number(p.budget.threads));
    canon.set("memory_mb", json::Value::number(p.budget.memory_mb));
    canon.set("timeout_s", json::Value::number(p.budget.wall_timeout_s));
    json::Value ex_arr = json::Value::array();
    for (const auto& bc : j.bcs) {
        if (bc.exchange_file.empty()) continue;
        json::Value ex = json::Value::object();
        ex.set("file", json::Value::string(bc.resolved_exchange_file));
        ex.set("hash", json::Value::string(bc.exchange_hash));
        ex.set("scale", json::Value::number(bc.exchange_scale));
        ex.set("max_dist_m", json::Value::number(bc.exchange_max_distance_m));
        ex_arr.push(std::move(ex));
    }
    if (!ex_arr.arr_val.empty()) {
        canon.set("exchange_bcs", std::move(ex_arr));
    }
    hashutil::Sha256 h;
    h.update(canon.dump(false));
    return h.hex();
}

inline json::Value plan_json(const Job& j, const Mesh& m, const Plan& p) {
    const std::string ph = compute_plan_hash(j, m, p);
    json::Value out = json::Value::object();
    out.set("status", json::Value::string("ok"));
    out.set("schema_version", json::Value::number(SCHEMA_VERSION));
    out.set("plan_hash", json::Value::string(ph));
    out.set("name", json::Value::string(j.name));
    out.set("analysis", json::Value::string(j.analysis));
    if (const auto* cap = registry::find_analysis(j.analysis)) {
        out.set("maturity", json::Value::string(cap->maturity));
        out.set("vv_pack", json::Value::string(cap->vv_pack));
    }
    out.set("mesh", mesh_info_json(m, &j));

    json::Value solver = json::Value::object();
    solver.set("requested", json::Value::string(resources::solver_name(j.solver)));
    solver.set("recommended", json::Value::string(resources::solver_name(p.solver)));
    if (j.analysis == "modal") {
        const bool iterative = (p.solver == LinearSolverType::CG);
        solver.set("preconditioner", json::Value::string(
            iterative ? preconditioners::preconditioner_name(p.prec)
                      : "n/a (direct subspace)"));
        solver.set("algorithm", json::Value::string(
            iterative ? "iterative_shift_invert_subspace"
                      : "direct_shift_invert_subspace"));
        solver.set("shift_hz", json::Value::number(j.modal_shift_hz));
    } else {
        solver.set("preconditioner", json::Value::string(
            preconditioners::preconditioner_name(p.prec)));
    }
    solver.set("backend", json::Value::string(j.solver_backend));
    out.set("solver", std::move(solver));

    json::Value res = json::Value::object();
    res.set("profile", json::Value::string(runtime::profile_name(p.budget.profile)));
    res.set("threads", json::Value::number(p.budget.threads));
    res.set("memory_budget_mb", json::Value::number(p.budget.memory_mb));
    res.set("timeout_s", json::Value::number(p.budget.wall_timeout_s));
    res.set("estimated_peak_mb", json::Value::number(p.peak_bytes / (1024 * 1024)));
    res.set("estimated_assembly_mb", json::Value::number(p.est.assembly_bytes / (1024 * 1024)));
    res.set("estimated_csr_mb", json::Value::number(p.est.csr_bytes / (1024 * 1024)));
    res.set("estimated_solver_workspace_mb",
            json::Value::number(p.est.solver_workspace_bytes(p.solver) / (1024 * 1024)));
    res.set("dofs", json::Value::number(static_cast<double>(p.est.dofs)));
    res.set("elements", json::Value::number(static_cast<double>(p.est.elements)));
    res.set("triplets", json::Value::number(static_cast<double>(p.est.triplets)));
    res.set("nnz_estimate", json::Value::number(static_cast<double>(p.est.nnz_est)));
    res.set("force", json::Value::boolean(p.allowed && !p.fits));
    out.set("resources", std::move(res));

    json::Value budget = json::Value::object();
    budget.set("fits", json::Value::boolean(p.fits));
    budget.set("allowed", json::Value::boolean(p.allowed));
    budget.set("verdict", json::Value::string(p.verdict));
    if (!p.explain.empty()) budget.set("explain", json::Value::string(p.explain));
    out.set("budget", std::move(budget));
    out.set("output_dir", json::Value::string(j.output_dir.string()));

    json::Value assumptions = json::Value::array();
    {
        json::Value a1 = json::Value::object();
        a1.set("id", json::Value::string("units_system"));
        a1.set("field", json::Value::string("units"));
        a1.set("value", json::Value::string(j.unit_system));
        a1.set("basis", json::Value::string(j.unit_system == "SI" ? "canonical SI or default" : "declared job.units converted to SI"));
        assumptions.push(std::move(a1));

        json::Value a2 = json::Value::object();
        a2.set("id", json::Value::string("solver_policy"));
        a2.set("field", json::Value::string("solver"));
        a2.set("value", json::Value::string(resources::solver_name(p.solver)));
        a2.set("basis", json::Value::string("shared plan/runtime solver selection"));
        assumptions.push(std::move(a2));
    }
    for (size_t i = 0; i < j.bcs.size(); ++i) {
        const auto& bc = j.bcs[i];
        if (bc.exchange_file.empty()) continue;
        json::Value ax = json::Value::object();
        ax.set("id", json::Value::string("surface_exchange_" + std::to_string(i)));
        ax.set("field", json::Value::string(bc.field + ".exchange_file"));
        ax.set("value", json::Value::string(bc.resolved_exchange_file));
        ax.set("basis", json::Value::string(
            "fsi-cht-exchange-v1 bundle from " +
            (bc.exchange_source_solver.empty() ? std::string("external") : bc.exchange_source_solver) +
            " (surface=" + bc.exchange_surface_name +
            ", sha256=" + bc.exchange_hash.substr(0, 12) +
            ", max_dist_m=" + std::to_string(bc.exchange_max_distance_m) + ")"));
        assumptions.push(std::move(ax));
    }
    out.set("assumptions", std::move(assumptions));

    json::Value confirmations = json::Value::array();
    if (!j.has_acceptance) {
        json::Value c = json::Value::object();
        c.set("id", json::Value::string("confirm_acceptance_criteria"));
        c.set("severity", json::Value::string("advisory"));
        c.set("question", json::Value::string("No acceptance_criteria specified; run will be descriptive only (outcome: unknown). Confirm if a max displacement, stress, or frequency limit is required."));
        json::Value opts = json::Value::array();
        opts.push(json::Value::string("proceed descriptive"));
        opts.push(json::Value::string("add acceptance_criteria to job"));
        c.set("options", std::move(opts));
        c.set("default_if_unanswered", json::Value::string("descriptive only"));
        confirmations.push(std::move(c));
    }
    if (j.force_budget) {
        json::Value c = json::Value::object();
        c.set("id", json::Value::string("confirm_over_budget"));
        c.set("severity", json::Value::string("recommended"));
        c.set("question", json::Value::string("Estimated memory exceeds budget; force_budget is enabled. Confirm proceeding."));
        json::Value opts = json::Value::array();
        opts.push(json::Value::string("approve force_budget"));
        opts.push(json::Value::string("switch to cg or lower mesh size"));
        c.set("options", std::move(opts));
        c.set("default_if_unanswered", json::Value::string("force_budget"));
        confirmations.push(std::move(c));
    }
    for (size_t i = 0; i < j.bcs.size(); ++i) {
        const auto& bc = j.bcs[i];
        if (bc.exchange_file.empty() || bc.exchange_max_distance_m <= 1e-3) continue;
        json::Value cx = json::Value::object();
        cx.set("id", json::Value::string("confirm_exchange_distance_" + std::to_string(i)));
        cx.set("severity", json::Value::string("advisory"));
        cx.set("question", json::Value::string(
            "Surface exchange BC '" + bc.set_name + "' allows up to " +
            std::to_string(bc.exchange_max_distance_m) +
            " m spatial mapping offset. Confirm interface alignment between fluid and solid meshes."));
        json::Value opts = json::Value::array();
        opts.push(json::Value::string("confirm alignment"));
        opts.push(json::Value::string("tighten exchange_max_distance_m"));
        cx.set("options", std::move(opts));
        cx.set("default_if_unanswered", json::Value::string("proceed with IDW mapping"));
        confirmations.push(std::move(cx));
    }
    out.set("confirmations_needed", std::move(confirmations));

    json::Value next = json::Value::array();
    {
        json::Value n = json::Value::object();
        std::string cmd = "crucible run " + j.path.string() + " --approve " + ph;
        if (j.overwrite) cmd += " --overwrite";
        if (j.force_budget) cmd += " --force-budget";
        cmd += " --out " + j.output_dir.string() + " --summary";
        n.set("cmd", json::Value::string(cmd));
        n.set("why", json::Value::string("execute approved simulation"));
        next.push(std::move(n));
    }
    out.set("next", std::move(next));
    return out;
}

}  // namespace job
