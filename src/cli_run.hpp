#pragma once
#include "job.hpp"
#include "registry.hpp"
#include "hash.hpp"
#include "verification.hpp"
#include "plots.hpp"
#include "explanation.hpp"
#include "acceptance.hpp"
#include "vv.hpp"
#include "convergence_analysis.hpp"
#include "runtime.hpp"
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#endif

// ==========================================================================
// CLI COMMANDS -- inspect, validate, plan, run, result, capabilities, batch
// ==========================================================================

namespace cli {

namespace fs = std::filesystem;

struct CliOverrides {
    bool has_out = false;
    fs::path out_dir;
    bool overwrite = false;
    bool force_budget = false;
    bool has_profile = false;
    runtime::Profile profile = runtime::Profile::BALANCED;
    int threads = -1;       // -1 = not set
    int memory_mb = -1;
    double timeout_s = -1.0;
    bool experimental = false;
    bool has_approve = false;
    std::string approve_hash;
};

inline void apply_overrides(job::Job& j, const CliOverrides& o) {
    if (o.has_out) {
        fs::path p = fs::absolute(o.out_dir).lexically_normal();
        j.output_dir = p;
    }
    if (o.overwrite) j.overwrite = true;
    if (o.experimental) j.experimental = true;
    if (o.force_budget) j.force_budget = true;
    if (o.has_profile) j.profile = o.profile;
    if (o.threads >= 0) {
        if (o.threads < 1)
            job::fail(2, "usage_error", "--threads", "--threads must be at least 1");
        j.threads = o.threads;
    }
    if (o.memory_mb >= 0) {
        if (o.memory_mb < 64)
            job::fail(2, "usage_error", "--memory-mb", "--memory-mb must be at least 64");
        j.memory_budget_mb = o.memory_mb;
    }
    if (o.timeout_s >= 0.0) {
        if (o.timeout_s <= 0.0)
            job::fail(2, "usage_error", "--timeout-s", "--timeout-s must be positive");
        j.wall_timeout_s = o.timeout_s;
    }
}

inline void print_json(const json::Value& v, bool pretty) {
    std::cout << v.dump(pretty) << "\n";
}

struct CoutRedirect {
    std::ofstream file;
    std::streambuf* old_buf = nullptr;
    explicit CoutRedirect(const fs::path& p) : file(p) {
        if (file) old_buf = std::cout.rdbuf(file.rdbuf());
    }
    ~CoutRedirect() {
        if (old_buf) std::cout.rdbuf(old_buf);
        file.flush();
    }
};

inline void remove_all_quiet(const fs::path& p) {
    std::error_code ec;
    fs::remove_all(p, ec);
}

inline void publish_dir(const fs::path& temp, const fs::path& target, bool overwrite) {
    std::error_code ec;
    fs::create_directories(target.parent_path(), ec);
    if (fs::exists(target)) {
        if (!overwrite) {
            job::fail(7, "output_exists", "output_dir",
                      "output directory already exists: " + target.string(),
                      "choose a new output_dir, set overwrite true, or pass --overwrite");
        }
        fs::path backup = target.parent_path() /
                          ("." + target.filename().string() + ".old-" +
                           std::to_string(static_cast<long long>(getpid())));
        remove_all_quiet(backup);
        fs::rename(target, backup, ec);
        if (ec) {
            job::fail(7, "io_error", "output_dir",
                      "cannot replace existing output directory: " + ec.message());
        }
        fs::rename(temp, target, ec);
        if (ec) {
            std::error_code ec2;
            fs::rename(backup, target, ec2);
            job::fail(7, "io_error", "output_dir",
                      "cannot publish output directory: " + ec.message());
        }
        remove_all_quiet(backup);
    } else {
        fs::rename(temp, target, ec);
        if (ec) {
            job::fail(7, "io_error", "output_dir",
                      "cannot publish output directory: " + ec.message());
        }
    }
}

inline std::string temp_sibling(const fs::path& target, const char* tag) {
    return "." + target.filename().string() + "." + tag + "-" +
           std::to_string(static_cast<long long>(getpid()));
}

inline fs::path status_sidecar_path(const fs::path& output_dir) {
    return fs::path(output_dir.string() + ".status.json");
}

inline void atomic_write_json_file(const fs::path& path, const json::Value& value) {
    std::error_code ec;
    if (!path.parent_path().empty()) fs::create_directories(path.parent_path(), ec);
    const fs::path tmp = path.parent_path() / temp_sibling(path, "tmp");
    {
        std::ofstream f(tmp, std::ios::binary);
        if (!f) return;
        f << value.dump(true) << "\n";
    }
    fs::rename(tmp, path, ec);
    if (ec) {
        std::error_code ec2;
        fs::remove(tmp, ec2);
    }
}

inline json::Value status_json(const std::string& name, const std::string& analysis,
                               const std::string& output_dir, int sequence,
                               const std::string& status, const std::string& phase,
                               const std::string& verdict, int exit_code,
                               const std::string& error_code) {
    json::Value o = json::Value::object();
    o.set("schema_version", json::Value::number(1));
    o.set("sequence", json::Value::number(sequence));
    o.set("name", json::Value::string(name));
    o.set("analysis", json::Value::string(analysis));
    o.set("output_dir", json::Value::string(output_dir));
    o.set("status", json::Value::string(status));
    o.set("phase", json::Value::string(phase));
    if (!verdict.empty()) o.set("verdict", json::Value::string(verdict));
    o.set("exit_code", json::Value::number(exit_code));
    if (!error_code.empty()) o.set("error_code", json::Value::string(error_code));
    return o;
}

inline void emit_progress_event(const std::string& event, const std::string& name,
                                const std::string& analysis, int sequence,
                                const std::string& phase, const std::string& status,
                                const std::string& verdict, int exit_code) {
    json::Value ev = json::Value::object();
    ev.set("event", json::Value::string(event));
    ev.set("sequence", json::Value::number(sequence));
    ev.set("name", json::Value::string(name));
    ev.set("analysis", json::Value::string(analysis));
    if (!phase.empty()) ev.set("phase", json::Value::string(phase));
    if (!status.empty()) ev.set("status", json::Value::string(status));
    if (!verdict.empty()) ev.set("verdict", json::Value::string(verdict));
    if (exit_code >= 0) ev.set("exit_code", json::Value::number(exit_code));
    std::cerr << ev.dump(false) << "\n";
    std::cerr.flush();
}

inline int status_command(const std::string& path_arg, bool pretty) {
    try {
        fs::path raw = fs::absolute(path_arg).lexically_normal();
        fs::path chosen;
        if (fs::is_regular_file(raw)) chosen = raw;
        else if (fs::exists(raw / "status.json")) chosen = raw / "status.json";
        else {
            fs::path side = status_sidecar_path(raw);
            if (fs::exists(side)) chosen = side;
        }
        if (chosen.empty() || !fs::exists(chosen)) {
            job::fail(7, "io_error", "run",
                      "status file not found for: " + raw.string(),
                      "pass a run directory or the job output_dir; live status is written to <output_dir>.status.json");
        }
        json::Value v;
        try {
            v = json::Value::parse_file(chosen.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "status", std::string("invalid status JSON: ") + e.what());
        }
        print_json(v, pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "status", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

inline json::Value error_object(const job::JobFailure& f) {
    json::Value err = json::Value::object();
    err.set("code", json::Value::string(f.code));
    err.set("message", json::Value::string(f.message));
    if (!f.field.empty()) err.set("field", json::Value::string(f.field));
    if (!f.hint.empty()) err.set("hint", json::Value::string(f.hint));
    return err;
}

inline json::Value make_object(std::initializer_list<std::pair<const char*, json::Value>> items) {
    json::Value o = json::Value::object();
    for (const auto& kv : items) o.set(kv.first, kv.second);
    return o;
}

// ------------------------------------------------------------------
// capabilities / version
// ------------------------------------------------------------------
inline void add_solver_plugins_json(json::Value& caps) {
    json::Value* backends = caps.find("backends");
    if (!backends || !backends->is_object()) return;
    json::Value plugins = json::Value::array();
    for (const auto& info : solver_backend::list()) {
        json::Value o = json::Value::object();
        o.set("name", json::Value::string(info.name));
        o.set("license", json::Value::string(info.license));
        o.set("determinism", json::Value::string(info.determinism));
        o.set("threaded", json::Value::boolean(info.threaded));
        plugins.push(std::move(o));
    }
    backends->set("solver_plugins", std::move(plugins));
}

inline json::Value capabilities() {
    registry::validate_registry();
    json::Value caps = registry::capabilities_json(has_eigen_backend(), runtime::hardware_threads(), false);
    caps.set("vv_packs", vv::packs_json());
    add_solver_plugins_json(caps);
    return caps;
}

inline json::Value capabilities_compact() {
    registry::validate_registry();
    json::Value caps = registry::capabilities_json(has_eigen_backend(), runtime::hardware_threads(), true);
    json::Value vp = vv::packs_json();
    json::Value vp_ids = json::Value::array();
    for (const auto& kv : vp.obj_val) vp_ids.push(json::Value::string(kv.first));
    caps.set("vv_pack_ids", std::move(vp_ids));
    add_solver_plugins_json(caps);
    return caps;
}

inline std::string trim_copy(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t')) --b;
    return s.substr(a, b - a);
}

inline json::Value capabilities_section(const std::string& section_csv) {
    registry::validate_registry();
    json::Value full = capabilities();
    json::Value out = json::Value::object();
    size_t start = 0;
    bool any = false;
    while (start <= section_csv.size()) {
        size_t comma = section_csv.find(',', start);
        std::string key = trim_copy(section_csv.substr(
            start, comma == std::string::npos ? std::string::npos : comma - start));
        if (key.empty()) {
            job::fail(2, "usage_error", "section",
                      "capabilities --section requires a section name",
                      "available sections: " + job::list_keys(
                          [&] { std::vector<std::string> k; for (const auto& kv : full.obj_val) k.push_back(kv.first); return k; }(), 30));
        }
        if (!full.contains(key)) {
            job::fail(2, "usage_error", "section",
                      "unknown capabilities section '" + key + "'",
                      "available sections: " + job::list_keys(
                          [&] { std::vector<std::string> k; for (const auto& kv : full.obj_val) k.push_back(kv.first); return k; }(), 30));
        }
        out.set(key, full.at(key));
        any = true;
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    if (!any) {
        job::fail(2, "usage_error", "section", "no capabilities section requested");
    }
    return out;
}

inline int capabilities_command(bool pretty, bool all, const std::string& section) {
    try {
        if (!section.empty()) {
            print_json(capabilities_section(section), pretty);
        } else if (all) {
            print_json(capabilities(), pretty);
        } else {
            print_json(capabilities_compact(), pretty);
        }
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    }
}

// Compact, evidence-carrying summary shared by `result --summary` and
// `run --summary`. Full detail remains in result.json and full result output.
inline json::Value build_summary_json(const json::Value& full, const json::Value& drift,
                                      bool include_artifacts) {
    json::Value sm = json::Value::object();
    for (const char* k : {"schema_version", "status", "name", "analysis", "verdict",
                          "maturity", "vv_pack", "plan_hash", "reused", "results", "error"}) {
        const json::Value* f = full.find(k);
        if (f) sm.set(k, *f);
    }
    if (const json::Value* fh = full.find("fields_hash")) {
        sm.set("fields_hash", *fh);
    } else if (const json::Value* rp = full.find("reproducibility")) {
        if (rp->contains("fields_hash")) sm.set("fields_hash", rp->at("fields_hash"));
    }
    if (const json::Value* solver = full.find("solver")) sm.set("solver", *solver);
    if (const json::Value* acc = full.find("acceptance")) {
        if (acc->is_object()) {
            json::Value sa = json::Value::object();
            for (const char* k : {"status", "criteria_supplied", "source", "outcome", "message", "criteria"}) {
                const json::Value* f = acc->find(k);
                if (f) sa.set(k, *f);
            }
            sm.set("acceptance", std::move(sa));
        }
    }
    if (const json::Value* resources = full.find("resources")) sm.set("resources", *resources);
    if (const json::Value* od = full.find("output_dir")) sm.set("output_dir", *od);
    if (include_artifacts) {
        if (const json::Value* outputs = full.find("outputs")) sm.set("outputs", *outputs);
    }
    if (const json::Value* ver = full.find("verification")) {
        if (ver->is_object()) {
            json::Value cv = json::Value::object();
            if (const json::Value* vv = ver->find("verdict")) cv.set("verdict", *vv);
            if (const json::Value* pol = ver->find("policy")) cv.set("policy", *pol);
            json::Value checks = json::Value::array();
            json::Value failed = json::Value::array();
            if (const json::Value* ch = ver->find("checks")) {
                if (ch->is_array()) {
                    for (const auto& c : ch->items()) {
                        if (!c.is_object()) continue;
                        json::Value cs = json::Value::object();
                        if (const json::Value* id = c.find("id")) cs.set("id", *id);
                        if (const json::Value* st = c.find("status")) cs.set("status", *st);
                        checks.push(std::move(cs));
                        const json::Value* st = c.find("status");
                        if (st && st->is_string() && st->as_string() != "pass") failed.push(c);
                    }
                }
            }
            cv.set("checks", std::move(checks));
            if (!failed.items().empty()) cv.set("failed_checks", std::move(failed));
            if (const json::Value* cvv = ver->find("caveats")) cv.set("caveats", *cvv);
            if (const json::Value* ovr = ver->find("threshold_overrides")) {
                if (ovr->is_object() && !ovr->obj_val.empty()) cv.set("threshold_overrides", *ovr);
            }
            sm.set("verification", std::move(cv));
        }
    }
    if (drift.is_object()) {
        const json::Value* dd = drift.find("drift_detected");
        if (dd && dd->is_bool() && !dd->as_bool()) {
            json::Value cd = json::Value::object();
            cd.set("drift_detected", json::Value::boolean(false));
            cd.set("message", json::Value::string("job and mesh match provenance manifest"));
            sm.set("drift", std::move(cd));
        } else {
            sm.set("drift", drift);
        }
    } else {
        sm.set("drift", drift);
    }
    return sm;
}

// ------------------------------------------------------------------
// inspect / validate / plan
// ------------------------------------------------------------------
inline int inspect_command(const std::string& mesh_path, bool pretty, bool scaffold = false) {
    try {
        print_json(job::inspect(mesh_path, scaffold), pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"mesh_error", e.what(), "mesh", "", 4};
        print_json(job::error_json(f), pretty);
        return 4;
    }
}

inline int validate_command(const std::string& job_path, const CliOverrides& ov, bool pretty) {
    try {
        job::Job j = job::load_job(job_path);
        apply_overrides(j, ov);
        Mesh m = job::load_mesh(j);
        job::validate_job(j, m);
        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        out.set("valid", json::Value::boolean(true));
        out.set("schema_version", json::Value::number(job::SCHEMA_VERSION));
        out.set("name", json::Value::string(j.name));
        out.set("analysis", json::Value::string(j.analysis));
        out.set("mesh", job::mesh_info_json(m, &j));
        out.set("output_dir", json::Value::string(j.output_dir.string()));
        json::Value warnings = json::Value::array();
        for (const auto& w : j.warnings) warnings.push(json::Value::string(w));
        out.set("warnings", std::move(warnings));
        json::Value assumptions = json::Value::array();
        json::Value confirmations = json::Value::array();
        for (size_t i = 0; i < j.bcs.size(); ++i) {
            const auto& bc = j.bcs[i];
            if (bc.exchange_file.empty()) continue;
            json::Value ax = json::Value::object();
            ax.set("id", json::Value::string("surface_exchange_" + std::to_string(i)));
            ax.set("field", json::Value::string(bc.field + ".exchange_file"));
            ax.set("value", json::Value::string(bc.resolved_exchange_file));
            ax.set("basis", json::Value::string(
                "fsi-cht-exchange-v1 bundle (surface=" + bc.exchange_surface_name +
                ", sha256=" + bc.exchange_hash.substr(0, 12) + ")"));
            assumptions.push(std::move(ax));
            if (bc.exchange_max_distance_m > 1e-3) {
                json::Value cx = json::Value::object();
                cx.set("id", json::Value::string("confirm_exchange_distance_" + std::to_string(i)));
                cx.set("severity", json::Value::string("advisory"));
                cx.set("question", json::Value::string(
                    "Surface exchange BC '" + bc.set_name + "' allows up to " +
                    std::to_string(bc.exchange_max_distance_m) +
                    " m spatial mapping offset. Confirm interface alignment."));
                json::Value opts = json::Value::array();
                opts.push(json::Value::string("confirm alignment"));
                opts.push(json::Value::string("tighten exchange_max_distance_m"));
                cx.set("options", std::move(opts));
                cx.set("default_if_unanswered", json::Value::string("proceed with IDW mapping"));
                confirmations.push(std::move(cx));
            }
        }
        if (!assumptions.arr_val.empty()) out.set("assumptions", std::move(assumptions));
        if (!confirmations.arr_val.empty()) out.set("confirmations_needed", std::move(confirmations));
        print_json(out, pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"validation_error", e.what(), "", "", 4};
        print_json(job::error_json(f), pretty);
        return 4;
    }
}

inline int plan_command(const std::string& job_path, const CliOverrides& ov, bool pretty) {
    try {
        job::Job j = job::load_job(job_path);
        apply_overrides(j, ov);
        Mesh m = job::load_mesh(j);
        job::validate_job(j, m);
        auto p = job::plan_job(j, m);
        print_json(job::plan_json(j, m, p), pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"validation_error", e.what(), "", "", 4};
        print_json(job::error_json(f), pretty);
        return 4;
    }
}

inline json::Value drift_check(const json::Value& result, const fs::path& base_dir = fs::path()) {
    json::Value d = json::Value::object();
    bool drift = false;
    std::vector<std::string> reasons;
    const json::Value* sv = result.find("schema_version");
    if (!sv || !sv->is_number() || sv->as_int() != registry::SCHEMA_VERSION) {
        drift = true;
        reasons.push_back("result schema version is missing or incompatible with this reader (supported: v" +
                          std::to_string(registry::SCHEMA_VERSION) + ")");
    }
    const json::Value* rep = result.find("reproducibility");
    if (!rep || !rep->is_object()) {
        drift = true;
        reasons.push_back("missing reproducibility manifest");
    } else {
        auto check_file = [&](const char* file_key, const char* relative_key,
                              const char* hash_key, const char* label) {
            json::Value f = json::Value::object();
            std::string file = (rep->contains(file_key) && rep->at(file_key).is_string())
                                   ? rep->at(file_key).as_string() : "";
            std::string rel = (rep->contains(relative_key) && rep->at(relative_key).is_string())
                                  ? rep->at(relative_key).as_string() : "";
            std::string stored = (rep->contains(hash_key) && rep->at(hash_key).is_string())
                                     ? rep->at(hash_key).as_string() : "";
            std::string chosen = file;
            bool resolved = false;
            if (!file.empty() && fs::exists(file)) {
                resolved = true;
            } else if (!rel.empty() && !base_dir.empty()) {
                fs::path candidate = (base_dir / rel).lexically_normal();
                std::error_code ec;
                if (fs::exists(candidate, ec)) {
                    chosen = candidate.string();
                    resolved = true;
                }
            }
            f.set("file", json::Value::string(chosen));
            if (!rel.empty()) f.set("relative_file", json::Value::string(rel));
            f.set("stored_sha256", json::Value::string(stored));
            if ((file.empty() && rel.empty()) || stored.empty()) {
                f.set("status", json::Value::string("missing_provenance"));
                drift = true;
                reasons.push_back(std::string("missing provenance hash for ") + label);
            } else if (!resolved) {
                f.set("status", json::Value::string("missing_file"));
                drift = true;
                reasons.push_back(std::string(label) + " file no longer exists: " +
                                  (file.empty() ? rel : file));
            } else {
                std::string cur;
                if (!hashutil::sha256_file(chosen, cur)) {
                    f.set("status", json::Value::string("unreadable"));
                    drift = true;
                    reasons.push_back(std::string(label) + " file cannot be read: " + chosen);
                } else {
                    f.set("current_sha256", json::Value::string("sha256:" + cur));
                    if (stored == "sha256:" + cur || stored == cur) {
                        f.set("status", json::Value::string("match"));
                    } else {
                        f.set("status", json::Value::string("modified"));
                        drift = true;
                        reasons.push_back(std::string(label) + " has changed since the run; the result may be stale");
                    }
                }
            }
            d.set(label, std::move(f));
        };
        check_file("job_file", "job_file_relative", "job_sha256", "job");
        check_file("mesh_file", "mesh_file_relative", "mesh_sha256", "mesh");
    }
    d.set("drift_detected", json::Value::boolean(drift));
    std::string msg;
    if (reasons.empty()) {
        msg = "current job and mesh match the recorded provenance manifest and result schema is supported";
    } else {
        for (size_t i = 0; i < reasons.size(); ++i) {
            if (i) msg += "; ";
            msg += reasons[i];
        }
    }
    d.set("message", json::Value::string(msg));
    return d;
}

inline int result_command(const std::string& path, bool summary, bool pretty) {
    try {
        fs::path p = fs::absolute(path).lexically_normal();
        if (fs::is_directory(p)) p /= "result.json";
        if (!fs::exists(p)) {
            job::fail(7, "io_error", "result", "result file not found: " + p.string(),
                      "pass a run directory or path to result.json");
        }
        json::Value v;
        try {
            v = json::Value::parse_file(p.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "result", std::string("invalid result JSON: ") + e.what(),
                      "the result file is corrupt or not JSON");
        }
        if (!v.is_object()) job::fail(3, "schema_error", "result", "result JSON must be an object");
        {
            const json::Value* sv = v.find("schema_version");
            if (!sv || !sv->is_number() || sv->as_int() != registry::SCHEMA_VERSION) {
                job::fail(3, "schema_error", "result",
                          "unsupported result schema version; this reader supports v" +
                              std::to_string(registry::SCHEMA_VERSION),
                          "re-run the job with this CLI version or use a compatible reader");
            }
        }
        json::Value drift = drift_check(v, p.parent_path());
        json::Value out = v;
        out.set("drift", drift);
        if (summary) {
            print_json(build_summary_json(out, drift, false), pretty);
        } else {
            print_json(out, pretty);
        }
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "result", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

inline void write_text_atomic(const fs::path& target, const std::string& content) {
    fs::path tmp = target.parent_path() / temp_sibling(target, "tmp");
    {
        std::ofstream f(tmp, std::ios::binary);
        if (!f) job::fail(7, "io_error", "report", "cannot write report file: " + tmp.string());
        f << content;
    }
    std::error_code ec;
    fs::rename(tmp, target, ec);
    if (ec) {
        remove_all_quiet(tmp);
        job::fail(7, "io_error", "report", "cannot publish report file: " + target.string() + ": " + ec.message());
    }
}

inline int check_command(const std::string& run_path_arg, bool pretty) {
    try {
        fs::path p = fs::absolute(run_path_arg).lexically_normal();
        if (fs::is_directory(p)) p /= "result.json";
        if (!fs::exists(p)) {
            job::fail(7, "io_error", "run", "result file not found: " + p.string(),
                      "pass a run directory or path to result.json");
        }
        json::Value v;
        try {
            v = json::Value::parse_file(p.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "result", std::string("invalid result JSON: ") + e.what());
        }
        if (!v.is_object()) job::fail(3, "schema_error", "result", "result JSON must be an object");
        if (!fs::is_directory(fs::absolute(run_path_arg)) &&
            v.contains("boundary_conditions") && v.contains("mesh") &&
            !v.contains("verdict") && !v.contains("results")) {
            return validate_command(p.string(), CliOverrides{}, pretty);
        }
        const json::Value* sv = v.find("schema_version");
        if (!sv || !sv->is_number() || sv->as_int() != registry::SCHEMA_VERSION) {
            job::fail(3, "schema_error", "result",
                      "unsupported result schema version; this reader supports v" +
                          std::to_string(registry::SCHEMA_VERSION));
        }
        json::Value acc = json::Value::object();
        const json::Value* top = v.find("acceptance");
        const json::Value* exp = v.find("explanation");
        const json::Value* ex_acc = (exp && exp->is_object()) ? exp->find("acceptance") : nullptr;
        if (top && top->is_object()) acc = *top;
        else if (ex_acc && ex_acc->is_object()) acc = *ex_acc;
        else {
            acc.set("status", json::Value::string("descriptive"));
            acc.set("criteria_supplied", json::Value::boolean(false));
            acc.set("outcome", json::Value::string("unknown"));
            acc.set("message", json::Value::string("No acceptance criteria were supplied in the run result."));
        }
        std::string outcome = "unknown";
        if (const json::Value* ov = acc.find("outcome")) {
            if (ov->is_string()) outcome = ov->as_string();
        }
        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        out.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
        if (const json::Value* n = v.find("name")) out.set("name", *n);
        if (const json::Value* a = v.find("analysis")) out.set("analysis", *a);
        if (const json::Value* vd = v.find("verdict")) out.set("verdict", *vd);
        out.set("outcome", json::Value::string(outcome));
        out.set("acceptance", acc);
        if (const json::Value* fh = v.find("fields_hash")) out.set("fields_hash", *fh);
        out.set("run_dir", json::Value::string(p.parent_path().string()));
        print_json(out, pretty);
        return outcome == "pass" ? 0 : 1;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "result", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

inline int vv_command(bool run_cases, bool pretty) {
    try {
        if (!run_cases) {
            json::Value out = json::Value::object();
            out.set("status", json::Value::string("ok"));
            out.set("packs", vv::packs_json());
            out.set("benchmarks", vv::benchmarks_json());
            print_json(out, pretty);
            return 0;
        }
        json::Value res = vv::run_all_benchmarks();
        print_json(res, pretty);
        return res.at("failed").as_double() == 0 ? 0 : 1;
    } catch (const std::exception& e) {
        job::JobFailure f{"solver_error", e.what(), "vv", "", 6};
        print_json(job::error_json(f), pretty);
        return 6;
    }
}

inline int export_surface_command(
    const std::string& run_dir_str,
    const std::string& set_name,
    const std::string& out_dir_str,
    bool pretty)
{
    try {
        if (out_dir_str.empty()) {
            job::fail(2, "usage_error", "--out", "export-surface requires --out <bundle_dir>");
        }
        fs::path run_dir(run_dir_str);
        fs::path res_path = run_dir / "result.json";
        if (!fs::exists(res_path)) {
            job::fail(7, "io_error", "run", "result.json not found in " + run_dir.string());
        }
        json::Value res = json::Value::parse_file(res_path.string());
        const std::string analysis = res.contains("analysis") ? res.at("analysis").as_string() : "static";
        const std::string run_id = res.contains("name") ? res.at("name").as_string() : run_dir.filename().string();

        fs::path mesh_json_path = run_dir / "mesh.json";
        if (!fs::exists(mesh_json_path)) {
            job::fail(7, "io_error", "mesh", "mesh.json not found in " + run_dir.string());
        }
        json::Value mesh_j = json::Value::parse_file(mesh_json_path.string());
        const int dim = mesh_j.contains("dim") ? static_cast<int>(mesh_j.at("dim").as_int()) : 3;
        const auto& j_nodes = mesh_j.at("nodes").arr_val;
        const size_t total_nodes = j_nodes.size();

        std::vector<int> selected_ids;
        const std::string eff_set = set_name.empty() ? "all" : set_name;
        if (eff_set == "all") {
            selected_ids.reserve(total_nodes);
            for (size_t i = 0; i < total_nodes; ++i) selected_ids.push_back(static_cast<int>(i));
        } else {
            std::string msh_file;
            if (res.contains("mesh") && res.at("mesh").is_object() && res.at("mesh").contains("path")) {
                msh_file = res.at("mesh").at("path").as_string();
            }
            if (msh_file.empty() || !fs::exists(msh_file)) {
                job::fail(7, "io_error", "mesh",
                          "original mesh file required to resolve named set '" + eff_set + "'");
            }
            Mesh m = gmsh_io::load_msh(msh_file);
            if (auto it = m.node_sets.find(eff_set); it != m.node_sets.end()) {
                selected_ids = it->second;
            } else if (auto sit = m.surface_sets.find(eff_set); sit != m.surface_sets.end()) {
                std::set<int> uniq;
                for (const auto& f : sit->second) {
                    for (int nid : f) uniq.insert(nid);
                }
                selected_ids.assign(uniq.begin(), uniq.end());
            } else {
                job::fail(4, "validation_error", "--set",
                          "surface/node set '" + eff_set + "' not found in mesh");
            }
        }

        std::vector<std::array<double, 3>> points;
        points.reserve(selected_ids.size());
        for (int nid : selected_ids) {
            const auto& n = j_nodes[static_cast<size_t>(nid)];
            points.push_back({
                n.at("x").as_double(),
                n.at("y").as_double(),
                n.contains("z") ? n.at("z").as_double() : 0.0
            });
        }

        std::vector<std::array<double, 3>> disp_out;
        fs::path disp_path = run_dir / "displacement.json";
        if (fs::exists(disp_path)) {
            json::Value dj = json::Value::parse_file(disp_path.string());
            const auto& dnodes = dj.at("nodes").arr_val;
            if (dnodes.size() == total_nodes) {
                disp_out.reserve(selected_ids.size());
                for (int nid : selected_ids) {
                    const auto& dn = dnodes[static_cast<size_t>(nid)];
                    disp_out.push_back({
                        dn.at("ux").as_double(),
                        dn.at("uy").as_double(),
                        dn.contains("uz") ? dn.at("uz").as_double() : 0.0
                    });
                }
            }
        }

        std::vector<double> temp_out;
        fs::path temp_path = run_dir / "temperature.json";
        if (fs::exists(temp_path)) {
            json::Value tj = json::Value::parse_file(temp_path.string());
            const auto& tarr = tj.at("temperature").arr_val;
            if (tarr.size() == total_nodes) {
                temp_out.reserve(selected_ids.size());
                for (int nid : selected_ids) {
                    temp_out.push_back(tarr[static_cast<size_t>(nid)].as_double());
                }
            }
        }

        if (disp_out.empty() && temp_out.empty()) {
            job::fail(7, "io_error", "run",
                      "no displacement.json or temperature.json field outputs found in " + run_dir.string());
        }

        const std::string fhash = surface_exchange::write_bundle(
            out_dir_str, run_id, eff_set, dim, points, disp_out, temp_out, analysis);

        json::Value fields_list = json::Value::array();
        if (!disp_out.empty()) fields_list.push(json::Value::string("displacement_m"));
        if (!temp_out.empty()) fields_list.push(json::Value::string("temperature_k"));

        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        out.set("manifest", json::Value::string((fs::path(out_dir_str) / "manifest.json").string()));
        out.set("surface_name", json::Value::string(eff_set));
        out.set("points", json::Value::number(static_cast<double>(points.size())));
        out.set("fields", std::move(fields_list));
        out.set("fields_hash", json::Value::string(fhash));
        print_json(out, pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

inline int report_command(const std::string& run_dir_arg, bool pretty) {
    try {
        fs::path dir = fs::absolute(run_dir_arg).lexically_normal();
        fs::path rp = fs::is_directory(dir) ? (dir / "result.json") : dir;
        if (!fs::exists(rp)) {
            job::fail(7, "io_error", "report", "result.json not found: " + rp.string(),
                      "pass a run directory produced by crucible run; report renders from result.json alone");
        }
        dir = rp.parent_path();
        json::Value result;
        try {
            result = json::Value::parse_file(rp.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "report", std::string("invalid result JSON: ") + e.what());
        }
        const json::Value* sv = result.find("schema_version");
        if (!sv || !sv->is_number() || sv->as_int() != registry::SCHEMA_VERSION) {
            job::fail(3, "schema_error", "report",
                      "unsupported result schema version; this reader supports v" +
                          std::to_string(registry::SCHEMA_VERSION),
                      "re-run the job with this CLI version or use a compatible reader");
        }
        json::Value drift = drift_check(result, dir);
        std::string md = explain::render_markdown(result, drift, dir.string());
        std::string html = explain::render_html(result, drift, dir.string());
        write_text_atomic(dir / "report.md", md);
        write_text_atomic(dir / "report.html", html);

        json::Value missing = json::Value::array();
        const json::Value* plots = result.find("plots");
        if (plots && plots->is_object()) {
            const json::Value* gen = plots->find("generated");
            if (gen && gen->is_array()) {
                for (const auto& g : gen->items()) {
                    if (!g.is_object()) continue;
                    const json::Value* f = g.find("file");
                    if (f && f->is_string() && !fs::exists(dir / f->as_string()))
                        missing.push(json::Value::string(f->as_string()));
                }
            }
        }
        if (!fs::exists(dir / "verification.json"))
            missing.push(json::Value::string("verification.json"));
        if (result.find("explanation") == nullptr)
            missing.push(json::Value::string("explanation section in result.json"));

        const json::Value* e = result.find("error");
        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        out.set("run_dir", json::Value::string(dir.string()));
        out.set("report_md", json::Value::string((dir / "report.md").string()));
        out.set("report_html", json::Value::string((dir / "report.html").string()));
        const json::Value* verdict = result.find("verdict");
        out.set("verdict", verdict && verdict->is_string() ? *verdict : json::Value::string("failed"));
        const json::Value* status = result.find("status");
        out.set("result_status", status && status->is_string() ? *status : json::Value::string("error"));
        out.set("drift", drift);
        out.set("missing_artifacts", std::move(missing));
        if (e) out.set("result_error", *e);
        print_json(out, pretty);
        return 0;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "report", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

// ------------------------------------------------------------------
// run
// ------------------------------------------------------------------
inline double max_displacement(const Mesh& m, const std::vector<double>& u) {
    double max_d = 0.0;
    const int dim = m.effective_dim();
    for (int i = 0; i < m.num_nodes(); ++i) {
        double s = 0.0;
        for (int d = 0; d < dim; ++d) {
            double v = u[static_cast<size_t>(m.dof_index(i, d))];
            s += v * v;
        }
        max_d = std::max(max_d, std::sqrt(s));
    }
    return max_d;
}

inline Node stress_element_centroid(const Mesh& m, int idx) {
    int off = 0;
    auto avg_nodes = [&](const int* ids, int n) {
        Node c{0, 0, 0};
        for (int i = 0; i < n; ++i) {
            const auto& p = m.nodes[static_cast<size_t>(ids[i])];
            c.x += p.x; c.y += p.y; c.z += p.z;
        }
        c.x /= n; c.y /= n; c.z /= n;
        return c;
    };
    if (idx < m.num_quads()) {
        const auto& e = m.quad_elements[static_cast<size_t>(idx)];
        int ids[4] = {e[0], e[1], e[2], e[3]};
        return avg_nodes(ids, 4);
    }
    off += m.num_quads();
    if (idx < off + m.num_quad8s()) {
        const auto& e = m.quad8_elements[static_cast<size_t>(idx - off)];
        int ids[4] = {e[0], e[1], e[2], e[3]};
        return avg_nodes(ids, 4);
    }
    off += m.num_quad8s();
    if (idx < off + m.num_tris()) {
        const auto& e = m.tri_elements[static_cast<size_t>(idx - off)];
        int ids[3] = {e[0], e[1], e[2]};
        return avg_nodes(ids, 3);
    }
    off += m.num_tris();
    if (idx < off + m.num_hexes()) {
        const auto& e = m.hex_elements[static_cast<size_t>(idx - off)];
        int ids[8] = {e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7]};
        return avg_nodes(ids, 8);
    }
    off += m.num_hexes();
    if (idx < off + m.num_tets()) {
        const auto& e = m.tet_elements[static_cast<size_t>(idx - off)];
        int ids[4] = {e[0], e[1], e[2], e[3]};
        return avg_nodes(ids, 4);
    }
    off += m.num_tets();
    if (idx < off + m.num_tet10s()) {
        const auto& e = m.tet10_elements[static_cast<size_t>(idx - off)];
        int ids[4] = {e[0], e[1], e[2], e[3]};
        return avg_nodes(ids, 4);
    }
    return Node{0, 0, 0};
}

inline std::string fields_hash_static(const fea::SolveResult& res) {
    hashutil::Sha256 h;
    h.update_doubles(res.displacement);
    for (const auto& s : res.stresses) {
        const double vals[10] = {s.sigma_xx, s.sigma_yy, s.sigma_zz, s.sigma_xy, s.sigma_yz,
                                 s.sigma_xz, s.von_mises, s.sigma_1, s.sigma_2, s.sigma_3};
        for (double v : vals) h.update_double(v);
    }
    return "sha256:" + h.hex();
}
inline std::string fields_hash_modal(const dynamics::ModalResult& md) {
    hashutil::Sha256 h;
    h.update_doubles(md.frequencies_hz);
    for (const auto& shape : md.mode_shapes) h.update_doubles(shape);
    return "sha256:" + h.hex();
}
inline std::string fields_hash_thermal(const std::vector<double>& T) {
    hashutil::Sha256 h;
    h.update_doubles(T);
    return "sha256:" + h.hex();
}
inline std::string fields_hash_thermoelastic(const std::vector<double>& T,
                                             const fea::SolveResult& res) {
    hashutil::Sha256 h;
    h.update_doubles(T);
    h.update_doubles(res.displacement);
    for (const auto& s : res.stresses) {
        for (double v : {s.sigma_xx, s.sigma_yy, s.sigma_zz, s.sigma_xy,
                         s.sigma_yz, s.sigma_xz, s.von_mises}) {
            h.update_double(v);
        }
    }
    return "sha256:" + h.hex();
}
inline std::string fields_hash_buckling(const buckling::BucklingResult& bres) {
    hashutil::Sha256 h;
    h.update_doubles(bres.load_factors);
    for (const auto& ms : bres.mode_shapes) h.update_doubles(ms);
    return "sha256:" + h.hex();
}
inline std::string fields_hash_plasticity(const plasticity::PlasticityResult& pres) {
    hashutil::Sha256 h;
    h.update_doubles(pres.displacement);
    h.update_doubles(pres.elem_eq_plastic_strain);
    h.update_doubles(pres.elem_von_mises);
    return "sha256:" + h.hex();
}
inline std::string fields_hash_contact(const fea::ActiveSetContactResult& cres) {
    hashutil::Sha256 h;
    h.update_doubles(cres.displacement);
    for (const auto& s : cres.stresses) {
        for (double v : {s.sigma_xx, s.sigma_yy, s.sigma_xy, s.von_mises}) h.update_double(v);
    }
    return "sha256:" + h.hex();
}

inline int run_job_command(const std::string& job_path, const CliOverrides& ov, bool pretty,
                           bool summary = false, const std::string& exe_path = "crucible",
                           const runtime::CancellationToken* cancel_token = nullptr) {
    using clock = std::chrono::steady_clock;
    const auto t_wall = clock::now();

    job::Job j;
    fs::path temp_dir;
    bool temp_created = false;
    fs::path status_path;
    bool status_active = false;
    int status_seq = 0;
    int progress_seq = 0;

    auto wall_s = [&]() {
        return std::chrono::duration<double>(clock::now() - t_wall).count();
    };
    auto update_status = [&](const std::string& status, const std::string& phase,
                             const std::string& verdict, int exit_code,
                             const std::string& error_code) {
        if (!status_active) return;
        ++status_seq;
        atomic_write_json_file(status_path,
                               status_json(j.name, j.analysis, j.output_dir.string(), status_seq,
                                           status, phase, verdict, exit_code, error_code));
    };
    auto emit_progress = [&](const std::string& event, const std::string& phase,
                             const std::string& status, const std::string& verdict,
                             int exit_code) {
        if (!status_active) return;
        ++progress_seq;
        emit_progress_event(event, j.name, j.analysis, progress_seq, phase, status, verdict, exit_code);
    };

    auto print_failure = [&](const job::JobFailure& f) {
        if (status_active) {
            update_status("error", "done", "failed", f.exit_code, f.code);
            emit_progress("run_finished", "done", "error", "failed", f.exit_code);
        }
        json::Value out = job::error_json(f);
        out.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
        out.set("name", json::Value::string(j.name));
        out.set("analysis", json::Value::string(j.analysis));
        out.set("output_dir", json::Value::string(j.output_dir.string()));
        out.set("wall_time_s", json::Value::number(wall_s()));
        out.set("peak_rss_mb", json::Value::number(runtime::peak_rss_mb()));
        if (f.code == "verification_failed") {
            out.set("verdict", json::Value::string("failed"));
            fs::path rj = j.output_dir / "result.json";
            if (fs::exists(rj)) {
                try {
                    json::Value rv = json::Value::parse_file(rj.string());
                    out.set("result_json", json::Value::string(rj.string()));
                    json::Value fc = json::Value::array();
                    if (const json::Value* ver = rv.find("verification")) {
                        if (const json::Value* ch = ver->find("checks")) {
                            if (ch->is_array()) {
                                for (const auto& c : ch->items()) {
                                    if (!c.is_object()) continue;
                                    const json::Value* st = c.find("status");
                                    if (st && st->is_string() && st->as_string() != "pass") {
                                        const json::Value* id = c.find("id");
                                        if (id && id->is_string()) fc.push(*id);
                                    }
                                }
                            }
                        }
                    }
                    out.set("failed_checks", std::move(fc));
                } catch (...) {
                }
            }
        }
        print_json(out, pretty);
        return f.exit_code;
    };

    try {
        j = job::load_job(job_path);
        apply_overrides(j, ov);
        status_path = status_sidecar_path(j.output_dir);
        status_active = true;
        update_status("running", "prepare", "", 0, "");
        emit_progress("run_started", "prepare", "running", "", -1);
        Mesh m = job::load_mesh(j);
        job::validate_job(j, m);
        job::apply_to_mesh(j, m);
        job::ThermalBCs thermal_bcs;
        if (j.analysis == "thermal" || j.analysis == "thermoelastic")
            thermal_bcs = job::resolve_thermal_bcs(j, m);

        const registry::AnalysisCapability* cap = registry::find_analysis(j.analysis);
        if (!cap || !cap->callable) {
            job::fail(4, "not_supported", "job.analysis",
                      "analysis '" + j.analysis + "' is not callable through this contract",
                      "run capabilities for callable and planned analyses");
        }
        const std::string maturity = (cap->maturity == "experimental" || cap->requires_opt_in)
                                         ? "experimental" : cap->maturity;

        job::Plan plan = job::plan_job(j, m);
        verify::ThresholdRequest tr;
        tr.has_residual = j.has_residual_tol;
        tr.residual = j.residual_tol;
        tr.has_equilibrium = j.has_equilibrium_tol;
        tr.equilibrium = j.equilibrium_tol;
        tr.has_energy = j.has_energy_tol;
        tr.energy = j.energy_tol;
        {
            const bool is_cg_expected = (j.analysis == "modal") ? false : (plan.solver == LinearSolverType::CG);
            const double res_def = (j.analysis == "modal")
                                       ? verify::EIGEN_RESIDUAL_TOL
                                       : (is_cg_expected ? verify::RESIDUAL_TOL_CG : verify::RESIDUAL_TOL_DIRECT);
            (void)verify::requested_or_default(tr.has_residual, tr.residual, res_def,
                                               "job.verification.residual_tolerance");
            (void)verify::requested_or_default(tr.has_equilibrium, tr.equilibrium, verify::EQUILIBRIUM_TOL,
                                               "job.verification.equilibrium_tolerance");
            (void)verify::requested_or_default(tr.has_energy, tr.energy, verify::ENERGY_TOL,
                                               "job.verification.energy_tolerance");
        }

        if (!plan.allowed) {
            job::fail(5, "resource_error", "resources.memory_mb", plan.explain,
                      "raise resources.memory_mb, choose solver cg, lower mesh size, "
                      "or set resources.force=true for an intentional over-budget run");
        }

        const std::string expected_hash = job::compute_plan_hash(j, m, plan);
        std::string plan_cmd = "crucible plan " + j.path.string();
        if (ov.has_out) plan_cmd += " --out " + j.output_dir.string();
        if (ov.overwrite) plan_cmd += " --overwrite";
        if (ov.force_budget) plan_cmd += " --force-budget";
        if (ov.has_profile) plan_cmd += " --profile " + std::string(runtime::profile_name(ov.profile));

        if (!ov.has_approve || ov.approve_hash.empty()) {
            job::fail(4, "approval_required", "--approve",
                      "run requires --approve <plan_hash>",
                      "run crucible plan first and pass the returned plan_hash",
                      {{plan_cmd, "compute plan_hash"}});
        }
        if (ov.approve_hash != expected_hash) {
            job::fail(4, "approval_mismatch", "--approve",
                      "provided approval hash '" + ov.approve_hash + "' does not match resolved plan_hash '" + expected_hash + "'",
                      "rerun crucible plan and approve the current plan_hash",
                      {{plan_cmd, "refresh plan_hash"}});
        }

        const fs::path existing_res_path = j.output_dir / "result.json";
        if (fs::exists(existing_res_path)) {
            try {
                json::Value existing = json::Value::parse_file(existing_res_path.string());
                const json::Value* eph = existing.find("plan_hash");
                const json::Value* ev = existing.find("verdict");
                const std::string evs = (ev && ev->is_string()) ? ev->as_string() : "";
                if (eph && eph->is_string() && eph->as_string() == expected_hash &&
                    (evs == "verified" || evs == "usable_with_caveats")) {
                    json::Value dr = drift_check(existing, j.output_dir);
                    const json::Value* dd = dr.find("drift_detected");
                    if (!dd || !dd->is_bool() || !dd->as_bool()) {
                        existing.set("reused", json::Value::boolean(true));
                        update_status("ok", "done", evs, 0, "");
                        emit_progress("run_finished", "done", "ok", evs, 0);
                        if (summary) {
                            print_json(build_summary_json(existing, dr, true), pretty);
                        } else {
                            print_json(existing, pretty);
                        }
                        return 0;
                    }
                }
            } catch (...) {
                // Fall through to normal overwrite check if existing result.json is unreadable.
            }
        }

        if (fs::exists(j.output_dir) && !j.overwrite) {
            job::fail(7, "output_exists", "output_dir",
                      "output directory already exists: " + j.output_dir.string(),
                      "choose a new output_dir, set overwrite true, or pass --overwrite");
        }

        std::string cmd_line = "crucible run " + j.path.string();
        if (ov.has_out) cmd_line += " --out " + j.output_dir.string();
        if (ov.overwrite) cmd_line += " --overwrite";
        if (ov.force_budget) cmd_line += " --force-budget";
        if (ov.has_profile) cmd_line += " --profile " + std::string(runtime::profile_name(ov.profile));
        if (ov.threads >= 0) cmd_line += " --threads " + std::to_string(ov.threads);
        if (ov.memory_mb >= 0) cmd_line += " --memory-mb " + std::to_string(ov.memory_mb);
        if (ov.timeout_s >= 0.0) cmd_line += " --timeout-s " + std::to_string(ov.timeout_s);
        if (ov.experimental) cmd_line += " --experimental";

        update_status("running", "solve", "", 0, "");
        emit_progress("phase", "prepare", "done", "", -1);
        emit_progress("phase", "solve", "started", "", -1);

        std::error_code ec;
        fs::create_directories(j.output_dir.parent_path(), ec);
        temp_dir = j.output_dir.parent_path() / temp_sibling(j.output_dir, "tmp");
        remove_all_quiet(temp_dir);
        fs::create_directories(temp_dir / "logs", ec);
        if (ec) {
            job::fail(7, "io_error", "output_dir",
                      "cannot create temporary output directory: " + ec.message());
        }
        temp_created = true;

        bool failed = false;
        bool ver_failed = false;
        job::JobFailure failure;
        json::Value final_result = json::Value::object();

        {
            CoutRedirect redirect(temp_dir / "logs" / "solver.log");
            const long long budget_bytes =
                static_cast<long long>(plan.budget.memory_mb) * 1024LL * 1024LL;
            runtime::ScopedThreads thread_scope(plan.budget.threads);
            runtime::Deadline deadline(plan.budget.wall_timeout_s);
            runtime::ScopedControl control(cancel_token, &deadline,
                                           j.force_budget ? 0LL : budget_bytes);

            json::Value solver_obj = json::Value::object();
            json::Value results = json::Value::object();
            json::Value resources = json::Value::object();
            resources.set("profile", json::Value::string(runtime::profile_name(plan.budget.profile)));
            resources.set("threads", json::Value::number(plan.budget.threads));
            resources.set("memory_budget_mb", json::Value::number(plan.budget.memory_mb));
            resources.set("timeout_s", json::Value::number(plan.budget.wall_timeout_s));
            resources.set("estimated_peak_mb", json::Value::number(plan.peak_bytes / (1024 * 1024)));
            resources.set("force", json::Value::boolean(plan.allowed && !plan.fits));

            std::vector<std::string> output_names;
            json::Value plots_json = json::Value::object();
            plots_json.set("generated", json::Value::array());
            plots_json.set("recommended", json::Value::array());
            verify::Bundle bundle;
            bool bundle_ready = false;
            std::string fields_hash;

            auto add_output = [&](const std::string& rel) { output_names.push_back(rel); };
            auto absorb_plots = [&](const plots::Manifest& pm) {
                plots_json.set("generated", pm.generated);
                plots_json.set("recommended", pm.recommended);
                for (const auto& f : pm.files) add_output(f);
            };

            try {
                runtime::check_interrupt_now();
                if (j.analysis == "static") {
                    fea::SolverConfig cfg = job::solver_config_for(j);
                    cfg.verbose = false;
                    cfg.solver = plan.solver;
                    cfg.prec = plan.prec;
                    cfg.cancel_token = cancel_token;
                    auto res = fea::solve(m, cfg);
                    const bool is_cg = (res.solver_used == LinearSolverType::CG);
                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string(
                        res.backend_used != "builtin" ? res.backend_used
                                                      : resources::solver_name(res.solver_used)));
                    solver_obj.set("backend", json::Value::string(res.backend_used));
                    solver_obj.set("preconditioner", json::Value::string(
                        res.backend_used != "builtin" ? "n/a (plugin backend)"
                                                      : preconditioners::preconditioner_name(res.prec_used)));
                    solver_obj.set("iterations", json::Value::number(res.cg_iterations));
                    solver_obj.set("converged", json::Value::boolean(is_cg ? res.cg_converged : true));
                    solver_obj.set("solve_time_ms", json::Value::number(res.solve_time_ms));
                    solver_obj.set("assembly_time_ms", json::Value::number(res.assembly_time_ms));
                    solver_obj.set("csr_time_ms", json::Value::number(res.csr_time_ms));
                    solver_obj.set("setup_time_ms", json::Value::number(res.setup_time_ms));
                    solver_obj.set("solve_only_time_ms", json::Value::number(res.solve_only_time_ms));
                    solver_obj.set("postprocess_time_ms", json::Value::number(res.postprocess_time_ms));

                    double max_disp = 0.0;
                    int max_node = -1;
                    const int dim = m.effective_dim();
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double s = 0.0;
                        for (int d = 0; d < dim; ++d) {
                            double v = res.displacement[static_cast<size_t>(m.dof_index(i, d))];
                            s += v * v;
                        }
                        double nrm = std::sqrt(s);
                        if (max_node < 0 || nrm > max_disp) { max_disp = nrm; max_node = i; }
                    }
                    double max_vm = 0.0;
                    int max_elem = -1;
                    for (size_t i = 0; i < res.stresses.size(); ++i) {
                        if (max_elem < 0 || res.stresses[i].von_mises > max_vm) {
                            max_vm = res.stresses[i].von_mises;
                            max_elem = static_cast<int>(i);
                        }
                    }
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("element_stress_count", json::Value::number(static_cast<double>(res.stresses.size())));
                    json::Value ext = json::Value::object();
                    if (max_node >= 0) {
                        json::Value e = json::Value::object();
                        e.set("value", json::Value::number(max_disp));
                        e.set("node", json::Value::number(max_node));
                        const auto& p = m.nodes[static_cast<size_t>(max_node)];
                        char loc[160];
                        std::snprintf(loc, sizeof(loc), "node %d at (%.6g, %.6g, %.6g) m",
                                      max_node, p.x, p.y, p.z);
                        e.set("location", json::Value::string(loc));
                        ext.set("max_displacement", std::move(e));
                    }
                    if (max_elem >= 0) {
                        json::Value e = json::Value::object();
                        e.set("value", json::Value::number(max_vm));
                        e.set("element", json::Value::number(max_elem));
                        Node c = stress_element_centroid(m, max_elem);
                        char loc[160];
                        std::snprintf(loc, sizeof(loc), "element %d centroid at (%.6g, %.6g, %.6g) m",
                                      max_elem, c.x, c.y, c.z);
                        e.set("location", json::Value::string(loc));
                        ext.set("max_von_mises", std::move(e));
                    }
                    results.set("extremes", std::move(ext));

                    bundle = verify::verify_static(j, m, res, res.solver_used, tr);
                    bundle.maturity = maturity;
                    if (maturity == "experimental") {
                        bundle.caveats.push_back({"experimental_capability",
                            "analysis '" + j.analysis + "' is experimental and requires explicit opt-in",
                            "Treat results as provisional; full V&V coverage is pending"});
                    }
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_static(res);

                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, res.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, res.stresses);
                        add_output("stress.json");
                        postprocess::write_meta_json((temp_dir / "meta.json").string(), m, res.displacement,
                                                     res.stresses, res.cg_iterations, res.solve_time_ms);
                        add_output("meta.json");
                        if (j.vtk) {
                            vtk_export::write_vtu((temp_dir / "result.vtu").string(), m,
                                                  res.displacement, res.stresses);
                            add_output("result.vtu");
                        }
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            res.displacement, res.stresses));
                    }
                } else if (j.analysis == "modal") {
                    const auto modal_t0 = std::chrono::steady_clock::now();
                    auto K_csr = fea::assemble(m, j.integration).to_csr();
                    dynamics::ModalConfig modal_cfg;
                    modal_cfg.solver = plan.solver;
                    modal_cfg.prec = plan.prec;
                    modal_cfg.cg_max_iter = j.cg_max_iter;
                    modal_cfg.cg_tol = j.cg_tol;
                    modal_cfg.shift_hz = j.modal_shift_hz;
                    auto modal = dynamics::modal_analysis(m, K_csr, j.modal_modes, 100, 1e-8,
                                                          modal_cfg);
                    const double modal_ms = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - modal_t0).count();
                    const bool modal_cg = (modal.solver_path == LinearSolverType::CG);
                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string(resources::solver_name(modal.solver_path)));
                    solver_obj.set("preconditioner", json::Value::string(
                        modal_cg ? preconditioners::preconditioner_name(modal.prec_used)
                                 : "n/a (direct subspace)"));
                    solver_obj.set("algorithm", json::Value::string(modal.algorithm));
                    solver_obj.set("shift_hz", json::Value::number(modal.shift_hz));
                    solver_obj.set("iterations", json::Value::number(modal.iterations));
                    solver_obj.set("inner_iterations", json::Value::number(modal.inner_iterations));
                    solver_obj.set("converged", json::Value::boolean(modal.converged));
                    solver_obj.set("inner_converged", json::Value::boolean(modal.inner_converged));
                    solver_obj.set("solve_time_ms", json::Value::number(modal_ms));
                    if (!modal.iteration_residuals.empty()) {
                        json::Value hist = json::Value::array();
                        for (double rv : modal.iteration_residuals)
                            hist.push(json::Value::number(rv));
                        solver_obj.set("residual_history", std::move(hist));
                    }

                    results.set("num_modes", json::Value::number(modal.num_modes));
                    json::Value freqs = json::Value::array();
                    for (double f : modal.frequencies_hz) freqs.push(json::Value::number(f));
                    results.set("frequencies_hz", std::move(freqs));
                    if (!modal.frequencies_hz.empty()) {
                        results.set("min_frequency_hz", json::Value::number(modal.frequencies_hz.front()));
                        results.set("max_frequency_hz", json::Value::number(modal.frequencies_hz.back()));
                    } else {
                        results.set("min_frequency_hz", json::Value::number(0.0));
                        results.set("max_frequency_hz", json::Value::number(0.0));
                    }

                    bundle = verify::verify_modal(j, m, modal.frequencies_hz, modal.mode_shapes,
                                                  j.modal_modes, modal.iterations, modal.converged,
                                                  modal.max_eigen_residual,
                                                  modal.eigen_residual_available, tr);
                    bundle.maturity = maturity;
                    if (maturity == "experimental") {
                        bundle.caveats.push_back({"experimental_capability",
                            "analysis '" + j.analysis + "' is experimental and requires explicit opt-in",
                            "Treat results as provisional; full V&V coverage is pending"});
                    }
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_modal(modal);

                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        json::Value mj = json::Value::object();
                        mj.set("frequencies_hz", results.at("frequencies_hz"));
                        mj.set("num_modes", json::Value::number(modal.num_modes));
                        { std::ofstream mf(temp_dir / "modal.json"); mf << mj.dump(true) << "\n"; }
                        add_output("modal.json");
                        if (j.vtk && !modal.mode_shapes.empty()) {
                            vtk_export::write_vtu((temp_dir / "mode1.vtu").string(), m, modal.mode_shapes[0]);
                            add_output("mode1.vtu");
                        }
                        absorb_plots(plots::generate_modal(temp_dir.string(), j.name, j, m,
                                                           modal.frequencies_hz, modal.mode_shapes));
                    }
                } else if (j.analysis == "thermal") {
                    if (m.effective_dim() == 2) {
                        std::vector<double> heat_gen(static_cast<size_t>(m.num_quads()), j.heat_source);
                        const bool use_cg = (plan.solver == LinearSolverType::CG);
                        auto res = thermal::solve_thermal(
                            m.nodes, m.quad_elements, m.mat, m.mat.t,
                            thermal_bcs.dirichlet, thermal_bcs.neumann_2d, {},
                            heat_gen, use_cg, j.cg_tol, j.cg_max_iter, plan.solver);
                        if (!res.success) {
                            job::fail(6, "solver_error", "solver",
                                      "thermal solve failed: " + res.error_message,
                                      "check temperature constraints and material k");
                        }
                        const bool cg_ok = use_cg ? res.cg_converged : true;
                        double tmin = 0, tmax = 0;
                        int imin = -1, imax = -1;
                        for (size_t i = 0; i < res.temperature.size(); ++i) {
                            double T = res.temperature[i];
                            if (imin < 0 || T < tmin) { tmin = T; imin = static_cast<int>(i); }
                            if (imax < 0 || T > tmax) { tmax = T; imax = static_cast<int>(i); }
                        }
                        results.set("min_temperature_k", json::Value::number(tmin));
                        results.set("max_temperature_k", json::Value::number(tmax));
                        json::Value ext = json::Value::object();
                        auto add_temp_ext = [&](const char* key, int node, double val) {
                            if (node < 0) return;
                            json::Value e = json::Value::object();
                            e.set("value", json::Value::number(val));
                            e.set("node", json::Value::number(node));
                            const auto& p = m.nodes[static_cast<size_t>(node)];
                            char loc[160];
                            std::snprintf(loc, sizeof(loc), "node %d at (%.6g, %.6g, %.6g) m", node, p.x, p.y, p.z);
                            e.set("location", json::Value::string(loc));
                            ext.set(key, std::move(e));
                        };
                        add_temp_ext("min_temperature", imin, tmin);
                        add_temp_ext("max_temperature", imax, tmax);
                        results.set("extremes", std::move(ext));
                        solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                        solver_obj.set("used", json::Value::string(resources::solver_name(plan.solver)));
                        solver_obj.set("preconditioner", json::Value::string("jacobi"));
                        solver_obj.set("iterations", json::Value::number(res.cg_iterations));
                        solver_obj.set("converged", json::Value::boolean(cg_ok));
                        solver_obj.set("solve_time_ms", json::Value::number(res.solve_time_ms));

                        std::vector<bool> constrained(static_cast<size_t>(m.num_nodes()), false);
                        for (const auto& d : thermal_bcs.dirichlet)
                            if (d.node >= 0 && d.node < m.num_nodes()) constrained[static_cast<size_t>(d.node)] = true;
                        auto lm = verify::linear_metrics(res.K_thermal, res.f_thermal, res.temperature, constrained);
                        bundle = verify::verify_thermal(j, m, res.temperature, lm.residual_relative, lm.finite,
                                                        lm.equilibrium_relative, lm.energy_relative,
                                                        use_cg, cg_ok, res.cg_iterations, j.cg_max_iter, tr);
                        bundle.maturity = maturity;
                        bundle.finalize();
                        bundle_ready = true;
                        fields_hash = fields_hash_thermal(res.temperature);

                        if (bundle.verdict != "failed") {
                            postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                            add_output("mesh.json");
                            postprocess::write_temperature_json((temp_dir / "temperature.json").string(),
                                                                m.nodes, res.temperature);
                            add_output("temperature.json");
                            postprocess::write_heat_flux_json((temp_dir / "heat_flux.json").string(),
                                                              res.heat_flux_x, res.heat_flux_y);
                            add_output("heat_flux.json");
                            postprocess::write_thermal_meta_json(
                                (temp_dir / "meta.json").string(), m.num_nodes(), m.num_quads(),
                                m.mat.k, tmin, tmax, res.solve_time_ms, res.cg_iterations);
                            add_output("meta.json");
                            if (j.vtk) {
                                vtk_export::write_vtu((temp_dir / "result.vtu").string(), m, {}, {},
                                                      res.temperature);
                                add_output("result.vtu");
                            }
                            std::vector<double> fmag;
                            for (size_t i = 0; i < res.heat_flux_x.size(); ++i)
                                fmag.push_back(std::hypot(res.heat_flux_x[i], res.heat_flux_y[i]));
                            absorb_plots(plots::generate_thermal(temp_dir.string(), j.name, j, m,
                                                                 res.temperature, res.heat_flux_x,
                                                                 res.heat_flux_y, fmag));
                        }
                    } else {
                        thermal_3d::Thermal3DConfig tcfg;
                        tcfg.solver = plan.solver;
                        tcfg.cg_max_iter = j.cg_max_iter;
                        tcfg.cg_tol = j.cg_tol;
                        tcfg.verbose = false;
                        auto res = thermal_3d::solve_thermal_3d(
                            m, thermal_bcs.dirichlet, thermal_bcs.flux_3d,
                            thermal_bcs.convection_3d, j.heat_source, tcfg);
                        const bool use_cg = (plan.solver == LinearSolverType::CG);
                        if (!res.success && !use_cg) {
                            job::fail(6, "solver_error", "solver", "thermal 3D solve failed",
                                      "check temperature constraints and material k");
                        }
                        const bool cg_ok = use_cg ? res.success : true;
                        double tmin = 0, tmax = 0;
                        int imin = -1, imax = -1;
                        for (size_t i = 0; i < res.temperature.size(); ++i) {
                            double T = res.temperature[i];
                            if (imin < 0 || T < tmin) { tmin = T; imin = static_cast<int>(i); }
                            if (imax < 0 || T > tmax) { tmax = T; imax = static_cast<int>(i); }
                        }
                        results.set("min_temperature_k", json::Value::number(tmin));
                        results.set("max_temperature_k", json::Value::number(tmax));
                        json::Value ext = json::Value::object();
                        auto add_temp_ext = [&](const char* key, int node, double val) {
                            if (node < 0) return;
                            json::Value e = json::Value::object();
                            e.set("value", json::Value::number(val));
                            e.set("node", json::Value::number(node));
                            const auto& p = m.nodes[static_cast<size_t>(node)];
                            char loc[160];
                            std::snprintf(loc, sizeof(loc), "node %d at (%.6g, %.6g, %.6g) m", node, p.x, p.y, p.z);
                            e.set("location", json::Value::string(loc));
                            ext.set(key, std::move(e));
                        };
                        add_temp_ext("min_temperature", imin, tmin);
                        add_temp_ext("max_temperature", imax, tmax);
                        results.set("extremes", std::move(ext));
                        solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                        solver_obj.set("used", json::Value::string(resources::solver_name(plan.solver)));
                        solver_obj.set("preconditioner", json::Value::string("ssor"));
                        solver_obj.set("iterations", json::Value::number(res.cg_iterations));
                        solver_obj.set("converged", json::Value::boolean(cg_ok));
                        solver_obj.set("solve_time_ms", json::Value::number(res.solve_time_ms));

                        std::vector<bool> constrained(static_cast<size_t>(m.num_nodes()), false);
                        for (const auto& d : thermal_bcs.dirichlet)
                            if (d.node >= 0 && d.node < m.num_nodes()) constrained[static_cast<size_t>(d.node)] = true;
                        bundle = verify::verify_thermal(j, m, res.temperature,
                                                        res.residual_relative, res.metrics_available,
                                                        res.equilibrium_relative, res.energy_relative,
                                                        use_cg, cg_ok, res.cg_iterations, j.cg_max_iter, tr);
                        bundle.maturity = maturity;
                        bundle.finalize();
                        bundle_ready = true;
                        fields_hash = fields_hash_thermal(res.temperature);

                        if (bundle.verdict != "failed") {
                            postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                            add_output("mesh.json");
                            postprocess::write_temperature_json((temp_dir / "temperature.json").string(),
                                                                m.nodes, res.temperature);
                            add_output("temperature.json");
                            postprocess::write_thermal_meta_json(
                                (temp_dir / "meta.json").string(), m.num_nodes(), m.num_tet10s(),
                                m.mat.k, tmin, tmax, res.solve_time_ms, res.cg_iterations);
                            add_output("meta.json");
                            if (j.vtk) {
                                vtk_export::write_vtu((temp_dir / "result.vtu").string(), m, {}, {},
                                                      res.temperature);
                                add_output("result.vtu");
                            }
                            absorb_plots(plots::generate_thermal(temp_dir.string(), j.name, j, m,
                                                                 res.temperature, {}, {}, {}));
                        }
                    }
                } else if (j.analysis == "thermoelastic") {
                    std::vector<double> T_field;
                    double t_res_rel = 1.0;
                    bool t_ok = false;
                    if (m.effective_dim() == 2) {
                        std::vector<double> heat_gen(static_cast<size_t>(m.num_quads()), j.heat_source);
                        const bool use_cg = (plan.solver == LinearSolverType::CG);
                        auto tres = thermal::solve_thermal(
                            m.nodes, m.quad_elements, m.mat, m.mat.t,
                            thermal_bcs.dirichlet, thermal_bcs.neumann_2d, {},
                            heat_gen, use_cg, j.cg_tol, j.cg_max_iter, plan.solver);
                        if (!tres.success) {
                            job::fail(6, "solver_error", "solver",
                                      "thermoelastic thermal solve failed: " + tres.error_message,
                                      "check temperature constraints and material k");
                        }
                        t_ok = !use_cg || tres.cg_converged;
                        std::vector<bool> t_con(static_cast<size_t>(m.num_nodes()), false);
                        for (const auto& d : thermal_bcs.dirichlet)
                            if (d.node >= 0 && d.node < m.num_nodes()) t_con[static_cast<size_t>(d.node)] = true;
                        auto lm = verify::linear_metrics(tres.K_thermal, tres.f_thermal, tres.temperature, t_con);
                        t_res_rel = lm.residual_relative;
                        T_field = std::move(tres.temperature);
                    } else {
                        thermal_3d::Thermal3DConfig tcfg;
                        tcfg.solver = plan.solver;
                        tcfg.cg_max_iter = j.cg_max_iter;
                        tcfg.cg_tol = j.cg_tol;
                        tcfg.verbose = false;
                        auto tres = thermal_3d::solve_thermal_3d(
                            m, thermal_bcs.dirichlet, thermal_bcs.flux_3d,
                            thermal_bcs.convection_3d, j.heat_source, tcfg);
                        const bool use_cg = (plan.solver == LinearSolverType::CG);
                        if (!tres.success && !use_cg) {
                            job::fail(6, "solver_error", "solver", "thermoelastic 3D thermal solve failed",
                                      "check temperature constraints and material k");
                        }
                        t_ok = !use_cg || tres.success;
                        t_res_rel = tres.residual_relative;
                        T_field = std::move(tres.temperature);
                    }
                    m.temperature = T_field;
                    m.T_ref = j.t_ref;
                    fea::SolverConfig cfg = job::solver_config_for(j);
                    cfg.verbose = false;
                    cfg.solver = plan.solver;
                    cfg.prec = plan.prec;
                    cfg.cancel_token = cancel_token;
                    auto sres = fea::solve(m, cfg);
                    const bool is_cg = (sres.solver_used == LinearSolverType::CG);
                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string(resources::solver_name(sres.solver_used)));
                    solver_obj.set("backend", json::Value::string(sres.backend_used));
                    solver_obj.set("preconditioner", json::Value::string(
                        preconditioners::preconditioner_name(sres.prec_used)));
                    solver_obj.set("iterations", json::Value::number(sres.cg_iterations));
                    solver_obj.set("converged", json::Value::boolean((is_cg ? sres.cg_converged : true) && t_ok));
                    solver_obj.set("solve_time_ms", json::Value::number(sres.solve_time_ms));

                    double tmin = T_field.empty() ? 0.0 : T_field[0];
                    double tmax = tmin;
                    for (double t : T_field) { tmin = std::min(tmin, t); tmax = std::max(tmax, t); }
                    double max_disp = 0.0;
                    const int dim = m.effective_dim();
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double s = 0.0;
                        for (int d = 0; d < dim; ++d) {
                            double v = sres.displacement[static_cast<size_t>(m.dof_index(i, d))];
                            s += v * v;
                        }
                        max_disp = std::max(max_disp, std::sqrt(s));
                    }
                    double max_vm = 0.0;
                    for (const auto& st : sres.stresses) max_vm = std::max(max_vm, st.von_mises);
                    results.set("min_temperature_k", json::Value::number(tmin));
                    results.set("max_temperature_k", json::Value::number(tmax));
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("element_stress_count", json::Value::number(static_cast<double>(sres.stresses.size())));

                    bundle = verify::verify_thermoelastic(j, m, T_field, t_res_rel, t_ok,
                                                          sres, sres.solver_used, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_thermoelastic(T_field, sres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_temperature_json((temp_dir / "temperature.json").string(), m.nodes, T_field);
                        add_output("temperature.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, sres.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, sres.stresses);
                        add_output("stress.json");
                        if (j.vtk) {
                            vtk_export::write_vtu((temp_dir / "result.vtu").string(), m, sres.displacement, sres.stresses, T_field);
                            add_output("result.vtu");
                        }
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            sres.displacement, sres.stresses));
                    }
                } else if (j.analysis == "plasticity") {
                    auto f_ext = fea::build_rhs(m);
                    plasticity::PlasticityConfig pcfg;
                    pcfg.load_steps = j.load_steps;
                    pcfg.max_nr_iter = j.max_nr_iter;
                    pcfg.tol = j.nr_tol;
                    pcfg.elem_sigma_y0.assign(static_cast<size_t>(m.num_tet10s()), m.mat.sigma_y);
                    pcfg.elem_hardening_H.assign(static_cast<size_t>(m.num_tet10s()), m.mat.hardening_h);
                    for (int e = 0; e < m.num_tet10s(); ++e) {
                        const auto& mat_e = m.material_for_element(e);
                        pcfg.elem_sigma_y0[static_cast<size_t>(e)] = mat_e.sigma_y;
                        pcfg.elem_hardening_H[static_cast<size_t>(e)] = mat_e.hardening_h;
                    }
                    auto pres = plasticity::solve_elastoplastic_t10(m, f_ext, pcfg);
                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("newton_raphson_j2"));
                    solver_obj.set("iterations", json::Value::number(pres.total_nr_iters));
                    solver_obj.set("converged", json::Value::boolean(pres.converged));

                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double s = 0.0;
                        for (int d = 0; d < 3; ++d) {
                            double v = pres.displacement[static_cast<size_t>(m.dof_index(i, d))];
                            s += v * v;
                        }
                        max_disp = std::max(max_disp, std::sqrt(s));
                    }
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(pres.max_von_mises));
                    results.set("max_eq_plastic_strain", json::Value::number(pres.max_eq_plastic_strain));
                    results.set("total_nr_iters", json::Value::number(pres.total_nr_iters));

                    bundle = verify::verify_plasticity(j, m, pres.displacement, pres.elem_von_mises,
                                                       pres.elem_eq_plastic_strain, pres.total_nr_iters,
                                                       pres.converged, pres.final_residual, j.nr_tol, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_plasticity(pres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, pres.displacement);
                        add_output("displacement.json");
                        json::Value pjson = json::Value::object();
                        pjson.set("converged", json::Value::boolean(pres.converged));
                        pjson.set("total_nr_iters", json::Value::number(pres.total_nr_iters));
                        pjson.set("max_eq_plastic_strain", json::Value::number(pres.max_eq_plastic_strain));
                        pjson.set("max_von_mises_pa", json::Value::number(pres.max_von_mises));
                        std::ofstream pf(temp_dir / "plasticity.json");
                        pf << pjson.dump(true) << "\n";
                        add_output("plasticity.json");
                    }
                } else if (j.analysis == "contact") {
                    std::vector<int> slave_nodes;
                    contact::ContactSurface master_surf;
                    for (const auto& bc : j.bcs) {
                        if (bc.type != "contact_pair") continue;
                        auto s_ids = job::node_ids_for(j, m, bc);
                        slave_nodes.insert(slave_nodes.end(), s_ids.begin(), s_ids.end());
                        for (size_t k = 0; k + 1 < bc.master_nodes.size(); ++k) {
                            master_surf.add_segment(bc.master_nodes[k], bc.master_nodes[k + 1]);
                        }
                    }
                    fea::ActiveSetContactConfig ccfg;
                    ccfg.penalty = j.contact_penalty;
                    ccfg.max_iter = j.contact_max_iter;
                    ccfg.integration = j.integration;
                    auto cres = fea::solve_contact_active_set(m, slave_nodes, master_surf, ccfg);

                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("active_set_penalty"));
                    solver_obj.set("iterations", json::Value::number(cres.iterations));
                    solver_obj.set("converged", json::Value::boolean(cres.converged));
                    solver_obj.set("solve_time_ms", json::Value::number(cres.solve_time_ms));

                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double dx = cres.displacement[static_cast<size_t>(m.dof_index(i, 0))];
                        double dy = cres.displacement[static_cast<size_t>(m.dof_index(i, 1))];
                        max_disp = std::max(max_disp, std::hypot(dx, dy));
                    }
                    double max_vm = 0.0;
                    for (const auto& st : cres.stresses) max_vm = std::max(max_vm, st.von_mises);
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("max_penetration_m", json::Value::number(cres.max_penetration));
                    results.set("active_contact_pairs", json::Value::number(cres.active_pairs));

                    bundle = verify::verify_contact(j, m, cres.displacement, cres.iterations, cres.converged,
                                                    cres.linear_residual, cres.max_penetration,
                                                    ccfg.penetration_tol, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_contact(cres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, cres.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, cres.stresses);
                        add_output("stress.json");
                        json::Value cjson = json::Value::object();
                        cjson.set("converged", json::Value::boolean(cres.converged));
                        cjson.set("iterations", json::Value::number(cres.iterations));
                        cjson.set("active_pairs", json::Value::number(cres.active_pairs));
                        cjson.set("max_penetration_m", json::Value::number(cres.max_penetration));
                        std::ofstream cf(temp_dir / "contact.json");
                        cf << cjson.dump(true) << "\n";
                        add_output("contact.json");
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            cres.displacement, cres.stresses));
                    }
                } else if (j.analysis == "nonlinear") {
                    auto f_ext = fea::build_rhs(m);
                    nonlinear::NewtonRaphsonConfig ncfg;
                    ncfg.load_steps = j.load_steps;
                    ncfg.max_iterations = j.max_nr_iter;
                    ncfg.relative_tolerance = j.nr_tol;
                    ncfg.initial_load_fraction = 1.0 / static_cast<double>(std::max(1, j.load_steps));
                    ncfg.verbose = false;
                    auto nres = nonlinear::newton_raphson(m, f_ext, ncfg);
                    auto stresses = postprocess::compute_all_stresses(m, nres.displacement);
                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double ux = nres.displacement[static_cast<size_t>(m.dof_index(i, 0))];
                        double uy = nres.displacement[static_cast<size_t>(m.dof_index(i, 1))];
                        max_disp = std::max(max_disp, std::sqrt(ux * ux + uy * uy));
                    }
                    double max_vm = 0.0;
                    for (const auto& s : stresses) max_vm = std::max(max_vm, s.von_mises);

                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("total_lagrangian_nr"));
                    solver_obj.set("iterations", json::Value::number(nres.iterations));
                    solver_obj.set("converged", json::Value::boolean(nres.converged));
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("newton_iterations", json::Value::number(nres.iterations));

                    bundle = verify::verify_nonlinear(j, m, nres.displacement, stresses,
                                                      nres.iterations, nres.converged,
                                                      nres.final_residual_norm);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    hashutil::Sha256 nh;
                    nh.update_doubles(nres.displacement);
                    fields_hash = nh.hex();
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, nres.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, stresses);
                        add_output("stress.json");
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            nres.displacement, stresses));
                    }
                } else if (j.analysis == "buckling") {
                    fea::SolverConfig cfg = job::solver_config_for(j);
                    cfg.verbose = false;
                    cfg.solver = plan.solver;
                    cfg.prec = plan.prec;
                    cfg.cancel_token = cancel_token;
                    auto sres = fea::solve(m, cfg);
                    std::vector<bool> s_con(static_cast<size_t>(m.num_dofs()), false);
                    for (const auto& bc : m.dirichlet) {
                        int dof = m.dof_index(bc.node, bc.dof);
                        if (dof >= 0 && dof < m.num_dofs()) s_con[static_cast<size_t>(dof)] = true;
                    }
                    auto lm = verify::linear_metrics(sres.K_csr, sres.f, sres.displacement, s_con);
                    const double s_res = lm.residual_relative;
                    auto bres = buckling::linear_buckling(m, sres.displacement, j.buckling_modes, 100, 1e-7, cfg.integration);
                    const double b_res = buckling::max_buckling_residual(m, sres.displacement, bres, cfg.integration);

                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string(resources::solver_name(sres.solver_used)));
                    solver_obj.set("iterations", json::Value::number(bres.iterations));
                    solver_obj.set("converged", json::Value::boolean(bres.converged));
                    solver_obj.set("solve_time_ms", json::Value::number(sres.solve_time_ms));

                    json::Value lfs = json::Value::array();
                    for (double lf : bres.load_factors) lfs.push(json::Value::number(lf));
                    results.set("load_factors", std::move(lfs));
                    if (!bres.load_factors.empty()) {
                        results.set("critical_load_factor", json::Value::number(bres.load_factors[0]));
                    }

                    bundle = verify::verify_buckling(j, m, bres.load_factors, bres.mode_shapes,
                                                     j.buckling_modes, bres.iterations, bres.converged,
                                                     b_res, s_res, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_buckling(bres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        json::Value bjson = json::Value::object();
                        bjson.set("iterations", json::Value::number(bres.iterations));
                        bjson.set("converged", json::Value::boolean(bres.converged));
                        bjson.set("max_buckling_residual", json::Value::number(b_res));
                        json::Value arr = json::Value::array();
                        for (double lf : bres.load_factors) arr.push(json::Value::number(lf));
                        bjson.set("load_factors", std::move(arr));
                        std::ofstream bf(temp_dir / "buckling.json");
                        bf << bjson.dump(true) << "\n";
                        add_output("buckling.json");
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            sres.displacement, sres.stresses));
                    }
                } else if (j.analysis == "plasticity") {
                    auto f_ext = fea::build_rhs(m);
                    plasticity::PlasticityConfig pcfg;
                    pcfg.load_steps = j.load_steps;
                    pcfg.max_nr_iter = j.max_nr_iter;
                    pcfg.tol = j.nr_tol;
                    pcfg.elem_sigma_y0.assign(static_cast<size_t>(m.num_tet10s()), m.mat.sigma_y);
                    pcfg.elem_hardening_H.assign(static_cast<size_t>(m.num_tet10s()), m.mat.hardening_h);
                    for (int e = 0; e < m.num_tet10s(); ++e) {
                        const auto& mat_e = m.material_for_element(e);
                        pcfg.elem_sigma_y0[static_cast<size_t>(e)] = mat_e.sigma_y;
                        pcfg.elem_hardening_H[static_cast<size_t>(e)] = mat_e.hardening_h;
                    }
                    auto pres = plasticity::solve_elastoplastic_t10(m, f_ext, pcfg);
                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("newton_raphson_j2"));
                    solver_obj.set("iterations", json::Value::number(pres.total_nr_iters));
                    solver_obj.set("converged", json::Value::boolean(pres.converged));

                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double s = 0.0;
                        for (int d = 0; d < 3; ++d) {
                            double v = pres.displacement[static_cast<size_t>(m.dof_index(i, d))];
                            s += v * v;
                        }
                        max_disp = std::max(max_disp, std::sqrt(s));
                    }
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(pres.max_von_mises));
                    results.set("max_eq_plastic_strain", json::Value::number(pres.max_eq_plastic_strain));
                    results.set("total_nr_iters", json::Value::number(pres.total_nr_iters));

                    bundle = verify::verify_plasticity(j, m, pres.displacement, pres.elem_von_mises,
                                                       pres.elem_eq_plastic_strain, pres.total_nr_iters,
                                                       pres.converged, pres.final_residual, j.nr_tol, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_plasticity(pres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, pres.displacement);
                        add_output("displacement.json");
                        json::Value pjson = json::Value::object();
                        pjson.set("converged", json::Value::boolean(pres.converged));
                        pjson.set("total_nr_iters", json::Value::number(pres.total_nr_iters));
                        pjson.set("max_eq_plastic_strain", json::Value::number(pres.max_eq_plastic_strain));
                        pjson.set("max_von_mises_pa", json::Value::number(pres.max_von_mises));
                        std::ofstream pf(temp_dir / "plasticity.json");
                        pf << pjson.dump(true) << "\n";
                        add_output("plasticity.json");
                    }
                } else if (j.analysis == "contact") {
                    std::vector<int> slave_nodes;
                    contact::ContactSurface master_surf;
                    for (const auto& bc : j.bcs) {
                        if (bc.type != "contact_pair") continue;
                        auto s_ids = job::node_ids_for(j, m, bc);
                        slave_nodes.insert(slave_nodes.end(), s_ids.begin(), s_ids.end());
                        for (size_t k = 0; k + 1 < bc.master_nodes.size(); ++k) {
                            master_surf.add_segment(bc.master_nodes[k], bc.master_nodes[k + 1]);
                        }
                    }
                    fea::ActiveSetContactConfig ccfg;
                    ccfg.penalty = j.contact_penalty;
                    ccfg.max_iter = j.contact_max_iter;
                    ccfg.integration = j.integration;
                    auto cres = fea::solve_contact_active_set(m, slave_nodes, master_surf, ccfg);

                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("active_set_penalty"));
                    solver_obj.set("iterations", json::Value::number(cres.iterations));
                    solver_obj.set("converged", json::Value::boolean(cres.converged));
                    solver_obj.set("solve_time_ms", json::Value::number(cres.solve_time_ms));

                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double dx = cres.displacement[static_cast<size_t>(m.dof_index(i, 0))];
                        double dy = cres.displacement[static_cast<size_t>(m.dof_index(i, 1))];
                        max_disp = std::max(max_disp, std::hypot(dx, dy));
                    }
                    double max_vm = 0.0;
                    for (const auto& st : cres.stresses) max_vm = std::max(max_vm, st.von_mises);
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("max_penetration_m", json::Value::number(cres.max_penetration));
                    results.set("active_contact_pairs", json::Value::number(cres.active_pairs));

                    bundle = verify::verify_contact(j, m, cres.displacement, cres.iterations, cres.converged,
                                                    cres.linear_residual, cres.max_penetration,
                                                    ccfg.penetration_tol, tr);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    fields_hash = fields_hash_contact(cres);
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, cres.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, cres.stresses);
                        add_output("stress.json");
                        json::Value cjson = json::Value::object();
                        cjson.set("converged", json::Value::boolean(cres.converged));
                        cjson.set("iterations", json::Value::number(cres.iterations));
                        cjson.set("active_pairs", json::Value::number(cres.active_pairs));
                        cjson.set("max_penetration_m", json::Value::number(cres.max_penetration));
                        std::ofstream cf(temp_dir / "contact.json");
                        cf << cjson.dump(true) << "\n";
                        add_output("contact.json");
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            cres.displacement, cres.stresses));
                    }
                } else if (j.analysis == "nonlinear") {
                    auto f_ext = fea::build_rhs(m);
                    nonlinear::NewtonRaphsonConfig ncfg;
                    ncfg.load_steps = j.load_steps;
                    ncfg.max_iterations = j.max_nr_iter;
                    ncfg.relative_tolerance = j.nr_tol;
                    ncfg.initial_load_fraction = 1.0 / static_cast<double>(std::max(1, j.load_steps));
                    ncfg.verbose = false;
                    auto nres = nonlinear::newton_raphson(m, f_ext, ncfg);
                    auto stresses = postprocess::compute_all_stresses(m, nres.displacement);
                    double max_disp = 0.0;
                    for (int i = 0; i < m.num_nodes(); ++i) {
                        double ux = nres.displacement[static_cast<size_t>(m.dof_index(i, 0))];
                        double uy = nres.displacement[static_cast<size_t>(m.dof_index(i, 1))];
                        max_disp = std::max(max_disp, std::sqrt(ux * ux + uy * uy));
                    }
                    double max_vm = 0.0;
                    for (const auto& s : stresses) max_vm = std::max(max_vm, s.von_mises);

                    solver_obj.set("requested", json::Value::string(resources::solver_name(j.solver)));
                    solver_obj.set("used", json::Value::string("total_lagrangian_nr"));
                    solver_obj.set("iterations", json::Value::number(nres.iterations));
                    solver_obj.set("converged", json::Value::boolean(nres.converged));
                    results.set("max_displacement_m", json::Value::number(max_disp));
                    results.set("max_von_mises_pa", json::Value::number(max_vm));
                    results.set("newton_iterations", json::Value::number(nres.iterations));

                    bundle = verify::verify_nonlinear(j, m, nres.displacement, stresses,
                                                      nres.iterations, nres.converged,
                                                      nres.final_residual_norm);
                    bundle.maturity = maturity;
                    bundle.finalize();
                    bundle_ready = true;
                    hashutil::Sha256 nh;
                    nh.update_doubles(nres.displacement);
                    fields_hash = nh.hex();
                    if (bundle.verdict != "failed") {
                        postprocess::write_mesh_json((temp_dir / "mesh.json").string(), m);
                        add_output("mesh.json");
                        postprocess::write_displacement_json((temp_dir / "displacement.json").string(), m, nres.displacement);
                        add_output("displacement.json");
                        postprocess::write_stress_json((temp_dir / "stress.json").string(), m, stresses);
                        add_output("stress.json");
                        absorb_plots(plots::generate_static(temp_dir.string(), j.name, j, m,
                                                            nres.displacement, stresses));
                    }
                }
            } catch (const runtime::Interrupted& e) {
                failed = true;
                failure.code = (e.reason == runtime::InterruptReason::MEMORY_BUDGET)
                                   ? "memory_budget_exceeded"
                                   : (e.reason == runtime::InterruptReason::TIMED_OUT ? "timeout" : "cancelled");
                failure.message = e.what();
                failure.field = "resources";
                failure.hint = (e.reason == runtime::InterruptReason::MEMORY_BUDGET)
                                   ? "lower mesh size, use solver cg, or raise resources.memory_mb"
                                   : "increase resources.timeout_s or reduce mesh size";
                failure.exit_code = 5;
            } catch (const job::JobException& e) {
                failed = true;
                failure = e.failure;
            } catch (const std::exception& e) {
                failed = true;
                failure.code = "solver_error";
                failure.message = e.what();
                failure.field = "solver";
                failure.hint = "check mesh quality, material values, constraints and loads";
                failure.exit_code = 6;
            }

            if (!failed && bundle_ready && bundle.verdict == "failed") {
                failed = true;
                ver_failed = true;
                std::string ids;
                for (const auto& c : bundle.checks) {
                    if (c.status != "pass") {
                        if (!ids.empty()) ids += ", ";
                        ids += c.id;
                    }
                }
                failure.code = "verification_failed";
                failure.message = "mandatory verification check(s) failed: " + ids;
                failure.field = "verification";
                failure.hint = "inspect result.json verification.checks and apply each remedy; "
                               "no verified claim is permitted and exit code 8 is returned";
                failure.exit_code = 8;
            }

            if (ver_failed) {
                // Strip any partial outputs and render a failed report without plots.
                plots_json.set("generated", json::Value::array());
                plots_json.set("recommended", json::Value::array());
                output_names.clear();
            }

            if (failed) emit_progress("phase", "solve", "failed", "", -1);
            else emit_progress("phase", "solve", "done", "", -1);
            update_status("running", "output", "", 0, "");
            emit_progress("phase", "output", "started", "", -1);

            // Reproducibility and result construction (success or verification failure).
            json::Value reproducibility = explain::build_reproducibility(
                j, m, exe_path, cmd_line, bundle, fields_hash, plan.budget);
            resources.set("peak_rss_mb", json::Value::number(runtime::peak_rss_mb()));
            resources.set("wall_time_s", json::Value::number(wall_s()));

            auto build_explanation_for = [&](const json::Value& res_obj) {
                return explain::build_explanation(j, m, j.name, results, bundle, plots_json,
                                                  reproducibility, j.output_dir.string(), solver_obj);
            };

            if (failed) {
                if (ver_failed) {
                    for (const auto& nm : output_names) {
                        std::error_code ec2;
                        fs::remove(temp_dir / nm, ec2);
                    }
                    remove_all_quiet(temp_dir / "plots");
                    // Recompute results without outputs; keep failed values but clearly labelled.
                    verify::Bundle b2 = bundle;
                    json::Value ver = b2.to_json();
                    // result placeholders filled below
                    final_result = json::Value::object();
                    final_result.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
                    final_result.set("status", json::Value::string("error"));
                    final_result.set("verdict", json::Value::string("failed"));
                    final_result.set("maturity", json::Value::string(maturity));
                    final_result.set("vv_pack", json::Value::string(bundle.vv_pack));
                    final_result.set("name", json::Value::string(j.name));
                    final_result.set("analysis", json::Value::string(j.analysis));
                    json::Value jobj = json::Value::object();
                    jobj.set("path", json::Value::string(j.path.string()));
                    jobj.set("name", json::Value::string(j.name));
                    final_result.set("job", std::move(jobj));
                    final_result.set("mesh", job::mesh_info_json(m, &j));
                    final_result.set("solver", solver_obj);
                    final_result.set("results", results);
                    final_result.set("acceptance", acceptance::evaluate(j, results, bundle.verdict));
                    final_result.set("resources", resources);
                    final_result.set("warnings", json::Value::array());
                    final_result.set("output_dir", json::Value::string(j.output_dir.string()));
                    final_result.set("outputs", json::Value::array());
                    final_result.set("logs", json::Value::string("logs/solver.log"));
                    final_result.set("error", error_object(failure));
                    final_result.set("verification", std::move(ver));
                    final_result.set("reproducibility", reproducibility);
                    final_result.set("plots", plots_json);
                    final_result.set("fields_hash", json::Value::string(fields_hash));
                    final_result.set("explanation", build_explanation_for(final_result));
                } else {
                    // Solver / resource failure after temp creation: minimal error manifest.
                    final_result = json::Value::object();
                    final_result.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
                    final_result.set("status", json::Value::string("error"));
                    final_result.set("verdict", json::Value::string("failed"));
                    final_result.set("maturity", json::Value::string(maturity));
                    final_result.set("vv_pack", json::Value::string(bundle_ready ? bundle.vv_pack : cap->vv_pack));
                    final_result.set("name", json::Value::string(j.name));
                    final_result.set("analysis", json::Value::string(j.analysis));
                    json::Value jobj = json::Value::object();
                    jobj.set("path", json::Value::string(j.path.string()));
                    jobj.set("name", json::Value::string(j.name));
                    final_result.set("job", std::move(jobj));
                    final_result.set("error", error_object(failure));
                    final_result.set("solver", solver_obj);
                    final_result.set("results", results);
                    final_result.set("resources", resources);
                    final_result.set("output_dir", json::Value::string(j.output_dir.string()));
                    final_result.set("outputs", json::Value::array());
                    final_result.set("reproducibility", reproducibility);
                    final_result.set("wall_time_s", json::Value::number(wall_s()));
                    final_result.set("peak_rss_mb", json::Value::number(runtime::peak_rss_mb()));
                }
                if (final_result.contains("verification")) {
                    json::Value ver_out = final_result.at("verification");
                    std::ofstream vf(temp_dir / "verification.json");
                    vf << ver_out.dump(true) << "\n";
                }
                json::Value drift0 = json::Value::object();
                drift0.set("drift_detected", json::Value::boolean(false));
                drift0.set("message", json::Value::string("fresh run; current job and mesh match the provenance manifest"));
                {
                    std::string md = explain::render_markdown(final_result, drift0, temp_dir.string());
                    std::string html = explain::render_html(final_result, drift0, temp_dir.string());
                    std::ofstream mf(temp_dir / "report.md");
                    mf << md;
                    std::ofstream hf(temp_dir / "report.html");
                    hf << html;
                }
                if (auto* res = final_result.find("resources")) {
                    res->set("peak_rss_mb", json::Value::number(runtime::peak_rss_mb()));
                }
                if (failure.code == "cancelled" || failure.code == "timeout" ||
                    failure.code == "memory_budget_exceeded") {
                    final_result.set("cancel_reason", json::Value::string(failure.code));
                }
                {
                    std::ofstream rf(temp_dir / "result.json");
                    rf << final_result.dump(true) << "\n";
                }
                if (ver_failed) vv::write_manifest(temp_dir, bundle, fields_hash);
                atomic_write_json_file(temp_dir / "status.json",
                                       status_json(j.name, j.analysis, j.output_dir.string(),
                                                   status_seq + 1, "error", "done", "failed",
                                                   failure.exit_code, failure.code));
            } else {
                // Success path: verification passed and plots/fields are in temp.
                add_output("vv_manifest.json");
                add_output("status.json");
                json::Value out = json::Value::object();
                out.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
                out.set("status", json::Value::string("ok"));
                out.set("verdict", json::Value::string(bundle.verdict));
                out.set("maturity", json::Value::string(maturity));
                out.set("vv_pack", json::Value::string(bundle.vv_pack));
                out.set("plan_hash", json::Value::string(expected_hash));
                out.set("reused", json::Value::boolean(false));
                out.set("name", json::Value::string(j.name));
                out.set("analysis", json::Value::string(j.analysis));
                json::Value jobj = json::Value::object();
                jobj.set("path", json::Value::string(j.path.string()));
                jobj.set("name", json::Value::string(j.name));
                out.set("job", std::move(jobj));
                out.set("mesh", job::mesh_info_json(m, &j));
                out.set("solver", solver_obj);
                out.set("results", results);
                out.set("acceptance", acceptance::evaluate(j, results, bundle.verdict));
                out.set("resources", resources);
                json::Value warnings = json::Value::array();
                for (const auto& w : j.warnings) warnings.push(json::Value::string(w));
                out.set("warnings", std::move(warnings));
                out.set("output_dir", json::Value::string(j.output_dir.string()));
                json::Value outputs = json::Value::array();
                for (const auto& nm : output_names) outputs.push(json::Value::string(nm));
                out.set("outputs", std::move(outputs));
                out.set("logs", json::Value::string("logs/solver.log"));
                std::ofstream vf(temp_dir / "verification.json");
                json::Value ver = bundle.to_json();
                vf << ver.dump(true) << "\n";
                out.set("verification", std::move(ver));
                out.set("reproducibility", reproducibility);
                out.set("plots", plots_json);
                out.set("fields_hash", json::Value::string(fields_hash));
                out.set("explanation", build_explanation_for(out));
                json::Value drift0 = json::Value::object();
                drift0.set("drift_detected", json::Value::boolean(false));
                drift0.set("message", json::Value::string("fresh run; current job and mesh match the provenance manifest"));
                {
                    std::string md = explain::render_markdown(out, drift0, temp_dir.string());
                    std::string html = explain::render_html(out, drift0, temp_dir.string());
                    std::ofstream mf(temp_dir / "report.md");
                    mf << md;
                    std::ofstream hf(temp_dir / "report.html");
                    hf << html;
                }
                if (auto* res = out.find("resources")) {
                    res->set("peak_rss_mb", json::Value::number(runtime::peak_rss_mb()));
                }
                {
                    std::ofstream rf(temp_dir / "result.json");
                    rf << out.dump(true) << "\n";
                }
                vv::write_manifest(temp_dir, bundle, fields_hash);
                atomic_write_json_file(temp_dir / "status.json",
                                       status_json(j.name, j.analysis, j.output_dir.string(),
                                                   status_seq + 1, "ok", "done", bundle.verdict,
                                                   0, ""));
                final_result = out;
            }
        }

        if (failed) {
            if (temp_created) {
                publish_dir(temp_dir, j.output_dir, j.overwrite);
                temp_created = false;
            }
            emit_progress("phase", "output", "done", "", -1);
            emit_progress("phase", "publish", "done", "", -1);
            return print_failure(failure);
        }
        publish_dir(temp_dir, j.output_dir, j.overwrite);
        temp_created = false;
        {
            std::string v = "failed";
            if (const json::Value* vv = final_result.find("verdict")) {
                if (vv->is_string()) v = vv->as_string();
            }
            update_status("ok", "done", v, 0, "");
            emit_progress("phase", "output", "done", "", -1);
            emit_progress("phase", "publish", "done", "", -1);
            emit_progress("run_finished", "done", "ok", v, 0);
        }
        if (summary) {
            json::Value drift0 = json::Value::object();
            drift0.set("drift_detected", json::Value::boolean(false));
            drift0.set("message", json::Value::string("fresh run; current job and mesh match the provenance manifest"));
            print_json(build_summary_json(final_result, drift0, true), pretty);
        } else {
            print_json(final_result, pretty);
        }
        return 0;
    } catch (const job::JobException& e) {
        if (temp_created) {
            std::error_code ec;
            fs::remove_all(temp_dir, ec);
            temp_created = false;
        }
        return print_failure(e.failure);
    } catch (const std::exception& e) {
        job::JobFailure f{"internal_error", e.what(), "", "", 6};
        if (temp_created) {
            std::error_code ec;
            fs::remove_all(temp_dir, ec);
            temp_created = false;
        }
        return print_failure(f);
    }
}

// ------------------------------------------------------------------
// convergence (GCI study over a manifest of contract jobs)
// ------------------------------------------------------------------
inline int convergence_command(const std::string& manifest_path_arg, bool pretty) {
    try {
        fs::path mpath = fs::absolute(manifest_path_arg).lexically_normal();
        if (!fs::exists(mpath)) {
            job::fail(7, "io_error", "manifest", "manifest file not found: " + mpath.string());
        }
        json::Value root;
        try {
            root = json::Value::parse_file(mpath.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "manifest", std::string("invalid JSON: ") + e.what());
        }
        if (!root.is_object()) job::fail(3, "schema_error", "manifest", "manifest must be a JSON object");
        job::check_allowed(root, "manifest",
                           {"schema_version", "name", "metric", "safety_factor",
                            "acceptance", "levels"});
        const long long sv = job::opt_int(root, "schema_version", "manifest", 0, true);
        if (sv != 1) {
            job::fail(3, "schema_error", "manifest.schema_version",
                      "unsupported schema_version " + std::to_string(sv),
                      "this CLI supports convergence manifest schema_version 1");
        }
        const std::string name = job::req_string(root, "name", "manifest");
        if (name.empty() || name.find('/') != std::string::npos ||
            name.find('\\') != std::string::npos || name == "." || name == "..") {
            job::fail(3, "schema_error", "manifest.name",
                      "name must be a non-empty file-name-safe string");
        }
        const std::string metric = job::req_string(root, "metric", "manifest");
        const std::vector<std::string> allowed_metrics = {
            "max_displacement_m", "max_von_mises_pa", "min_frequency_hz",
            "max_frequency_hz", "min_temperature_k", "max_temperature_k"};
        bool metric_ok = false;
        for (const auto& m : allowed_metrics) if (m == metric) metric_ok = true;
        if (!metric_ok) {
            job::fail(4, "validation_error", "manifest.metric",
                      "unsupported convergence metric '" + metric + "'",
                      "allowed metrics: " + job::list_keys(allowed_metrics));
        }
        double safety = job::opt_number(root, "safety_factor", "manifest", 1.25);
        if (!(safety >= 1.0) || !std::isfinite(safety)) {
            job::fail(3, "schema_error", "manifest.safety_factor",
                      "safety_factor must be a finite number >= 1.0");
        }
        struct Limit { std::string name, op; double value; };
        std::vector<Limit> limits;
        std::string acceptance_source = "manifest acceptance";
        if (const json::Value* acc = root.find("acceptance")) {
            job::check_object(*acc, "manifest.acceptance");
            job::check_allowed(*acc, "manifest.acceptance",
                               {"source", "max_gci_relative", "min_observed_order",
                                "max_relative_change"});
            acceptance_source = job::opt_string(*acc, "source", "manifest.acceptance",
                                                "manifest acceptance");
            auto add_limit = [&](const char* key, const char* op, const char* field) {
                if (acc->contains(key)) {
                    double v = job::opt_number(*acc, key, "manifest.acceptance", 0.0, true);
                    if (!(v >= 0.0) || !std::isfinite(v)) {
                        job::fail(3, "schema_error", field, "'" + std::string(key) + "' must be finite and >= 0");
                    }
                    limits.push_back({key, op, v});
                }
            };
            add_limit("max_gci_relative", "<=", "manifest.acceptance.max_gci_relative");
            add_limit("min_observed_order", ">=", "manifest.acceptance.min_observed_order");
            add_limit("max_relative_change", "<=", "manifest.acceptance.max_relative_change");
        }
        const json::Value* levels_v = root.find("levels");
        if (!levels_v || !levels_v->is_array() || levels_v->arr_val.size() < 3) {
            job::fail(3, "schema_error", "manifest.levels",
                      "manifest.levels must be an array of at least 3 levels");
        }
        struct LevelSpec { fs::path job; double h = 0.0; size_t original_index = 0; };
        std::vector<LevelSpec> specs;
        const fs::path mdir = mpath.parent_path();
        for (size_t i = 0; i < levels_v->arr_val.size(); ++i) {
            const std::string field = "manifest.levels[" + std::to_string(i) + "]";
            const json::Value& lv = levels_v->arr_val[i];
            job::check_object(lv, field);
            job::check_allowed(lv, field, {"job", "h"});
            LevelSpec ls;
            ls.job = fs::path(job::req_string(lv, "job", field));
            if (!ls.job.is_absolute()) ls.job = (mdir / ls.job).lexically_normal();
            ls.h = job::opt_number(lv, "h", field, 0.0, true);
            if (!(ls.h > 0.0) || !std::isfinite(ls.h)) {
                job::fail(3, "schema_error", field + ".h", "h must be a finite positive number");
            }
            ls.original_index = i;
            specs.push_back(std::move(ls));
        }
        std::sort(specs.begin(), specs.end(),
                  [](const LevelSpec& a, const LevelSpec& b) { return a.h > b.h; });
        for (size_t i = 1; i < specs.size(); ++i) {
            if (std::abs(specs[i].h - specs[i - 1].h) <= 1e-15) {
                job::fail(3, "schema_error", "manifest.levels",
                          "level h values must be distinct");
            }
        }

        const fs::path runs_root = mdir / "convergence_runs" / name;
        json::Value levels_out = json::Value::array();
        struct LevelValue { double h, value; int original_index; };
        std::vector<LevelValue> available;
        bool any_level_failed = false;
        std::string failure_reason;
        for (size_t i = 0; i < specs.size(); ++i) {
            const auto& ls = specs[i];
            const fs::path out_dir = runs_root / ("level_" + std::to_string(i));
            CliOverrides ov;
            ov.has_out = true;
            ov.out_dir = out_dir;
            ov.overwrite = true;
            try {
                job::Job lj = job::load_job(ls.job.string());
                apply_overrides(lj, ov);
                Mesh lm = job::load_mesh(lj);
                auto lp = job::plan_job(lj, lm);
                ov.approve_hash = job::compute_plan_hash(lj, lm, lp);
                ov.has_approve = true;
            } catch (...) {
                // Let run_job_command report validation or load failure cleanly.
            }
            int rc = 0;
            std::string captured;
            {
                std::ostringstream ss;
                std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
                try {
                    rc = run_job_command(ls.job.string(), ov, false, false);
                } catch (...) {
                    std::cout.rdbuf(old);
                    throw;
                }
                std::cout.rdbuf(old);
                captured = ss.str();
            }
            json::Value lo = json::Value::object();
            lo.set("original_index", json::Value::number(static_cast<double>(ls.original_index)));
            lo.set("job", json::Value::string(ls.job.string()));
            lo.set("h", json::Value::number(ls.h));
            lo.set("run_dir", json::Value::string(out_dir.string()));
            lo.set("exit_code", json::Value::number(rc));
            const fs::path rp = out_dir / "result.json";
            const json::Value* value_ptr = nullptr;
            json::Value result;
            bool has_result = false;
            if (fs::exists(rp)) {
                try {
                    result = json::Value::parse_file(rp.string());
                    has_result = result.is_object();
                } catch (...) {
                }
            }
            bool ok = false;
            double value = 0.0;
            if (has_result) {
                const json::Value* verdict = result.find("verdict");
                if (verdict && verdict->is_string()) lo.set("verdict", *verdict);
                const json::Value* results = result.find("results");
                if (results && results->is_object()) {
                    value_ptr = results->find(metric);
                    if (value_ptr && value_ptr->is_number() && std::isfinite(value_ptr->as_double())) {
                        value = value_ptr->as_double();
                        ok = (rc == 0 && verdict && verdict->is_string() &&
                              verdict->as_string() != "failed");
                    }
                }
            }
            if (ok) {
                lo.set("value", json::Value::number(value));
                lo.set("status", json::Value::string("ok"));
                available.push_back({ls.h, value, static_cast<int>(ls.original_index)});
            } else {
                lo.set("value", json::Value::null());
                lo.set("status", json::Value::string("unavailable"));
                any_level_failed = true;
                if (failure_reason.empty()) {
                    failure_reason = "level " + std::to_string(ls.original_index) +
                                     " did not produce a verified metric '" + metric + "'";
                }
            }
            levels_out.push(std::move(lo));
        }

        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        out.set("schema_version", json::Value::number(1));
        out.set("name", json::Value::string(name));
        out.set("metric", json::Value::string(metric));
        out.set("safety_factor", json::Value::number(safety));
        out.set("levels", levels_out);

        convergence_study::Result gci;
        bool have_three = (available.size() >= 3);
        std::vector<LevelValue> used;
        if (have_three) {
            // available is in coarse-to-fine order (sorted descending h)
            used.assign(available.end() - 3, available.end());
            json::Value used_json = json::Value::array();
            for (const auto& lv : used) {
                used_json.push(json::Value::number(static_cast<double>(lv.original_index)));
            }
            out.set("used_level_indices", std::move(used_json));
            gci = convergence_study::compute(used[0].value, used[0].h,
                                             used[1].value, used[1].h,
                                             used[2].value, used[2].h, safety);
        }
        std::string outcome = "unknown";
        std::string reason;
        if (any_level_failed) {
            outcome = "unknown";
            reason = failure_reason;
        } else if (!have_three) {
            outcome = "unknown";
            reason = "fewer than three verified level values are available";
        } else if (!gci.valid) {
            outcome = "unknown";
            reason = gci.reason.empty() ? "GCI could not be computed" : gci.reason;
        }
        if (have_three) {
            out.set("observed_order", json::Value::number(gci.observed_order));
            out.set("refinement_ratio_21", json::Value::number(gci.refinement_ratio_21));
            out.set("refinement_ratio_32", json::Value::number(gci.refinement_ratio_32));
            out.set("richardson_value", json::Value::number(gci.richardson_value));
            out.set("gci_fine_relative", json::Value::number(gci.gci_fine_relative));
            out.set("gci_fine_absolute", json::Value::number(gci.gci_fine_absolute));
            out.set("relative_change_fine", json::Value::number(gci.relative_change_fine));
            out.set("monotonic", json::Value::boolean(gci.monotonic));
            out.set("oscillatory", json::Value::boolean(gci.oscillatory));
            out.set("gci_valid", json::Value::boolean(gci.valid));
        }
        json::Value acc_out = json::Value::object();
        acc_out.set("source", json::Value::string(acceptance_source));
        json::Value criteria_out = json::Value::array();
        bool all_satisfied = true;
        bool all_evaluable = true;
        if (limits.empty()) {
            acc_out.set("criteria_supplied", json::Value::boolean(false));
        } else {
            acc_out.set("criteria_supplied", json::Value::boolean(true));
            for (const auto& lim : limits) {
                json::Value c = json::Value::object();
                c.set("name", json::Value::string(lim.name));
                c.set("op", json::Value::string(lim.op));
                c.set("limit", json::Value::number(lim.value));
                double val = 0.0;
                bool evaluable = gci.valid;
                if (lim.name == "max_gci_relative") val = gci.gci_fine_relative;
                else if (lim.name == "min_observed_order") val = gci.observed_order;
                else if (lim.name == "max_relative_change") val = gci.relative_change_fine;
                else evaluable = false;
                bool sat = false;
                double margin = 0.0;
                if (evaluable) {
                    if (lim.op == "<=") { sat = val <= lim.value; margin = lim.value - val; }
                    else { sat = val >= lim.value; margin = val - lim.value; }
                    if (!sat) all_satisfied = false;
                } else {
                    all_evaluable = false;
                    all_satisfied = false;
                }
                c.set("value", evaluable ? json::Value::number(val) : json::Value::null());
                c.set("margin", evaluable ? json::Value::number(margin) : json::Value::null());
                c.set("satisfied", json::Value::boolean(sat));
                c.set("evaluable", json::Value::boolean(evaluable));
                criteria_out.push(std::move(c));
            }
            acc_out.set("criteria", std::move(criteria_out));
        }

        if (limits.empty()) {
            acc_out.set("outcome", json::Value::string("unknown"));
            if (reason.empty()) {
                reason = gci.valid
                             ? "GCI computed; no acceptance criteria supplied, so outcome is descriptive unknown"
                             : "GCI could not be computed";
            }
            outcome = "unknown";
        } else if (!gci.valid) {
            acc_out.set("outcome", json::Value::string("unknown"));
            outcome = "unknown";
            if (reason.empty()) reason = gci.reason.empty() ? "GCI could not be computed" : gci.reason;
        } else if (!all_evaluable) {
            acc_out.set("outcome", json::Value::string("unknown"));
            outcome = "unknown";
            reason = "one or more convergence criteria could not be evaluated";
        } else if (all_satisfied) {
            acc_out.set("outcome", json::Value::string("pass"));
            outcome = "pass";
            reason = "all convergence criteria satisfied";
        } else {
            acc_out.set("outcome", json::Value::string("fail"));
            outcome = "fail";
            reason = "one or more convergence criteria were not satisfied";
        }
        out.set("acceptance", std::move(acc_out));
        out.set("outcome", json::Value::string(outcome));
        out.set("reason", json::Value::string(reason));
        print_json(out, pretty);
        return outcome == "pass" ? 0 : 1;
    } catch (const job::JobException& e) {
        print_json(job::error_json(e.failure), pretty);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"io_error", e.what(), "manifest", "", 7};
        print_json(job::error_json(f), pretty);
        return 7;
    }
}

// ------------------------------------------------------------------
// batch (POSIX process scheduler)
// ------------------------------------------------------------------
#ifndef _WIN32
inline volatile std::sig_atomic_t g_batch_interrupted = 0;

inline void batch_signal_handler(int) { g_batch_interrupted = 1; }

struct BatchJob {
    int index = 0;
    std::string name;
    fs::path job_path;
    fs::path output_dir;
    fs::path log_path;
    std::string plan_hash;
    int threads = 1;
    int memory_budget_mb = 4096;
    long long est_mb = 0;
    double hard_timeout_s = 0.0;

    std::string state = "pending";  // pending, running, done
    std::string status;             // ok, error
    std::string code;
    std::string message;
    int exit_code = -1;
    double wall_s = 0.0;
    long long peak_rss_mb = 0;

    pid_t pid = -1;
    std::chrono::steady_clock::time_point start;
    std::chrono::steady_clock::time_point terminate_at;
    bool terminating = false;
    std::string kill_reason;
};

inline json::Value batch_event_finished(const BatchJob& j) {
    json::Value ev = json::Value::object();
    ev.set("event", json::Value::string("job_finished"));
    ev.set("index", json::Value::number(j.index));
    ev.set("name", json::Value::string(j.name));
    ev.set("status", json::Value::string(j.status));
    ev.set("exit_code", json::Value::number(j.exit_code));
    if (!j.code.empty()) ev.set("code", json::Value::string(j.code));
    if (!j.message.empty()) ev.set("message", json::Value::string(j.message));
    ev.set("wall_s", json::Value::number(j.wall_s));
    ev.set("peak_rss_mb", json::Value::number(j.peak_rss_mb));
    ev.set("output_dir", json::Value::string(j.output_dir.string()));
    return ev;
}

inline std::string code_for_exit(int code) {
    switch (code) {
        case 2: return "usage_error";
        case 3: return "schema_error";
        case 4: return "validation_error";
        case 5: return "resource_error";
        case 6: return "solver_error";
        case 7: return "io_error";
        case 8: return "verification_failed";
        default: return "job_failed";
    }
}

inline void extract_child_failure(const fs::path& log_path, std::string& message,
                                  std::string& code) {
    std::ifstream f(log_path, std::ios::binary);
    if (!f) return;
    std::ostringstream ss;
    ss << f.rdbuf();
    std::string content = ss.str();
    if (content.size() > 32768) content = content.substr(content.size() - 32768);
    // Find the last line that parses as an error JSON object.
    size_t pos = content.rfind("\n{");
    while (pos != std::string::npos) {
        size_t start = pos + 1;
        std::string line = content.substr(start);
        size_t nl = line.find('\n');
        while (nl != std::string::npos) {
            std::string candidate = line.substr(0, nl);
            if (!candidate.empty() && candidate.back() == '\r') candidate.pop_back();
            if (!candidate.empty() && candidate.front() == '{') {
                try {
                    json::Value v = json::Value::parse(candidate);
                    const json::Value* st = v.find("status");
                    const json::Value* err = v.find("error");
                    if (st && st->is_string() && st->as_string() == "error" && err && err->is_object()) {
                        if (const json::Value* m = err->find("message"))
                            if (m->is_string()) message = m->as_string();
                        if (const json::Value* c = err->find("code"))
                            if (c->is_string()) code = c->as_string();
                        return;
                    }
                } catch (...) {
                }
            }
            line = line.substr(nl + 1);
            nl = line.find('\n');
        }
        if (pos == 0) break;
        pos = content.rfind("\n{", pos - 1);
    }
}

inline std::string self_executable(const char* argv0) {
#ifdef __APPLE__
    uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    std::vector<char> buf(size + 1, 0);
    if (_NSGetExecutablePath(buf.data(), &size) == 0) {
        std::error_code ec;
        fs::path p = fs::canonical(buf.data(), ec);
        return ec ? std::string(buf.data()) : p.string();
    }
#endif
    std::error_code ec;
    fs::path p = fs::absolute(argv0 ? argv0 : "crucible", ec);
    return p.string();
}

inline int batch_command(const std::string& manifest_path, const std::string& exe_path,
                         bool pretty) {
    using clock = std::chrono::steady_clock;
    std::vector<BatchJob> jobs;
    int total_threads = 0;
    int total_memory_mb = 0;
    double batch_hard_timeout = 0.0;
    fs::path temp_root;

    auto print_err = [&](const job::JobFailure& f) {
        json::Value out = job::error_json(f);
        out.set("schema_version", json::Value::number(job::SCHEMA_VERSION));
        print_json(out, pretty);
        return f.exit_code;
    };

    try {
        fs::path mpath = fs::absolute(manifest_path).lexically_normal();
        if (!fs::exists(mpath)) {
            job::fail(7, "io_error", "manifest", "manifest file not found: " + mpath.string());
        }
        json::Value root;
        try {
            root = json::Value::parse_file(mpath.string());
        } catch (const json::ParseError& e) {
            job::fail(3, "schema_error", "manifest", std::string("invalid JSON: ") + e.what());
        }
        if (!root.is_object())
            job::fail(3, "schema_error", "manifest", "manifest must be a JSON object");
        job::check_allowed(root, "manifest", {"schema_version", "resources", "jobs"});
        const long long sv = job::opt_int(root, "schema_version", "manifest", 0, true);
        if (sv != job::SCHEMA_VERSION)
            job::fail(3, "schema_error", "manifest.schema_version",
                      "unsupported schema_version " + std::to_string(sv),
                      "this CLI supports schema_version " + std::to_string(job::SCHEMA_VERSION));

        runtime::Profile profile = runtime::Profile::BALANCED;
        total_threads = runtime::profile_budget(profile).threads;
        total_memory_mb = 8192;
        if (const json::Value* res = root.find("resources")) {
            job::check_object(*res, "manifest.resources");
            job::check_allowed(*res, "manifest.resources",
                               {"profile", "threads", "memory_mb", "timeout_s"});
            const std::string p = job::opt_string(*res, "profile", "manifest.resources", "balanced");
            if (!runtime::parse_profile(p, profile))
                job::fail(3, "schema_error", "manifest.resources.profile",
                          "unknown profile '" + p + "'",
                          job::allowed_hint({"eco", "balanced", "max"}));
            auto pb = runtime::profile_budget(profile);
            total_threads = pb.threads;
            total_memory_mb = 8192;
            const long long th = job::opt_int(*res, "threads", "manifest.resources", total_threads);
            const long long mb = job::opt_int(*res, "memory_mb", "manifest.resources", total_memory_mb);
            const double to = job::opt_number(*res, "timeout_s", "manifest.resources", 0.0);
            if (th < 1 || th > 1024)
                job::fail(3, "schema_error", "manifest.resources.threads", "threads must be >= 1");
            if (mb < 64)
                job::fail(3, "schema_error", "manifest.resources.memory_mb", "memory_mb must be >= 64");
            if (to < 0.0)
                job::fail(3, "schema_error", "manifest.resources.timeout_s", "timeout_s must be >= 0");
            total_threads = static_cast<int>(th);
            total_memory_mb = static_cast<int>(mb);
            batch_hard_timeout = to;
        }

        const json::Value* jobs_v = root.find("jobs");
        if (!jobs_v || !jobs_v->is_array() || jobs_v->arr_val.empty())
            job::fail(3, "schema_error", "manifest.jobs",
                      "manifest.jobs must be a non-empty array");
        const fs::path mdir = mpath.parent_path();

        temp_root = fs::temp_directory_path() /
                    ("crucible-batch-" + std::to_string(static_cast<long long>(getpid())));
        remove_all_quiet(temp_root);
        std::error_code ec;
        fs::create_directories(temp_root, ec);

        std::set<std::string> used_outputs;
        for (size_t i = 0; i < jobs_v->arr_val.size(); ++i) {
            const std::string field = "manifest.jobs[" + std::to_string(i) + "]";
            const json::Value& entry = jobs_v->arr_val[i];
            job::check_object(entry, field);
            job::check_allowed(entry, field, {"job", "output_dir"});
            BatchJob bj;
            bj.index = static_cast<int>(i);
            bj.log_path = temp_root / ("job-" + std::to_string(i) + ".log");
            try {
                std::string job_arg = job::req_string(entry, "job", field);
                fs::path jp(job_arg);
                bj.job_path = (jp.is_absolute() ? jp : (mdir / jp)).lexically_normal();
                job::Job j = job::load_job(bj.job_path.string());
                CliOverrides ov;
                if (const json::Value* od = entry.find("output_dir")) {
                    if (!od->is_string())
                        job::fail(3, "schema_error", field + ".output_dir", "output_dir must be a string");
                    ov.has_out = true;
                    ov.out_dir = (fs::path(od->as_string()).is_absolute()
                                      ? fs::path(od->as_string())
                                      : (mdir / od->as_string()));
                }
                apply_overrides(j, ov);
                bj.name = j.name;
                bj.job_path = j.path;
                bj.output_dir = j.output_dir;

                Mesh m = job::load_mesh(j);
                job::validate_job(j, m);
                auto p = job::plan_job(j, m);
                bj.plan_hash = job::compute_plan_hash(j, m, p);
                bj.threads = p.budget.threads;
                bj.memory_budget_mb = p.budget.memory_mb;
                bj.est_mb = (p.peak_bytes + (1024 * 1024 - 1)) / (1024 * 1024);
                bj.hard_timeout_s = (batch_hard_timeout > 0.0)
                                        ? batch_hard_timeout
                                        : (p.budget.wall_timeout_s + 30.0);
                const std::string key = bj.output_dir.lexically_normal().string();
                if (used_outputs.count(key)) {
                    bj.state = "done";
                    bj.status = "error";
                    bj.code = "validation_error";
                    bj.message = "duplicate output_dir in batch: " + key;
                    bj.exit_code = 4;
                    bj.est_mb = 0;
                } else {
                    used_outputs.insert(key);
                    if (!p.allowed) {
                        bj.state = "done";
                        bj.status = "error";
                        bj.code = "resource_error";
                        bj.message = "job exceeds its own memory budget: " + p.explain;
                        bj.exit_code = 5;
                    } else if (bj.threads > total_threads) {
                        bj.state = "done";
                        bj.status = "error";
                        bj.code = "resource_error";
                        bj.message = "job needs " + std::to_string(bj.threads) +
                                     " threads but batch budget is " + std::to_string(total_threads);
                        bj.exit_code = 5;
                    } else if (bj.est_mb > total_memory_mb) {
                        bj.state = "done";
                        bj.status = "error";
                        bj.code = "resource_error";
                        bj.message = "estimated peak " + std::to_string(bj.est_mb) +
                                     " MB exceeds batch memory budget " +
                                     std::to_string(total_memory_mb) + " MB";
                        bj.exit_code = 5;
                    } else if (fs::exists(bj.output_dir) && !j.overwrite) {
                        bj.state = "done";
                        bj.status = "error";
                        bj.code = "output_exists";
                        bj.message = "output directory already exists: " + bj.output_dir.string();
                        bj.exit_code = 7;
                    }
                }
            } catch (const job::JobException& e) {
                bj.state = "done";
                bj.status = "error";
                bj.code = e.failure.code;
                bj.message = e.failure.message;
                bj.exit_code = e.failure.exit_code;
            } catch (const std::exception& e) {
                bj.state = "done";
                bj.status = "error";
                bj.code = "validation_error";
                bj.message = e.what();
                bj.exit_code = 4;
            }
            jobs.push_back(std::move(bj));
        }
    } catch (const job::JobException& e) {
        return print_err(e.failure);
    } catch (const std::exception& e) {
        job::JobFailure f{"validation_error", e.what(), "manifest", "", 4};
        return print_err(f);
    }

    // Emit preflight errors first and compute pending count.
    for (auto& bj : jobs) {
        if (bj.state == "done") print_json(batch_event_finished(bj), false);
    }
    bool any_preflight_pending = false;
    for (const auto& bj : jobs) if (bj.state == "pending") any_preflight_pending = true;
    if (!any_preflight_pending) {
        // emit summary below
    }

    int running_threads = 0;
    long long running_mem_mb = 0;
    std::vector<size_t> running;
    g_batch_interrupted = 0;
    std::signal(SIGINT, batch_signal_handler);
    std::signal(SIGTERM, batch_signal_handler);

    auto start_job = [&](BatchJob& bj) -> bool {
        std::vector<std::string> args;
        args.push_back(exe_path);
        args.push_back("run");
        args.push_back(bj.job_path.string());
        args.push_back("--out");
        args.push_back(bj.output_dir.string());
        args.push_back("--approve");
        args.push_back(bj.plan_hash);
        std::vector<char*> argv;
        for (auto& s : args) argv.push_back(const_cast<char*>(s.c_str()));
        argv.push_back(nullptr);

        pid_t pid = fork();
        if (pid < 0) return false;
        if (pid == 0) {
            int fd = open(bj.log_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
            if (fd >= 0) {
                dup2(fd, STDOUT_FILENO);
                dup2(fd, STDERR_FILENO);
                if (fd > 2) close(fd);
            }
            int devnull = open("/dev/null", O_RDONLY);
            if (devnull >= 0) {
                dup2(devnull, STDIN_FILENO);
                if (devnull > 2) close(devnull);
            }
            setpriority(PRIO_PROCESS, 0, 10);
            execv(exe_path.c_str(), argv.data());
            _exit(127);
        }
        bj.pid = pid;
        bj.state = "running";
        bj.start = clock::now();
        bj.terminating = false;
        bj.kill_reason.clear();
        running_threads += bj.threads;
        running_mem_mb += bj.est_mb;
        running.push_back(static_cast<size_t>(&bj - jobs.data()));

        json::Value ev = json::Value::object();
        ev.set("event", json::Value::string("job_started"));
        ev.set("index", json::Value::number(bj.index));
        ev.set("name", json::Value::string(bj.name));
        ev.set("pid", json::Value::number(bj.pid));
        ev.set("threads", json::Value::number(bj.threads));
        ev.set("estimated_mb", json::Value::number(bj.est_mb));
        print_json(ev, false);
        return true;
    };

    auto finish_job = [&](size_t idx, int status_code, int exit_code, const std::string& kill_reason) {
        BatchJob& bj = jobs[idx];
        bj.exit_code = exit_code;
        bj.wall_s = std::chrono::duration<double>(clock::now() - bj.start).count();
        if (!kill_reason.empty()) {
            bj.status = "error";
            bj.code = kill_reason;
            if (kill_reason == "memory_budget_exceeded") {
                bj.message = "terminated: RSS " + std::to_string(bj.peak_rss_mb) +
                             " MB exceeded per-job budget " +
                             std::to_string(bj.memory_budget_mb) + " MB";
            } else if (kill_reason == "timeout") {
                bj.message = "terminated: wall time exceeded " + std::to_string(bj.hard_timeout_s) + " s";
            } else {
                bj.message = "terminated: batch interrupted";
            }
            bj.exit_code = 5;
        } else if (WIFEXITED(status_code) && WEXITSTATUS(status_code) == 0) {
            bj.status = "ok";
        } else {
            bj.status = "error";
            if (WIFEXITED(status_code)) {
                bj.exit_code = WEXITSTATUS(status_code);
                bj.code = code_for_exit(bj.exit_code);
            } else if (WIFSIGNALED(status_code)) {
                bj.exit_code = 128 + WTERMSIG(status_code);
                bj.code = "crashed";
            }
            extract_child_failure(bj.log_path, bj.message, bj.code);
            if (bj.message.empty())
                bj.message = "child exited with code " + std::to_string(bj.exit_code);
        }
        running_threads -= bj.threads;
        running_mem_mb -= bj.est_mb;
        bj.state = "done";
        print_json(batch_event_finished(bj), false);
    };

    auto active = [&]() {
        int n = 0;
        for (const auto& bj : jobs) if (bj.state == "running") ++n;
        return n;
    };
    auto pending = [&]() {
        int n = 0;
        for (const auto& bj : jobs) if (bj.state == "pending") ++n;
        return n;
    };

    while (pending() > 0 || active() > 0) {
        if (g_batch_interrupted) {
            for (auto& bj : jobs) {
                if (bj.state == "running" && !bj.terminating) {
                    bj.terminating = true;
                    bj.kill_reason = "cancelled";
                    bj.terminate_at = clock::now();
                    kill(bj.pid, SIGTERM);
                }
            }
        } else {
            // Admit pending jobs whose resources fit alongside what is running.
            for (auto& bj : jobs) {
                if (bj.state != "pending") continue;
                if (running_threads + bj.threads > total_threads) continue;
                if (running_mem_mb + bj.est_mb > total_memory_mb) continue;
                if (!start_job(bj)) {
                    bj.state = "done";
                    bj.status = "error";
                    bj.code = "io_error";
                    bj.message = "fork failed";
                    bj.exit_code = 7;
                    print_json(batch_event_finished(bj), false);
                }
            }
        }

        // Poll running children.
        for (size_t idx = 0; idx < jobs.size(); ++idx) {
            BatchJob& bj = jobs[idx];
            if (bj.state != "running") continue;
            int st = 0;
            struct rusage ru;
            std::memset(&ru, 0, sizeof(ru));
            pid_t r = wait4(bj.pid, &st, WNOHANG, &ru);
            if (r == bj.pid) {
                long long child_peak = 0;
#ifdef __APPLE__
                child_peak = static_cast<long long>(ru.ru_maxrss) / (1024LL * 1024LL);
#else
                child_peak = static_cast<long long>(ru.ru_maxrss) / 1024LL;
#endif
                if (child_peak > bj.peak_rss_mb) bj.peak_rss_mb = child_peak;
                finish_job(idx, st, WEXITSTATUS(st), bj.kill_reason);
                continue;
            }
            if (r < 0 && errno != EINTR) {
                bj.status = "error";
                bj.code = "io_error";
                bj.message = "waitpid failed for child";
                finish_job(idx, 0, 7, bj.kill_reason);
                continue;
            }

            const auto now = clock::now();
            const double elapsed = std::chrono::duration<double>(now - bj.start).count();
            const long long rss = runtime::process_rss_mb(bj.pid);
            if (rss > bj.peak_rss_mb) bj.peak_rss_mb = rss;

            if (!bj.terminating) {
                if (g_batch_interrupted) {
                    bj.terminating = true;
                    bj.kill_reason = "cancelled";
                    bj.terminate_at = now;
                    kill(bj.pid, SIGTERM);
                } else if (rss > bj.memory_budget_mb) {
                    bj.terminating = true;
                    bj.kill_reason = "memory_budget_exceeded";
                    bj.terminate_at = now;
                    kill(bj.pid, SIGTERM);
                } else if (bj.hard_timeout_s > 0.0 && elapsed > bj.hard_timeout_s) {
                    bj.terminating = true;
                    bj.kill_reason = "timeout";
                    bj.terminate_at = now;
                    kill(bj.pid, SIGTERM);
                }
            } else {
                const double waited =
                    std::chrono::duration<double>(now - bj.terminate_at).count();
                if (waited > 0.5) {
                    kill(bj.pid, SIGKILL);
                }
            }
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }

    remove_all_quiet(temp_root);

    int ok_count = 0, failed_count = 0;
    for (const auto& bj : jobs) {
        if (bj.status == "ok") ++ok_count;
        else ++failed_count;
    }
    json::Value summary = json::Value::object();
    summary.set("event", json::Value::string("batch_finished"));
    summary.set("schema_version", json::Value::number(job::SCHEMA_VERSION));
    summary.set("status", json::Value::string(failed_count == 0 ? "ok" : "error"));
    summary.set("total", json::Value::number(static_cast<double>(jobs.size())));
    summary.set("ok", json::Value::number(ok_count));
    summary.set("failed", json::Value::number(failed_count));
    json::Value res = json::Value::object();
    res.set("threads", json::Value::number(total_threads));
    res.set("memory_mb", json::Value::number(total_memory_mb));
    summary.set("resources", std::move(res));
    json::Value arr = json::Value::array();
    for (const auto& bj : jobs) {
        json::Value o = json::Value::object();
        o.set("index", json::Value::number(bj.index));
        o.set("name", json::Value::string(bj.name));
        o.set("status", json::Value::string(bj.status.empty() ? "error" : bj.status));
        o.set("exit_code", json::Value::number(bj.exit_code));
        if (!bj.code.empty()) o.set("code", json::Value::string(bj.code));
        if (!bj.message.empty()) o.set("message", json::Value::string(bj.message));
        o.set("wall_s", json::Value::number(bj.wall_s));
        o.set("peak_rss_mb", json::Value::number(bj.peak_rss_mb));
        o.set("output_dir", json::Value::string(bj.output_dir.string()));
        arr.push(std::move(o));
    }
    summary.set("jobs", std::move(arr));
    print_json(summary, pretty);
    if (g_batch_interrupted) return 130;
    return failed_count == 0 ? 0 : 1;
}
#endif

inline std::string find_external_tool(const char* env_var,
                                      std::initializer_list<const char*> candidates) {
    if (env_var) {
        if (const char* ev = std::getenv(env_var)) {
            std::error_code ec;
            if (fs::exists(ev, ec)) return ev;
        }
    }
    if (const char* path_env = std::getenv("PATH")) {
        std::stringstream ss(path_env);
        std::string dir;
        const std::string name = *candidates.begin();
        while (std::getline(ss, dir, ':')) {
            if (dir.empty()) continue;
            fs::path p = fs::path(dir) / name;
            std::error_code ec;
            if (fs::exists(p, ec) && !fs::is_directory(p, ec)) return p.string();
        }
    }
    for (const char* cand : candidates) {
        std::error_code ec;
        if (cand[0] == '/' && fs::exists(cand, ec)) return cand;
    }
    return "";
}

inline int doctor_command(bool pretty) {
    const std::string anvil_path = find_external_tool("ANVIL_BIN", {
        "anvil",
        "/Users/ajeet/Projects/Tools/anvil-mesh/target/release/anvil",
        "/opt/homebrew/bin/anvil",
        "/usr/local/bin/anvil"
    });
    const std::string gmsh_path = find_external_tool("GMSH_BIN", {
        "gmsh",
        "/opt/homebrew/bin/gmsh",
        "/usr/local/bin/gmsh"
    });
    json::Value out = json::Value::object();
    out.set("status", json::Value::string("ok"));
    out.set("schema_version", json::Value::number(job::SCHEMA_VERSION));
    out.set("cli_version", json::Value::string(registry::CLI_VERSION));
#if defined(__APPLE__)
    out.set("os", json::Value::string("macos"));
#elif defined(__linux__)
    out.set("os", json::Value::string("linux"));
#else
    out.set("os", json::Value::string("other"));
#endif
    out.set("hardware_threads", json::Value::number(runtime::hardware_threads()));
    out.set("default_profile", json::Value::string("balanced"));
    out.set("eigen_backend", json::Value::boolean(has_eigen_backend()));
    out.set("anvil_found", json::Value::boolean(!anvil_path.empty()));
    if (!anvil_path.empty()) out.set("anvil_path", json::Value::string(anvil_path));
    out.set("gmsh_found", json::Value::boolean(!gmsh_path.empty()));
    if (!gmsh_path.empty()) out.set("gmsh_path", json::Value::string(gmsh_path));
    print_json(out, pretty);
    return 0;
}

inline int help_json_command(const std::string& target, bool pretty) {
    for (const auto& c : registry::commands()) {
        if (c.name == target) {
            json::Value out = json::Value::object();
            out.set("command", json::Value::string(c.name));
            out.set("summary", json::Value::string(c.summary));
            json::Value pos = json::Value::array();
            for (const auto& p : c.positionals) pos.push(json::Value::string(p));
            out.set("positionals", std::move(pos));
            json::Value fl = json::Value::array();
            for (const auto& f : c.flags) fl.push(json::Value::string(f));
            out.set("flags", std::move(fl));
            out.set("mcp_exposed", json::Value::boolean(c.mcp_exposed));
            print_json(out, pretty);
            return 0;
        }
    }
    job::JobFailure f{"usage_error", "unknown command '" + target + "'", "command",
                      "run crucible capabilities for available commands", 2,
                      {{"crucible capabilities", "list supported commands"}}};
    print_json(job::error_json(f), pretty);
    return 2;
}

inline int show_command(const std::string& run_arg, bool summary, bool pretty) {
    fs::path p(run_arg);
    if (fs::is_directory(p) && fs::exists(p / "result.json")) {
        return result_command(run_arg, summary, pretty);
    }
    if (fs::is_regular_file(p) && p.filename() == "result.json") {
        return result_command(run_arg, summary, pretty);
    }
    return status_command(run_arg, pretty);
}

inline int forward_anvil_command(const std::vector<std::string>& sub_args, bool pretty) {
    const std::string anvil_path = find_external_tool("ANVIL_BIN", {
        "anvil",
        "/Users/ajeet/Projects/Tools/anvil-mesh/target/release/anvil",
        "/opt/homebrew/bin/anvil",
        "/usr/local/bin/anvil"
    });
    if (anvil_path.empty()) {
        job::JobFailure f{"dependency_missing",
                          "anvil mesher binary not found on PATH or ANVIL_BIN",
                          "anvil",
                          "install anvil-mesh or set ANVIL_BIN to the anvil binary",
                          4,
                          {{"crucible doctor", "inspect external tool availability"}}};
        print_json(job::error_json(f), pretty);
        return 4;
    }
#ifndef _WIN32
    pid_t pid = fork();
    if (pid < 0) return 1;
    if (pid == 0) {
        std::vector<std::string> argv_str;
        argv_str.push_back(anvil_path);
        for (const auto& a : sub_args) argv_str.push_back(a);
        std::vector<char*> argv;
        for (auto& s : argv_str) argv.push_back(const_cast<char*>(s.c_str()));
        argv.push_back(nullptr);
        execv(anvil_path.c_str(), argv.data());
        _exit(127);
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    return 1;
#else
    (void)sub_args;
    job::JobFailure f{"not_supported", "anvil forwarding is supported on macOS and Linux only",
                      "anvil", "invoke anvil directly", 4, {}};
    print_json(job::error_json(f), pretty);
    return 4;
#endif
}

}  // namespace cli
