#include "fea.hpp"
#include "dynamics.hpp"
#include "thermal.hpp"
#include "gmsh_io.hpp"
#include "vtk_export.hpp"
#include "cli_run.hpp"
#include "mcp.hpp"
#include <iostream>
#include <filesystem>
#include <string>
#include <vector>
#include <cmath>

// ==========================================================================
// CRUCIBLE CLI -- benchmarks plus agent-facing job contract commands
// ==========================================================================

namespace {

void print_usage() {
    std::cout
        << "CrucibleFEA CLI (schema v" << job::SCHEMA_VERSION << ")\n"
        << "Usage:\n"
        << "  crucible version\n"
        << "  crucible capabilities [--pretty]\n"
        << "  crucible inspect <mesh> [--scaffold] [--pretty]\n"
        << "  crucible validate <job.json> [--pretty]\n"
        << "  crucible plan <job.json> [flags] [--pretty]\n"
        << "  crucible run <job.json> --approve <plan_hash> [flags] [--pretty]\n"
        << "  crucible result <run_dir> [--summary] [--pretty]\n"
        << "  crucible show <run_dir> [--pretty]\n"
        << "  crucible report <run_dir> [--pretty]\n"
        << "  crucible batch <manifest.json> [--pretty]\n"
        << "  crucible sweep <manifest.json> [--pretty]\n"
        << "  crucible doctor [--pretty]\n"
        << "  crucible geometry inspect <file> [--pretty]\n"
        << "  crucible mesh generate <spec.json> --approve <plan_hash> [--pretty]\n"
        << "  crucible help <command> --json\n"
        << "  crucible mcp\n"
        << "  crucible list | bench <name> [--solver ...] [--prec ...] [--nx N] [--q8] [--vtk] [--out DIR]\n\n"
        << "Job flags:\n"
        << "  --approve HASH         Required plan_hash from 'crucible plan'\n"
        << "  --out DIR              Override output directory (atomic publish; no overwrite by default)\n"
        << "  --overwrite            Allow replacing an existing output directory\n"
        << "  --force-budget         Allow an intentionally over-budget run\n"
        << "  --experimental         Opt in to an experimental analysis family\n"
        << "  --profile eco|balanced|max\n"
        << "  --threads N            Worker thread cap (capped to hardware threads)\n"
        << "  --memory-mb N          Per-job memory budget in MB\n"
        << "  --timeout-s S          Wall-time limit in seconds\n"
        << "  --json                 Accepted for compatibility (JSON is the default)\n\n"
        << "Benchmarks: cantilever, cook, patch, plate_hole, cantilever_3d, modal, thermal_1d\n"
        << "Docs: docs/agent-usage.md\n";
}

LinearSolverType parse_solver(const std::string& s) {
    if (s == "cholesky") return LinearSolverType::CHOLESKY_DENSE;
    if (s == "eigen")    return LinearSolverType::EIGEN_LDLT;
    if (s == "cg")       return LinearSolverType::CG;
    return LinearSolverType::AUTO;
}

preconditioners::PreconditionerType parse_prec(const std::string& s) {
    if (s == "ssor")  return preconditioners::PreconditionerType::SSOR;
    if (s == "ic0")   return preconditioners::PreconditionerType::IC0;
    if (s == "block") return preconditioners::PreconditionerType::BLOCK_JACOBI;
    return preconditioners::PreconditionerType::JACOBI;
}

BCEnforcement parse_bc(const std::string& s) {
    if (s == "penalty") return BCEnforcement::PENALTY;
    return BCEnforcement::ELIMINATION;
}

std::string parse_json_string_field(const std::string& content, const std::string& key, const std::string& def = "") {
    std::string pattern = "\"" + key + "\"";
    size_t pos = content.find(pattern);
    if (pos == std::string::npos) return def;
    pos = content.find(':', pos + pattern.size());
    if (pos == std::string::npos) return def;
    ++pos;
    json::skip_ws(content, pos);
    if (pos >= content.size() || content[pos] != '"') return def;
    ++pos;
    size_t end = content.find('"', pos);
    if (end == std::string::npos) return def;
    return content.substr(pos, end - pos);
}

bool parse_json_bool_field(const std::string& content, const std::string& key, bool def = false) {
    std::string pattern = "\"" + key + "\"";
    size_t pos = content.find(pattern);
    if (pos == std::string::npos) return def;
    pos = content.find(':', pos + pattern.size());
    if (pos == std::string::npos) return def;
    ++pos;
    json::skip_ws(content, pos);
    if (content.compare(pos, 4, "true") == 0) return true;
    if (content.compare(pos, 5, "false") == 0) return false;
    return def;
}

int run_bench_inner(int argc, char* argv[]) {
    if (argc < 3) {
        print_usage();
        return 1;
    }

    std::string name = argv[2];
    fea::SolverConfig cfg;
    int nx = 0;
    bool use_q8 = false;
    bool export_vtk = false;
    std::string outdir;

    for (int i = 3; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--solver" && i + 1 < argc) cfg.solver = parse_solver(argv[++i]);
        else if (arg == "--prec" && i + 1 < argc) cfg.prec = parse_prec(argv[++i]);
        else if (arg == "--bc" && i + 1 < argc) cfg.bc_mode = parse_bc(argv[++i]);
        else if (arg == "--nx" && i + 1 < argc) nx = std::atoi(argv[++i]);
        else if (arg == "--q8") use_q8 = true;
        else if (arg == "--vtk") export_vtk = true;
        else if (arg == "--out" && i + 1 < argc) outdir = argv[++i];
    }

    if (outdir.empty()) outdir = "output/cli_" + name;
    std::filesystem::create_directories(outdir);

    if (name == "cantilever") {
        int mx = (nx > 0) ? nx : 32;
        int my = std::max(2, mx / 4);
        double L = 1.0, H = 0.25, P = -1000.0;
        Mesh m = use_q8 ? mesh::generate_structured_quad8(L, H, mx, my)
                        : mesh::generate_structured_quad(L, H, mx, my);
        m.mat = Material::steel();
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) {
                m.dirichlet.push_back({i, 0, 0.0});
                m.dirichlet.push_back({i, 1, 0.0});
            }
        }
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x - L) < 1e-10 && std::abs(m.nodes[i].y - H) < 1e-10) {
                m.neumann.push_back({i, 1, P});
                break;
            }
        }
        auto res = fea::solve(m, cfg);
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_displacement_json(outdir + "/displacement.json", m, res.displacement);
        postprocess::write_stress_json(outdir + "/stress.json", m, res.stresses);
        postprocess::write_meta_json(outdir + "/meta.json", m, res.displacement, res.stresses,
                                     res.cg_iterations, res.solve_time_ms);
        if (export_vtk) vtk_export::write_vtu(outdir + "/result.vtu", m, res.displacement, res.stresses);
        return 0;
    }

    if (name == "cook") {
        int mx = (nx > 0) ? nx : 16;
        Mesh m = mesh::generate_cook_quad8(48.0, 44.0, 60.0, mx, mx);
        m.mat = {1.0, 1.0 / 3.0, 1000.0, 1.0};
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) {
                m.dirichlet.push_back({i, 0, 0.0});
                m.dirichlet.push_back({i, 1, 0.0});
            }
        }
        std::vector<int> right_nodes;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x - 48.0) < 1e-10) right_nodes.push_back(i);
        }
        for (size_t k = 0; k < right_nodes.size(); ++k) {
            double w = (k == 0 || k + 1 == right_nodes.size()) ? 0.5 / (right_nodes.size() - 1) : 1.0 / (right_nodes.size() - 1);
            m.neumann.push_back({right_nodes[k], 1, w});
        }
        auto res = fea::solve(m, cfg);
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_displacement_json(outdir + "/displacement.json", m, res.displacement);
        postprocess::write_stress_json(outdir + "/stress.json", m, res.stresses);
        if (export_vtk) vtk_export::write_vtu(outdir + "/result.vtu", m, res.displacement, res.stresses);
        return 0;
    }

    if (name == "patch") {
        int mx = (nx > 0) ? nx : 4;
        Mesh m = mesh::generate_structured_quad(1.0, 1.0, mx, mx);
        m.mat = Material::steel();
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) m.dirichlet.push_back({i, 0, 0.0});
            if (std::abs(m.nodes[i].y) < 1e-10) m.dirichlet.push_back({i, 1, 0.0});
            if (std::abs(m.nodes[i].x - 1.0) < 1e-10) m.dirichlet.push_back({i, 0, 0.001});
        }
        auto res = fea::solve(m, cfg);
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_displacement_json(outdir + "/displacement.json", m, res.displacement);
        postprocess::write_stress_json(outdir + "/stress.json", m, res.stresses);
        if (export_vtk) vtk_export::write_vtu(outdir + "/result.vtu", m, res.displacement, res.stresses);
        return 0;
    }

    if (name == "plate_hole") {
        int mx = (nx > 0) ? nx : 16;
        Mesh m = mesh::generate_structured_quad(2.0, 2.0, mx, mx);
        // Remove elements inside quarter-circle hole r < 0.5 around (0,0)
        std::vector<std::array<int, 4>> kept;
        for (const auto& elem : m.quad_elements) {
            double cx = 0.0, cy = 0.0;
            for (int k = 0; k < 4; ++k) {
                cx += m.nodes[elem[k]].x * 0.25;
                cy += m.nodes[elem[k]].y * 0.25;
            }
            if (cx * cx + cy * cy >= 0.25) kept.push_back(elem);
        }
        m.quad_elements = std::move(kept);
        m.mat = Material::steel();
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) m.dirichlet.push_back({i, 0, 0.0});
            if (std::abs(m.nodes[i].y) < 1e-10 && std::abs(m.nodes[i].x) < 1e-10) {
                m.dirichlet.push_back({i, 1, 0.0});
            }
            if (std::abs(m.nodes[i].x - 2.0) < 1e-10) {
                m.neumann.push_back({i, 0, 1e6 * 2.0 * m.mat.t / (mx + 1)});
            }
        }
        auto res = fea::solve(m, cfg);
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_displacement_json(outdir + "/displacement.json", m, res.displacement);
        postprocess::write_stress_json(outdir + "/stress.json", m, res.stresses);
        if (export_vtk) vtk_export::write_vtu(outdir + "/result.vtu", m, res.displacement, res.stresses);
        return 0;
    }

    if (name == "cantilever_3d") {
        int mx = (nx > 0) ? nx : 16;
        double L = 1.0, H = 0.25, W = 0.1;
        Mesh m = mesh::generate_structured_hex(L, H, W, mx, 4, 2);
        m.dim = 3;
        m.mat = Material::steel();
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) {
                m.dirichlet.push_back({i, 0, 0.0});
                m.dirichlet.push_back({i, 1, 0.0});
                m.dirichlet.push_back({i, 2, 0.0});
            }
        }
        std::vector<int> tip_nodes;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x - L) < 1e-10 && std::abs(m.nodes[i].y - H) < 1e-10) {
                tip_nodes.push_back(i);
            }
        }
        for (int nid : tip_nodes) {
            m.neumann.push_back({nid, 1, -1000.0 / static_cast<double>(tip_nodes.size())});
        }
        auto res = fea::solve(m, cfg);
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_displacement_json(outdir + "/displacement.json", m, res.displacement);
        postprocess::write_stress_json(outdir + "/stress.json", m, res.stresses);
        if (export_vtk) vtk_export::write_vtu(outdir + "/result.vtu", m, res.displacement, res.stresses);
        return 0;
    }

    if (name == "modal") {
        int mx = (nx > 0) ? nx : 24;
        Mesh m = mesh::generate_structured_quad(1.0, 0.05, mx, 2);
        m.mat = Material::steel();
        m.mat.t = 0.01;
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) {
                m.dirichlet.push_back({i, 0, 0.0});
                m.dirichlet.push_back({i, 1, 0.0});
            }
        }
        auto K = fea::assemble(m, IntegrationType::SRI).to_csr();
        auto modal = dynamics::modal_analysis(m, K, 5, 100, 1e-8);
        if (export_vtk && !modal.mode_shapes.empty()) {
            vtk_export::write_vtu(outdir + "/mode1.vtu", m, modal.mode_shapes[0]);
        }
        return 0;
    }

    if (name == "thermal_1d") {
        int mx = (nx > 0) ? nx : 32;
        Mesh m = mesh::generate_structured_quad(1.0, 0.1, mx, std::max(2, mx / 8));
        m.mat = Material::steel();
        std::vector<thermal::ThermalDirichletBC> dbcs;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-10) dbcs.push_back({i, 500.0});
            if (std::abs(m.nodes[i].x - 1.0) < 1e-10) dbcs.push_back({i, 300.0});
        }
        auto res = thermal::solve_thermal(m.nodes, m.quad_elements, m.mat, 0.01, dbcs, {}, {}, {});
        postprocess::write_mesh_json(outdir + "/mesh.json", m);
        postprocess::write_temperature_json(outdir + "/temperature.json", m.nodes, res.temperature);
        if (export_vtk) vtk_export::write_vtu(outdir + "/thermal.vtu", m, {}, {}, res.temperature);
        return res.success ? 0 : 1;
    }

    std::cerr << "Unknown benchmark: " << name << "\n";
    return 1;
}

int run_bench(int argc, char* argv[]) {
    if (argc < 3) {
        job::fail(2, "usage_error", "bench", "bench requires a benchmark name",
                  "run 'crucible list' for built-in benchmark names");
    }
    const std::string name = argv[2];
    std::string outdir;
    for (int i = 3; i < argc; ++i) {
        if (std::string(argv[i]) == "--out" && i + 1 < argc) outdir = argv[++i];
    }
    if (outdir.empty()) outdir = "output/cli_" + name;
    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(outdir) / "logs", ec);
    int rc = 0;
    {
        cli::CoutRedirect redirect(std::filesystem::path(outdir) / "logs" / "solver.log");
        rc = run_bench_inner(argc, argv);
    }
    if (rc != 0) {
        job::JobFailure f{"usage_error", "unknown benchmark '" + name + "'", "bench",
                          "run 'crucible list' for built-in benchmark names", 2};
        cli::print_json(job::error_json(f), false);
        return 2;
    }
    json::Value out = json::Value::object();
    out.set("status", json::Value::string("ok"));
    out.set("name", json::Value::string(name));
    out.set("out_dir", json::Value::string(std::filesystem::absolute(outdir).lexically_normal().string()));
    out.set("logs", json::Value::string("logs/solver.log"));
    cli::print_json(out, false);
    return 0;
}

struct ParsedFlags {
    cli::CliOverrides ov;
    bool pretty = false;
    bool scaffold = false;
    bool summary = false;
    bool all = false;
    bool run_vv = false;
    std::string section;
    std::string set_name;
    std::string positional;
};

ParsedFlags parse_cli_flags(int argc, char* argv[], int start) {
    ParsedFlags pf;
    for (int i = start; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_value = [&](const std::string& flag) -> std::string {
            if (i + 1 >= argc)
                job::fail(2, "usage_error", flag, flag + " requires a value");
            return argv[++i];
        };
        if (arg == "--json") {
            // JSON is the default output format.
        } else if (arg == "--pretty") {
            pf.pretty = true;
        } else if (arg == "--summary") {
            pf.summary = true;
        } else if (arg == "--scaffold") {
            pf.scaffold = true;
        } else if (arg == "--all") {
            pf.all = true;
        } else if (arg == "--run") {
            pf.run_vv = true;
        } else if (arg == "--section") {
            pf.section = need_value(arg);
        } else if (arg == "--set") {
            pf.set_name = need_value(arg);
        } else if (arg == "--overwrite") {
            pf.ov.overwrite = true;
        } else if (arg == "--force-budget") {
            pf.ov.force_budget = true;
        } else if (arg == "--experimental") {
            pf.ov.experimental = true;
        } else if (arg == "--approve") {
            pf.ov.approve_hash = need_value(arg);
            pf.ov.has_approve = true;
        } else if (arg == "--out" || arg == "--output") {
            pf.ov.has_out = true;
            pf.ov.out_dir = need_value(arg);
        } else if (arg == "--profile") {
            std::string p = need_value(arg);
            if (!runtime::parse_profile(p, pf.ov.profile))
                job::fail(2, "usage_error", "--profile", "unknown profile '" + p + "'",
                          "allowed values: eco, balanced, max");
            pf.ov.has_profile = true;
        } else if (arg == "--threads") {
            std::string v = need_value(arg);
            try {
                pf.ov.threads = std::stoi(v);
            } catch (...) {
                job::fail(2, "usage_error", "--threads", "threads must be an integer");
            }
        } else if (arg == "--memory-mb") {
            std::string v = need_value(arg);
            try {
                pf.ov.memory_mb = std::stoi(v);
            } catch (...) {
                job::fail(2, "usage_error", "--memory-mb", "memory budget must be an integer");
            }
        } else if (arg == "--timeout-s") {
            std::string v = need_value(arg);
            try {
                pf.ov.timeout_s = std::stod(v);
            } catch (...) {
                job::fail(2, "usage_error", "--timeout-s", "timeout must be a number");
            }
        } else if (arg.rfind("--", 0) == 0) {
            job::fail(2, "usage_error", arg, "unknown option '" + arg + "'",
                      "run 'crucible --help' for the command list");
        } else if (pf.positional.empty()) {
            pf.positional = arg;
        } else {
            job::fail(2, "usage_error", arg,
                      "unexpected extra argument '" + arg + "'");
        }
    }
    return pf;
}

int dispatch(int argc, char* argv[]) {
    namespace fs = std::filesystem;
    if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
        print_usage();
        return 0;
    }
    const std::string cmd = argv[1];
    if (cmd == "help") {
        if (argc >= 3 && std::string(argv[2]).rfind("--", 0) != 0) {
            bool pretty = false;
            for (int i = 3; i < argc; ++i) {
                if (std::string(argv[i]) == "--pretty") pretty = true;
            }
            return cli::help_json_command(argv[2], pretty);
        }
        print_usage();
        return 0;
    }
    if (cmd == "geometry" || cmd == "mesh") {
        std::vector<std::string> sub;
        sub.push_back(cmd);
        for (int i = 2; i < argc; ++i) sub.emplace_back(argv[i]);
        return cli::forward_anvil_command(sub, false);
    }
    const std::string exe_path = cli::self_executable(argv[0]);
    if (cmd == "list") {
        json::Value out = json::Value::object();
        out.set("status", json::Value::string("ok"));
        json::Value b = json::Value::array();
        for (const char* nm : {"cantilever", "cook", "patch", "plate_hole",
                               "cantilever_3d", "modal", "thermal_1d"})
            b.push(json::Value::string(nm));
        out.set("benchmarks", std::move(b));
        out.set("eigen_backend", json::Value::string(has_eigen_backend() ? "enabled" : "disabled"));
        cli::print_json(out, false);
        return 0;
    }
    if (cmd == "bench") return run_bench(argc, argv);
    ParsedFlags pf = parse_cli_flags(argc, argv, 2);

    if (cmd == "version") {
        json::Value v = json::Value::object();
        v.set("name", json::Value::string("crucible"));
        v.set("version", json::Value::string(job::CLI_VERSION));
        v.set("schema_version", json::Value::number(job::SCHEMA_VERSION));
        cli::print_json(v, pf.pretty);
        return 0;
    }
    if (cmd == "capabilities") {
        return cli::capabilities_command(pf.pretty, pf.all, pf.section);
    }
    if (cmd == "doctor") {
        return cli::doctor_command(pf.pretty);
    }
    if (cmd == "inspect") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "mesh", "inspect requires a mesh path");
        return cli::inspect_command(pf.positional, pf.pretty, pf.scaffold);
    }
    if (cmd == "validate") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "job", "validate requires a job JSON path");
        return cli::validate_command(pf.positional, pf.ov, pf.pretty);
    }
    if (cmd == "plan") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "job", "plan requires a job JSON path");
        return cli::plan_command(pf.positional, pf.ov, pf.pretty);
    }
    if (cmd == "run") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "job", "run requires a job JSON path");
        return cli::run_job_command(pf.positional, pf.ov, pf.pretty, pf.summary, exe_path);
    }
    if (cmd == "result") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "result requires a run directory or result.json path");
        return cli::result_command(pf.positional, pf.summary, pf.pretty);
    }
    if (cmd == "show") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "show requires a run directory or result.json path");
        return cli::show_command(pf.positional, pf.summary, pf.pretty);
    }
    if (cmd == "check") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "check requires a run directory or result.json path");
        return cli::check_command(pf.positional, pf.pretty);
    }
    if (cmd == "convergence") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "manifest", "convergence requires a manifest JSON path");
        return cli::convergence_command(pf.positional, pf.pretty);
    }
    if (cmd == "report") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "report requires a run directory path");
        return cli::report_command(pf.positional, pf.pretty);
    }
    if (cmd == "export-surface") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "export-surface requires a run directory path");
        return cli::export_surface_command(
            pf.positional,
            pf.set_name,
            pf.ov.has_out ? pf.ov.out_dir.string() : "",
            pf.pretty);
    }
    if (cmd == "status") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "run", "status requires a run directory or output_dir path");
        return cli::status_command(pf.positional, pf.pretty);
    }
    if (cmd == "vv") {
        return cli::vv_command(pf.run_vv, pf.pretty);
    }
    if (cmd == "mcp") {
        return mcp::serve_stdio(exe_path);
    }
    if (cmd == "batch" || cmd == "sweep") {
        if (pf.positional.empty())
            job::fail(2, "usage_error", "manifest", cmd + " requires a manifest JSON path");
#ifndef _WIN32
        return cli::batch_command(pf.positional, exe_path, pf.pretty);
#else
        job::fail(2, "usage_error", cmd, cmd + " is supported on macOS and Linux only");
#endif
    }
    job::fail(2, "usage_error", cmd, "unknown command '" + cmd + "'",
              "run 'crucible --help' for the command list");
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        return dispatch(argc, argv);
    } catch (const job::JobException& e) {
        cli::print_json(job::error_json(e.failure), false);
        return e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"internal_error", e.what(), "", "", 6};
        cli::print_json(job::error_json(f), false);
        return 6;
    }
}
