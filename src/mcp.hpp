#pragma once
#include "cli_run.hpp"
#include "registry.hpp"
#include "json.hpp"
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// ==========================================================================
// MCP WRAPPER -- stdio JSON-RPC server generated from the capability registry
// Tool names, descriptions and input schemas come from registry::commands()
// and registry::command_input_schema(); the wrapper does not hand-maintain
// tool descriptions.
// ==========================================================================

namespace mcp {

inline json::Value rpc_result(const json::Value& id, const json::Value& result) {
    json::Value r = json::Value::object();
    r.set("jsonrpc", json::Value::string("2.0"));
    r.set("id", id);
    r.set("result", result);
    return r;
}

inline json::Value rpc_error(const json::Value& id, int code, const std::string& message) {
    json::Value r = json::Value::object();
    r.set("jsonrpc", json::Value::string("2.0"));
    r.set("id", id);
    json::Value e = json::Value::object();
    e.set("code", json::Value::number(code));
    e.set("message", json::Value::string(message));
    r.set("error", std::move(e));
    return r;
}

inline json::Value tool_list() {
    json::Value arr = json::Value::array();
    for (const auto& c : registry::commands()) {
        if (!c.mcp_exposed) continue;
        json::Value tool = json::Value::object();
        tool.set("name", json::Value::string(c.name));
        tool.set("description", json::Value::string(c.summary));
        tool.set("inputSchema", registry::command_input_schema(c));
        arr.push(std::move(tool));
    }
    return arr;
}

inline bool arg_bool(const json::Value& args, const std::string& key) {
    const json::Value* v = args.find(key);
    return v && v->is_bool() && v->as_bool();
}
inline std::string arg_string(const json::Value& args, const std::string& key, const std::string& def = "") {
    const json::Value* v = args.find(key);
    if (!v) return def;
    if (v->is_string()) return v->as_string();
    if (v->is_number()) return json::Value::format_number(v->as_double());
    return def;
}
inline long long arg_int(const json::Value& args, const std::string& key, long long def) {
    const json::Value* v = args.find(key);
    if (!v) return def;
    if (v->is_number()) return static_cast<long long>(v->as_double());
    if (v->is_string()) {
        try { return std::stoll(v->as_string()); } catch (...) { return def; }
    }
    return def;
}

inline cli::CliOverrides overrides_from_args(const json::Value& args) {
    cli::CliOverrides ov;
    ov.overwrite = arg_bool(args, "overwrite");
    ov.force_budget = arg_bool(args, "force-budget");
    ov.experimental = arg_bool(args, "experimental");
    if (args.contains("out")) {
        ov.has_out = true;
        ov.out_dir = arg_string(args, "out");
        if (ov.out_dir.empty())
            job::fail(2, "usage_error", "out", "out must be a non-empty path");
    }
    if (args.contains("approve")) {
        ov.approve_hash = arg_string(args, "approve");
        ov.has_approve = !ov.approve_hash.empty();
    }
    if (args.contains("profile")) {
        std::string p = arg_string(args, "profile");
        if (!runtime::parse_profile(p, ov.profile))
            job::fail(2, "usage_error", "profile", "unknown profile '" + p + "'",
                      "allowed values: eco, balanced, max");
        ov.has_profile = true;
    }
    if (args.contains("threads")) ov.threads = static_cast<int>(arg_int(args, "threads", -1));
    if (args.contains("memory-mb")) ov.memory_mb = static_cast<int>(arg_int(args, "memory-mb", -1));
    if (args.contains("timeout-s")) {
        const json::Value* v = args.find("timeout-s");
        if (v && v->is_number()) ov.timeout_s = v->as_double();
        else if (v && v->is_string()) {
            try { ov.timeout_s = std::stod(v->as_string()); } catch (...) {}
        }
    }
    return ov;
}

// Run one CLI contract command in-process, capturing stdout so the JSON-RPC
// stream is never mixed with command output. Returns {exit_code, output}.
inline std::pair<int, std::string> run_contract_tool(const std::string& name,
                                                     const json::Value& args,
                                                     const std::string& exe_path = "crucible") {
    const bool pretty = arg_bool(args, "pretty");
    std::ostringstream captured;
    std::streambuf* old = std::cout.rdbuf(captured.rdbuf());
    int rc = 0;
    try {
        if (name == "version") {
            json::Value v = json::Value::object();
            v.set("name", json::Value::string("crucible"));
            v.set("version", json::Value::string(registry::CLI_VERSION));
            v.set("schema_version", json::Value::number(registry::SCHEMA_VERSION));
            cli::print_json(v, pretty);
            rc = 0;
        } else if (name == "capabilities") {
            const std::string section = arg_string(args, "section");
            if (!section.empty()) cli::print_json(cli::capabilities_section(section), pretty);
            else if (arg_bool(args, "all")) cli::print_json(cli::capabilities(), pretty);
            else cli::print_json(cli::capabilities_compact(), pretty);
        } else if (name == "inspect") {
            const std::string mesh = arg_string(args, "mesh");
            if (mesh.empty()) job::fail(2, "usage_error", "mesh", "inspect requires a mesh path", "pass the mesh path in arguments.mesh; call tools/list for inputSchema");
            rc = cli::inspect_command(mesh, pretty, arg_bool(args, "scaffold"));
        } else if (name == "validate") {
            const std::string jobp = arg_string(args, "job");
            if (jobp.empty()) job::fail(2, "usage_error", "job", "validate requires a job path", "pass the job path in arguments.job; call tools/list for inputSchema");
            rc = cli::validate_command(jobp, overrides_from_args(args), pretty);
        } else if (name == "plan") {
            const std::string jobp = arg_string(args, "job");
            if (jobp.empty()) job::fail(2, "usage_error", "job", "plan requires a job path", "pass the job path in arguments.job; call tools/list for inputSchema");
            rc = cli::plan_command(jobp, overrides_from_args(args), pretty);
        } else if (name == "run") {
            const std::string jobp = arg_string(args, "job");
            if (jobp.empty()) job::fail(2, "usage_error", "job", "run requires a job path", "pass the job path in arguments.job; call tools/list for inputSchema");
            rc = cli::run_job_command(jobp, overrides_from_args(args), pretty,
                                      arg_bool(args, "summary"), exe_path);
        } else if (name == "result") {
            const std::string runp = arg_string(args, "run");
            if (runp.empty()) job::fail(2, "usage_error", "run", "result requires a run directory or result.json path", "pass the run directory in arguments.run; call tools/list for inputSchema");
            rc = cli::result_command(runp, arg_bool(args, "summary"), pretty);
        } else if (name == "report") {
            const std::string runp = arg_string(args, "run");
            if (runp.empty()) job::fail(2, "usage_error", "run", "report requires a run directory path", "pass the run directory in arguments.run; call tools/list for inputSchema");
            rc = cli::report_command(runp, pretty);
        } else {
            job::fail(2, "usage_error", "tool", "unknown or non-exposed command '" + name + "'",
                      "call tools/list to see MCP-exposed commands");
        }
    } catch (const job::JobException& e) {
        json::Value err = job::error_json(e.failure);
        cli::print_json(err, pretty);
        rc = e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure f{"internal_error", e.what(), "", "", 6};
        cli::print_json(job::error_json(f), pretty);
        rc = 6;
    }
    std::cout.rdbuf(old);
    return {rc, captured.str()};
}

inline json::Value tool_call_response(const json::Value& id, const std::string& name,
                                      const json::Value& args,
                                      const std::string& exe_path = "crucible") {
    auto [rc, text] = run_contract_tool(name, args, exe_path);
    std::string trimmed = text;
    while (!trimmed.empty() && (trimmed.back() == '\n' || trimmed.back() == '\r' || trimmed.back() == ' '))
        trimmed.pop_back();
    json::Value content = json::Value::array();
    json::Value item = json::Value::object();
    item.set("type", json::Value::string("text"));
    item.set("text", json::Value::string(trimmed));
    content.push(std::move(item));
    json::Value result = json::Value::object();
    result.set("content", std::move(content));
    result.set("isError", json::Value::boolean(rc != 0));
    // Single-copy payload: the JSON text is already in content[0].text.
    // structuredContent is intentionally omitted to avoid doubling token cost.
    return rpc_result(id, result);
}

inline int serve_stdio(const std::string& exe_path = "crucible") {
    registry::validate_registry();
    std::string line;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        json::Value msg;
        try {
            msg = json::Value::parse(line);
        } catch (const std::exception& e) {
            json::Value err = rpc_error(json::Value::null(), -32700, std::string("parse error: ") + e.what());
            std::cout << err.dump(false) << "\n" << std::flush;
            continue;
        }
        if (!msg.is_object()) {
            json::Value err = rpc_error(json::Value::null(), -32600, "invalid request");
            std::cout << err.dump(false) << "\n" << std::flush;
            continue;
        }
        const bool has_id = msg.contains("id");
        json::Value id = has_id ? msg.at("id") : json::Value::null();
        const std::string method = msg.contains("method") && msg.at("method").is_string()
                                       ? msg.at("method").as_string() : "";
        // Notifications carry no id and expect no response.
        if (!has_id && method.rfind("notifications/", 0) == 0) continue;
        try {
            if (method == "initialize") {
                json::Value result = json::Value::object();
                std::string proto = "2024-11-05";
                if (const json::Value* params = msg.find("params")) {
                    if (const json::Value* pv = params->find("protocolVersion")) {
                        if (pv->is_string()) proto = pv->as_string();
                    }
                }
                result.set("protocolVersion", json::Value::string(proto));
                json::Value caps = json::Value::object();
                json::Value tools = json::Value::object();
                tools.set("listChanged", json::Value::boolean(false));
                caps.set("tools", std::move(tools));
                result.set("capabilities", std::move(caps));
                json::Value si = json::Value::object();
                si.set("name", json::Value::string("crucible"));
                si.set("version", json::Value::string(registry::CLI_VERSION));
                result.set("serverInfo", std::move(si));
                result.set("instructions", json::Value::string(
                    "CrucibleFEA contract tools generated from the capability registry. "
                    "Every tool returns one compact JSON payload in content[0].text; structuredContent is intentionally omitted to avoid duplicate tokens. "
                    "Run blocks until completion; pass summary=true for the compact evidence summary. "
                    "Cancellation is supported by killing or restarting the MCP server, "
                    "which leaves no child process and no partially published output directory."));
                std::cout << rpc_result(id, result).dump(false) << "\n" << std::flush;
            } else if (method == "ping") {
                std::cout << rpc_result(id, json::Value::object()).dump(false) << "\n" << std::flush;
            } else if (method == "tools/list") {
                json::Value result = json::Value::object();
                result.set("tools", tool_list());
                std::cout << rpc_result(id, result).dump(false) << "\n" << std::flush;
            } else if (method == "tools/call") {
                const json::Value* params = msg.find("params");
                if (!params || !params->is_object())
                    throw std::runtime_error("tools/call requires params object");
                const json::Value* nv = params->find("name");
                if (!nv || !nv->is_string())
                    throw std::runtime_error("tools/call requires params.name string");
                const std::string name = nv->as_string();
                bool known = false;
                for (const auto& c : registry::commands()) {
                    if (c.mcp_exposed && c.name == name) { known = true; break; }
                }
                if (!known) {
                    job::fail(2, "usage_error", "tool",
                              "unknown or non-exposed tool '" + name + "'",
                              "call tools/list to see MCP-exposed commands");
                }
                json::Value args = json::Value::object();
                if (const json::Value* av = params->find("arguments")) {
                    if (!av->is_object())
                        job::fail(2, "usage_error", "arguments", "arguments must be an object");
                    args = *av;
                }
                json::Value resp = tool_call_response(id, name, args, exe_path);
                std::cout << resp.dump(false) << "\n" << std::flush;
            } else {
                std::cout << rpc_error(id, -32601, "method not found: " + method).dump(false)
                          << "\n" << std::flush;
            }
        } catch (const job::JobException& e) {
            if (!has_id) continue;
            json::Value err_json = job::error_json(e.failure);
            json::Value content = json::Value::array();
            json::Value item = json::Value::object();
            item.set("type", json::Value::string("text"));
            item.set("text", json::Value::string(err_json.dump(false)));
            content.push(std::move(item));
            json::Value result = json::Value::object();
            result.set("content", std::move(content));
            result.set("isError", json::Value::boolean(true));
            std::cout << rpc_result(id, result).dump(false) << "\n" << std::flush;
        } catch (const std::exception& e) {
            if (has_id)
                std::cout << rpc_error(id, -32603, std::string("internal error: ") + e.what()).dump(false)
                          << "\n" << std::flush;
        }
    }
    return 0;
}

}  // namespace mcp
