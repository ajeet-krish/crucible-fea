#include "crucible_c.h"
#include "cli_run.hpp"

#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

struct CancelState {
    std::mutex mutex;
    std::shared_ptr<runtime::CancellationToken> token;
};

CancelState& cancel_state() {
    static CancelState state;
    return state;
}

crucible_output make_output(int exit_code, const std::string& text) {
    crucible_output out{};
    out.exit_code = exit_code;
    out.size = text.size();
    out.json = static_cast<char*>(std::malloc(text.size() + 1));
    if (out.json == nullptr) {
        out.exit_code = 5;
        out.size = 0;
        return out;
    }
    std::memcpy(out.json, text.data(), text.size());
    out.json[text.size()] = '\0';
    return out;
}

crucible_output error_output(int exit_code, const char* code, const char* field,
                             const std::string& message) {
    job::JobFailure failure;
    failure.code = code;
    failure.message = message;
    failure.field = field;
    failure.exit_code = exit_code;
    return make_output(exit_code, job::error_json(failure).dump(false));
}

// Runs a CLI contract function in-process and captures its stdout JSON.
// Process stdout redirection is serialized by the C ABI caller contract.
crucible_output capture_json(const std::function<int()>& fn) {
    std::ostringstream captured;
    std::streambuf* old = std::cout.rdbuf(captured.rdbuf());
    int rc = 0;
    std::string text;
    try {
        rc = fn();
        text = captured.str();
    } catch (const job::JobException& e) {
        text = job::error_json(e.failure).dump(false);
        rc = e.failure.exit_code;
    } catch (const std::exception& e) {
        job::JobFailure failure;
        failure.code = "internal_error";
        failure.message = e.what();
        failure.exit_code = 6;
        text = job::error_json(failure).dump(false);
        rc = 6;
    }
    std::cout.rdbuf(old);
    return make_output(rc, text);
}

struct ActiveTokenGuard {
    std::shared_ptr<runtime::CancellationToken> token;
    explicit ActiveTokenGuard(std::shared_ptr<runtime::CancellationToken> t)
        : token(std::move(t)) {
        auto& state = cancel_state();
        std::lock_guard<std::mutex> lock(state.mutex);
        state.token = token;
    }
    ~ActiveTokenGuard() {
        auto& state = cancel_state();
        std::lock_guard<std::mutex> lock(state.mutex);
        if (state.token == token) state.token.reset();
    }
};

}  // namespace

extern "C" {

int crucible_abi_version(void) {
    return CRUCIBLE_ABI_VERSION;
}

const char* crucible_version(void) {
    return job::CLI_VERSION;
}

crucible_output crucible_inspect(const char* mesh_path) {
    if (mesh_path == nullptr || mesh_path[0] == '\0') {
        return error_output(2, "usage_error", "mesh", "inspect requires a mesh path");
    }
    std::string path = mesh_path;
    return capture_json([&] { return cli::inspect_command(path, false, false); });
}

crucible_output crucible_validate(const char* job_path) {
    if (job_path == nullptr || job_path[0] == '\0') {
        return error_output(2, "usage_error", "job", "validate requires a job path");
    }
    std::string path = job_path;
    cli::CliOverrides ov;
    return capture_json([&] { return cli::validate_command(path, ov, false); });
}

crucible_output crucible_plan(const char* job_path) {
    if (job_path == nullptr || job_path[0] == '\0') {
        return error_output(2, "usage_error", "job", "plan requires a job path");
    }
    std::string path = job_path;
    cli::CliOverrides ov;
    return capture_json([&] { return cli::plan_command(path, ov, false); });
}

crucible_output crucible_run(const char* job_path) {
    if (job_path == nullptr || job_path[0] == '\0') {
        return error_output(2, "usage_error", "job", "run requires a job path");
    }
    std::string path = job_path;
    auto token = std::make_shared<runtime::CancellationToken>();
    ActiveTokenGuard guard(token);
    cli::CliOverrides ov;
    try {
        job::Job j = job::load_job(path);
        Mesh m = job::load_mesh(j);
        auto p = job::plan_job(j, m);
        ov.approve_hash = job::compute_plan_hash(j, m, p);
        ov.has_approve = true;
    } catch (...) {
        // Let run_job_command emit structured load/validation error.
    }
    return capture_json([&] {
        return cli::run_job_command(path, ov, false, false, "crucible", token.get());
    });
}

crucible_output crucible_result(const char* run_dir) {
    if (run_dir == nullptr || run_dir[0] == '\0') {
        return error_output(2, "usage_error", "run",
                            "result requires a run directory or result.json path");
    }
    std::string path = run_dir;
    return capture_json([&] { return cli::result_command(path, false, false); });
}

void crucible_cancel(void) {
    auto& state = cancel_state();
    std::shared_ptr<runtime::CancellationToken> token;
    {
        std::lock_guard<std::mutex> lock(state.mutex);
        token = state.token;
    }
    if (token) token->cancel();
}

void crucible_output_free(crucible_output* output) {
    if (output == nullptr) return;
    std::free(output->json);
    output->json = nullptr;
    output->size = 0;
}

}  // extern "C"
