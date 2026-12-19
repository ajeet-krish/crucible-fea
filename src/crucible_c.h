#ifndef CRUCIBLE_C_H
#define CRUCIBLE_C_H

#include <stddef.h>

/*
 * CrucibleFEA versioned C ABI (ABI version 1).
 *
 * Every contract function runs the same in-process CLI contract and returns
 * the compact JSON output in output.json (NUL-terminated, size excludes the
 * terminator). Call crucible_output_free when done. Exit codes and error JSON
 * match the CLI contract; this layer adds no validation rules of its own.
 *
 * Calls are synchronous. The implementation redirects process stdout while a
 * call runs, so callers must serialize calls within one process. Use the
 * Python CLI wrapper or separate processes for concurrent runs.
 */

#ifdef __cplusplus
extern "C" {
#endif

#define CRUCIBLE_ABI_VERSION 1

typedef struct crucible_output {
    int exit_code;
    char* json;
    size_t size;
} crucible_output;

/* Returns CRUCIBLE_ABI_VERSION of the loaded library. */
int crucible_abi_version(void);

/* Returns the product CLI version string (for example "1.0.0"). */
const char* crucible_version(void);

crucible_output crucible_inspect(const char* mesh_path);
crucible_output crucible_validate(const char* job_path);
crucible_output crucible_plan(const char* job_path);
crucible_output crucible_run(const char* job_path);
crucible_output crucible_result(const char* run_dir);

/* Requests cancellation of the active synchronous C ABI run, if any. */
void crucible_cancel(void);

/* Frees output.json and clears the structure. Safe on NULL or freed values. */
void crucible_output_free(crucible_output* output);

#ifdef __cplusplus
}
#endif

#endif /* CRUCIBLE_C_H */
