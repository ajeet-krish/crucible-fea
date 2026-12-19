#include "crucible_c.h"
#include <stddef.h>

int main(void) {
    if (crucible_abi_version() != CRUCIBLE_ABI_VERSION) return 1;
    const char* version = crucible_version();
    if (version == NULL || version[0] == '\0') return 2;

    crucible_output out = crucible_inspect(NULL);
    if (out.exit_code != 2 || out.json == NULL || out.size == 0) return 3;
    crucible_output_free(&out);
    if (out.json != NULL || out.size != 0) return 4;
    return 0;
}
