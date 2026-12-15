/* Compare complete calls through one runtime function pointer. */
#include "euler.h"
#include <stdint.h>
#include <time.h>

typedef ck_euler_status (*solve)(const ck_euler_config *, const ck_euler_state *,
                                 ck_euler_state *, ck_euler_report *);

int eu_timed(solve method, const ck_euler_config *config, const ck_euler_state *initial,
             ck_euler_state *out, ck_euler_report *report, uintptr_t *address, uint64_t *ns)
{
    struct timespec start, end;
    *address = (uintptr_t)method;
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &start))
        return -1;
    int status = method(config, initial, out, report);
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &end))
        return -2;
    int64_t elapsed = INT64_C(1000000000) * (end.tv_sec - start.tv_sec)
                      + end.tv_nsec - start.tv_nsec;
    if (elapsed <= 0)
        return -3;
    *ns = (uint64_t)elapsed;
    return status;
}
