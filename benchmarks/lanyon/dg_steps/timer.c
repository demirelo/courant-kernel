#include "driver.h"

#include <mach/mach_time.h>
#include <stdint.h>

int ck_dg_steps_timebase(uint32_t *numerator, uint32_t *denominator)
{
    mach_timebase_info_data_t timebase;
    if (mach_timebase_info(&timebase) != KERN_SUCCESS || timebase.numer == 0 || timebase.denom == 0) {
        return 1;
    }
    *numerator = timebase.numer;
    *denominator = timebase.denom;
    return 0;
}

uint64_t ck_dg_steps_adjacent_ticks(void)
{
    const uint64_t start = mach_absolute_time();
    return mach_absolute_time() - start;
}

ck_burgers_dg_status ck_dg_steps_noop(int rule, int provider, ck_burgers_dg_config config,
                                     const ck_burgers_dg_cell *initial,
                                     ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    (void)rule;
    (void)provider;
    (void)config;
    (void)initial;
    (void)out;
    (void)stats;
    return CK_BURGERS_DG_OK;
}

uint64_t ck_dg_steps_ticks(ck_dg_steps_solver solve, int rule, int provider, ck_burgers_dg_config config,
                          const ck_burgers_dg_cell *initial, ck_burgers_dg_cell *out,
                          ck_burgers_dg_stats *stats, int *status)
{
    const uint64_t start = mach_absolute_time();
    const ck_burgers_dg_status result = solve(rule, provider, config, initial, out, stats);
    const uint64_t elapsed = mach_absolute_time() - start;
    *status = result;
    return elapsed;
}

static volatile unsigned char touch_observer;

void ck_dg_steps_touch(const unsigned char *input, const unsigned char *output, size_t bytes)
{
    const volatile unsigned char *in = input;
    const volatile unsigned char *out = output;
    unsigned char check = 0;
    for (size_t offset = 0; offset < bytes; offset += 64) {
        check ^= in[offset];
        check ^= out[offset];
    }
    touch_observer = check;
}
