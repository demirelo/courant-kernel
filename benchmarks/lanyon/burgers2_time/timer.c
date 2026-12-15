#include <mach/mach_time.h>
#include <stddef.h>
#include <stdint.h>

typedef int (*solve_call)(int, const void *, const double *, double *, void *);

int ck_burgers2_timebase(uint32_t *numerator, uint32_t *denominator)
{
    mach_timebase_info_data_t timebase;
    if (mach_timebase_info(&timebase) != KERN_SUCCESS || timebase.numer == 0 || timebase.denom == 0) {
        return 1;
    }
    *numerator = timebase.numer;
    *denominator = timebase.denom;
    return 0;
}

uint64_t ck_burgers2_adjacent_ticks(void)
{
    const uint64_t start = mach_absolute_time();
    return mach_absolute_time() - start;
}

int ck_burgers2_empty_call(int provider, const void *config, const double *input,
                           double *out, void *stats)
{
    (void)provider;
    (void)config;
    (void)input;
    (void)out;
    (void)stats;
    return 0;
}

uint64_t ck_burgers2_solve_ticks(solve_call solve, int provider, const void *config,
                                const double *input, double *out, void *stats, int *status)
{
    const uint64_t start = mach_absolute_time();
    const int result = solve(provider, config, input, out, stats);
    const uint64_t elapsed = mach_absolute_time() - start;
    *status = result;
    return elapsed;
}

static volatile unsigned char touch_observer;

void ck_burgers2_touch(const volatile unsigned char *input, const volatile unsigned char *output,
                       size_t bytes)
{
    unsigned char result = 0;
    for (size_t offset = 0; offset < bytes; offset += 64) {
        result ^= input[offset];
        result ^= output[offset];
    }
    touch_observer = result;
}
