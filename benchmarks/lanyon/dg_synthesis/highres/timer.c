#include <mach/mach_time.h>
#include <stddef.h>
#include <stdint.h>

typedef void (*volume_batch)(size_t cells, const void *input, void *output);
static mach_timebase_info_data_t timebase;
static uint64_t last_ticks;

int ck_burgers_volume_mach_init(uint32_t *numerator, uint32_t *denominator)
{
    if (mach_timebase_info(&timebase) != KERN_SUCCESS || timebase.numer == 0 || timebase.denom == 0) {
        return 1;
    }
    *numerator = timebase.numer;
    *denominator = timebase.denom;
    return 0;
}

uint64_t ck_burgers_volume_mach_pair_ticks(void)
{
    const uint64_t start = mach_absolute_time();
    return mach_absolute_time() - start;
}

void ck_burgers_volume_mach_noop(size_t cells, const void *input, void *out)
{
    (void)cells;
    (void)input;
    (void)out;
}

uint64_t ck_burgers_volume_mach_last_ticks(void)
{
    return last_ticks;
}

uint64_t ck_burgers_volume_mach_time(volume_batch evaluate, size_t cells, const void *input, void *output)
{
    const uint64_t start = mach_absolute_time();
    evaluate(cells, input, output);
    const uint64_t ticks = mach_absolute_time() - start;
    last_ticks = ticks;
    /* Divide before multiplication for the integer portion. The remainder
     * is less than the 32-bit denominator. Both operations follow the timer. */
    return (ticks / timebase.denom) * timebase.numer
           + ((ticks % timebase.denom) * timebase.numer) / timebase.denom;
}
