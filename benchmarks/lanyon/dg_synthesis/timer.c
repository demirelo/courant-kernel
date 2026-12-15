#define _POSIX_C_SOURCE 200809L

#include <stddef.h>
#include <stdint.h>
#include <time.h>

typedef void (*volume_batch)(size_t cells, const void *input, void *output);

static volatile unsigned char cache_observer;

void ck_burgers_volume_touch(const unsigned char *input, const unsigned char *output, size_t bytes)
{
    const volatile unsigned char *in = input;
    const volatile unsigned char *out = output;
    unsigned char check = 0;
    /* A 64-byte stride touches every cache line on the test host. */
    for (size_t offset = 0; offset < bytes; offset += 64) {
        check ^= in[offset];
        check ^= out[offset];
    }
    cache_observer = check;
}

void ck_burgers_volume_evict(const unsigned char *buffer, size_t bytes)
{
    const volatile unsigned char *memory = buffer;
    unsigned char check = 0;
    for (size_t offset = 0; offset < bytes; offset += 64) {
        check ^= memory[offset];
    }
    cache_observer = check;
}

uint64_t ck_burgers_volume_time(volume_batch evaluate, size_t cells, const void *input, void *output)
{
    struct timespec start, end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0) {
        return 0;
    }
    evaluate(cells, input, output);
    if (clock_gettime(CLOCK_MONOTONIC, &end) != 0) {
        return 0;
    }
    const int64_t elapsed = ((int64_t)end.tv_sec - (int64_t)start.tv_sec) * INT64_C(1000000000)
                            + ((int64_t)end.tv_nsec - (int64_t)start.tv_nsec);
    return elapsed > 0 ? (uint64_t)elapsed : 0;
}
