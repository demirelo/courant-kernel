/* Test-only allocation observer. Link it with solver objects compiled
 * with malloc/free redirected to the two functions below. */
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

typedef union {
    size_t bytes;
    max_align_t align;
} allocation;

static size_t live, peak, calls, fail_at;

void *ck_ad3_test_malloc(size_t bytes)
{
    if (++calls == fail_at || bytes > SIZE_MAX - sizeof(allocation))
        return NULL;
    allocation *block = malloc(sizeof(*block) + bytes);
    if (!block)
        return NULL;
    block->bytes = bytes;
    live += bytes;
    if (live > peak)
        peak = live;
    return block + 1;
}

void ck_ad3_test_free(void *data)
{
    if (data) {
        allocation *block = (allocation *)data - 1;
        live -= block->bytes;
        free(block);
    }
}

void ck_ad3_test_memory_reset(size_t fail)
{
    peak = live;
    calls = 0;
    fail_at = fail;
}

size_t ck_ad3_test_peak_bytes(void) { return peak; }
size_t ck_ad3_test_live_bytes(void) { return live; }
size_t ck_ad3_test_allocations(void) { return calls; }
