/*
 * solver.c - Infer the geometry and replacement policy of a mystery cache.
 */
#include "solver.h"

/*
 * Return 1 iff count distinct blocks fit simultaneously in one set.
 * If a block is absent after the fill, its first replay access is a miss,
 * so this test works for LRU, FIFO, and RANDOM.
 */
static int all_fit(uint32_t stride, int count)
{
    cache_flush();
    for (int i = 0; i < count; ++i)
        cache_load(stride * (uint32_t)i);
    for (int i = 0; i < count; ++i) {
        if (!cache_load(stride * (uint32_t)i))
            return 0;
    }
    return 1;
}

void solve(void)
{
    int b = 0;

    /* The first power-of-two byte offset that misses is the block size. */
    cache_flush();
    cache_load(0);
    while (cache_load(1u << b))
        ++b;

    /*
     * A stride of 2^(b+9) blocks maps every possible set to set zero.
     * Increase the number of blocks until one more can no longer fit.
     */
    uint32_t set_stride = 1u << (b + 9);
    int E = 1;
    while (E < 16 && all_fit(set_stride, E + 1))
        ++E;

    /*
     * For strides below the true set stride, E+1 blocks are split among
     * multiple sets and still fit. At the true stride they share one set,
     * so the first failing test identifies s.
     */
    int s = 1;
    while (s < 9 &&
           all_fit(1u << (b + s), E + 1))
        ++s;

    /* A store miss followed by a load exposes whether the store allocated. */
    cache_flush();
    cache_store(0);
    int write_allocate = cache_load(0);

    int policy = POLICY_LRU;
    if (E > 1) {
        int saw_hit = 0;
        int saw_miss = 0;

        for (int trial = 0; trial < 512 && !(saw_hit && saw_miss);
             ++trial) {
            cache_flush();
            for (int i = 0; i < E; ++i)
                cache_load(set_stride * (uint32_t)i);

            /*
             * Touch block 0, then insert a new block. LRU evicts block 1;
             * FIFO evicts block 0. Testing block 1 distinguishes them.
             */
            cache_load(0);
            cache_load(set_stride * (uint32_t)E);
            if (cache_load(set_stride))
                saw_hit = 1;
            else
                saw_miss = 1;
        }

        if (saw_hit)
            policy = saw_miss ? POLICY_RANDOM : POLICY_FIFO;
    }

    report(b, s, E, policy, write_allocate);
}
