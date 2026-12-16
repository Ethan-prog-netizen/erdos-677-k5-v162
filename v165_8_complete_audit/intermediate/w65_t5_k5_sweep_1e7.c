/*
 * Wave 65-5: Compiled C Exhaustive k=5 Sweep (1 <= n < m <= 10^7)
 * Checks M(n, 5) = lcm(n+1, n+2, n+3, n+4, n+5) = M(m, 5)
 * using an exact prime-exponent hash + exact 128-bit multi-precision verification
 * of every hash collision.
 *
 * Also checks the n = 0 boundary (n = 0, m = 1: M(0, 5) = M(1, 5) = 60).
 *
 * Compile: gcc -O3 -Wall -Wextra -o w65_t5_k5_sweep_1e7 w65_t5_k5_sweep_1e7.c
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAX_N 10000000U
#define MAX_X (MAX_N + 5U)
#define HT_BITS 24
#define HT_SIZE (1U << HT_BITS)
#define HT_MASK (HT_SIZE - 1U)

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t hash_pe(uint32_t p, uint32_t e) {
    return splitmix64((((uint64_t)p) << 8) | (uint64_t)e);
}

static inline unsigned __int128 gcd128(unsigned __int128 a, unsigned __int128 b) {
    while (b != 0) {
        unsigned __int128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline unsigned __int128 lcm5_u128(uint32_t n) {
    unsigned __int128 L = (unsigned __int128)(n + 1U);
    for (uint32_t j = 2U; j <= 5U; j++) {
        unsigned __int128 x = (unsigned __int128)(n + j);
        L = (L / gcd128(L, x)) * x;
    }
    return L;
}

static void u128_to_str(unsigned __int128 v, char *buf, size_t bufsz) {
    char tmp[64];
    int pos = 0;
    if (v == 0) {
        tmp[pos++] = '0';
    } else {
        while (v > 0) {
            tmp[pos++] = (char)('0' + (int)(v % 10));
            v /= 10;
        }
    }
    int len = pos;
    if ((size_t)(len + 1) > bufsz) len = (int)bufsz - 1;
    for (int i = 0; i < len; i++) {
        buf[i] = tmp[pos - 1 - i];
    }
    buf[len] = '\0';
}

typedef struct {
    uint64_t h_gt5;
    uint8_t e2;
    uint8_t e3;
    uint8_t e5;
} ElemInfo;

static inline ElemInfo factor_elem(uint32_t x, const uint32_t *spf) {
    ElemInfo info;
    info.e2 = 0;
    info.e3 = 0;
    info.e5 = 0;
    info.h_gt5 = 0;

    while ((x & 1U) == 0U) {
        info.e2++;
        x >>= 1;
    }
    while (x % 3U == 0U) {
        info.e3++;
        x /= 3U;
    }
    while (x % 5U == 0U) {
        info.e5++;
        x /= 5U;
    }
    while (x > 1U) {
        uint32_t p = spf[x];
        uint32_t e = 0;
        do {
            x /= p;
            e++;
        } while (x > 1U && spf[x] == p);
        info.h_gt5 ^= hash_pe(p, e);
    }
    return info;
}

static inline uint8_t max5(uint8_t a, uint8_t b, uint8_t c, uint8_t d, uint8_t e) {
    uint8_t m = a;
    if (b > m) m = b;
    if (c > m) m = c;
    if (d > m) m = d;
    if (e > m) m = e;
    return m;
}

typedef struct {
    uint32_t n;
    uint32_t m;
    int is_disjoint;
    unsigned __int128 lcm_val;
} Collision;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

int main(void) {
    double t0 = now_sec();

    /* 1. Build smallest prime factor (SPF) sieve up to MAX_X */
    uint32_t *spf = (uint32_t *)malloc((size_t)(MAX_X + 1U) * sizeof(uint32_t));
    if (!spf) {
        fprintf(stderr, "Failed to allocate spf\n");
        return 1;
    }
    for (uint32_t i = 0; i <= MAX_X; i++) spf[i] = i;
    for (uint32_t i = 2; (uint64_t)i * i <= MAX_X; i++) {
        if (spf[i] == i) {
            for (uint32_t j = i * i; j <= MAX_X; j += i) {
                if (spf[j] == j) spf[j] = i;
            }
        }
    }
    double t_sieve = now_sec();

    /* 2. Allocate hash table and per-n hash storage */
    int32_t *ht_head = (int32_t *)malloc((size_t)HT_SIZE * sizeof(int32_t));
    int32_t *ht_next = (int32_t *)malloc((size_t)(MAX_N + 1U) * sizeof(int32_t));
    uint64_t *hashes = (uint64_t *)malloc((size_t)(MAX_N + 1U) * sizeof(uint64_t));
    if (!ht_head || !ht_next || !hashes) {
        fprintf(stderr, "Failed to allocate hash tables\n");
        free(spf); free(ht_head); free(ht_next); free(hashes);
        return 1;
    }
    memset(ht_head, -1, (size_t)HT_SIZE * sizeof(int32_t));

    /* Precompute hash_pe for small primes 2, 3, 5 */
    uint64_t h2[32], h3[32], h5[32];
    for (uint32_t e = 0; e < 32; e++) {
        h2[e] = (e == 0) ? 0ULL : hash_pe(2U, e);
        h3[e] = (e == 0) ? 0ULL : hash_pe(3U, e);
        h5[e] = (e == 0) ? 0ULL : hash_pe(5U, e);
    }

    /* 3. Sliding window over x = 1 .. MAX_N + 5 */
    ElemInfo win[5];
    uint64_t win_xor = 0;
    for (uint32_t j = 0; j < 5; j++) {
        win[j] = factor_elem(j + 1U, spf);
        win_xor ^= win[j].h_gt5;
    }

    uint64_t hash_collisions_total = 0;
    uint64_t false_hash_collisions = 0;
    uint64_t overlapping_count = 0;
    uint64_t disjoint_count = 0;

    Collision *overlaps = NULL;
    size_t overlaps_cap = 0, overlaps_len = 0;
    Collision *disjoints = NULL;
    size_t disjoints_cap = 0, disjoints_len = 0;

    /* Check n = 0 .. MAX_N */
    for (uint32_t n = 0; n <= MAX_N; n++) {
        if (n > 0) {
            uint32_t slot = (n - 1U) % 5U;
            win_xor ^= win[slot].h_gt5;
            win[slot] = factor_elem(n + 5U, spf);
            win_xor ^= win[slot].h_gt5;
        }

        uint8_t e2 = max5(win[0].e2, win[1].e2, win[2].e2, win[3].e2, win[4].e2);
        uint8_t e3 = max5(win[0].e3, win[1].e3, win[2].e3, win[3].e3, win[4].e3);
        uint8_t e5 = max5(win[0].e5, win[1].e5, win[2].e5, win[3].e5, win[4].e5);

        uint64_t h = win_xor ^ h2[e2] ^ h3[e3] ^ h5[e5];
        hashes[n] = h;

        uint32_t bucket = (uint32_t)(h & HT_MASK);
        for (int32_t prev = ht_head[bucket]; prev != -1; prev = ht_next[prev]) {
            if (hashes[prev] == h) {
                hash_collisions_total++;
                unsigned __int128 L_prev = lcm5_u128((uint32_t)prev);
                unsigned __int128 L_curr = lcm5_u128(n);
                if (L_prev == L_curr) {
                    int is_disjoint = (n >= (uint32_t)prev + 5U);
                    Collision c;
                    c.n = (uint32_t)prev;
                    c.m = n;
                    c.is_disjoint = is_disjoint;
                    c.lcm_val = L_curr;
                    if (is_disjoint) {
                        disjoint_count++;
                        if (disjoints_len == disjoints_cap) {
                            disjoints_cap = disjoints_cap ? disjoints_cap * 2 : 16;
                            disjoints = (Collision *)realloc(disjoints, disjoints_cap * sizeof(Collision));
                        }
                        disjoints[disjoints_len++] = c;
                    } else {
                        overlapping_count++;
                        if (overlaps_len == overlaps_cap) {
                            overlaps_cap = overlaps_cap ? overlaps_cap * 2 : 64;
                            overlaps = (Collision *)realloc(overlaps, overlaps_cap * sizeof(Collision));
                        }
                        overlaps[overlaps_len++] = c;
                    }
                } else {
                    false_hash_collisions++;
                }
            }
        }

        ht_next[n] = ht_head[bucket];
        ht_head[bucket] = (int32_t)n;
    }

    double t_end = now_sec();

    /* Count collisions strictly in 1 <= n < m <= MAX_N vs n = 0 boundary */
    uint64_t overlaps_pos = 0, overlaps_n0 = 0;
    uint64_t disjoints_pos = 0, disjoints_n0 = 0;
    for (size_t i = 0; i < overlaps_len; i++) {
        if (overlaps[i].n == 0) overlaps_n0++; else overlaps_pos++;
    }
    for (size_t i = 0; i < disjoints_len; i++) {
        if (disjoints[i].n == 0) disjoints_n0++; else disjoints_pos++;
    }

    /* Output machine-readable JSON */
    printf("{\n");
    printf("  \"max_n\": %u,\n", MAX_N);
    printf("  \"sieve_time_sec\": %.4f,\n", t_sieve - t0);
    printf("  \"sweep_time_sec\": %.4f,\n", t_end - t_sieve);
    printf("  \"total_time_sec\": %.4f,\n", t_end - t0);
    printf("  \"hash_collisions_total\": %llu,\n", (unsigned long long)hash_collisions_total);
    printf("  \"false_hash_collisions\": %llu,\n", (unsigned long long)false_hash_collisions);
    printf("  \"disjoint_collisions_1_to_max\": %llu,\n", (unsigned long long)disjoints_pos);
    printf("  \"disjoint_collisions_n0\": %llu,\n", (unsigned long long)disjoints_n0);
    printf("  \"overlapping_collisions_1_to_max\": %llu,\n", (unsigned long long)overlaps_pos);
    printf("  \"overlapping_collisions_n0\": %llu,\n", (unsigned long long)overlaps_n0);
    printf("  \"disjoint_pairs\": [\n");
    for (size_t i = 0; i < disjoints_len; i++) {
        char buf[64];
        u128_to_str(disjoints[i].lcm_val, buf, sizeof(buf));
        printf("    {\"n\": %u, \"m\": %u, \"lcm\": \"%s\"}%s\n",
               disjoints[i].n, disjoints[i].m, buf, (i + 1 < disjoints_len) ? "," : "");
    }
    printf("  ],\n");
    printf("  \"overlapping_pairs\": [\n");
    for (size_t i = 0; i < overlaps_len; i++) {
        char buf[64];
        u128_to_str(overlaps[i].lcm_val, buf, sizeof(buf));
        printf("    {\"n\": %u, \"m\": %u, \"V\": %u, \"U\": %u, \"lcm\": \"%s\"}%s\n",
               overlaps[i].n, overlaps[i].m,
               overlaps[i].n + 3U, overlaps[i].m + 3U,
               buf, (i + 1 < overlaps_len) ? "," : "");
    }
    printf("  ]\n");
    printf("}\n");

    free(overlaps);
    free(disjoints);
    free(spf);
    free(ht_head);
    free(ht_next);
    free(hashes);
    return 0;
}
