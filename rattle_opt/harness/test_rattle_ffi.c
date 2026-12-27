/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "supersplat_rattle.h"

static uint32_t rng_state = 0x51e7a1u;
static double next_f64(void) {
    uint32_t a = rng_state + 0x6d2b79f5u;
    rng_state = a;
    uint32_t t = (a ^ (a >> 15)) * (1u | a);
    t = (t + ((t ^ (t >> 7)) * (61u | t))) ^ t;
    return ((double)(t ^ (t >> 14)) / 4294967296.0 - 0.5) * 4.0;
}

static uint64_t f64_bits(double x) {
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static double ref_dot(const double *src, size_t s_off, const double *mat, size_t m_off, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; ++i) {
        sum += src[s_off + i] * mat[m_off + i];
    }
    return sum;
}

static void check_band(const char *name, size_t n, size_t off, size_t total_len,
                       void (*opt_fn)(const double *, size_t, double *, size_t, size_t)) {
    double *mat = (double *)malloc(n * n * sizeof(double));
    double *orig = (double *)malloc(total_len * sizeof(double));
    double *c_base = (double *)malloc(total_len * sizeof(double));
    double *c_opt = (double *)malloc(total_len * sizeof(double));
    double *c_ref = (double *)malloc(total_len * sizeof(double));
    double *scratch = (double *)malloc(n * sizeof(double));

    for (size_t i = 0; i < n * n; ++i) mat[i] = next_f64();
    for (size_t i = 0; i < total_len; ++i) orig[i] = next_f64();
    memcpy(c_base, orig, total_len * sizeof(double));
    memcpy(c_opt, orig, total_len * sizeof(double));
    memcpy(c_ref, orig, total_len * sizeof(double));

    for (size_t r = 0; r < n; ++r) {
        c_ref[off + r] = ref_dot(orig, off, mat, r * n, n);
    }

    supersplat_apply_band_inplace_base(mat, n * n, c_base, total_len, scratch, n, off, n);
    opt_fn(mat, n * n, c_opt, total_len, off);

    for (size_t i = 0; i < total_len; ++i) {
        uint64_t b_ref = f64_bits(c_ref[i]);
        uint64_t b_base = f64_bits(c_base[i]);
        uint64_t b_opt = f64_bits(c_opt[i]);
        if (b_base != b_ref || b_opt != b_ref) {
            fprintf(stderr, "MISMATCH %s idx=%zu: ref=%016llx base=%016llx opt=%016llx\n",
                    name, i,
                    (unsigned long long)b_ref,
                    (unsigned long long)b_base,
                    (unsigned long long)b_opt);
            exit(1);
        }
    }

    free(mat);
    free(orig);
    free(c_base);
    free(c_opt);
    free(c_ref);
    free(scratch);
}

int main(void) {
    for (int trial = 0; trial < 32; ++trial) {
        check_band("b1", 3, 0, 24, supersplat_apply_b1_inplace_opt);
        check_band("b2", 5, 3, 24, supersplat_apply_b2_inplace_opt);
        check_band("b3", 7, 8, 24, supersplat_apply_b3_inplace_opt);
        check_band("b4", 9, 15, 24, supersplat_apply_b4_inplace_opt);
    }

    /* Batch b1+b2+b3 over 64 channels (15 f64 each) */
    const size_t nch = 64;
    double sh1[9], sh2[25], sh3[49];
    for (size_t i = 0; i < 9; ++i) sh1[i] = next_f64();
    for (size_t i = 0; i < 25; ++i) sh2[i] = next_f64();
    for (size_t i = 0; i < 49; ++i) sh3[i] = next_f64();

    double *orig = (double *)malloc(nch * 15 * sizeof(double));
    double *c_opt = (double *)malloc(nch * 15 * sizeof(double));
    double *c_ref = (double *)malloc(nch * 15 * sizeof(double));
    for (size_t i = 0; i < nch * 15; ++i) orig[i] = next_f64();
    memcpy(c_opt, orig, nch * 15 * sizeof(double));
    memcpy(c_ref, orig, nch * 15 * sizeof(double));

    for (size_t ch = 0; ch < nch; ++ch) {
        size_t o = ch * 15;
        for (size_t r = 0; r < 3; ++r) c_ref[o + r] = ref_dot(orig, o, sh1, r * 3, 3);
        for (size_t r = 0; r < 5; ++r) c_ref[o + 3 + r] = ref_dot(orig, o + 3, sh2, r * 5, 5);
        for (size_t r = 0; r < 7; ++r) c_ref[o + 8 + r] = ref_dot(orig, o + 8, sh3, r * 7, 7);
    }
    supersplat_apply_b123_batch_opt(sh1, 9, sh2, 25, sh3, 49, c_opt, nch * 15, nch);
    for (size_t i = 0; i < nch * 15; ++i) {
        if (f64_bits(c_opt[i]) != f64_bits(c_ref[i])) {
            fprintf(stderr, "MISMATCH batch idx=%zu\n", i);
            return 1;
        }
    }
    free(orig);
    free(c_opt);
    free(c_ref);

    printf("PASS: supersplat Rattle FFI parity (32 trials x bands 1..4 + 64ch batch, 0-ULP)\n");
    return 0;
}
