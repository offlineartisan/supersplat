/* SPDX-License-Identifier: MIT */
#ifndef SUPERSPLAT_RATTLE_H
#define SUPERSPLAT_RATTLE_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Baseline sequential dot-product band rotation (out-of-place).
 * Preconditions:
 *   - src_ptr, mat_ptr, dst_ptr non-NULL and non-aliasing.
 *   - s_off + n <= src_len
 *   - s_off + n <= dst_len
 *   - n * n <= mat_len
 */
void supersplat_apply_band_out_base(
    const double *src_ptr, size_t src_len,
    const double *mat_ptr, size_t mat_len,
    double *dst_ptr, size_t dst_len,
    size_t s_off, size_t n);

/*
 * Baseline sequential dot-product band rotation (in-place via scratch copy).
 * Preconditions:
 *   - mat_ptr, dst_ptr, scratch_ptr non-NULL and non-aliasing.
 *   - s_off + n <= dst_len
 *   - n <= scratch_len
 *   - n * n <= mat_len
 */
void supersplat_apply_band_inplace_base(
    const double *mat_ptr, size_t mat_len,
    double *dst_ptr, size_t dst_len,
    double *scratch_ptr, size_t scratch_len,
    size_t s_off, size_t n);

/*
 * Optimized flat-matrix unrolled zero-scratch in-place band 1 (3x3).
 * Preconditions: sh1_len >= 9, off + 3 <= coeffs_len, non-NULL, non-aliasing.
 */
void supersplat_apply_b1_inplace_opt(
    const double *sh1_ptr, size_t sh1_len,
    double *coeffs_ptr, size_t coeffs_len,
    size_t off);

/*
 * Optimized flat-matrix unrolled zero-scratch in-place band 2 (5x5).
 * Preconditions: sh2_len >= 25, off + 5 <= coeffs_len, non-NULL, non-aliasing.
 */
void supersplat_apply_b2_inplace_opt(
    const double *sh2_ptr, size_t sh2_len,
    double *coeffs_ptr, size_t coeffs_len,
    size_t off);

/*
 * Optimized flat-matrix unrolled zero-scratch in-place band 3 (7x7).
 * Preconditions: sh3_len >= 49, off + 7 <= coeffs_len, non-NULL, non-aliasing.
 */
void supersplat_apply_b3_inplace_opt(
    const double *sh3_ptr, size_t sh3_len,
    double *coeffs_ptr, size_t coeffs_len,
    size_t off);

/*
 * Optimized flat-matrix unrolled zero-scratch in-place band 4 (9x9).
 * Preconditions: sh4_len >= 81, off + 9 <= coeffs_len, non-NULL, non-aliasing.
 */
void supersplat_apply_b4_inplace_opt(
    const double *sh4_ptr, size_t sh4_len,
    double *coeffs_ptr, size_t coeffs_len,
    size_t off);

/*
 * Optimized batch band 1+2+3 (15 coefficients per channel) in-place rotation.
 * Preconditions:
 *   - sh1_len >= 9, sh2_len >= 25, sh3_len >= 49
 *   - coeffs_len == num_channels * 15
 *   - non-NULL, non-aliasing.
 */
void supersplat_apply_b123_batch_opt(
    const double *sh1_ptr, size_t sh1_len,
    const double *sh2_ptr, size_t sh2_len,
    const double *sh3_ptr, size_t sh3_len,
    double *coeffs_ptr, size_t coeffs_len,
    size_t num_channels);

#ifdef __cplusplus
}
#endif

#endif /* SUPERSPLAT_RATTLE_H */
