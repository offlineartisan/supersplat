# Flow Ledger — `playcanvas/supersplat`

## Status Log
- **License & policy check:** Root `LICENSE` is MIT (Copyright 2011-2026 PlayCanvas Ltd.); target files `src/sh-utils.ts` and `src/splat-serialize.ts` carry no override header; no CLA/DCO; `README.md` has "Developing with AI" section linking the guides index (no AI ban).
- **Upstream HEAD:** `ad944eb` (`v3.10.2`, branch `main`).
- **Open overlapping PRs:** None touching `src/sh-utils.ts`.
- **Environment:** AMD Ryzen 9 7900X3D (x86-64 Linux), Node `v26.15.1`, npm `11.21.3`, TypeScript `6.0.3`, Rollup `4.68.8`, Prettier `3.10.1`, ESLint `10.15.0`, Bazel `8.4.2`, `rattle/build/rattle` present, `untificate` present.

## Golden Oracle & Shipped Baseline
- Frozen oracle SHA-256 digests saved in `rattle_opt/harness/golden_oracle.json` (captured from unmodified `ad944eb` across Identity, Rx(+90), Ry(+90), and seeded random rotations; lengths `0, 2, 3, 5, 8, 12, 15, 20, 24`; `Float32Array` in-place/out-of-place, `number[]` out-of-place, and signed-zero / extreme-magnitude edges).
- Upstream baseline tests passed: 64 passed (`npm test`).

## Rattle Proofs (`rattle_opt/`)
- Crates:
  - `//base:supersplat_base` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, `0` axioms, `0` `unsafe`) — sequential `dp_base`, `apply_band_out_base`, `apply_band_inplace_base` over exact left-to-right binary64 `dot_off64` / `sh_row_f64` (Regime B, 0 ULP). Reuses `@rattle_dsp_proofs//dsp_core` (`fir_mac64`, `dot_seq64`, `lane_f64`, `zero64`, `Canon`).
  - `//opt:supersplat_opt` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, `0` axioms, `0` `unsafe`) — unrolled `dot3/5/7/9_seq64_opt`, zero-scratch in-place `apply_sh_b1/b2/b3/b4_inplace_opt`, and `apply_sh_b123_batch_opt`. Reuses `WignerSh` (`wigner_rx90_b1/b2/b3_norm_q`), `DotAlgebra`, and `Canon`.
  - `//:supersplat_bridge` + `//:libsupersplat_rattle.so` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, `0` axioms, `0` `unsafe`).
- `bazel test --jobs=2 --nocache_test_results //base:all //opt:all`:
  - `//base:supersplat_base_test`: PASSED (0.1s)
  - `//opt:supersplat_opt_test`: PASSED (0.0s)
- `bazel build --jobs=2 //:supersplat_bridge //:libsupersplat_rattle.so`: succeeded (1.674s).
- `dup_scan.py --min 2 --extra rattle_opt`: 0 duplicates of `dsp_core`.
- Codegen audit (`objdump -d build/libsupersplat_rattle.so`): `supersplat_apply_b1_inplace_opt` lowers to branchless, bounds-check-free, allocation-free, FMA-free AVX scalar (`vmovsd`, `vmulsd`, `vaddsd`, `ret`), 0 `ud2` traps across all `supersplat_*` symbols.
- Direct C ABI parity harness (`rattle_opt/harness/test_rattle_ffi.c`): `PASS: supersplat Rattle FFI parity (32 trials x bands 1..4 + 64ch batch, 0-ULP)`.

## Planted-Bug Checks
- **Rattle (`opt/src/lib.rt`):** mutated `let a1 = fir_mac64(a0, s1, m1);` to `m0` in `dot3_seq64_opt`. `bazel test //opt:all` FAILED as expected (`dot3_seq64_opt` `returns` goal rejected). Restored clean code; re-passed in 0.217s.
- **Native TS (`src/sh-utils.ts`):** all 5 mutations caught by `npm test`, then restored clean (66 passed):
  - `band1_len_guard` (`len < 3` -> `len < 2`): CAUGHT by frozen oracle test.
  - `band1_coeff_idx` (`m101` -> `m100`): CAUGHT by frozen oracle + L2 norm tests.
  - `band2_flat_idx` (`f2[4]` -> `f2[3]`): CAUGHT by frozen oracle + L2 norm tests.
  - `band3_flat_idx` (`f3[6]` -> `f3[5]`): CAUGHT by L2 norm test.
  - `band4_flat_idx` (`f4[80]` -> `f4[79]`): CAUGHT by frozen oracle + L2 norm tests.

## Native Backport & Benchmarks (`perf/flatten-sh-rotation`, commit `72b5705`)
- Changes: `src/sh-utils.ts` (flattened `band4Matrix` to `Float64Array(81)`, flattened `sh2`/`sh3` to `Float64Array(25)`/`Float64Array(49)`, captured band 1 as scalar locals, removed `dp` helper and module-level `coeffsIn` 24-elem scratch copy, unrolled bands 1–4 with leading `0 +` left-to-right IEEE-754 order), `test/sh-utils.mjs`, `test/queue-ordering.mjs`.
- Verification: `npm test` (66 passed), `npm run fmt` (pass), `npm run lint` (pass), `npm run lint:locales` (8 locales ok), `npm run build` (Rollup release build ok).
- Interleaved pinned CPU-0 benchmark (AMD Ryzen 9 7900X3D, Node `v26.15.1`, TypeScript `6.0.3 --target ES2022 --module ES2022`, `taskset -c 0`, 20 alternating-order rounds after 3 warmup rounds, 4096 rotating `Float32Array` channel templates, includes caller copy loop into `tmpSH`):

| Workload | Calls (R/G/B) | Upstream (ms) | Patched (ms) | Speedup |
|---|---:|---:|---:|---:|
| band1_100k | 300,000 | 27.62 | 20.59 | 1.34x |
| band1_500k | 1,500,000 | 137.71 | 90.62 | 1.52x |
| band2_100k | 300,000 | 43.02 | 25.02 | 1.72x |
| band2_500k | 1,500,000 | 270.14 | 165.00 | 1.64x |
| band3_100k | 300,000 | 71.66 | 42.59 | 1.68x |
| band3_500k | 1,500,000 | 460.36 | 266.61 | 1.73x |
| band4_100k | 300,000 | 144.92 | 66.69 | 2.17x |
| band4_500k | 1,500,000 | 802.03 | 428.13 | 1.87x |

## Cleanroom `dsp_core` Candidates
- Offset-parameterized binary64 sequential dot product (`dot_off64`) with congruence (`dot_off64_congr`) and `lane_f64` read/write helpers (`lane_from_some`, `lane_set_same`, `lane_set_other`) — general, MIT-clean, reusable for any non-FMA block-matrix / SH rotation kernel.
