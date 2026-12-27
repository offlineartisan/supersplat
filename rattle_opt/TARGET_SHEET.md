# Target Sheet — `playcanvas/supersplat`

## 1. Integration & Policy Rules
- **Upstream repository:** `https://github.com/playcanvas/supersplat`
- **Default / PR base branch:** `main` (HEAD at `ad944eb`, tag `v3.10.2`)
- **Root license:** `MIT` ([`LICENSE`](../LICENSE), Copyright (c) 2011-2026 PlayCanvas Ltd.)
- **Target file license:** `MIT` (no override header in `src/sh-utils.ts` or `src/splat-serialize.ts`)
- **CLA / DCO:** None found.
- **AI policy:** `README.md` includes a `"Developing with AI"` section linking the SuperSplat guides index; no AI ban found.
- **Formatter / linter / test gates (from `package.json` & `.github/workflows/ci.yml`):**
  - Build: `npm run build` (Rollup)
  - Format: `npm run fmt` (Prettier)
  - Lint: `npm run lint` (ESLint)
  - Locales: `npm run lint:locales`
  - Typecheck + tests: `npm test` (`tsc -p test/tsconfig.json && node --import ./test/register.mjs test/queue-ordering.mjs`)
- **Open overlapping PRs (checked via `gh pr list`):** None touching `src/sh-utils.ts`. (PR #1139 touches `src/iframe-api.ts`; #1138 `src/shortcuts.ts`; #1137 timeline; #1136 render backdrop; #1120/#1119 free camera / recorder.)

## 2. Target Kernel & Shipped Impact Map
- **Primary target:** `src/sh-utils.ts:362-405` (`SHRotation.apply`, plus matrix construction at lines 159-360)
- **Shipped caller:** `src/splat-serialize.ts:533` (`transform.getSHRot(instance).apply(tmpSH)`) — invoked 3 times per exported splat (R, G, B channels) inside `readGroup()` during splat export/save.
- **Secondary observation:** `src/sh-utils.ts:121-149` (`band4Matrix`) returns `number[][]`; flattening `sh1..sh4` in constructor benefits every subsequent `apply()` call.

## 3. Execution Targets & Numerical Contract
- **Runtime:** Node.js `>=20.19.0` (host `v26.15.1`), browsers via Rollup bundle (`ES2022`).
- **Hardware (host):** AMD Ryzen 9 7900X3D 12-Core Processor (x86-64 Linux, AVX2/AVX-512/FMA).
- **Numerical contract:** **Regime B** — exact IEEE-754 binary64 arithmetic (`0 ULP` on `Float32Array` inputs/outputs, matching left-to-right `((0 + a[0]*b[0]) + a[1]*b[1]) + ...` summation order with no FMA contraction).
  - Subtlety audited: original `SHRotation.apply` copies `result` into module-level `coeffsIn = new Float32Array(24)` when `!src || src === result`.
    - For `Float32Array` (the shipped caller in `splat-serialize.ts:474`), reading active scalars `s0..sN` directly produces the **exact same IEEE-754 bits** (zero rounding difference, including signed zero via leading `0 + ...`), while removing the full 24-element copy and module-level mutable scratch buffer.
    - For `number[]` with `!src || src === result`, original code silently quantized inputs to `f32` via `Float32Array` and threw `RangeError` if `length > 24`. We will preserve exact `Float32Array` parity and test `number[]` out-of-place and in-place explicitly.

## 4. Rattle Proof Scope
- `rattle_opt/base` (`supersplat_base`) and `rattle_opt/opt` (`supersplat_opt`):
  - `#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, `0` axioms, `0` `unsafe`.
  - Reuses `@rattle_dsp_proofs//dsp_core` (`fir_mac64`, `dot_seq64`, `f32_to_f64`, `Canon`, `DotAlgebra`, `WignerSh`).
  - Proves exact binary64 (`0 ULP`, Regime B) equivalence between the sequential `dp` loop kernel (`base`) and the flat-matrix, unrolled, in-place active-band-scalar SH rotation kernels (`opt`) for bands 1 (3x3), 2 (5x5), 3 (7x7), and 4 (9x9), plus batch channel rotation over `f32` slices.
  - Scope note: Rattle proofs cover the x86-64 Linux Rattle kernels in `rattle_opt/`, NOT the TypeScript backport.

## 5. Verification Coverage
- **Native host (x86-64 Linux):** `npm ci`, `npm test`, `npm run fmt`, `npm run lint`, `npm run lint:locales`, `npm run build`, pinned CPU-0 (`taskset -c 0`) Node benchmarks across 100k, 500k, and 1M splats for bands 1, 2, 3, and 4 (both `Float32Array` in-place and out-of-place).
- **Rattle host (x86-64 Linux):** `bazel test` on `@rattle_dsp_proofs//dsp_core:dsp_core_test //base:... //opt:...`, `bazel build //:supersplat_bridge //:libsupersplat_rattle.so`, `dup_scan.py --min 2`, Rattle planted-bug check, `objdump -d` check, and C FFI parity harness calling `libsupersplat_rattle.so`.
- **Other architectures / browsers:** Not tested natively.
