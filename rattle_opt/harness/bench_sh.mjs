// Oracle & pinned CPU-0 benchmark harness for SHRotation.apply
// Runs unmodified upstream or modified build via --module <path>
import { createHash } from 'node:crypto';
import { performance } from 'node:perf_hooks';

const args = process.argv.slice(2);
const mode = args.includes('--oracle') ? 'oracle' : 'bench';
const modPath = args[args.indexOf('--module') + 1] ?? '../../test/.build/src/sh-utils.js';
const rounds = Number(args[args.indexOf('--rounds') + 1] ?? 25);
const warmup = Number(args[args.indexOf('--warmup') + 1] ?? 5);

const { SHRotation } = await import(modPath);

// Deterministic mulberry32 PRNG
function makeRng(seed) {
    let a = seed >>> 0;
    return () => {
        a |= 0;
        a = (a + 0x6d2b79f5) | 0;
        let t = Math.imul(a ^ (a >>> 15), 1 | a);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
}

function randomRotMat3(rng) {
    // Random unit quaternion -> column-major 3x3 rotation matrix
    const u1 = rng(), u2 = rng(), u3 = rng();
    const s1 = Math.sqrt(1 - u1), s2 = Math.sqrt(u1);
    const t1 = 2 * Math.PI * u2, t2 = 2 * Math.PI * u3;
    const x = s1 * Math.sin(t1), y = s1 * Math.cos(t1), z = s2 * Math.sin(t2), w = s2 * Math.cos(t2);
    const xx = x * x, yy = y * y, zz = z * z;
    const xy = x * y, xz = x * z, yz = y * z;
    const wx = w * x, wy = w * y, wz = w * z;
    return {
        data: new Float32Array([
            1 - 2 * (yy + zz), 2 * (xy + wz),     2 * (xz - wy),
            2 * (xy - wz),     1 - 2 * (xx + zz), 2 * (yz + wx),
            2 * (xz + wy),     2 * (yz - wx),     1 - 2 * (xx + yy)
        ])
    };
}

function hashFloat32(arr) {
    const h = createHash('sha256');
    h.update(Buffer.from(arr.buffer, arr.byteOffset, arr.byteLength));
    return h.digest('hex');
}

function hashFloat64(arr) {
    const f64 = Float64Array.from(arr);
    const h = createHash('sha256');
    h.update(Buffer.from(f64.buffer, f64.byteOffset, f64.byteLength));
    return h.digest('hex');
}

function runOracle() {
    const rng = makeRng(0x51e7a1);
    const mats = [
        { data: new Float32Array([1, 0, 0, 0, 1, 0, 0, 0, 1]) }, // identity
        { data: new Float32Array([1, 0, 0, 0, 0, 1, 0, -1, 0]) }, // Rx(+90)
        { data: new Float32Array([0, 0, -1, 0, 1, 0, 1, 0, 0]) }, // Ry(+90)
        randomRotMat3(rng),
        randomRotMat3(rng)
    ];

    const report = { cases: {} };
    for (const [mi, mat] of mats.entries()) {
        const shRot = new SHRotation(mat);
        for (const len of [0, 2, 3, 5, 8, 12, 15, 20, 24]) {
            // Float32Array in-place
            const bufIn = new Float32Array(len);
            for (let i = 0; i < len; i++) bufIn[i] = (rng() - 0.5) * 4.0;
            const bufSrc = Float32Array.from(bufIn);
            const bufOut = Float32Array.from(bufIn);
            shRot.apply(bufIn);
            shRot.apply(bufOut, bufSrc);
            // Check in-place == out-of-place
            for (let i = 0; i < len; i++) {
                if (!Object.is(bufIn[i], bufOut[i])) {
                    throw new Error(`mat=${mi} len=${len} idx=${i} inplace=${bufIn[i]} out=${bufOut[i]}`);
                }
            }
            report.cases[`f32_m${mi}_n${len}`] = hashFloat32(bufIn);

            // number[] out-of-place
            const numSrc = Array.from({ length: len }, () => (rng() - 0.5) * 4.0);
            const numOut = new Array(len).fill(0);
            shRot.apply(numOut, numSrc);
            report.cases[`num_oop_m${mi}_n${len}`] = hashFloat64(numOut);
        }
        // Signed-zero / NaN / Inf edge cases on Float32Array(24)
        const edge = new Float32Array(24);
        edge[0] = -0.0; edge[1] = 0.0; edge[2] = -0.0;
        edge[3] = 1e-20; edge[4] = -1e-20; edge[5] = 1e20; edge[6] = -1e20; edge[7] = 1e-38;
        edge[8] = 1.0; edge[9] = -1.0; edge[10] = 0.5; edge[11] = -0.5;
        shRot.apply(edge);
        report.cases[`edge_m${mi}`] = hashFloat32(edge);
    }
    console.log(JSON.stringify(report, null, 2));
}

function median(xs) {
    const s = [...xs].sort((a, b) => a - b);
    const m = s.length >> 1;
    return s.length % 2 ? s[m] : 0.5 * (s[m - 1] + s[m]);
}

function runBench() {
    const rng = makeRng(0xbeef1234);
    const shRot = new SHRotation(randomRotMat3(rng));
    const workloads = [
        { band: 1, coeffs: 3, splats: 100_000 },
        { band: 1, coeffs: 3, splats: 500_000 },
        { band: 2, coeffs: 8, splats: 100_000 },
        { band: 2, coeffs: 8, splats: 500_000 },
        { band: 3, coeffs: 15, splats: 100_000 },
        { band: 3, coeffs: 15, splats: 500_000 },
        { band: 3, coeffs: 15, splats: 1_000_000 },
        { band: 4, coeffs: 24, splats: 100_000 },
        { band: 4, coeffs: 24, splats: 500_000 },
    ];

    // Pre-generate deterministic input templates (4096 distinct channels to avoid constant folding while staying L2-hot like real export chunks)
    const numTemplates = 4096;
    const results = [];
    for (const w of workloads) {
        const templates = new Float32Array(numTemplates * w.coeffs);
        for (let i = 0; i < templates.length; i++) templates[i] = (rng() - 0.5) * 2.0;
        const tmpSH = new Float32Array(w.coeffs);
        const totalCalls = w.splats * 3; // R, G, B channels per splat

        const runOnce = () => {
            let sink = 0;
            const c = w.coeffs;
            for (let i = 0; i < totalCalls; i++) {
                const off = (i & (numTemplates - 1)) * c;
                for (let k = 0; k < c; k++) tmpSH[k] = templates[off + k];
                shRot.apply(tmpSH);
                sink += tmpSH[0];
            }
            return sink;
        };

        for (let i = 0; i < warmup; i++) runOnce();
        const times = [];
        let sink = 0;
        for (let i = 0; i < rounds; i++) {
            const t0 = performance.now();
            sink += runOnce();
            times.push(performance.now() - t0);
        }
        results.push({
            label: `band${w.band}_${w.splats / 1000}k`,
            band: w.band,
            coeffs: w.coeffs,
            splats: w.splats,
            calls: totalCalls,
            median_ms: Number(median(times).toFixed(3)),
            min_ms: Number(Math.min(...times).toFixed(3)),
            max_ms: Number(Math.max(...times).toFixed(3)),
            sink: Number(sink.toFixed(4)),
        });
    }
    console.log(JSON.stringify({ module: modPath, rounds, warmup, results }, null, 2));
}

if (mode === 'oracle') runOracle();
else runBench();
