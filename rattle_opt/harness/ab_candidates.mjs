// Compare upstream SHRotation vs Candidate A (flat Float64Array) vs Candidate B (closure scalar locals)
// Wait: imports unmodified upstream from ../../test/.build/src/sh-utils.js
import { performance } from 'node:perf_hooks';

const { SHRotation: UpstreamSHRotation } = await import('../../test/.build/src/sh-utils.js');

const kSqrt03_02 = Math.sqrt(3.0 / 2.0);
const kSqrt01_03 = Math.sqrt(1.0 / 3.0);
const kSqrt02_03 = Math.sqrt(2.0 / 3.0);
const kSqrt04_03 = Math.sqrt(4.0 / 3.0);
const kSqrt01_04 = Math.sqrt(1.0 / 4.0);
const kSqrt03_04 = Math.sqrt(3.0 / 4.0);
const kSqrt01_05 = Math.sqrt(1.0 / 5.0);
const kSqrt03_05 = Math.sqrt(3.0 / 5.0);
const kSqrt06_05 = Math.sqrt(6.0 / 5.0);
const kSqrt08_05 = Math.sqrt(8.0 / 5.0);
const kSqrt09_05 = Math.sqrt(9.0 / 5.0);
const kSqrt01_06 = Math.sqrt(1.0 / 6.0);
const kSqrt05_06 = Math.sqrt(5.0 / 6.0);
const kSqrt03_08 = Math.sqrt(3.0 / 8.0);
const kSqrt05_08 = Math.sqrt(5.0 / 8.0);
const kSqrt09_08 = Math.sqrt(9.0 / 8.0);
const kSqrt05_09 = Math.sqrt(5.0 / 9.0);
const kSqrt08_09 = Math.sqrt(8.0 / 9.0);
const kSqrt01_10 = Math.sqrt(1.0 / 10.0);
const kSqrt03_10 = Math.sqrt(3.0 / 10.0);
const kSqrt01_12 = Math.sqrt(1.0 / 12.0);
const kSqrt04_15 = Math.sqrt(4.0 / 15.0);
const kSqrt01_16 = Math.sqrt(1.0 / 16.0);
const kSqrt15_16 = Math.sqrt(15.0 / 16.0);
const kSqrt01_18 = Math.sqrt(1.0 / 18.0);
const kSqrt01_60 = Math.sqrt(1.0 / 60.0);

const BAND4_DIRS = 64;
const band4Basis = (x, y, z, out, o) => {
    const xx = x * x, yy = y * y, zz = z * z;
    out[o] = 2.5033429417967046 * x * y * (xx - yy);
    out[o + 1] = -1.7701307697799304 * y * z * (3 * xx - yy);
    out[o + 2] = 0.9461746957575601 * x * y * (7 * zz - 1);
    out[o + 3] = -0.6690465435572892 * y * z * (7 * zz - 3);
    out[o + 4] = 0.10578554691520431 * (zz * (35 * zz - 30) + 3);
    out[o + 5] = -0.6690465435572892 * x * z * (7 * zz - 3);
    out[o + 6] = 0.47308734787878004 * (xx - yy) * (7 * zz - 1);
    out[o + 7] = -1.7701307697799304 * x * z * (xx - 3 * yy);
    out[o + 8] = 0.6258357354491761 * (xx * (xx - 3 * yy) - yy * (3 * xx - yy));
};
let band4 = null;
const getBand4 = () => {
    if (band4) return band4;
    const n = BAND4_DIRS;
    const dirs = new Float64Array(n * 3);
    const A = new Float64Array(n * 9);
    const golden = Math.PI * (3 - Math.sqrt(5));
    for (let k = 0; k < n; k++) {
        const z = 1 - (2 * (k + 0.5)) / n;
        const r = Math.sqrt(1 - z * z);
        const x = r * Math.cos(golden * k);
        const y = r * Math.sin(golden * k);
        dirs.set([x, y, z], k * 3);
        band4Basis(x, y, z, A, k * 9);
    }
    const M = new Float64Array(9 * 18);
    for (let i = 0; i < 9; i++) {
        for (let j = 0; j < 9; j++) {
            let sum = 0;
            for (let k = 0; k < n; k++) sum += A[k * 9 + i] * A[k * 9 + j];
            M[i * 18 + j] = sum;
        }
        M[i * 18 + 9 + i] = 1;
    }
    for (let c = 0; c < 9; c++) {
        let piv = c;
        for (let r = c + 1; r < 9; r++) if (Math.abs(M[r * 18 + c]) > Math.abs(M[piv * 18 + c])) piv = r;
        for (let j = 0; j < 18; j++) {
            const t = M[c * 18 + j]; M[c * 18 + j] = M[piv * 18 + j]; M[piv * 18 + j] = t;
        }
        const inv = 1 / M[c * 18 + c];
        for (let j = 0; j < 18; j++) M[c * 18 + j] *= inv;
        for (let r = 0; r < 9; r++) {
            if (r === c) continue;
            const f = M[r * 18 + c];
            if (f !== 0) for (let j = 0; j < 18; j++) M[r * 18 + j] -= f * M[c * 18 + j];
        }
    }
    const pinv = new Float64Array(9 * n);
    for (let i = 0; i < 9; i++) {
        for (let k = 0; k < n; k++) {
            let sum = 0;
            for (let j = 0; j < 9; j++) sum += M[i * 18 + 9 + j] * A[k * 9 + j];
            pinv[i * n + k] = sum;
        }
    }
    band4 = { dirs, pinv };
    return band4;
};

const band4MatrixFlat = (rot) => {
    const { dirs, pinv } = getBand4();
    const n = BAND4_DIRS;
    const B = new Float64Array(n * 9);
    for (let k = 0; k < n; k++) {
        const x = dirs[k * 3], y = dirs[k * 3 + 1], z = dirs[k * 3 + 2];
        band4Basis(
            rot[0] * x + rot[1] * y + rot[2] * z,
            rot[3] * x + rot[4] * y + rot[5] * z,
            rot[6] * x + rot[7] * y + rot[8] * z,
            B, k * 9
        );
    }
    const flat = new Float64Array(81);
    for (let i = 0; i < 9; i++) {
        for (let j = 0; j < 9; j++) {
            let sum = 0;
            for (let k = 0; k < n; k++) sum += pinv[i * n + k] * B[k * 9 + j];
            flat[i * 9 + j] = sum;
        }
    }
    return flat;
};

function buildMats(rot) {
    const sh1 = [
        [rot[4], -rot[7], rot[1]],
        [-rot[5], rot[8], -rot[2]],
        [rot[3], -rot[6], rot[0]]
    ];
    const sh2 = [
        [kSqrt01_04 * (sh1[2][2] * sh1[0][0] + sh1[2][0] * sh1[0][2] + (sh1[0][2] * sh1[2][0] + sh1[0][0] * sh1[2][2])),
            sh1[2][1] * sh1[0][0] + sh1[0][1] * sh1[2][0],
            kSqrt03_04 * (sh1[2][1] * sh1[0][1] + sh1[0][1] * sh1[2][1]),
            sh1[2][1] * sh1[0][2] + sh1[0][1] * sh1[2][2],
            kSqrt01_04 * (sh1[2][2] * sh1[0][2] - sh1[2][0] * sh1[0][0] + (sh1[0][2] * sh1[2][2] - sh1[0][0] * sh1[2][0]))],
        [kSqrt01_04 * (sh1[1][2] * sh1[0][0] + sh1[1][0] * sh1[0][2] + (sh1[0][2] * sh1[1][0] + sh1[0][0] * sh1[1][2])),
            sh1[1][1] * sh1[0][0] + sh1[0][1] * sh1[1][0],
            kSqrt03_04 * (sh1[1][1] * sh1[0][1] + sh1[0][1] * sh1[1][1]),
            sh1[1][1] * sh1[0][2] + sh1[0][1] * sh1[1][2],
            kSqrt01_04 * (sh1[1][2] * sh1[0][2] - sh1[1][0] * sh1[0][0] + (sh1[0][2] * sh1[1][2] - sh1[0][0] * sh1[1][0]))],
        [kSqrt01_03 * (sh1[1][2] * sh1[1][0] + sh1[1][0] * sh1[1][2]) - kSqrt01_12 * (sh1[2][2] * sh1[2][0] + sh1[2][0] * sh1[2][2] + (sh1[0][2] * sh1[0][0] + sh1[0][0] * sh1[0][2])),
            kSqrt04_03 * sh1[1][1] * sh1[1][0] - kSqrt01_03 * (sh1[2][1] * sh1[2][0] + sh1[0][1] * sh1[0][0]),
            sh1[1][1] * sh1[1][1] - kSqrt01_04 * (sh1[2][1] * sh1[2][1] + sh1[0][1] * sh1[0][1]),
            kSqrt04_03 * sh1[1][1] * sh1[1][2] - kSqrt01_03 * (sh1[2][1] * sh1[2][2] + sh1[0][1] * sh1[0][2]),
            kSqrt01_03 * (sh1[1][2] * sh1[1][2] - sh1[1][0] * sh1[1][0]) - kSqrt01_12 * (sh1[2][2] * sh1[2][2] - sh1[2][0] * sh1[2][0] + (sh1[0][2] * sh1[0][2] - sh1[0][0] * sh1[0][0]))],
        [kSqrt01_04 * (sh1[1][2] * sh1[2][0] + sh1[1][0] * sh1[2][2] + (sh1[2][2] * sh1[1][0] + sh1[2][0] * sh1[1][2])),
            sh1[1][1] * sh1[2][0] + sh1[2][1] * sh1[1][0],
            kSqrt03_04 * (sh1[1][1] * sh1[2][1] + sh1[2][1] * sh1[1][1]),
            sh1[1][1] * sh1[2][2] + sh1[2][1] * sh1[1][2],
            kSqrt01_04 * (sh1[1][2] * sh1[2][2] - sh1[1][0] * sh1[2][0] + (sh1[2][2] * sh1[1][2] - sh1[2][0] * sh1[1][0]))],
        [kSqrt01_04 * (sh1[2][2] * sh1[2][0] + sh1[2][0] * sh1[2][2] - (sh1[0][2] * sh1[0][0] + sh1[0][0] * sh1[0][2])),
            sh1[2][1] * sh1[2][0] - sh1[0][1] * sh1[0][0],
            kSqrt03_04 * (sh1[2][1] * sh1[2][1] - sh1[0][1] * sh1[0][1]),
            sh1[2][1] * sh1[2][2] - sh1[0][1] * sh1[0][2],
            kSqrt01_04 * (sh1[2][2] * sh1[2][2] - sh1[2][0] * sh1[2][0] - (sh1[0][2] * sh1[0][2] - sh1[0][0] * sh1[0][0]))]
    ];
    const sh3 = [
        [kSqrt01_04 * (sh1[2][2] * sh2[0][0] + sh1[2][0] * sh2[0][4] + (sh1[0][2] * sh2[4][0] + sh1[0][0] * sh2[4][4])),
            kSqrt03_02 * (sh1[2][1] * sh2[0][0] + sh1[0][1] * sh2[4][0]),
            kSqrt15_16 * (sh1[2][1] * sh2[0][1] + sh1[0][1] * sh2[4][1]),
            kSqrt05_06 * (sh1[2][1] * sh2[0][2] + sh1[0][1] * sh2[4][2]),
            kSqrt15_16 * (sh1[2][1] * sh2[0][3] + sh1[0][1] * sh2[4][3]),
            kSqrt03_02 * (sh1[2][1] * sh2[0][4] + sh1[0][1] * sh2[4][4]),
            kSqrt01_04 * (sh1[2][2] * sh2[0][4] - sh1[2][0] * sh2[0][0] + (sh1[0][2] * sh2[4][4] - sh1[0][0] * sh2[4][0]))],
        [kSqrt01_06 * (sh1[1][2] * sh2[0][0] + sh1[1][0] * sh2[0][4]) + kSqrt01_06 * (sh1[2][2] * sh2[1][0] + sh1[2][0] * sh2[1][4] + (sh1[0][2] * sh2[3][0] + sh1[0][0] * sh2[3][4])),
            sh1[1][1] * sh2[0][0] + (sh1[2][1] * sh2[1][0] + sh1[0][1] * sh2[3][0]),
            kSqrt05_08 * sh1[1][1] * sh2[0][1] + kSqrt05_08 * (sh1[2][1] * sh2[1][1] + sh1[0][1] * sh2[3][1]),
            kSqrt05_09 * sh1[1][1] * sh2[0][2] + kSqrt05_09 * (sh1[2][1] * sh2[1][2] + sh1[0][1] * sh2[3][2]),
            kSqrt05_08 * sh1[1][1] * sh2[0][3] + kSqrt05_08 * (sh1[2][1] * sh2[1][3] + sh1[0][1] * sh2[3][3]),
            sh1[1][1] * sh2[0][4] + (sh1[2][1] * sh2[1][4] + sh1[0][1] * sh2[3][4]),
            kSqrt01_06 * (sh1[1][2] * sh2[0][4] - sh1[1][0] * sh2[0][0]) + kSqrt01_06 * (sh1[2][2] * sh2[1][4] - sh1[2][0] * sh2[1][0] + (sh1[0][2] * sh2[3][4] - sh1[0][0] * sh2[3][0]))],
        [kSqrt04_15 * (sh1[1][2] * sh2[1][0] + sh1[1][0] * sh2[1][4]) + kSqrt01_05 * (sh1[0][2] * sh2[2][0] + sh1[0][0] * sh2[2][4]) - kSqrt01_60 * (sh1[2][2] * sh2[0][0] + sh1[2][0] * sh2[0][4] - (sh1[0][2] * sh2[4][0] + sh1[0][0] * sh2[4][4])),
            kSqrt08_05 * sh1[1][1] * sh2[1][0] + kSqrt06_05 * sh1[0][1] * sh2[2][0] - kSqrt01_10 * (sh1[2][1] * sh2[0][0] - sh1[0][1] * sh2[4][0]),
            sh1[1][1] * sh2[1][1] + kSqrt03_04 * sh1[0][1] * sh2[2][1] - kSqrt01_16 * (sh1[2][1] * sh2[0][1] - sh1[0][1] * sh2[4][1]),
            kSqrt08_09 * sh1[1][1] * sh2[1][2] + kSqrt02_03 * sh1[0][1] * sh2[2][2] - kSqrt01_18 * (sh1[2][1] * sh2[0][2] - sh1[0][1] * sh2[4][2]),
            sh1[1][1] * sh2[1][3] + kSqrt03_04 * sh1[0][1] * sh2[2][3] - kSqrt01_16 * (sh1[2][1] * sh2[0][3] - sh1[0][1] * sh2[4][3]),
            kSqrt08_05 * sh1[1][1] * sh2[1][4] + kSqrt06_05 * sh1[0][1] * sh2[2][4] - kSqrt01_10 * (sh1[2][1] * sh2[0][4] - sh1[0][1] * sh2[4][4]),
            kSqrt04_15 * (sh1[1][2] * sh2[1][4] - sh1[1][0] * sh2[1][0]) + kSqrt01_05 * (sh1[0][2] * sh2[2][4] - sh1[0][0] * sh2[2][0]) - kSqrt01_60 * (sh1[2][2] * sh2[0][4] - sh1[2][0] * sh2[0][0] - (sh1[0][2] * sh2[4][4] - sh1[0][0] * sh2[4][0]))],
        [kSqrt03_10 * (sh1[1][2] * sh2[2][0] + sh1[1][0] * sh2[2][4]) - kSqrt01_10 * (sh1[2][2] * sh2[3][0] + sh1[2][0] * sh2[3][4] + (sh1[0][2] * sh2[1][0] + sh1[0][0] * sh2[1][4])),
            kSqrt09_05 * sh1[1][1] * sh2[2][0] - kSqrt03_05 * (sh1[2][1] * sh2[3][0] + sh1[0][1] * sh2[1][0]),
            kSqrt09_08 * sh1[1][1] * sh2[2][1] - kSqrt03_08 * (sh1[2][1] * sh2[3][1] + sh1[0][1] * sh2[1][1]),
            sh1[1][1] * sh2[2][2] - kSqrt01_03 * (sh1[2][1] * sh2[3][2] + sh1[0][1] * sh2[1][2]),
            kSqrt09_08 * sh1[1][1] * sh2[2][3] - kSqrt03_08 * (sh1[2][1] * sh2[3][3] + sh1[0][1] * sh2[1][3]),
            kSqrt09_05 * sh1[1][1] * sh2[2][4] - kSqrt03_05 * (sh1[2][1] * sh2[3][4] + sh1[0][1] * sh2[1][4]),
            kSqrt03_10 * (sh1[1][2] * sh2[2][4] - sh1[1][0] * sh2[2][0]) - kSqrt01_10 * (sh1[2][2] * sh2[3][4] - sh1[2][0] * sh2[3][0] + (sh1[0][2] * sh2[1][4] - sh1[0][0] * sh2[1][0]))],
        [kSqrt04_15 * (sh1[1][2] * sh2[3][0] + sh1[1][0] * sh2[3][4]) + kSqrt01_05 * (sh1[2][2] * sh2[2][0] + sh1[2][0] * sh2[2][4]) - kSqrt01_60 * (sh1[2][2] * sh2[4][0] + sh1[2][0] * sh2[4][4] + (sh1[0][2] * sh2[0][0] + sh1[0][0] * sh2[0][4])),
            kSqrt08_05 * sh1[1][1] * sh2[3][0] + kSqrt06_05 * sh1[2][1] * sh2[2][0] - kSqrt01_10 * (sh1[2][1] * sh2[4][0] + sh1[0][1] * sh2[0][0]),
            sh1[1][1] * sh2[3][1] + kSqrt03_04 * sh1[2][1] * sh2[2][1] - kSqrt01_16 * (sh1[2][1] * sh2[4][1] + sh1[0][1] * sh2[0][1]),
            kSqrt08_09 * sh1[1][1] * sh2[3][2] + kSqrt02_03 * sh1[2][1] * sh2[2][2] - kSqrt01_18 * (sh1[2][1] * sh2[4][2] + sh1[0][1] * sh2[0][2]),
            sh1[1][1] * sh2[3][3] + kSqrt03_04 * sh1[2][1] * sh2[2][3] - kSqrt01_16 * (sh1[2][1] * sh2[4][3] + sh1[0][1] * sh2[0][3]),
            kSqrt08_05 * sh1[1][1] * sh2[3][4] + kSqrt06_05 * sh1[2][1] * sh2[2][4] - kSqrt01_10 * (sh1[2][1] * sh2[4][4] + sh1[0][1] * sh2[0][4]),
            kSqrt04_15 * (sh1[1][2] * sh2[3][4] - sh1[1][0] * sh2[3][0]) + kSqrt01_05 * (sh1[2][2] * sh2[2][4] - sh1[2][0] * sh2[2][0]) - kSqrt01_60 * (sh1[2][2] * sh2[4][4] - sh1[2][0] * sh2[4][0] + (sh1[0][2] * sh2[0][4] - sh1[0][0] * sh2[0][0]))],
        [kSqrt01_06 * (sh1[1][2] * sh2[4][0] + sh1[1][0] * sh2[4][4]) + kSqrt01_06 * (sh1[2][2] * sh2[3][0] + sh1[2][0] * sh2[3][4] - (sh1[0][2] * sh2[1][0] + sh1[0][0] * sh2[1][4])),
            sh1[1][1] * sh2[4][0] + (sh1[2][1] * sh2[3][0] - sh1[0][1] * sh2[1][0]),
            kSqrt05_08 * sh1[1][1] * sh2[4][1] + kSqrt05_08 * (sh1[2][1] * sh2[3][1] - sh1[0][1] * sh2[1][1]),
            kSqrt05_09 * sh1[1][1] * sh2[4][2] + kSqrt05_09 * (sh1[2][1] * sh2[3][2] - sh1[0][1] * sh2[1][2]),
            kSqrt05_08 * sh1[1][1] * sh2[4][3] + kSqrt05_08 * (sh1[2][1] * sh2[3][3] - sh1[0][1] * sh2[1][3]),
            sh1[1][1] * sh2[4][4] + (sh1[2][1] * sh2[3][4] - sh1[0][1] * sh2[1][4]),
            kSqrt01_06 * (sh1[1][2] * sh2[4][4] - sh1[1][0] * sh2[4][0]) + kSqrt01_06 * (sh1[2][2] * sh2[3][4] - sh1[2][0] * sh2[3][0] - (sh1[0][2] * sh2[1][4] - sh1[0][0] * sh2[1][0]))],
        [kSqrt01_04 * (sh1[2][2] * sh2[4][0] + sh1[2][0] * sh2[4][4] - (sh1[0][2] * sh2[0][0] + sh1[0][0] * sh2[0][4])),
            kSqrt03_02 * (sh1[2][1] * sh2[4][0] - sh1[0][1] * sh2[0][0]),
            kSqrt15_16 * (sh1[2][1] * sh2[4][1] - sh1[0][1] * sh2[0][1]),
            kSqrt05_06 * (sh1[2][1] * sh2[4][2] - sh1[0][1] * sh2[0][2]),
            kSqrt15_16 * (sh1[2][1] * sh2[4][3] - sh1[0][1] * sh2[0][3]),
            kSqrt03_02 * (sh1[2][1] * sh2[4][4] - sh1[0][1] * sh2[0][4]),
            kSqrt01_04 * (sh1[2][2] * sh2[4][4] - sh1[2][0] * sh2[4][0] - (sh1[0][2] * sh2[0][4] - sh1[0][0] * sh2[0][0]))]
    ];
    return {
        f1: new Float64Array(sh1.flat()),
        f2: new Float64Array(sh2.flat()),
        f3: new Float64Array(sh3.flat()),
        f4: band4MatrixFlat(rot),
    };
}

class FlatSHRotation {
    constructor(mat) {
        const { f1, f2, f3, f4 } = buildMats(mat.data);
        this.apply = (result, src) => {
            const len = result.length;
            if (len < 3) return;
            const s = !src || src === result ? result : src;
            const s0 = s[0], s1 = s[1], s2 = s[2];
            result[0] = 0 + s0 * f1[0] + s1 * f1[1] + s2 * f1[2];
            result[1] = 0 + s0 * f1[3] + s1 * f1[4] + s2 * f1[5];
            result[2] = 0 + s0 * f1[6] + s1 * f1[7] + s2 * f1[8];
            if (len < 8) return;
            const s3 = s[3], s4 = s[4], s5 = s[5], s6 = s[6], s7 = s[7];
            for (let r = 0; r < 5; r++) {
                const o = r * 5;
                result[3 + r] = 0 + s3 * f2[o] + s4 * f2[o + 1] + s5 * f2[o + 2] + s6 * f2[o + 3] + s7 * f2[o + 4];
            }
            if (len < 15) return;
            const s8 = s[8], s9 = s[9], s10 = s[10], s11 = s[11], s12 = s[12], s13 = s[13], s14 = s[14];
            for (let r = 0; r < 7; r++) {
                const o = r * 7;
                result[8 + r] = 0 + s8 * f3[o] + s9 * f3[o + 1] + s10 * f3[o + 2] + s11 * f3[o + 3] + s12 * f3[o + 4] + s13 * f3[o + 5] + s14 * f3[o + 6];
            }
            if (len < 24) return;
            const s15 = s[15], s16 = s[16], s17 = s[17], s18 = s[18], s19 = s[19], s20 = s[20], s21 = s[21], s22 = s[22], s23 = s[23];
            for (let r = 0; r < 9; r++) {
                const o = r * 9;
                result[15 + r] = 0 + s15 * f4[o] + s16 * f4[o + 1] + s17 * f4[o + 2] + s18 * f4[o + 3] + s19 * f4[o + 4] + s20 * f4[o + 5] + s21 * f4[o + 6] + s22 * f4[o + 7] + s23 * f4[o + 8];
            }
        };
    }
}

class UnrolledFlatSHRotation {
    constructor(mat) {
        const { f1, f2, f3, f4 } = buildMats(mat.data);
        const m100 = f1[0], m101 = f1[1], m102 = f1[2];
        const m110 = f1[3], m111 = f1[4], m112 = f1[5];
        const m120 = f1[6], m121 = f1[7], m122 = f1[8];
        this.apply = (result, src) => {
            const len = result.length;
            if (len < 3) return;
            const s = !src || src === result ? result : src;
            const s0 = s[0], s1 = s[1], s2 = s[2];
            result[0] = 0 + s0 * m100 + s1 * m101 + s2 * m102;
            result[1] = 0 + s0 * m110 + s1 * m111 + s2 * m112;
            result[2] = 0 + s0 * m120 + s1 * m121 + s2 * m122;
            if (len < 8) return;
            const s3 = s[3], s4 = s[4], s5 = s[5], s6 = s[6], s7 = s[7];
            result[3] = 0 + s3 * f2[0] + s4 * f2[1] + s5 * f2[2] + s6 * f2[3] + s7 * f2[4];
            result[4] = 0 + s3 * f2[5] + s4 * f2[6] + s5 * f2[7] + s6 * f2[8] + s7 * f2[9];
            result[5] = 0 + s3 * f2[10] + s4 * f2[11] + s5 * f2[12] + s6 * f2[13] + s7 * f2[14];
            result[6] = 0 + s3 * f2[15] + s4 * f2[16] + s5 * f2[17] + s6 * f2[18] + s7 * f2[19];
            result[7] = 0 + s3 * f2[20] + s4 * f2[21] + s5 * f2[22] + s6 * f2[23] + s7 * f2[24];
            if (len < 15) return;
            const s8 = s[8], s9 = s[9], s10 = s[10], s11 = s[11], s12 = s[12], s13 = s[13], s14 = s[14];
            result[8] = 0 + s8 * f3[0] + s9 * f3[1] + s10 * f3[2] + s11 * f3[3] + s12 * f3[4] + s13 * f3[5] + s14 * f3[6];
            result[9] = 0 + s8 * f3[7] + s9 * f3[8] + s10 * f3[9] + s11 * f3[10] + s12 * f3[11] + s13 * f3[12] + s14 * f3[13];
            result[10] = 0 + s8 * f3[14] + s9 * f3[15] + s10 * f3[16] + s11 * f3[17] + s12 * f3[18] + s13 * f3[19] + s14 * f3[20];
            result[11] = 0 + s8 * f3[21] + s9 * f3[22] + s10 * f3[23] + s11 * f3[24] + s12 * f3[25] + s13 * f3[26] + s14 * f3[27];
            result[12] = 0 + s8 * f3[28] + s9 * f3[29] + s10 * f3[30] + s11 * f3[31] + s12 * f3[32] + s13 * f3[33] + s14 * f3[34];
            result[13] = 0 + s8 * f3[35] + s9 * f3[36] + s10 * f3[37] + s11 * f3[38] + s12 * f3[39] + s13 * f3[40] + s14 * f3[41];
            result[14] = 0 + s8 * f3[42] + s9 * f3[43] + s10 * f3[44] + s11 * f3[45] + s12 * f3[46] + s13 * f3[47] + s14 * f3[48];
            if (len < 24) return;
            const s15 = s[15], s16 = s[16], s17 = s[17], s18 = s[18], s19 = s[19], s20 = s[20], s21 = s[21], s22 = s[22], s23 = s[23];
            result[15] = 0 + s15 * f4[0] + s16 * f4[1] + s17 * f4[2] + s18 * f4[3] + s19 * f4[4] + s20 * f4[5] + s21 * f4[6] + s22 * f4[7] + s23 * f4[8];
            result[16] = 0 + s15 * f4[9] + s16 * f4[10] + s17 * f4[11] + s18 * f4[12] + s19 * f4[13] + s20 * f4[14] + s21 * f4[15] + s22 * f4[16] + s23 * f4[17];
            result[17] = 0 + s15 * f4[18] + s16 * f4[19] + s17 * f4[20] + s18 * f4[21] + s19 * f4[22] + s20 * f4[23] + s21 * f4[24] + s22 * f4[25] + s23 * f4[26];
            result[18] = 0 + s15 * f4[27] + s16 * f4[28] + s17 * f4[29] + s18 * f4[30] + s19 * f4[31] + s20 * f4[32] + s21 * f4[33] + s22 * f4[34] + s23 * f4[35];
            result[19] = 0 + s15 * f4[36] + s16 * f4[37] + s17 * f4[38] + s18 * f4[39] + s19 * f4[40] + s20 * f4[41] + s21 * f4[42] + s22 * f4[43] + s23 * f4[44];
            result[20] = 0 + s15 * f4[45] + s16 * f4[46] + s17 * f4[47] + s18 * f4[48] + s19 * f4[49] + s20 * f4[50] + s21 * f4[51] + s22 * f4[52] + s23 * f4[53];
            result[21] = 0 + s15 * f4[54] + s16 * f4[55] + s17 * f4[56] + s18 * f4[57] + s19 * f4[58] + s20 * f4[59] + s21 * f4[60] + s22 * f4[61] + s23 * f4[62];
            result[22] = 0 + s15 * f4[63] + s16 * f4[64] + s17 * f4[65] + s18 * f4[66] + s19 * f4[67] + s20 * f4[68] + s21 * f4[69] + s22 * f4[70] + s23 * f4[71];
            result[23] = 0 + s15 * f4[72] + s16 * f4[73] + s17 * f4[74] + s18 * f4[75] + s19 * f4[76] + s20 * f4[77] + s21 * f4[78] + s22 * f4[79] + s23 * f4[80];
        };
    }
}

const mat = { data: new Float32Array([0.36, 0.48, -0.8, -0.8, 0.6, 0.0, 0.48, 0.64, 0.6]) };
const arms = [
    ['upstream', new UpstreamSHRotation(mat)],
    ['flat_loop', new FlatSHRotation(mat)],
    ['flat_unroll', new UnrolledFlatSHRotation(mat)],
];

// Verify bit-exact parity first
for (const len of [0, 2, 3, 5, 8, 12, 15, 20, 24]) {
    const base = new Float32Array(len);
    for (let i = 0; i < len; i++) base[i] = (i - 10) * 0.1234567;
    const ref = Float32Array.from(base);
    arms[0][1].apply(ref);
    for (const [name, obj] of arms.slice(1)) {
        const cur = Float32Array.from(base);
        obj.apply(cur);
        for (let i = 0; i < len; i++) {
            if (!Object.is(ref[i], cur[i])) throw new Error(`mismatch ${name} len=${len} i=${i}: ${ref[i]} vs ${cur[i]}`);
        }
    }
}

const median = (xs) => {
    const s = [...xs].sort((a, b) => a - b);
    return s[s.length >> 1];
};

for (const w of [
    { band: 1, coeffs: 3, splats: 500_000 },
    { band: 2, coeffs: 8, splats: 500_000 },
    { band: 3, coeffs: 15, splats: 500_000 },
    { band: 4, coeffs: 24, splats: 500_000 },
]) {
    const templates = new Float32Array(4096 * w.coeffs);
    for (let i = 0; i < templates.length; i++) templates[i] = Math.sin(i * 1.2345);
    const tmpSH = new Float32Array(w.coeffs);
    const calls = w.splats * 3;
    const times = Object.fromEntries(arms.map(([n]) => [n, []]));
    for (let r = 0; r < 23; r++) {
        for (const [name, obj] of arms) {
            const t0 = performance.now();
            let sink = 0;
            for (let i = 0; i < calls; i++) {
                const off = (i & 4095) * w.coeffs;
                for (let k = 0; k < w.coeffs; k++) tmpSH[k] = templates[off + k];
                obj.apply(tmpSH);
                sink += tmpSH[0];
            }
            const dt = performance.now() - t0;
            if (r >= 3) times[name].push(dt);
            if (!Number.isFinite(sink)) throw new Error('nan');
        }
    }
    const baseMs = median(times.upstream);
    console.log(`band${w.band} (${w.splats / 1000}k splats, ${calls} calls):`);
    for (const [name] of arms) {
        const ms = median(times[name]);
        console.log(`  ${name.padEnd(12)} ${ms.toFixed(2).padStart(7)} ms  (${(baseMs / ms).toFixed(2)}x)`);
    }
}
