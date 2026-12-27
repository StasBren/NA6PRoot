// Muon-by-muon calculation. T: lookup tables from the field geometry (see tables.py). Lengths in mm, angles in degrees, times in ns, charge in fC.
function makeEngine(T, NM = 4000) {
  const L = 3, PITCH = 3, LAM = 3.5573, Q1 = 5.75, P0 = .17, NA = T.ages.length, LM = 9.6, rad = Math.PI / 180;
  let s = 20261227; const rnd = () => { s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296 };
  const gauss = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
  const GAM = () => { const k = 1.5, d = k - 1 / 3, c = 1 / Math.sqrt(9 * d); for (;;) { const x = gauss(), v = (1 + c * x) ** 3; if (v > 0 && Math.log(1 - rnd()) < .5 * x * x + d - d * v + d * Math.log(v)) return d * v / k } };
  const cum = []; let tot = 0; for (const [n, c] of T.sizes) { tot += c; cum.push([tot, n]) }
  const size = () => { const x = rnd() * tot; return cum.find(c => x < c[0])[1] };
  // fixed random muons: clusters along the longest possible track, then a gain and an arrival deviation for every electron
  const mStart = new Int32Array(NM + 1), cs = [], cn = [], ce = [], gain = [], dev = [];
  for (let m = 0; m < NM; m++) { mStart[m] = cs.length; for (let x = -Math.log(1 - rnd()) / LAM; x < LM; x -= Math.log(1 - rnd()) / LAM) { const n = size(); cs.push(x); cn.push(n); ce.push(gain.length); for (let i = 0; i < n; i++) { gain.push(rnd() < P0 ? 0 : GAM() * Q1 / (1 - P0)); dev.push(gauss()) } } }
  mStart[NM] = cs.length;
  // arrival angle around the wire (0 = sideways towards the birth side, 90 = from above) and drift time, bilinear in the birth point
  const look = (A, du, v) => { const x = Math.min(du / 1.5 * 30, 29.999), y = Math.min(v / 3 * 60, 59.999), i = x | 0, j = y | 0, f = x - i, g = y - j, k = i * 61 + j; return (1 - f) * ((1 - g) * A[k] + g * A[k + 1]) + f * ((1 - g) * A[k + 61] + g * A[k + 62]) };
  const arrive = (u, v) => { const w = Math.round(u / PITCH), x = u - w * PITCH; let a = look(T.ang, Math.abs(x), Math.abs(v)); if (x < 0) a = 180 - a; return [w, v < 0 ? -a : a, look(T.t, Math.abs(x), Math.abs(v))] };
  // spread of one avalanche around the wire: average of the ion tables over a Gaussian of width sa
  const NP = 180, UP = new Float64Array(NP), S = new Float64Array(NP * NA), RR = new Float64Array(NP * NA);
  const raw = (A, p, a, sg) => { p = ((p % 360) + 360) % 360; let g = 1; if (p > 180) { p = 360 - p; g = sg } if (p > 90) p = 180 - p; const x = Math.min(p / 5, 17.999), i = x | 0, f = x - i; return g * ((1 - f) * A[i * NA + a] + f * A[(i + 1) * NA + a]) };
  function setSpread(sa) { const w = []; let W = 0; for (let k = -24; k <= 24; k++) { const g = Math.exp(-.5 * (k / 8) ** 2); w.push([k / 8 * sa, g]); W += g }
    for (let p = 0; p < NP; p++) { let u = 0; for (const [d, g] of w) { const q = Math.sin((p * 2 + d) * rad); u += g * (Math.abs(q) < 1e-9 ? .5 : q > 0 ? 1 : 0) } UP[p] = u / W; for (let a = 0; a < NA; a++) { let x = 0, y = 0; for (const [d, g] of w) { x += g * raw(T.S, p * 2 + d, a, -1); y += g * raw(T.R, p * 2 + d, a, 1) } S[p * NA + a] = x / W; RR[p * NA + a] = y / W } } }
  const la = Math.log(T.ages[1]), dl = (Math.log(T.ages[NA - 1]) - la) / (NA - 2);
  const ageIx = t => t <= 0 ? -1 : t < T.ages[1] ? t / T.ages[1] : Math.min(1 + (Math.log(t) - la) / dl, NA - 1.0001);
  const E = { n: 0, q: new Float32Array(gain.length), p: new Float32Array(gain.length), t: new Float32Array(gain.length), m0: new Int32Array(NM + 1) };
  const out = { A0: new Float64Array(NM), Aa: new Float64Array(NM), Qa: new Float64Array(NM), N0: new Int32Array(NM), Qw: new Map() };
  function run(d, tu, tw, sj) { const a = Math.tan(tu * rad), l = 2 * L * Math.sqrt(1 + a * a + Math.tan(tw * rad) ** 2); let k = 0; out.Qw.clear();
    for (let m = 0; m < NM; m++) { E.m0[m] = k; let n = 0, up = 0, q = 0, qu = 0;
      for (let c = mStart[m]; c < mStart[m + 1] && cs[c] < l; c++) { const v = -L + 2 * L * cs[c] / l, u = d + (v + L) * a, [w, ph, td] = arrive(u, v); n += cn[c]; if (v > 0) up += cn[c];
        for (let i = 0; i < cn[c]; i++) { const g = gain[ce[c] + i]; if (!g) continue; const p = (((ph + sj * dev[ce[c] + i]) % 360) + 360) % 360, x = p / 2, j = x | 0, f = x - j; E.q[k] = g; E.p[k] = x; E.t[k++] = td; q += g; qu += g * ((1 - f) * UP[j % NP] + f * UP[(j + 1) % NP]); out.Qw.set(w, (out.Qw.get(w) || 0) + g) } }
      out.N0[m] = n; out.A0[m] = n ? 2 * up / n - 1 : NaN; out.Qa[m] = q; out.Aa[m] = q ? 2 * qu / q - 1 : NaN }
    E.m0[NM] = k; E.n = k; return out }
  function at(t, M = NM) { const U = new Float64Array(M), V = new Float64Array(M);
    for (let m = 0; m < M; m++) { let s1 = 0, r1 = 0; for (let k = E.m0[m]; k < E.m0[m + 1]; k++) { const y = ageIx(t - E.t[k]); if (y < 0) continue; const b = y | 0, g = y - b, x = E.p[k], j = (x | 0) % NP, f = x - (x | 0), i0 = j * NA + b, i1 = ((j + 1) % NP) * NA + b, w0 = E.q[k] * (1 - f), w1 = E.q[k] * f; s1 += w0 * (S[i0] + g * (S[i0 + 1] - S[i0])) + w1 * (S[i1] + g * (S[i1 + 1] - S[i1])); r1 += w0 * (RR[i0] + g * (RR[i0 + 1] - RR[i0])) + w1 * (RR[i1] + g * (RR[i1 + 1] - RR[i1])) } U[m] = (r1 + s1) / 2; V[m] = (r1 - s1) / 2 }
    return { U, V } }
  // means without random muons: ratio of charge sums along the track, equal ionisation per length
  function line(d, tu, sj, t) { const a = Math.tan(tu * rad), n = 120; let qu = 0, s1 = 0, r1 = 0; for (let i = 0; i < n; i++) { const v = -L + (i + .5) / n * 2 * L, [, ph, td] = arrive(d + (v + L) * a, v), y = ageIx(t - td); for (let k = -4; k <= 4; k++) { const g = GW[k + 4], p = (((ph + sj * k * .75) % 360) + 360) % 360 / 2, j = Math.round(p) % NP; qu += g * UP[j]; if (y >= 0) { const b = y | 0, f = y - b; s1 += g * (S[j * NA + b] * (1 - f) + S[j * NA + b + 1] * f); r1 += g * (RR[j * NA + b] * (1 - f) + RR[j * NA + b + 1] * f) } } } return [2 * qu / n - 1, r1 ? s1 / r1 : 0] }
  const GW = []; { let W = 0; for (let k = -4; k <= 4; k++) { GW.push(Math.exp(-.5 * (k * .75) ** 2)); W += GW[k + 4] } for (let i = 0; i < 9; i++) GW[i] /= W }
  return { X: (p, a) => { p = ((p % 360) + 360) % 360; if (p > 180) p = 360 - p; const g = p > 90 ? -1 : 1; if (p > 90) p = 180 - p; const x = Math.min(p / 5, 17.999), i = x | 0, f = x - i, b = a | 0, h = a - b, q = (i, b) => T.X[i * NA + b]; return g * ((1 - f) * ((1 - h) * q(i, b) + h * q(i, b + 1)) + f * ((1 - h) * q(i + 1, b) + h * q(i + 1, b + 1))) }, UP, setSpread, run, at, line, arrive, NM, E, raw: (p, a) => [raw(T.S, p, a, -1), raw(T.R, p, a, 1)], ageIx, clusters: m => { const r = []; for (let c = mStart[m]; c < mStart[m + 1]; c++) r.push([cs[c], cn[c], ce[c]]); return r }, gain, dev }
}
const stat = x => { let n = 0, s = 0, q = 0; for (const v of x) if (v === v) { n++; s += v } const m = s / n; for (const v of x) if (v === v) q += (v - m) ** 2; return [m, Math.sqrt(q / (n - 1)), n] };
if (typeof module !== 'undefined') module.exports = { makeEngine, stat };
