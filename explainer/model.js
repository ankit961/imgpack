// model.js -- the fast level's probability model, restated in JavaScript for the explainer page.
// It follows imgpack.c step by step for one colour channel and one band, but instead of producing
// bytes it adds up the ideal cost of every decision: -log2(probability) bits.
// (The real coder, rANS, lands within about 0.1% of that sum.)
var MODEL = (function () {
  'use strict';
  const ZZ = [0, 1, 8, 16, 9, 2, 3, 10, 17, 24, 32, 25, 18, 11, 4, 5, 12, 19, 26, 33, 40, 48, 41, 34, 27, 20, 13, 6, 7, 14, 21, 28,
    35, 42, 49, 56, 57, 50, 43, 36, 29, 22, 15, 23, 30, 37, 44, 51, 58, 59, 52, 45, 38, 31, 39, 46, 53, 60, 61, 54, 47, 55, 62, 63];
  const MK = [1024, 1420, 1338, 1204, 1024, 805, 554, 283];      // 1024 * sqrt(2) * cos(k * pi / 16)
  const WD = [1024, 1474, 1534, 1576, 1536, 1361, 1027, 555];
  const ACB = [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 256, 512];      // first value of each size symbol
  const ACN = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 6, 7, 8, 9];                  // bits that pick the value inside it
  const DCB = [0, 1, 2, 3, 4, 6, 8, 12, 16, 32, 64, 128, 256, 512, 1024, 2048];
  const DCN = [0, 0, 0, 0, 1, 1, 2, 2, 4, 5, 6, 7, 8, 9, 10, 11];
  const CI_SIZE = [9631, 16442, 21258, 24664, 27073, 28776, 29981, 30833, 31436, 31863, 32165, 32379, 32530, 32638, 32714, 0x8000];
  const CI_13 = [2520, 5040, 7561, 10081, 12601, 15122, 17642, 20163, 22683, 25203, 27724, 30244, 32765, 32766, 32767, 0x8000];
  const CI_4 = [8189, 16378, 24567, 32756, 32757, 32758, 32759, 32760, 32761, 32762, 32763, 32764, 32765, 32766, 32767, 0x8000];
  const CI_8 = [4095, 8190, 12285, 16380, 20475, 24570, 28665, 32760, 32761, 32762, 32763, 32764, 32765, 32766, 32767, 0x8000];
  const WARM = 512;

  const bitlen = a => (a ? 32 - Math.clz32(a) : 0);
  const LG = new Uint8Array(4097);
  for (let x = 0; x <= 4096; x++) {
    if (x < 5) { LG[x] = x; continue; }
    let t = x - 1, fl = 0;
    while ((t >> (fl + 1)) !== 0) fl++;
    LG[x] = 5 + 2 * (fl - 2) + ((t >> (fl - 1)) & 1);
  }
  const ZINV = new Uint8Array(64); for (let i = 0; i < 64; i++) ZINV[ZZ[i]] = i;
  const INT7 = []; for (let i = 1; i < 64; i++) { const n = ZZ[i]; if ((n >> 3) && (n & 7)) INT7.push(n); }
  const DUPA = new Uint8Array(49), ADJT = new Uint8Array(49);
  for (let i = 0; i < 49; i++) {
    const n = INT7[i], u = n & 7, v = n >> 3;
    ADJT[i] = (v === 1 ? 1 : 0) | (u === 1 ? 16 : 0);
    DUPA[i] = 64;
    if (u === 1 && v < 7) DUPA[i] = (v + 1) * 8; else if (v === 1 && u < 7) DUPA[i] = u + 1;
  }
  const LK12 = new Uint8Array(50), LB5 = new Uint8Array(50);
  for (let x = 0; x < 50; x++) { LK12[x] = LG[x] * 12; LB5[x] = x <= 2 ? (x ? x - 1 : 0) : (x <= 4 ? 2 : (x <= 8 ? 3 : 4)); }
  const WQT = new Uint8Array(34); for (let x = 0; x < 34; x++) WQT[x] = Math.min(LG[x], 11);
  const PBT = new Uint8Array(18); for (let x = 0; x < 18; x++) PBT[x] = 1 + Math.min(LG[x], 9);
  const TQT = new Uint8Array(66); for (let x = 0; x < 66; x++) TQT[x] = Math.min(LG[x], 13);
  const TLT = new Uint8Array(10); for (let x = 0; x < 10; x++) TLT[x] = Math.min(LG[x], 7);
  const RT = new Uint8Array(128); for (let n = 0; n < 128; n++) RT[n] = Math.min(7, bitlen((2 * n + 4) >> 2));
  const TG = new Int32Array(256);       // the table a symbol pulls toward: all chance on it, a sliver left for the others
  for (let s = 0; s < 16; s++) for (let i = 0; i < 15; i++) TG[s * 16 + i] = i + 1 <= s ? i + 1 : 32768 - 16 + i + 1;
  function acsym(a) { if (a < 4) return a; const e = bitlen(a); return e <= 6 ? 4 + 2 * (e - 3) + ((a >> (e - 2)) & 1) : 5 + e; }
  function dcsym(a) { if (a < 4) return a; const e = bitlen(a); return e <= 4 ? 4 + 2 * (e - 3) + ((a >> (e - 2)) & 1) : 3 + e; }
  const clamp15 = x => (x > 32767 ? 32767 : (x < -32767 ? -32767 : x));
  const L2 = f => 15 - Math.log2(f);    // cost in bits of something with chance f / 32768

  // table groups (offsets count tables of 16 entries)
  const O = {}; let nt = 0;
  for (const [k, n] of [['IA', 49 * 156], ['IC', 49 * 85], ['EA', 2 * 7 * 88], ['EC', 2 * 7 * 256], ['NH', 51], ['NL', 16 * 6], ['C0', 2 * 13 * 8], ['C1', 2 * 9 * 9],
    ['D', 16], ['PIA', 156], ['PIC', 85], ['PEA', 2 * 88], ['PEC', 2 * 256]]) { O[k] = nt; nt += n; }
  const BX = 0, BSE = 64 * 640, BSD = BSE + 2 * 7 * 8 * 3, NSLOT = BSD + 16 * 4;

  // Parse the patch: blocks arrive as zigzag lists, are kept in natural (row, column) order.
  function loadPatch(meta, rows) {
    const n = meta.bw * meta.bh, coef = new Int16Array(n * 64), jpegBits = new Int32Array(n);
    for (let b = 0; b < n; b++) {
      const z = rows[b].z;
      for (let k = 0; k < z.length; k++) coef[b * 64 + ZZ[k]] = z[k];
      jpegBits[b] = rows[b].j;
    }
    return { bw: meta.bw, bh: meta.bh, q: meta.q, dcLen: meta.dcLen, acLen: meta.acLen, scanBytes: meta.scanBytes, coef, jpegBits };
  }

  // Run the model over the first `upto` blocks. Returns the bits each block cost, by part, and, if `trace` names a
  // block, what happened to every coefficient of that block (its context, the predicted chances, the bits spent).
  function run(P, upto, trace) {
    const bw = P.bw, nblk = Math.min(upto, bw * P.bh), coef = P.coef, q = P.q;
    const qr = q.map(v => Math.floor(16777216 / v));
    const T = new Uint16Array(nt * 16), S = new Uint32Array(NSLOT).fill(0x80000000);
    const fill = (from, to, init) => { for (let k = from; k < to; k++) T.set(init, k * 16); };
    fill(0, O.NH, CI_SIZE); fill(O.NH, O.NL, CI_13); fill(O.NL, O.C0, CI_4); fill(O.C0, O.D, CI_8); fill(O.D, nt, CI_SIZE);
    const nz7 = new Uint8Array(nblk), nzr = new Uint8Array(nblk), nzc = new Uint8Array(nblk);
    const G = new Int32Array(nblk * 16);
    const parts = new Float64Array(nblk * 6);      // per block: counts, inner sizes, edge sizes, value bits, signs, DC
    const stats = { edgeSigns: 0, edgeAgree: 0, edgeSignBits: 0, innerSigns: 0, symbols: 0 };
    const ZB = new Int16Array(64);
    let tr = null;

    const freq1 = (a, s) => (s < 15 ? T[a + s] : 32768) - (s ? T[a + s - 1] : 0);
    const freq2 = (a, b, s) => (s < 15 ? (T[a + s] + T[b + s]) >> 1 : 32768) - (s ? (T[a + s - 1] + T[b + s - 1]) >> 1 : 0);
    function adapt(a, s) {
      const n = T[a + 15] & 127, r = RT[n], g = s * 16;
      for (let i = 0; i < 15; i++) T[a + i] += (TG[g + i] - T[a + i]) >> r;
      T[a + 15] = 0x8000 | (n + (n < 127 ? 1 : 0));
    }
    function seed(a, p) {                 // a table used for the first time starts as a copy of its parent
      const n = T[p + 15] & 127;
      if (!(T[a + 15] & 127) && n) { T.copyWithin(a, p, p + 15); T[a + 15] = 0x8000 | (n < 4 ? n : 4); }
    }
    function sym1(a, s) { const c = L2(freq1(a, s)); adapt(a, s); return c; }
    function dist2(a, b) { const d = []; for (let s = 0; s < 16; s++) d.push(freq2(a, b, s) / 32768); return d; }
    function dist1(a) { const d = []; for (let s = 0; s < 16; s++) d.push(freq1(a, s) / 32768); return d; }
    function sym2(a, b, s) { const c = L2(freq2(a, b, s)); adapt(a, s); adapt(b, s); return c; }
    function sym2p(warm, a, pa, b, pb, s) {
      if (warm) { seed(a, pa); seed(b, pb); }
      const c = L2(freq2(a, b, s)); adapt(a, s); adapt(b, s);
      if (warm) { adapt(pa, s); adapt(pb, s); }
      return c;
    }
    function bit(t, y) {
      const v = S[t], p = v >>> 17, n = v & 127;
      const c = L2(y ? p : 32768 - p);
      let qq = v >>> 16;
      qq += ((y ? 65504 : 32) - qq) >> RT[n];
      S[t] = ((qq << 16) | (n + (n < 127 ? 1 : 0))) >>> 0;
      return c;
    }
    function extra(a, t, nb) {            // the bits that pick the value inside a symbol's range, highest first
      let c = 0, pre = 0;
      for (let k = 0; k < nb; k++) {
        const y = (a >> (nb - 1 - k)) & 1;
        c += bit(t + (k < 9 ? k : 9) * 4 + pre, y);
        if (k === 0) pre = y; else if (k === 1) pre = pre * 2 + y;
      }
      return c;
    }
    function seedTables() {
      const grp = (child, groups, stride, parent) => { for (let g = 0; g < groups; g++) for (let k = 0; k < stride; k++) seed((child + g * stride + k) * 16, (parent + k) * 16); };
      grp(O.IA, 49, 156, O.PIA); grp(O.IC, 49, 85, O.PIC);
      for (let kind = 0; kind < 2; kind++) { grp(O.EA + kind * 7 * 88, 7, 88, O.PEA + kind * 88); grp(O.EC + kind * 7 * 256, 7, 256, O.PEC + kind * 256); }
    }

    for (let b = 0; b < nblk; b++) {
      const bx = b % bw, by = (b / bw) | 0, up = by > 0, lf = bx > 0, warm = b < WARM;
      if (b === WARM) seedTables();
      const tb = trace === b;
      if (tb) tr = { block: b, cost: new Float64Array(64), jcost: null, info: new Array(64).fill(null), overhead: 0, pred: new Array(64).fill(null) };
      const Tc = coef.subarray(b * 64, b * 64 + 64);
      const A = up ? coef.subarray((b - bw) * 64, (b - bw) * 64 + 64) : ZB, L = lf ? coef.subarray((b - 1) * 64, b * 64) : ZB;
      const AL = (lf && up) ? coef.subarray((b - bw - 1) * 64, (b - bw) * 64) : ZB, AR = (up && bx + 1 < bw) ? coef.subarray((b - bw + 1) * 64, (b - bw + 2) * 64) : ZB;
      const E = new Uint8Array(66), colS = new Int32Array(8), rowS = new Int32Array(8), colA = new Int32Array(8), rowA = new Int32Array(8), er = new Int32Array(8), ec = new Int32Array(8);
      const pb6 = b * 6;
      let adj = 0;

      // ---- how many of the 49 inner coefficients are nonzero ----
      const nA = up ? nz7[b - bw] : 50, nL = lf ? nz7[b - 1] : 50;
      const navg = (up && lf) ? (nA + nL + 1) >> 1 : (up ? nA : (lf ? nL : 50));
      let n7 = 0;
      for (let i = 0; i < 49; i++) if (Tc[INT7[i]]) n7++;
      {
        const hi = n7 >> 2;
        let d = navg - 4 * hi + 1; d = d < 0 ? 0 : (d > 5 ? 5 : d);
        const c = sym1((O.NH + navg) * 16, hi) + sym1((O.NL + hi * 6 + d) * 16, n7 & 3);
        parts[pb6] += c; if (tb) { tr.overhead += c; tr.count = { n7, navg: navg === 50 ? null : navg, bits: c }; }
      }
      nz7[b] = n7;

      // ---- the inner coefficients: first every size symbol, then the values ----
      if (n7) {
        const pi = [], ps = [];
        let left = n7, lag = n7;
        E[1] = E[8] = 16;
        for (let i = 0; i < 49 && left > 0; i++) {
          const n = INT7[i];
          const w = Math.min(2 * Math.abs(A[n]) + 2 * Math.abs(L[n]) + Math.abs(AL[n]) + Math.abs(AR[n]), 33);
          const oa = LK12[lag] + WQT[w], oc = ((E[n - 1] + E[n - 8] + 1) >> 1) * 5 + LB5[lag];
          const a = (O.IA + i * 156 + oa) * 16, pa = (O.PIA + oa) * 16, c = (O.IC + i * 85 + oc) * 16, pc = (O.PIC + oc) * 16;
          const s = acsym(Math.abs(Tc[n]));
          if (warm) { seed(a, pa); seed(c, pc); }
          if (tb) tr.info[n] = { kind: 'inner', sym: s, left, neighbours: w, beside: (E[n - 1] + E[n - 8] + 1) >> 1, dist: dist2(a, c), seenA: T[a + 15] & 127, seenC: T[c + 15] & 127 };
          const cost = L2(freq2(a, c, s)); adapt(a, s); adapt(c, s);
          if (warm) { adapt(pa, s); adapt(pc, s); }
          parts[pb6 + 1] += cost; if (tb) tr.cost[n] += cost;
          E[n] = s; E[DUPA[i]] = s; if (!i) E[2] = s;
          if (s) { pi.push(i); ps.push(s); left--; lag = left + 1; } else lag = left;
        }
        for (let j = 0; j < pi.length; j++) {
          const i = pi[j], s = ps[j], n = INT7[i], u = n & 7, v = n >> 3, val = Tc[n], a = Math.abs(val);
          let cx = 0;
          if (s >= 4) cx = extra(a, BX + i * 640 + s * 40, ACN[s]);
          parts[pb6 + 3] += cx; parts[pb6 + 4] += 1;
          stats.innerSigns++;
          if (tb) { tr.cost[n] += cx + 1; tr.info[n].valueBits = cx; tr.info[n].signBits = 1; }
          const d = clamp15(val * q[n]), dv = MK[v] * d, du = MK[u] * d;
          colS[u] += dv; rowS[v] += du;
          colA[u] += (v & 1) ? -dv : dv; rowA[v] += (u & 1) ? -du : du;
          adj += ADJT[i];
        }
      }

      // ---- top row and left column: predicted from the neighbour's touching pixel row ----
      for (let kind = 0; kind < 2; kind++) {
        const nzE = kind ? nzc : nzr, step = kind ? 8 : 1, perp = kind ? 1 : 8, have = kind ? lf : up;
        const g0 = have ? (kind ? (b - 1) * 16 + 8 : (b - bw) * 16) : -1;
        const sum = kind ? rowS : colS, ed = kind ? ec : er;
        let cnt = 0;
        for (let t = 1; t <= 7; t++) if (Tc[t * step]) cnt++;
        {
          const eA = up ? nzE[b - bw] : 8, eL = lf ? nzE[b - 1] : 8;
          const c = sym2((O.C0 + (kind * 13 + LG[n7]) * 8 + ((adj >> (kind * 4)) & 15)) * 16, (O.C1 + (kind * 9 + eA) * 9 + eL) * 16, cnt);
          parts[pb6] += c; if (tb) tr.overhead += c;
        }
        nzE[b] = cnt;
        let left = cnt, pe = 0;
        for (let t = 1; t <= 7; t++) {
          const n = t * step;
          let pr = 0, pbk = 0;
          if (have) {
            pr = Math.floor(((G[g0 + t] - sum[t]) * qr[n] + 8589934592) / 17179869184);
            pr = pr > 1023 ? 1023 : (pr < -1023 ? -1023 : pr);
            pbk = PBT[Math.min(Math.abs(pr), 17)];
          }
          if (tb) tr.pred[n] = have ? pr : null;
          if (left <= 0) continue;
          const apr = Math.abs(pr), val = Tc[n], s = acsym(Math.abs(val));
          const oa = left * 11 + pbk, oc = E[n + perp] * 16 + pe;
          const a = (O.EA + (kind * 7 + t - 1) * 88 + oa) * 16, pa = (O.PEA + kind * 88 + oa) * 16;
          const c = (O.EC + (kind * 7 + t - 1) * 256 + oc) * 16, pc = (O.PEC + kind * 256 + oc) * 16;
          if (warm) { seed(a, pa); seed(c, pc); }
          if (tb) tr.info[n] = { kind: 'edge', sym: s, left, prediction: have ? pr : null, dist: dist2(a, c), seenA: T[a + 15] & 127, seenC: T[c + 15] & 127 };
          const cost = L2(freq2(a, c, s)); adapt(a, s); adapt(c, s);
          if (warm) { adapt(pa, s); adapt(pc, s); }
          parts[pb6 + 2] += cost; if (tb) tr.cost[n] += cost;
          pe = (s > 3 ? 3 : s) * 4 + (pe >> 2);
          if (s) {
            let cx = 0;
            if (s >= 4) cx = extra(Math.abs(val), BX + (49 + kind * 7 + t - 1) * 640 + s * 40, ACN[s]);
            const ref = pr < 0 ? 1 : 0, y = (val < 0 ? 1 : 0) ^ ref;
            const cs = bit(BSE + ((kind * 7 + t - 1) * 8 + Math.min(apr, 7)) * 3 + Math.min(s, 3) - 1, y);
            parts[pb6 + 3] += cx; parts[pb6 + 4] += cs;
            if (have) { stats.edgeSigns++; stats.edgeAgree += y ? 0 : 1; stats.edgeSignBits += cs; }
            if (tb) { tr.cost[n] += cx + cs; tr.info[n].valueBits = cx; tr.info[n].signBits = cs; tr.info[n].signAgrees = !y; }
            ed[t] = clamp15(val * q[n]); left--;
          }
        }
      }

      // ---- DC: predicted so the block's border rows match the neighbours' on average ----
      {
        let sc = 0, sr = 0, scA = 0, srA = 0;
        for (let t = 1; t < 8; t++) {
          const a = WD[t] * ec[t], e = WD[t] * er[t];
          sc += a; sr += e; scA += (t & 1) ? -a : a; srA += (t & 1) ? -e : e;
        }
        const pt = up ? Math.floor(((G[(b - bw) * 16] - sc) * qr[0] + 8589934592) / 17179869184) : 0;
        const pl = lf ? Math.floor(((G[(b - 1) * 16 + 8] - sr) * qr[0] + 8589934592) / 17179869184) : 0;
        const tl = (up && lf) ? pt - pl : 0, atl = Math.abs(tl);
        let Pd = (up && lf) ? (pt + pl + 1) >> 1 : pt + pl;
        Pd = Pd > 2047 ? 2047 : (Pd < -2047 ? -2047 : Pd);
        const tq = (up && lf) ? TQT[Math.min(atl, 65)] : ((up || lf) ? 14 : 15);
        const dc = Tc[0], r = dc - Pd, a = Math.abs(r), s = dcsym(a);
        const ta = (O.D + tq) * 16;
        if (tb) tr.info[0] = { kind: 'dc', sym: s, prediction: (up || lf) ? Pd : null, residual: r, dist: dist1(ta), seenA: T[ta + 15] & 127 };
        let c = sym1(ta, s), cx = 0, cs = 0;
        if (s) {
          if (s >= 4) cx = extra(a, BX + 63 * 640 + s * 40, DCN[s]);
          const tlb = (tl < 0 ? -1 : 1) * TLT[Math.min(atl, 9)] + 8;
          cs = bit(BSD + tlb * 4 + Math.min(s, 3), r < 0 ? 1 : 0);
        }
        parts[pb6 + 5] += c + cx + cs;
        if (tb) { tr.cost[0] = c + cx + cs; tr.info[0].valueBits = cx; tr.info[0].signBits = cs; tr.pred[0] = (up || lf) ? Pd : null; }
        const g = b * 16, d0 = clamp15(dc * q[0]) * 1024;
        G[g] = d0 + scA; G[g + 8] = d0 + srA;
        for (let t = 1; t < 8; t++) { G[g + t] = 1024 * er[t] + colA[t]; G[g + 8 + t] = 1024 * ec[t] + rowA[t]; }
      }
    }
    const bits = new Float64Array(nblk);
    for (let b = 0; b < nblk; b++) for (let k = 0; k < 6; k++) bits[b] += parts[b * 6 + k];
    return { bits, parts, trace: tr, stats };
  }

  // What the JPEG itself spends on one block, coefficient by coefficient (Huffman code + value bits).
  function jpegCost(P, b) {
    const Tc = P.coef.subarray(b * 64, b * 64 + 64), cost = new Float64Array(64), syms = [];
    const prev = b ? P.coef[(b - 1) * 64] : 0, diff = Tc[0] - prev, sd = bitlen(Math.abs(diff));
    cost[0] = P.dcLen[sd] + sd; syms.push({ k: 0, what: 'DC change ' + (diff > 0 ? '+' : '') + diff, code: P.dcLen[sd], value: sd });
    let last = 0, run = 0, eob = 0;
    for (let k = 1; k < 64; k++) if (Tc[ZZ[k]]) last = k;
    for (let k = 1; k <= last; k++) {
      const v = Tc[ZZ[k]];
      if (!v) { run++; continue; }
      let extraBits = 0;
      while (run > 15) { extraBits += P.acLen[0xF0]; run -= 16; }
      const s = bitlen(Math.abs(v)), len = P.acLen[(run << 4) | s];
      cost[ZZ[k]] = extraBits + len + s;
      syms.push({ k, what: (run ? run + ' zero' + (run > 1 ? 's' : '') + ', then ' : '') + v, code: extraBits + len, value: s });
      run = 0;
    }
    if (last < 63) { eob = P.acLen[0]; syms.push({ k: 64, what: 'end of block', code: eob, value: 0 }); }
    return { cost, eob, syms, total: P.jpegBits[b] };
  }

  // Inverse DCT of one block of quantized coefficients -> 8x8 pixels (0..255), the way a JPEG decoder does it.
  const COS = new Float64Array(64);
  for (let x = 0; x < 8; x++) for (let u = 0; u < 8; u++) COS[x * 8 + u] = (u ? 1 : Math.SQRT1_2) * Math.cos((2 * x + 1) * u * Math.PI / 16) / 2;
  function pixels(P, b) {
    const c = P.coef.subarray(b * 64, b * 64 + 64), f = new Float64Array(64), tmp = new Float64Array(64), out = new Uint8ClampedArray(64);
    for (let i = 0; i < 64; i++) f[i] = c[i] * P.q[i];
    for (let v = 0; v < 8; v++) for (let x = 0; x < 8; x++) { let s = 0; for (let u = 0; u < 8; u++) s += COS[x * 8 + u] * f[v * 8 + u]; tmp[v * 8 + x] = s; }
    for (let x = 0; x < 8; x++) for (let y = 0; y < 8; y++) { let s = 0; for (let v = 0; v < 8; v++) s += COS[y * 8 + v] * tmp[v * 8 + x]; out[y * 8 + x] = Math.round(s + 128); }
    return out;
  }

  return { ZZ, ZINV, INT7, ACB, ACN, DCB, DCN, RT, TG, CI_SIZE, acsym, dcsym, bitlen, loadPatch, run, jpegCost, pixels, WARM };
})();
if (typeof module !== 'undefined') module.exports = MODEL;
