// explainer.js -- the interactive parts of the page. model.js holds the model itself.
(function () {
  'use strict';

  // Numbers measured with the real library (see the page's captions for how).
  const MEASURED = {
    size: [['JPEG', 1389.7], ['JPEG XL', 1168.1], ['imgpack fast', 1116.4], ['imgpack max', 1084.3]],
    unpack1: [['3 MP, JPEG XL', 37.2], ['3 MP, imgpack', 27.0], ['12 MP, JPEG XL', 273.1], ['12 MP, imgpack', 221.5]],
    unpackAll: [['3 MP, JPEG XL', 25.2], ['3 MP, imgpack', 16.2], ['12 MP, JPEG XL', 115.5], ['12 MP, imgpack', 77.4]]
  };

  const $ = id => document.getElementById(id);
  const AC_LABEL = ['0', '1', '2', '3', '4–5', '6–7', '8–11', '12–15', '16–23', '24–31', '32–47', '48–63', '64–127', '128–255', '256–511', '512–1023'];
  const DC_LABEL = ['0', '1', '2', '3', '4–5', '6–7', '8–11', '12–15', '16–31', '32–63', '64–127', '128–255', '256–511', '512–1023', '1024–2047', '2048–4095'];
  const SHORT = ['0', '1', '2', '3', '4+', '6+', '8+', '12+', '16+', '24+', '32+', '48+', '64+', '128+', '256+', '512+'];
  const fmt = (x, d) => x.toLocaleString('en-US', { minimumFractionDigits: d, maximumFractionDigits: d });
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const reduced = () => window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  const el = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text !== undefined) e.textContent = text; return e; };

  // ---------- parts that need no data ----------
  function measuredBars() {
    const draw = (host, rows, ours) => {
      const max = Math.max(...rows.map(r => r[1]));
      host.textContent = '';
      for (const [name, v] of rows) {
        const row = el('div', 'hbar'), bar = el('i', ours(name) ? 'us' : '');
        bar.style.width = (100 * v / max) + '%';
        row.append(el('span', '', name), bar, el('span', '', fmt(v, v < 100 ? 1 : 0)));
        host.append(row);
      }
    };
    const us = n => n.includes('imgpack');
    draw($('m-size'), MEASURED.size, us); draw($('m-un1'), MEASURED.unpack1, us); draw($('m-unall'), MEASURED.unpackAll, us);
    const jpeg = MEASURED.size[0][1], fast = MEASURED.size[2][1];
    const pct = fmt(100 * (1 - fast / jpeg), 1) + '%';
    $('st-size').textContent = pct; $('cap-full').textContent = pct;
    $('st-speed').textContent = fmt(MEASURED.unpack1[1][1] / MEASURED.unpack1[0][1], 2).replace(/0$/, '') + '×';
  }

  function slider() {
    const s = $('p-slider');
    const upd = () => {
      const p = s.value / 1000, bits = -Math.log2(p);
      $('p-val').textContent = fmt(100 * p, 1) + '%';
      $('p-ideal').textContent = fmt(bits, bits < 0.1 ? 3 : 2);
      $('p-waste').textContent = fmt(1 / bits, 1);
    };
    s.addEventListener('input', upd); upd();
  }

  // ---------- the learning table ----------
  function sandbox(P) {
    let c, n, timer = null;
    const bars = $('sb-bars'), labels = $('sb-labels');
    for (let s = 0; s < 16; s++) { bars.append(el('div')); labels.append(el('span', '', SHORT[s])); }
    const probs = () => { const p = []; for (let s = 0; s < 16; s++) p.push(((s < 15 ? c[s] : 32768) - (s ? c[s - 1] : 0)) / 32768); return p; };
    const draw = hit => {
      const p = probs();
      for (let s = 0; s < 16; s++) { bars.children[s].style.height = Math.max(0.6, 100 * p[s]) + '%'; bars.children[s].className = s === hit ? 'hit' : ''; }
      $('sb-n').textContent = n; $('sb-r').textContent = '1/' + (1 << MODEL.RT[Math.min(n, 127)]);
    };
    const reset = () => { c = Uint16Array.from(MODEL.CI_SIZE); n = 0; $('sb-p').textContent = '–'; $('sb-c').textContent = '–'; draw(-1); };
    const feed = s => {
      const p = probs()[s], r = MODEL.RT[Math.min(n, 127)];
      for (let i = 0; i < 15; i++) c[i] += (MODEL.TG[s * 16 + i] - c[i]) >> r;
      n++;
      $('sb-p').textContent = fmt(100 * p, p < 0.01 ? 2 : 1) + '%'; $('sb-c').textContent = fmt(-Math.log2(p), 2) + ' bits';
      draw(s);
    };
    const feedBox = $('sb-feed');
    feedBox.append(el('span', 'note', 'Feed a size class:'));
    for (let s = 0; s < 8; s++) { const b = el('button', '', AC_LABEL[s]); b.type = 'button'; b.addEventListener('click', () => { stop(); feed(s); }); feedBox.append(b); }
    const stop = () => { if (timer) { clearInterval(timer); timer = null; } };
    $('sb-reset').addEventListener('click', () => { stop(); reset(); });
    $('sb-play').addEventListener('click', () => {
      stop(); reset();
      if (!P) return;
      const seq = []; for (let b = 0; b < 80; b++) seq.push(MODEL.acsym(Math.abs(P.coef[b * 64 + 9])));
      if (reduced()) { seq.forEach(feed); return; }
      let i = 0;
      timer = setInterval(() => { feed(seq[i++]); if (i >= seq.length) stop(); }, 110);
    });
    reset();
  }

  // ---------- the toy rANS coder ----------
  function ransToy() {
    const F = { A: 8, B: 4, C: 3, D: 1 }, START = { A: 0, B: 8, C: 12, D: 15 }, SYM = 'AAAAAAAABBBBCCCD';
    let msg = 'ABACABAD';
    const hex = d => d.toString(16).toUpperCase();
    const render = () => {
      $('ra-msg').textContent = msg;
      const out = [], enc = [];
      let x = 16;
      for (let i = msg.length - 1; i >= 0; i--) {
        const s = msg[i], f = F[s], before = x, digits = [];
        while (x >= 16 * f) { digits.push(x & 15); out.push(x & 15); x >>= 4; }
        x = Math.floor(x / f) * 16 + START[s] + (x % f);
        enc.push([s, f + '/16', before, digits.length ? digits.map(hex).join(' ') : '–', x]);
      }
      const finalX = x, dec = [], stack = out.slice();
      for (let i = 0; i < msg.length; i++) {
        const before = x, slot = x & 15, s = SYM[slot], digits = [];
        x = F[s] * (x >> 4) + slot - START[s];
        while (x < 16 && stack.length) { const d = stack.pop(); digits.push(d); x = (x << 4) | d; }
        dec.push([before, slot, s, digits.length ? digits.map(hex).join(' ') : '–', x]);
      }
      const fill = (id, rows, monoCols) => {
        const tb = $(id).tBodies[0]; tb.textContent = '';
        for (const r of rows) { const tr = el('tr'); r.forEach((v, k) => tr.append(el('td', 'mono' + (monoCols.includes(k) ? ' r' : ''), String(v)))); tb.append(tr); }
      };
      fill('t-enc', enc, [1, 2, 4]); fill('t-dec', dec, [0, 1, 4]);
      const ideal = [...msg].reduce((a, s) => a + Math.log2(16 / F[s]), 0), used = out.length * 4 + 8;
      const back = dec.map(r => r[2]).join('');
      $('ra-sum').textContent = `Written to the file: ${out.length} digit${out.length === 1 ? '' : 's'} of 4 bits and the final state ${finalX} (8 bits), ${used} bits in all. `
        + `The ideal cost of these ${msg.length} letters is ${fmt(ideal, 1)} bits. Read back: ${back}${back === msg ? ', the same message' : ''}. `
        + 'The final state is a fixed cost paid once per run; imgpack pays it once for several thousand blocks.';
    };
    const keys = $('ra-keys');
    keys.append(el('span', 'note', 'Add a letter:'));
    for (const s of 'ABCD') { const b = el('button', '', s); b.type = 'button'; b.addEventListener('click', () => { if (msg.length < 12) { msg += s; render(); } }); keys.append(b); }
    const del = el('button', '', 'Remove the last'); del.type = 'button'; del.addEventListener('click', () => { if (msg.length > 1) { msg = msg.slice(0, -1); render(); } });
    const rst = el('button', '', 'Reset'); rst.type = 'button'; rst.addEventListener('click', () => { msg = 'ABACABAD'; render(); });
    keys.append(del, rst);
    render();
  }

  // ---------- everything that uses the photo patch ----------
  function patchParts(P) {
    const N = P.bw * P.bh, W = P.bw * 8, H = P.bh * 8;
    const full = MODEL.run(P, N, -1);
    const cumJ = new Float64Array(N + 1), cumO = new Float64Array(N + 1);
    for (let b = 0; b < N; b++) { cumJ[b + 1] = cumJ[b] + P.jpegBits[b]; cumO[b + 1] = cumO[b] + full.bits[b]; }

    // the patch as an image, decoded block by block the way a JPEG decoder would
    const img = document.createElement('canvas'); img.width = W; img.height = H;
    {
      const ctx = img.getContext('2d'), id = ctx.createImageData(W, H);
      for (let b = 0; b < N; b++) {
        const px = MODEL.pixels(P, b), bx = b % P.bw, by = (b / P.bw) | 0;
        for (let y = 0; y < 8; y++) for (let x = 0; x < 8; x++) { const o = ((by * 8 + y) * W + bx * 8 + x) * 4, v = px[y * 8 + x]; id.data[o] = id.data[o + 1] = id.data[o + 2] = v; id.data[o + 3] = 255; }
      }
      ctx.putImageData(id, 0, 0);
    }

    let sel = 253, selCoef = 9, shown = N, anim = null, trace = null, jc = null;

    function drawPatch(canvas, overlayUpTo) {
      const ctx = canvas.getContext('2d'), k = canvas.width / W;
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
      if (overlayUpTo > 0) {
        const tag = css('--tag'), worse = css('--worse');
        for (let b = 0; b < overlayUpTo; b++) {
          const r = (P.jpegBits[b] - full.bits[b]) / P.jpegBits[b];
          ctx.globalAlpha = Math.min(0.72, 0.1 + Math.abs(r) * 1.5);
          ctx.fillStyle = r >= 0 ? tag : worse;
          ctx.fillRect((b % P.bw) * 8 * k, ((b / P.bw) | 0) * 8 * k, 8 * k, 8 * k);
        }
        ctx.globalAlpha = 1;
      }
      const x = (sel % P.bw) * 8 * k, y = ((sel / P.bw) | 0) * 8 * k;
      ctx.lineWidth = 3; ctx.strokeStyle = '#000'; ctx.strokeRect(x - 1.5, y - 1.5, 8 * k + 3, 8 * k + 3);
      ctx.lineWidth = 1.5; ctx.strokeStyle = '#fff'; ctx.strokeRect(x - 3.5, y - 3.5, 8 * k + 7, 8 * k + 7);
    }
    function liveReadout() {
      $('lv-blocks').textContent = `${shown} of ${N}`;
      $('lv-jpeg').textContent = fmt(cumJ[shown] / 8, 0) + ' bytes';
      $('lv-ours').textContent = fmt(cumO[shown] / 8, 0) + ' bytes';
      $('lv-save').textContent = shown ? fmt(100 * (1 - cumO[shown] / cumJ[shown]), 1) + '%' : '–';
    }
    function drawLive() { drawPatch($('live'), shown); liveReadout(); }
    function play() {
      if (anim) cancelAnimationFrame(anim);
      if (reduced()) { shown = N; drawLive(); return; }
      shown = 0;
      const step = () => {
        shown = Math.min(N, shown + Number($('lv-speed').value));
        drawLive();
        anim = shown < N ? requestAnimationFrame(step) : null;
      };
      anim = requestAnimationFrame(step);
    }

    function cellTint(cell, bits, token) {
      if (bits > 0) cell.style.background = `color-mix(in srgb, var(${token}) ${Math.min(85, 12 + bits * 9)}%, var(--ground))`;
      if (bits > 0 && token === '--tag') cell.style.color = 'var(--tag-ink)';
      if (bits > 4 && token === '--jpeg') cell.style.color = 'var(--ground)';
    }
    function grid(host, make) {
      host.textContent = '';
      for (let n = 0; n < 64; n++) host.append(make(n));
    }
    const posName = n => (n === 0 ? 'the DC number' : `row ${(n >> 3) + 1}, column ${(n & 7) + 1}`);

    function drawBlock() {
      const Tc = P.coef.subarray(sel * 64, sel * 64 + 64), bx = sel % P.bw, by = (sel / P.bw) | 0;
      trace = MODEL.run(P, sel + 1, sel).trace; jc = MODEL.jpegCost(P, sel);
      drawPatch($('pick'), 0); drawLive();

      // pixels
      {
        const cv = $('px'), ctx = cv.getContext('2d'), px = MODEL.pixels(P, sel), k = cv.width / 8;
        for (let i = 0; i < 64; i++) { const v = px[i]; ctx.fillStyle = `rgb(${v},${v},${v})`; ctx.fillRect((i & 7) * k, (i >> 3) * k, k, k); }
      }
      // stored numbers
      let nz = 0;
      grid($('g-stored'), n => { const c = el('span', Tc[n] ? '' : 'zero', String(Tc[n])); if (Tc[n]) nz++; if (n === 0) c.style.fontWeight = '600'; return c; });
      $('stored-note').textContent = `${nz} of the 64 are not zero.`;
      $('cap-block').textContent = `Selected: block in row ${by + 1}, column ${bx + 1} of the patch (pixels ${bx * 8}–${bx * 8 + 7} across, ${by * 8}–${by * 8 + 7} down). Brightness only; the photo's colour channels are stored the same way.`;

      // what JPEG wrote
      {
        const tb = $('t-huff').tBodies[0]; tb.textContent = '';
        for (const s of jc.syms) {
          const tr = el('tr');
          tr.append(el('td', '', s.what), el('td', 'r mono', String(s.code)), el('td', 'r mono', String(s.value)), el('td', 'r mono', String(s.code + s.value)));
          tb.append(tr);
        }
        const tr = el('tr', 'hl');
        tr.append(el('td', '', 'Whole block'), el('td', 'r mono', ''), el('td', 'r mono', ''), el('td', 'r mono', jc.total + ' bits'));
        tb.append(tr);
      }
      grid($('g-jcost'), n => { const c = el('span', jc.cost[n] ? '' : 'zero', jc.cost[n] ? String(jc.cost[n]) : '·'); cellTint(c, jc.cost[n], '--jpeg'); return c; });
      $('jcost-note').textContent = `Plus ${jc.eob} bits for “end of block”. Total ${jc.total} bits.`;

      // what imgpack spends
      if (!trace.info[selCoef]) selCoef = trace.info[9] ? 9 : (trace.info.findIndex(i => i && i.kind !== 'dc') >= 0 ? trace.info.findIndex(i => i && i.kind !== 'dc') : 0);
      grid($('g-ocost'), n => {
        const bits = trace.cost[n], coded = trace.info[n] !== null;
        const c = el('button', (coded ? '' : 'zero') + (n === selCoef ? ' sel' : ''), coded ? fmt(bits, 1) : '·');
        c.type = 'button'; c.setAttribute('aria-label', `${posName(n)}: ${coded ? fmt(bits, 1) + ' bits' : 'not coded'}`);
        cellTint(c, bits, '--tag');
        c.addEventListener('click', () => { selCoef = n; drawBlock(); });
        return c;
      });
      const ours = full.bits[sel];
      $('ocost-note').textContent = `Plus ${fmt(trace.overhead, 1)} bits for the three counts. Total ${fmt(ours, 1)} bits.`;
      drawContext(Tc);

      // edges
      const edge = (id, step, word) => {
        const tb = $(id).tBodies[0]; tb.textContent = '';
        for (let t = 1; t <= 7; t++) {
          const n = t * step, pr = trace.pred[n], v = Tc[n], tr = el('tr');
          const sign = (pr === null || !v || !pr) ? '–' : ((pr < 0) === (v < 0) ? 'agrees' : 'differs');
          tr.append(el('td', '', `${word} ${t + 1}`), el('td', 'r mono', pr === null ? '–' : String(pr)), el('td', 'r mono', String(v)), el('td', '', sign));
          if (sign === 'agrees') tr.className = 'hl';
          tb.append(tr);
        }
      };
      edge('t-row', 1, 'column'); edge('t-col', 8, 'row');
    }

    function drawContext(Tc) {
      const info = trace.info[selCoef], bars = $('ctx-bars'), labels = $('ctx-labels');
      if (!bars.children.length) for (let s = 0; s < 16; s++) { bars.append(el('div')); labels.append(el('span', '', SHORT[s])); }
      const lab = info && info.kind === 'dc' ? DC_LABEL : AC_LABEL;
      for (let s = 0; s < 16; s++) {
        bars.children[s].style.height = info ? Math.max(0.6, 100 * info.dist[s]) + '%' : '0.6%';
        bars.children[s].className = info && s === info.sym ? 'hit' : '';
      }
      const v = Tc[selCoef];
      $('ctx-title').textContent = `The model's chances for ${posName(selCoef)}`;
      let text;
      if (!info) {
        text = `Stored value ${v}. This number was not coded at all. The count of nonzero numbers for its part of the block had already been reached, so both sides know it is zero.`;
      } else {
        const p = info.dist[info.sym], size = -Math.log2(p);
        const parts = [`size class ${fmt(size, 2)} bits`];
        if (info.valueBits) parts.push(`value inside the class ${fmt(info.valueBits, 2)}`);
        if (info.signBits) parts.push(`sign ${fmt(info.signBits, 2)}`);
        if (info.kind === 'inner') {
          text = `Stored value ${v}, size class “${lab[info.sym]}”. The model gave that class a chance of ${fmt(100 * p, 1)}%. Cost: ${parts.join(' + ')}. `
            + `It knew that ${info.left} nonzero number${info.left === 1 ? ' was' : 's were'} still to come, that the neighbouring blocks hold a weighted size of ${info.neighbours}${info.neighbours === 33 ? ' or more' : ''} at this position, `
            + (info.beside === 16 ? 'and that nothing beside it had been coded yet.' : `and that the numbers beside it are of class “${AC_LABEL[info.beside]}”.`);
        } else if (info.kind === 'edge') {
          text = `Stored value ${v}, size class “${lab[info.sym]}”. `
            + (info.prediction === null ? 'There is no neighbour on this side, so no prediction. ' : `The neighbour predicted ${info.prediction}. `)
            + `The model gave the class a chance of ${fmt(100 * p, 1)}%. Cost: ${parts.join(' + ')}.`
            + (info.signAgrees === undefined ? '' : (info.signAgrees ? ' The sign agreed with the prediction.' : ' The sign went against the prediction.'));
        } else {
          text = `Stored value ${v}. ` + (info.prediction === null ? 'There is no neighbour to predict from, so the whole value is the miss. ' : `Predicted ${info.prediction}, a miss of ${info.residual}. `)
            + `The miss falls in size class “${lab[info.sym]}”, which the model gave a chance of ${fmt(100 * p, 1)}%. Cost: ${parts.join(' + ')}.`;
        }
      }
      $('ctx-text').textContent = text;
      const cj = jc.cost[selCoef], co = trace.cost[selCoef], m1 = Math.max(cj, co, 0.001);
      $('c-j').style.width = (100 * cj / m1) + '%'; $('c-o').style.width = (100 * co / m1) + '%';
      $('c-jv').textContent = cj + ' bits'; $('c-ov').textContent = fmt(co, 1) + ' bits';
      const bj = P.jpegBits[sel], bo = full.bits[sel], m2 = Math.max(bj, bo);
      $('b-j').style.width = (100 * bj / m2) + '%'; $('b-o').style.width = (100 * bo / m2) + '%';
      $('b-jv').textContent = bj + ' bits'; $('b-ov').textContent = fmt(bo, 1) + ' bits';
      const d = 100 * (1 - bo / bj);
      $('blk-text').textContent = d >= 0 ? `imgpack spends ${fmt(d, 0)}% less on this block.` : `imgpack spends ${fmt(-d, 0)}% more on this block. Some blocks lose; the total is what counts.`;
    }

    const pickAt = (canvas, ev) => {
      const r = canvas.getBoundingClientRect();
      const bx = Math.min(P.bw - 1, Math.max(0, Math.floor((ev.clientX - r.left) / r.width * P.bw)));
      const by = Math.min(P.bh - 1, Math.max(0, Math.floor((ev.clientY - r.top) / r.height * P.bh)));
      sel = by * P.bw + bx; selCoef = 9; drawBlock();
    };
    for (const id of ['live', 'pick']) $(id).addEventListener('click', ev => pickAt($(id), ev));
    $('lv-play').addEventListener('click', play);

    const st = full.stats;
    $('edge-stats').textContent = `${fmt(st.edgeSigns, 0)} edge numbers in this patch had a prediction. Its sign was right for ${fmt(100 * st.edgeAgree / st.edgeSigns, 0)}% of them, `
      + `so an edge sign costs ${fmt(st.edgeSignBits / st.edgeSigns, 2)} bits on average instead of 1. On whole photos, with more to learn from, it comes to about 0.87 bits. `
      + `The ${fmt(st.innerSigns, 0)} signs inside the blocks stay at 1 bit each: nothing tried so far predicts them.`;

    drawBlock();
    new MutationObserver(drawBlock).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
    window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', drawBlock);
    return P;
  }

  measuredBars(); slider(); ransToy();
  fetch('patch.json').then(r => { if (!r.ok) throw new Error(r.status); return r.json(); }).then(rows => {
    const P = MODEL.loadPatch(rows[0], rows.slice(1));
    patchParts(P); sandbox(P);
  }).catch(() => {
    sandbox(null);
    for (const id of ['cap-block', 'ctx-text', 'edge-stats']) $(id).textContent = 'The photo patch for this example did not load, so the live figures are empty. Reload the page to try again.';
  });
})();
