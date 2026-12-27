// Genome reading and prediction. No page code here, so it can be tested alone.
var Engine = (() => {
  const K = typeof KB !== 'undefined' ? KB : require('./kb.js');
  const L = typeof LINES !== 'undefined' ? LINES : require('./lines.js').LINES;
  const V = K.V, COMP = { A: 'T', T: 'A', C: 'G', G: 'C' };
  const POPS = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  const LEN = [0, 249.3, 243.2, 198.1, 191.2, 180.9, 171.2, 159.2, 146.4, 141.3, 135.6, 135.1, 133.9, 115.2, 107.4, 102.6, 90.4, 81.2, 78.1, 59.2, 63.1, 48.2, 51.4, 155.3, 59.4];
  const LET = '-ACGTDI', BIN = 4e6;
  const chrNum = c => { c = c.replace(/^chr/i, ''); const n = +c; if (n >= 1 && n <= 24) return n; if (n === 25) return 23; if (n === 26) return 25; return { X: 23, Y: 24, XY: 23, M: 25, MT: 25 }[c.toUpperCase()] || 0; };

  // Growable columns, so whole-genome files stay small in memory
  class Store {
    constructor() { this.n = 0; this.alloc(1 << 17); }
    alloc(size) { for (const [k, T] of [['rs', Uint32Array], ['ch', Uint8Array], ['pos', Uint32Array], ['gt', Uint8Array]]) { const a = new T(size); if (this[k]) a.set(this[k]); this[k] = a; } }
    add(rs, ch, pos, a, b) { if (this.n === this.rs.length) this.alloc(this.n * 2); const i = this.n++; this.rs[i] = rs; this.ch[i] = ch; this.pos[i] = pos; this.gt[i] = a * 8 + b; }
    geno(i) { const g = this.gt[i], b = g & 7; return LET[g >> 3] + (b === 7 ? '' : LET[b]); }
  }

  // Every family-line position in either build, with the reference letter there
  const hapSites = { 24: L.Y.flatMap(n => n[2].flatMap(m => [[m[2], m[6], 37], [m[3], m[7], 38]])), 25: Object.entries(L.mtRef).map(([p, l]) => [+p, l, 0]) };

  // ---------- inherited conditions ----------
  // Unpacks the ClinVar list once: position in either build -> variants there
  let IDX = null;
  const ready = () => !!IDX, scanList = () => IDX.list, geneCount = g => IDX ? IDX.list.reduce((n, v) => n + (v.gene === g), 0) : 0;
  // The simulated person: ordinary letters at a tenth of the list, plus one cystic fibrosis carrier result
  const sampleScan = () => IDX.list.filter((v, i) => i % 10 === 0 && v.ref.length === 1 && v.alt.length === 1).map(v => [v.rs, v.c, v.p37, LET.indexOf(v.ref), LET.indexOf(v.ref)]).concat([[0, 7, 117199645, 5, 6]]);
  function loadScan(D) {
    if (IDX) return IDX; const list = [], at = [new Map(), new Map()], rs = new Map(), byChr = [{}, {}], push = (m, k, v) => { const a = m.get(k); a ? a.push(v) : m.set(k, [v]); };
    const split = s => [+s.slice(0, -2), s.slice(-2)], full = s => { const m = /^(\d+)([A-Z]+)$/.exec(s); return [D.conds[+m[1]], m[2]]; };
    for (const row of D.rows.split('\n')) { if (!row) continue; const [gene, ch, def, vs] = row.split('~'), c = chrNum(ch); let p = 0;
      for (const t of vs.split(';')) { const f = t.split(','); p += parseInt(f[0], 36); const [cond, moi] = full(f[6] || def), v = { gene, c, p37: p, p38: p + parseInt(f[1], 36), rs: f[2] ? parseInt(f[2], 36) : 0, ref: f[3], alt: f[4], prot: f[5] || '', cond, moi, ppm: +f[7] || 0 }; list.push(v); push(at[0], c * 3e8 + v.p37, v); push(at[1], c * 3e8 + v.p38, v); if (v.rs) push(rs, v.rs, v); (byChr[0][c] ??= []).push(v.p37); (byChr[1][c] ??= []).push(v.p38); } }
    for (const b of byChr) for (const c in b) b[c] = Uint32Array.from(b[c]).sort();
    return IDX = { list, at, rs, byChr, genes: new Set(list.map(v => v.gene)).size };
  }
  const snvOf = v => v.ref.length === 1 && v.alt.length === 1;
  // Reads every disease-causing variant the file covers. Returns findings and how much was checked.
  function scan(G, extra = []) {
    const I = IDX, j = G.build === 38 ? 1 : 0, s = G.store, hits = new Map(), checked = new Set(), odd = new Set(), male = !!G.male;
    const hit = (v, n, why) => { checked.add(v); const h = hits.get(v); if (!h || n > h.n) hits.set(v, { v, n, why }); };
    if (G.vcf) {
      for (const [c, p, ref, alts, g] of G.raw) for (const v of I.at[j].get(c * 3e8 + p) || []) { const k = alts.indexOf(v.alt), same = v.ref === ref; if (!same) continue; const n = k < 0 ? 0 : g.filter(x => +x === k + 1).length; if (n) hit(v, n); else checked.add(v); }
      return done(G.covered);
    }
    const row = (rs, c, p, a, b) => {
      if (!a) return; const one = b === 7, la = LET[a], lb = one ? la : LET[b]; if (la === '-' || lb === '-') return;
      const indel = a > 4 || !one && b > 4; let L = I.at[j].get(c * 3e8 + p); if (!L && rs) L = I.rs.get(rs);
      if (indel) { // home-test files write only D or I, so match the nearest known deletion or insertion
        if (la === 'D' && lb === 'D' || la === 'I' && lb === 'I') { for (let d = -5; d <= 5; d++) for (const v of I.at[j].get(c * 3e8 + p + d) || []) if (!snvOf(v) && (v.ref.length > v.alt.length) === (la === 'I')) { checked.add(v); return; } return; }
        let best = null; for (const d of [0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5]) for (const v of I.at[j].get(c * 3e8 + p + d) || []) if (!snvOf(v) && (!best || v.ppm > best.ppm)) best = v;
        if (best) hit(best, 1, 'indel'); return;
      }
      if (!L) return; const S = L.filter(snvOf); if (!S.length) return;
      for (const v of S) { let x = la, y = lb; const amb = COMP[v.ref] === v.alt, fits = z => z === v.ref || z === v.alt || S.some(o => o.alt === z); if (!fits(x) || !fits(y)) { x = COMP[x]; y = COMP[y]; if (amb || !fits(x) || !fits(y)) { odd.add(v); continue; } }
        const n = (x === v.alt) + (!one && y === v.alt || one && (c === 23 || c >= 24) && x === v.alt ? 1 : 0); if (amb && (n === 2 || one && n)) { odd.add(v); continue; } if (n) hit(v, one ? 1 : n, one ? 'single' : ''); else checked.add(v); }
    };
    // the simulated person has random letters between named markers, which mean nothing here
    for (let i = 0; i < s.n; i++) if (!G.sample || s.rs[i]) row(s.rs[i], s.ch[i], s.pos[i], s.gt[i] >> 3, s.gt[i] & 7);
    for (const e of extra) row(...e);
    return done(0);
    function done(cov) {
      const by = {}; for (const h of hits.values()) (by[h.v.gene] ??= []).push(h); const out = [], carrier = [];
      for (const g in by) for (const h of by[g]) { const { v, n } = h, m = v.moi, x = v.c === 23, two = by[g].reduce((t, k) => t + k.n, 0) >= 2; let kind;
        if (m === 'AR') kind = n === 2 ? 'both' : two ? 'pair' : 'carrier'; else if (m === 'XL' || x) kind = n === 2 || h.why === 'single' || male ? 'affects' : 'xcarrier'; else if (m === 'MT') kind = 'affects'; else if (m === 'RD') kind = n === 2 ? 'both' : 'carrier'; else if (m === 'AB' || m === 'U') kind = 'maybe'; else kind = 'affects';
        const trust = G.vcf ? 'seq' : n === 2 && v.ppm < 1000 && m !== 'XL' ? 'poor' : v.ppm < 10 ? 'poor' : v.ppm < 100 ? 'fair' : 'good'; const r = { ...v, n, kind, trust, how: h.why }; (kind === 'carrier' || kind === 'xcarrier' ? carrier : out).push(r); }
      const rank = { good: 0, seq: 0, fair: 1, poor: 2 }, srt = (a, b) => rank[a.trust] - rank[b.trust] || b.ppm - a.ppm; const genes = {}; for (const v of checked) genes[v.gene] = (genes[v.gene] || 0) + 1;
      return { affects: out.sort(srt), carrier: carrier.sort(srt), checked: G.vcf ? (G.blocks ? cov + hits.size : 0) : checked.size, total: I.list.length, genes, unclear: odd.size, geneTotal: I.genes };
    }
  }

  class Reader {
    constructor() {
      this.s = new Store(); this.kind = ''; this.tail = ''; this.head = []; this.byRs = {}; this.at = [{}, {}]; this.blocks = false; this.filtered = 0; this.lines = 0; this.build = 0; this.hap = {}; this.hapSeen = {}; this.raw = []; this.cov = [0, 0]; this.last = [0, 0];
      this.pos = [new Map(), new Map()]; this.sites = [{}, {}];
      for (const id in V) for (const j of [0, 1]) { const c = chrNum(V[id][0]), p = V[id][1 + j]; this.pos[j].set(c * 3e8 + p, id); (this.sites[j][c] ??= []).push([p, id]); }
      for (const j of [0, 1]) for (const c in this.sites[j]) this.sites[j][c].sort((a, b) => a[0] - b[0]);
    }
    push(text) { const L = (this.tail + text).split('\n'); this.tail = L.pop(); for (const l of L) this.line(l.endsWith('\r') ? l.slice(0, -1) : l); if (this.tail.length > 5e7) throw Error('This does not look like a genotype file.'); }
    note(rs, c, p, al) {
      if (V['rs' + rs]) this.byRs['rs' + rs] = { al, c, p };
      for (const j of [0, 1]) { const id = this.pos[j].get(c * 3e8 + p); if (id) this.at[j][id] = al; }
    }
    line(l) {
      if (!l) return; this.lines++;
      if (l[0] === '#') {
        if (l.startsWith('##fileformat=VCF')) this.kind = 'VCF';
        if (/GRCh38|hg38|length=248956422/.test(l)) this.build = 38; else if (/GRCh37|hg19|b37|length=249250621|build ?37/i.test(l)) this.build = 37;
        if (this.head.length < 60) this.head.push(l); return;
      }
      if (this.kind === 'VCF') return this.vcf(l);
      if (this.lines < 3 && (l[0] === '>' || l[0] === '@')) throw Error('This is raw sequence (FASTA or FASTQ). It needs variant calling first; upload the resulting VCF.');
      const f = l.replace(/"/g, '').split(l.includes('\t') ? '\t' : l.includes(',') ? ',' : /\s+/); if (f.length < 4) return;
      const c = chrNum(f[1].trim()), p = +f[2]; if (!c || !(p > 0)) return;
      if (!this.kind) this.kind = f.length >= 5 ? 'AncestryDNA style' : l.includes('\t') ? '23andMe style' : 'MyHeritage / FamilyTreeDNA style';
      const g = (f.length >= 5 ? f[3] + f[4] : f[3]).trim().toUpperCase(), a = Math.max(0, LET.indexOf(g[0])), b = g.length > 1 ? Math.max(0, LET.indexOf(g[1])) : 7;
      const rs = /^rs\d+$/.test(f[0]) ? +f[0].slice(2) : 0;
      this.s.add(rs, c, p, a, a ? b : 0);
      if (a && b) this.note(rs, c, p, b === 7 ? [LET[a]] : [LET[a], LET[b]]);
    }
    vcf(l) {
      const f = l.split('\t'); if (f.length < 10) { if (f.length >= 5) throw Error('This VCF has no sample column, so it holds no genotypes.'); return; }
      const c = chrNum(f[0]); if (!c) return; const p = +f[1];
      if (f[6] !== 'PASS' && f[6] !== '.' && f[6] !== '') { this.filtered++; return; }
      const gi = f[8].split(':').indexOf('GT'); if (gi < 0) return;
      const g = f[9].split(':')[gi].split(/[|/]/); if (g[0] === '.' || g[1] === '.') return;
      const al = [f[3], ...f[4].split(',')], ref = g.every(x => x === '0');
      const end = /(?:^|;)END=(\d+)/.exec(f[7]);
      if (IDX && !(ref && end)) { const k = c * 3e8 + p; if (IDX.at[0].has(k) || IDX.at[1].has(k)) this.raw.push([c, p, f[3].toUpperCase(), al.slice(1).map(x => x.toUpperCase()), g]); }
      if (ref && end) {
        if (IDX) for (const j of [0, 1]) { const A = IDX.byChr[j][c]; if (!A) continue; let lo = 0, hi = A.length; while (lo < hi) { const m = lo + hi >> 1; A[m] < p ? lo = m + 1 : hi = m; } while (lo < A.length && A[lo] <= +end[1]) { this.cov[j]++; lo++; } }
        this.blocks = true; if (c >= 24) { this.hapSeen[c] = 1; for (const q of hapSites[c]) if (q[0] >= p && q[0] <= +end[1]) this.hap[c + ':' + q[0]] = q; }
        for (const j of [0, 1]) { const S = this.sites[j][c] || []; for (const [q, id] of S) if (q >= p && q <= +end[1]) { const r = V[id][3 + j]; this.at[j][id] = [r, r]; } }
        return;
      }
      const long = Math.max(...al.map(x => x[0] === '<' ? 0 : x.length)), snv = long === 1;
      const code = i => { const x = al[i]; return !x || x[0] === '<' || x === '*' ? 0 : snv ? LET.indexOf(x.toUpperCase()) : x.length === long ? 6 : 5; };
      const a = Math.max(0, code(+g[0])), b = g.length > 1 ? Math.max(0, code(+g[1])) : 7, rs = /^rs\d+/.test(f[2]) ? parseInt(f[2].slice(2)) : 0;
      this.s.add(rs, c, p, a, b);
      // An indel sharing a position with a known single-letter site is a different variant, so only note single letters
      if (snv && a && b) this.note(rs, c, p, b === 7 ? [LET[a]] : [LET[a], LET[b]]);
    }
    finish() {
      if (this.tail) { this.line(this.tail); this.tail = ''; }
      if (!this.s.n) throw Error('No genotypes found. Supported: 23andMe, AncestryDNA, MyHeritage, FamilyTreeDNA and VCF files, plain, .gz or .zip.');
      let v = [0, 0];
      for (const id in this.byRs) for (const j of [0, 1]) if (this.byRs[id].p === V[id][1 + j]) v[j]++;
      if (v[0] + v[1] < 5) v = [0, 1].map(j => Object.entries(this.at[j]).filter(([id, a]) => a.every(x => V[id][5].includes(x))).length);
      const known = v[0] + v[1] >= 5, j = known ? (v[1] > v[0] ? 1 : 0) : this.build === 38 ? 1 : 0;
      const calls = {}; let misfit = 0;
      for (const id in V) { const raw = this.byRs[id]?.al || (known || this.build ? this.at[j][id] : null), al = fix(raw, V[id][5]); if (raw && !al) misfit++; if (al) calls[id] = { al }; }
      return { store: this.s, calls, kind: this.kind + (this.blocks ? ' (with reference blocks)' : ''), vcf: this.kind === 'VCF', blocks: this.blocks, build: 37 + j, filtered: this.filtered, misfit, posHit: v[j], posAll: Object.keys(this.byRs).length, hap: this.hap, raw: this.raw, covered: this.cov[j] };
    }
  }
  // Puts a call on the forward strand; anything that still does not fit is treated as untested
  function fix(al, pair) { if (!al) return null; if (al.every(x => pair.includes(x))) return al; if (COMP[pair[0]] === pair[1]) return null; const c = al.map(x => COMP[x]); return c.every(x => x && pair.includes(x)) ? c : null; }

  async function readFile(file, progress) {
    const r = new Reader(), dec = new TextDecoder(), magic = new Uint8Array(await file.slice(0, 4).arrayBuffer());
    if (magic[0] === 0x42 && magic[1] === 0x41 && magic[2] === 0x4d || /\.(bam|cram)$/i.test(file.name)) throw Error('BAM and CRAM files hold raw reads. Upload the VCF made from them instead.');
    if (magic[0] === 0xff && magic[1] === 0xfe) throw Error('This file was saved as Unicode text by another program. Download the original again, or save it as plain UTF-8 text.');
    let err = null, picked = false; const text = (d, last) => { if (!err) try { r.push(dec.decode(d, { stream: !last })); } catch (e) { err = e; } };
    let sink = d => text(d), end = () => {};
    if (magic[0] === 0x1f && magic[1] === 0x8b) { const z = new fflate.Gunzip(d => text(d)); sink = d => z.push(d); end = () => { try { z.push(new Uint8Array(0), true); } catch (e) { throw Error('The compressed file is incomplete. Download it again and retry.'); } }; }
    else if (magic[0] === 0x50 && magic[1] === 0x4b) {
      const z = new fflate.Unzip(f => { if (picked || !/\.(txt|csv|tsv|vcf)$/i.test(f.name) || /__MACOSX|readme/i.test(f.name)) return; picked = true; f.ondata = (e, d) => { if (e) err = e; else text(d); }; f.start(); });
      z.register(fflate.UnzipInflate); sink = d => z.push(d); end = () => { z.push(new Uint8Array(0), true); if (!picked) throw Error('No genome text file inside this zip.'); };
    }
    const rd = file.stream().getReader(); let done = 0, t = Date.now();
    for (;;) { const x = await rd.read(); if (x.done) break; for (let i = 0; i < x.value.length; i += 262144) { sink(x.value.subarray(i, i + 262144)); if (err) throw err; if (Date.now() - t > 60) { progress?.((done + i) / file.size, r.s.n); await new Promise(q => setTimeout(q)); t = Date.now(); } } done += x.value.length; }
    end(); if (err) throw err;
    return Object.assign(r.finish(), { name: file.name });
  }

  // The letters someone on a given branch would show, as [rs, chromosome, position, letters]
  function lineage(which, name) {
    const T = L[which], on = new Set(); for (let n = name; n; n = T.find(x => x[0] === n)[1]) on.add(n); const st = {};
    for (const [n, , ms] of T) for (const m of ms) { const p = which === 'Y' ? m[2] : m[0], from = which === 'Y' ? m[4] : m[1], to = which === 'Y' ? m[5] : m[2]; st[p] ??= [which === 'Y' ? m[1] : 0, from]; if (on.has(n)) st[p][1] = to; }
    return Object.entries(st).map(([p, [rs, l]]) => [rs, which === 'Y' ? 24 : 25, +p, [l]]);
  }

  const freq = (id, al, mix) => { const v = V[id]; if (!v?.[6]) return null; const p = v[6].reduce((s, f, i) => s + f * mix[i], 0); return v[5][1] === al ? p : 1 - p; };
  const count = (G, id, al) => { const c = G.calls[id]; return c ? c.al.filter(x => x === al).length * (c.al.length === 1 && V[id][0] !== 'X' ? 2 : 1) : null; };

  function stats(G) {
    const s = G.store, ch = Array.from({ length: 26 }, () => ({ n: 0, het: 0, called: 0 })), bins = LEN.map(l => Array.from({ length: Math.ceil(l * 1e6 / BIN) }, () => [0, 0])), geno = {}, runs = [];
    let ord = null; for (let i = 1; i < s.n; i++) if (s.ch[i] < s.ch[i - 1] && s.ch[i - 1] <= 22 && s.ch[i] || s.ch[i] === s.ch[i - 1] && s.pos[i] < s.pos[i - 1]) { ord = Uint32Array.from({ length: s.n }, (_, k) => k).sort((a, b) => s.ch[a] - s.ch[b] || s.pos[a] - s.pos[b]); break; }
    let called = 0, het = 0, ti = 0, tv = 0, c0 = 0, st = 0, last = 0, k = 0; const close = () => { if (c0 && c0 <= 22 && k >= 100 && last - st >= 4e6) runs.push([c0, st, last, k]); };
    for (let q = 0; q < s.n; q++) {
      const i = ord ? ord[q] : q, c = s.ch[i], p = s.pos[i], a = s.gt[i] >> 3, b = s.gt[i] & 7, C = ch[c]; C.n++; if (!a || !b) continue; C.called++; called++;
      const h = b !== 7 && a !== b, B = bins[c]?.[p / BIN | 0]; if (B) { B[0]++; if (h) B[1]++; }
      if (h) { C.het++; if (c <= 22) het++; if (a < 5 && b < 5) { const x = a < b ? a * 8 + b : b * 8 + a; x === 11 || x === 20 ? ti++ : tv++; } }
      if (a < 5 && (b < 5 || b === 7)) { const g = b === 7 ? LET[a] + LET[a] : LET[Math.min(a, b)] + LET[Math.max(a, b)]; geno[g] = (geno[g] || 0) + 1; }
      if (c !== c0 || p - last > 1e6 || h) { close(); c0 = c; st = p; k = 0; if (h) { last = p; continue; } } last = p; k++;
    }
    close();
    const auto = ch.slice(1, 23).reduce((n, x) => n + x.called, 0), X = ch[23], xh = X.called ? X.het / X.called : 0;
    return { ch, bins, geno, runs, called, total: s.n, hetRate: auto ? het / auto : 0, titv: tv ? ti / tv : 0, froh: runs.reduce((n, r) => n + r[2] - r[1], 0) / 2881e6, x: X.called < 100 ? 'Not enough X markers' : xh > .1 ? 'Two different X copies (typical XX)' : xh < .05 ? 'One X copy (typical XY)' : 'Unclear' };
  }

  // Independent markers only (at least 500 kb apart), ancestry-informative ones first
  const panel = (() => { const out = []; const near = {}; for (const id of [...K.aim, ...Object.keys(V)]) { const v = V[id]; if (!v[6] || K.px?.[id] || out.length >= 1400 || !(+v[0] > 0) || near[v[0]]?.some(p => Math.abs(p - v[1]) < 5e5)) continue; (near[v[0]] ??= []).push(v[1]); out.push(id); } return out; })();
  function em(ids, G) {
    let q = [.2, .2, .2, .2, .2]; const obs = ids.map(id => [V[id][6].map(f => Math.min(.995, Math.max(.005, f))), count(G, id, V[id][5][1])]);
    for (let t = 0; t < 150; t++) { const n = [0, 0, 0, 0, 0]; for (const [f, d] of obs) { let a = 0, b = 0; for (let k = 0; k < 5; k++) { a += q[k] * f[k]; b += q[k] * (1 - f[k]); } for (let k = 0; k < 5; k++) n[k] += d * q[k] * f[k] / a + (2 - d) * q[k] * (1 - f[k]) / b; } const s = n[0] + n[1] + n[2] + n[3] + n[4]; q = n.map(x => x / s); }
    return q;
  }
  const rng = s => () => { s |= 0; s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
  function ancestry(G) {
    const ids = panel.filter(id => G.calls[id] && G.calls[id].al.length === 2); if (ids.length < 60) return { n: ids.length, q: null, mix: [.2, .2, .2, .2, .2] };
    const q = em(ids, G), r = rng(7), boot = Array.from({ length: 40 }, () => em(ids.map(() => ids[r() * ids.length | 0]), G));
    const range = q.map((_, k) => { const s = boot.map(b => b[k]).sort((a, b) => a - b); return [s[2], s[37]]; });
    // Principal axes of the five reference groups, with this genome placed on them
    const M = ids.map(id => { const f = V[id][6], m = f.reduce((a, b) => a + b) / 5; return [f.map(x => x - m), count(G, id, V[id][5][1]) / 2 - m]; });
    const gram = POPS.map((_, a) => POPS.map((_, b) => M.reduce((s, m) => s + m[0][a] * m[0][b], 0))), axes = [];
    for (let e = 0; e < 2; e++) { let v = [1, .3, -.7, .5, -.2], l = 0; for (let t = 0; t < 300; t++) { const w = gram.map(r => r.reduce((s, x, i) => s + x * v[i], 0)); l = Math.hypot(...w); v = w.map(x => x / l); } axes.push([v, l]); for (let a = 0; a < 5; a++) for (let b = 0; b < 5; b++) gram[a][b] -= l * v[a] * v[b]; }
    const refs = POPS.map((_, k) => axes.map(([v, l]) => v[k] * Math.sqrt(l))), you = axes.map(([v, l]) => M.reduce((s, m) => s + m[1] * m[0].reduce((t, x, i) => t + x * v[i], 0), 0) / Math.sqrt(l));
    return { n: ids.length, q, mix: q, range, refs, you };
  }

  const erf = x => { const t = 1 / (1 + .3275911 * Math.abs(x)), y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - .284496736) * t + .254829592) * t * Math.exp(-x * x); return x < 0 ? -y : y; };
  const cdf = z => .5 * (1 + erf(z / Math.SQRT2)), probit = p => { let a = -5, b = 5; for (let i = 0; i < 40; i++) { const m = (a + b) / 2; cdf(m) < p ? a = m : b = m; } return a; };
  // Stand-ins: K.X[marker] lists linked markers as [rsid, correlation between the two last letters in AFR, AMR, EAS, EUR, SAS].
  // The best one in the file is used, and its weight shrinks with the link, so a weak link adds little.
  function standIn(G, id, al, w, mix) {
    let best = null; for (const [x, r] of K.X?.[id] || []) { if (!G.calls[x] || !V[x]?.[6]) continue; const c = r.reduce((s, q, i) => s + q * mix[i], 0); if (c * c >= .5 && (!best || Math.abs(c) > Math.abs(best[1]))) best = [x, c]; }
    if (!best) return null; const [x, c] = best, t = freq(id, al, mix), a = V[x][5][1], q = freq(x, a, mix); if (!(q > .001 && q < .999)) return null;
    const k = w * c * (al === V[id][5][1] ? 1 : -1) * Math.sqrt(t * (1 - t) / (q * (1 - q))); return { x, a, q, w: k, r2: c * c, d: count(G, x, a) };
  }
  // Larger published scores, read by place (GRCh37). Used when the file holds at least nine tenths of a score's weight
  let B = null; const bin = t => typeof Buffer !== 'undefined' ? new Uint8Array(Buffer.from(t, 'base64')) : Uint8Array.from(atob(t), c => c.charCodeAt(0));
  function loadBig(D) {
    const m = bin(D.mk), fr = bin(D.fr), PAIR = ['AC', 'AG', 'CA', 'CT', 'GA', 'GT', 'TC', 'TG'], n = fr.length / 5, ch = new Uint8Array(n), pos = new Int32Array(n), al = new Uint8Array(n), at = new Map(); let i = 0, j = 0, c = 0, p = 0;
    const vi = b => { let v = 0, s = 0, x; do { x = b[i++]; v |= (x & 127) << s; s += 7; } while (x & 128); return v; };
    while (i < m.length) { let a = m[i++]; if (a === 255) { c = vi(m); p = 0; a = m[i++]; } p += vi(m); ch[j] = c; pos[j] = p; al[j] = a; at.set(c * 3e8 + p, j); j++; }
    const S = {}; for (const k in D.S) { const b = bin(D.S[k].w), ix = new Int32Array(D.S[k].n), w = new Int16Array(D.S[k].n); i = 0; let q = 0; for (let t = 0; t < ix.length; t++) { q += vi(b); ix[t] = q; w[t] = b[i] | b[i + 1] << 8; i += 2; } S[k] = { ...D.S[k], ix, w }; } B = { ch, pos, al, fr, at, S, PAIR };
  }
  function bigRead(G) {
    if (G.big) return G.big; const s = G.store, d = new Int8Array(B.ch.length).fill(3), rs = new Int32Array(B.ch.length);
    for (let i = 0; i < s.n; i++) { if (s.ch[i] > 22) continue; const j = B.at.get(s.ch[i] * 3e8 + s.pos[i]); if (j === undefined) continue; const a = LET[s.gt[i] >> 3], b = LET[s.gt[i] & 7], P = B.PAIR[B.al[j]]; if (!P.includes(a) || !P.includes(b) || (s.gt[i] & 7) > 4) continue; d[j] = (a === P[1]) + (b === P[1]); rs[j] = s.rs[i]; }
    return G.big = { d, rs };
  }
  function bigScore(G, key, mix) {
    const D = B?.S[key]; if (!D || G.build !== 37 || G.sample) return null; const { d, rs } = bigRead(G); let sum = 0, all = 0, got = 0, n = 0; const parts = [];
    const m = D.m.reduce((s, x, q) => s + x * mix[q], 0), sd = Math.sqrt(D.sd.reduce((s, x, q) => s + mix[q] * (x * x + (D.m[q] - m) ** 2), 0)), u = 1 / sd;
    for (let t = 0; t < D.ix.length; t++) { const j = D.ix[t], w = D.w[t]; let f = 0; for (let q = 0; q < 5; q++) f += B.fr[j * 5 + q] / 250 * mix[q]; const v = 2 * f * (1 - f) * w * w; all += v; if (d[j] === 3) { sum += 2 * f * w; continue; } got += v; n++; sum += d[j] * w; parts.push({ id: rs[j] ? 'rs' + rs[j] : B.ch[j] + ':' + B.pos[j], ch: B.ch[j], pos: B.pos[j], al: B.PAIR[B.al[j]][1], d: d[j], w: w * u, avg: 2 * f, diff: (d[j] - 2 * f) * w * u }); }
    if (got < all * .9) return null; const z = (sum - m) / sd; let pc = 100 * cdf(z); if (D.q) { const Q = D.q; let i = Q.findIndex(x => x > z); pc = i < 0 ? 99.7 : i === 0 ? .3 : (i - 1 + (z - Q[i - 1]) / (Q[i] - Q[i - 1] || 1)) * 2.5; }
    const pct = Math.min(99.99, Math.max(.01, pc)); parts.sort((a, b) => Math.abs(b.diff) - Math.abs(a.diff));
    return { key, n, via: 0, fit: got / all, of: D.n, ok: true, sum: sum * u, mean: m * u, diff: z, sd: 1, z, zb: probit(pct / 100), bent: !!D.q, pct, parts, big: D };
  }
  function score(G, key, mix) {
    const L = bigScore(G, key, mix); if (L) return L;
    let sum = 0, mean = 0, va = 0, all = 0, n = 0, via = 0; const parts = [], P = K.P[key], big = [];
    for (const [id, al, w] of P) { const p = freq(id, al, mix), v = 2 * p * (1 - p) * w * w, d = G.calls[id]?.est ? null : count(G, id, al); all += v; if (d == null) { const s = standIn(G, id, al, w, mix); if (!s) continue; const u = 2 * s.q * (1 - s.q) * s.w * s.w; n++; via++; sum += s.d * s.w; mean += 2 * s.q * s.w; va += u; big.push([u, s.q, s.w, s.d]); parts.push({ id: s.x, al: s.a, d: s.d, w: s.w, avg: 2 * s.q, diff: (s.d - 2 * s.q) * s.w, via: id, r2: s.r2 }); continue; } n++; sum += d * w; mean += 2 * p * w; va += v; big.push([v, p, w, d]); parts.push({ id, al, d, w, avg: 2 * p, diff: (d - 2 * p) * w }); }
    const sd = Math.sqrt(va), z = sd ? (sum - mean) / sd : 0; parts.sort((a, b) => Math.abs(b.diff) - Math.abs(a.diff));
    // The five strongest markers are counted out exactly, the rest follow a bell curve; ties count half
    big.sort((a, b) => b[0] - a[0]); const top = big.slice(0, 5), rs = Math.sqrt(Math.max(0, va - top.reduce((t, x) => t + x[0], 0))); let D = [[1, 0]];
    for (const [, p, w] of top) D = D.flatMap(([q, x]) => [[q * (1 - p) ** 2, x - 2 * p * w], [q * 2 * p * (1 - p), x + (1 - 2 * p) * w], [q * p * p, x + (2 - 2 * p) * w]]);
    const g = sum - mean, exact = D.reduce((t, [q, x]) => t + q * (rs > 1e-9 ? cdf((g - x) / rs) : g > x + 1e-9 ? 1 : g < x - 1e-9 ? 0 : .5), 0), pct = sd ? 100 * Math.min(.9999, Math.max(.0001, exact)) : 50;
    return { key, n, via, fit: all ? va / all : 0, of: P.length, ok: n >= Math.min(3, P.length) && va >= all * .45, sum, mean, diff: g, sd, z, zb: probit(pct / 100), bent: Math.abs(pct - 100 * cdf(z)) > 3, pct, parts };
  }

  // Letters D or I at one place, for the few well-known deletions home tests report that way
  function indel(G, c, p37, p38) { const s = G.store, p = G.build === 38 ? p38 : p37; for (let i = 0; i < s.n; i++) if (s.ch[i] === c && Math.abs(s.pos[i] - p) <= 6) { const a = s.gt[i] >> 3, b = s.gt[i] & 7; if (a > 4 && b > 4 && b < 7) return LET[a] + LET[b]; } return null; }
  const oDel = G => { const d = indel(G, 9, 136132908, 133257521); return d && [...d].filter(x => x === 'D').length; };

  // Which of 26 smaller reference groups explains these letters best, and how sure that is
  function nearest(G) {
    if (!K.F) return null; const T = K.P26, ids = Object.keys(K.F).filter(i => G.calls[i]?.al.length === 2); if (ids.length < 400) return null; const n = ids.length, k = T.length, M = new Float32Array(n * k);
    ids.forEach((id, r) => { const d = count(G, id, V[id][5][1]), F = K.F[id]; for (let t = 0; t < k; t++) { let x = F.charCodeAt(t) - 35; if (F[t] === '[') x = 57; const p = (x / 90 * 200 + 1) / 202; M[r * k + t] = d * Math.log(p) + (2 - d) * Math.log(1 - p); } });
    const win = Array(k).fill(0), R = rng(11), tot = new Float64Array(k); for (let r = 0; r < n; r++) for (let t = 0; t < k; t++) tot[t] += M[r * k + t];
    for (let b = 0; b < 100; b++) { const S = new Float64Array(k); for (let j = 0; j < n; j++) { const r = (R() * n | 0) * k; for (let t = 0; t < k; t++) S[t] += M[r + t]; } win[S.indexOf(Math.max(...S))]++; }
    return Object.assign(T.map((p, t) => ({ p, ll: tot[t], share: win[t] / 100 })).sort((a, b) => b.share - a.share || b.ll - a.ll), { n });
  }

  // Shared DNA between two files, with the KING method (Manichaikul 2010), which needs no population frequencies
  function kin(A, B) {
    const idx = new Map(), a = A.store, b = B.store, same = A.build === B.build; for (let i = 0; i < a.n; i++) if (a.ch[i] >= 1 && a.ch[i] <= 22) { if (a.rs[i]) idx.set(a.rs[i], i); else if (same) idx.set(-(a.ch[i] * 3e8 + a.pos[i]), i); }
    let n = 0, hh = 0, i0 = 0, ha = 0, hb = 0; const G1 = (s, i) => { const x = s.gt[i] >> 3, y = s.gt[i] & 7; return x && y && x < 5 && y < 5 ? [x, y] : null; };
    for (let j = 0; j < b.n; j++) { if (b.ch[j] < 1 || b.ch[j] > 22) continue; const i = (b.rs[j] ? idx.get(b.rs[j]) : undefined) ?? (same ? idx.get(-(b.ch[j] * 3e8 + b.pos[j])) : undefined); if (i === undefined) continue; const x = G1(a, i); let y = G1(b, j); if (!x || !y) continue;
      const set = new Set([...x, ...y]); if (set.size > 2) { y = y.map(z => 5 - z); if (new Set([...x, ...y]).size > 2) continue; } else if (set.size === 2 && [...set].reduce((p, q) => p + q) === 5) continue;
      n++; const p = x[0] !== x[1], q = y[0] !== y[1]; if (p) ha++; if (q) hb++; if (p && q) hh++; else if (!p && !q && x[0] !== y[0]) i0++; }
    const m = Math.min(ha, hb) || 1, phi = (hh - 2 * i0) / (2 * m) + .5 - (ha + hb) / (4 * m), z = i0 / (n || 1);
    const [label, text] = phi > .354 ? ['Same person or identical twins', 'The two files match almost everywhere.'] : phi > .177 ? z < .003 ? ['Parent and child', 'You share one copy at practically every marker, the sign of a parent and child.'] : ['Full siblings', 'You share about half of your DNA, in the pattern typical of brothers and sisters.'] : phi > .0884 ? ['Close relatives', 'About a quarter shared. Typical of half-siblings, grandparents, or an aunt or uncle.'] : phi > .0442 ? ['Distant relatives', 'About an eighth shared, typical of first cousins.'] : ['Not closely related', 'No sign of a link closer than first cousins.'];
    return { n, phi, z, label, text };
  }

  // Walks each family tree and keeps the branch with the most matching steps
  function family(G, which, assumeRef) {
    const s = G.store, c = which === 'Y' ? 24 : 25, at = {}, byRs = {}; let n = 0;
    for (let i = 0; i < s.n; i++) if (s.ch[i] === c) { const a = s.gt[i] >> 3, b = s.gt[i] & 7; if (!a || a > 4 || b !== 7 && b !== a) continue; n++; at[s.pos[i]] = LET[a]; if (s.rs[i]) byRs[s.rs[i]] = LET[a]; }
    for (const k in G.hap || {}) { const [cc, p] = k.split(':'), q = G.hap[k]; if (+cc === c && (!q[2] || q[2] === G.build)) { at[p] ??= q[1]; n++; } }
    const fill = assumeRef && n > 0, tree = L[which], res = {}; let best = null, tested = 0;
    const read = m => which === 'Y' ? byRs[m[1]] ?? at[G.build === 38 ? m[3] : m[2]] ?? (fill ? m[G.build === 38 ? 7 : 6] : null) : at[m[0]] ?? (fill ? L.mtRef[m[0]] : null);
    for (const [name, parent, marks] of tree) {
      const up = res[parent] || { score: 0, path: [], yes: 0, no: 0 }; let yes = 0, no = 0; const seen = [];
      for (const m of marks) { const l = read(m), [from, to] = which === 'Y' ? [m[4], m[5]] : [m[1], m[2]], label = which === 'Y' ? m[0] : from + m[0] + to; if (l === to) { yes++; seen.push([label, 1]); } else if (l === from) { no++; seen.push([label, 0]); } }
      tested += yes + no; const o = res[name] = { name, score: up.score + yes - 1.5 * no, yes: up.yes + yes, no: up.no + no, path: [...up.path, { name, seen }] };
      if (yes > no && (!best || o.score > best.score)) best = o;
    }
    return { n, tested, best: best && best.yes >= 2 ? best : null };
  }

  // Plain checks on the file itself: [state, title, detail]
  function check(G, S) {
    const o = [], add = (st, t, d) => o.push([st, t, d]), pct = x => (x * 100).toFixed(x < .1 ? 1 : 0) + '%', nm = n => n.toLocaleString('en-US');
    add('ok', 'File type', `${G.kind}, positions on GRCh${G.build}`);
    const few = G.vcf ? 1e5 : 3e5; add(G.sample || S.total >= few ? 'ok' : 'warn', 'Number of markers', G.sample ? `${nm(S.total)}, a small simulated set` : S.total >= few ? `${nm(S.total)}, as expected${G.vcf ? '' : ' for a home test. That is a chip reading chosen spots, not a full genome, even if the file name says "Full"'}` : `Only ${nm(S.total)}. Consumer files usually hold 500,000 or more, so this one may be cut short or be a partial export.`);
    const miss = 1 - S.called / S.total; add(miss < .05 ? 'ok' : 'warn', 'Unread markers', miss < .05 ? `${pct(miss)}, which is normal` : `${pct(miss)}. Over 5% suggests a weak sample, so treat rare findings with extra care.`);
    const known = Object.keys(G.calls).filter(i => !G.calls[i].assumed && !G.calls[i].est && !K.px?.[i]).length, all = Object.keys(V).filter(i => !K.px?.[i]).length, kc = known / all; add(kc > .5 || G.vcf ? 'ok' : kc > .2 ? 'note' : 'warn', 'Markers this app uses', `${nm(known)} of ${nm(all)} read from the file${kc <= .5 && !G.vcf ? '. Each company tests a different set, so some results will be missing' : ''}`);
    if (!G.sample && !G.vcf && G.posAll >= 5) { const r = G.posHit / G.posAll; add(r > .8 ? 'ok' : 'note', 'Positions', r > .8 ? 'They match the reference genome' : 'They do not match the current reference, so this may be an older file. Markers were matched by rsID, but the chromosome map may be slightly off.'); }
    if (!G.sample) { const m = G.misfit / Math.max(1, G.misfit + known); add(m < .02 ? 'ok' : 'warn', 'Letters', m < .02 ? 'They fit the known variants' : `${pct(m)} do not fit the known variants. The file may be damaged or changed by another tool.`); }
    const gone = []; for (let c = 1; c <= 22; c++) if (!S.ch[c].called) gone.push(c); add(gone.length ? 'warn' : 'ok', 'Chromosomes', gone.length ? `No data for ${gone.join(', ')}` : 'All 22 numbered chromosomes are present');
    if (!G.vcf) add(S.hetRate > .1 && S.hetRate < .45 ? 'ok' : 'warn', 'Two-letter balance', S.hetRate > .1 && S.hetRate < .45 ? `${pct(S.hetRate)} of markers have two different letters, within the usual range` : `${pct(S.hetRate)} of markers have two different letters, which is unusual. The sample may be mixed or the file incomplete.`);
    return o;
  }

  function sample() {
    const r = rng(20), s = new Store(), all = [], calls = {}, set = { rs4244285: 1, rs9923231: 1, rs1800562: 1, rs4149056: 1, rs12913832: 1, rs4988235: 1, rs762551: 0, rs3892097: 1, rs28929474: 0, rs1050828: 0, rs429358: 1, rs7412: 0 };
    for (const id in V) { const v = V[id], f = v[6]?.[3]; if (f == null || K.px?.[id]) continue; const d = id in set ? set[id] : (r() < f) + (r() < f), a = v[5]; const al = v[0] === 'X' ? [a[d ? 1 : 0]] : d === 0 ? [a[0], a[0]] : d === 1 ? [a[0], a[1]] : [a[1], a[1]]; calls[id] = { al }; all.push([+id.slice(2), chrNum(v[0]), v[1], al]); }
    const pairs = ['AG', 'CT', 'AG', 'CT', 'AC', 'GT'];
    for (let c = 1; c <= 23; c++) for (let p = 9e5 + r() * 3e4; p < LEN[c] * 1e6; p += 2e4 + r() * 5e4) { const a = pairs[r() * 6 | 0], f = .05 + r() * .45, quiet = c === 5 && p > 98e6 && p < 109e6 || c === 12 && p > 61e6 && p < 67e6, x = r() < f ? 1 : 0, y = quiet ? x : r() < f ? 1 : 0; all.push([0, c, p | 0, r() < .006 ? ['-', '-'] : c === 23 ? [a[x]] : [a[x], a[y]]]); }
    for (let p = 28e5; p < 285e5; p += 3e4 + r() * 6e4) if (p < 101e5 || p > 135e5) all.push([0, 24, p | 0, [pairs[r() * 6 | 0][0]]]);
    all.push(...lineage('Y', 'R1b-L21'), ...lineage('MT', 'J1'));
    all.sort((a, b) => a[1] - b[1] || a[2] - b[2]); for (const [rs, c, p, al] of all) s.add(rs, c, p, LET.indexOf(al[0]), al.length > 1 ? LET.indexOf(al[1]) : 7);
    return { store: s, calls, kind: 'Simulated', build: 37, vcf: false, filtered: 0, name: 'Sample genome', sample: true };
  }
  // Results that rest on one untested marker: read a closely linked marker instead (r2 of at least .7 in this person's mix, .85 for the one medicine gene) and flag it
  function fill(G, mix) {
    for (const id in G.calls) if (G.calls[id].est) delete G.calls[id];
    for (const id in K.O || {}) { if (G.calls[id] || !V[id]) continue; let best = null;
      for (const [x, r] of K.O[id]) { const k = G.calls[x]; if (!k || k.assumed || k.est || k.al.length !== 2) continue; const c = r.reduce((s, q, i) => s + q * mix[i], 0); if (c * c >= (id === 'rs3745274' ? .85 : .7) && (!best || Math.abs(c) > Math.abs(best[1]))) best = [x, c]; }
      if (!best) continue; const [x, c] = best, n = count(G, x, V[x][5][1]), d = c > 0 ? n : 2 - n; G.calls[id] = { al: [0, 1].map(i => V[id][5][i < d ? 1 : 0]), est: x, r2: c * c }; }
  }
  // A variants-only VCF leaves out sites that match the reference; optionally fill those in
  function assume(G, on) { for (const id in G.calls) if (G.calls[id].assumed) delete G.calls[id]; if (on) for (const id in V) if (!G.calls[id] && V[id][0] !== 'X') { const r = V[id][G.build === 38 ? 4 : 3]; if (V[id][5].includes(r)) G.calls[id] = { al: [r, r], assumed: true }; } }
  return { V, POPS, LEN, BIN, Reader, readFile, stats, ancestry, score, sample, family, loadScan, loadBig, scan, ready, scanList, geneCount, sampleScan, indel, oDel, nearest, kin, count, lineage, check, Store, count, freq, assume, fill, rng };
})();
if (typeof module !== 'undefined') module.exports = Engine;
