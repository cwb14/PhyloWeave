// A finished run in memory: genes of every genome, the pairs between them, and search.
// Genes of a genome are numbered along the genome; that number is the gene everywhere else.
import { parseRegion } from "./coords.mjs";
import { readFeatures } from "./tracks.mjs";
import { stack } from "./tracks.mjs";

export const TRACK_COLORS = ["#4d5562", "#7b3294", "#8c510a", "#01665e", "#c51b7d", "#35978f", "#bf812d", "#2166ac"];

export const CODE = 16777216;            // a gene of any genome as one number: genome * CODE + gene

export class Run {
  constructor(meta, getChunk) {
    this.meta = meta;
    this.getChunk = getChunk;
    this.genomes = meta.genomes.map((g, k) => ({ ...g, k, cols: null, ranges: [], seqIndex: new Map() }));
    this.byId = new Map(this.genomes.map(g => [g.id, g]));
    this.byName = new Map();
    this.byProt = new Map();
    this.cache = new Map();
    this.tracks = [];
    this.trackSerial = 0;
    // a short stamp of what this file holds, so that a view code made with another run is noticed
    let h = 2166136261;
    for (const ch of meta.genomes.map(g => `${g.id}:${g.n}`).join(",")) h = Math.imul(h ^ ch.charCodeAt(0), 16777619) >>> 0;
    this.stamp = h.toString(36);
  }

  // A track of one genome: features (0-based, half-open) get a row each so that overlapping
  // ones never share one, and their names become searchable. Returns the track's id.
  addTrack({ id, genome, label, features }) {
    const g = this.genome(genome), bySeq = new Map(), names = new Map(), types = [];
    let n = 0;
    features.forEach((f, k) => {
      f.k = k;
      if (!g.seqIndex.has(f.seq)) return;
      n++;
      if (!bySeq.has(f.seq)) bySeq.set(f.seq, { list: [] });
      bySeq.get(f.seq).list.push(f);
      if (f.type && !types.includes(f.type)) types.push(f.type);
      for (const name of f.names) {
        if (!names.has(name)) names.set(name, f);
        if (!names.has(name.toLowerCase())) names.set(name.toLowerCase(), f);
      }
    });
    for (const s of bySeq.values()) {
      s.list.sort((a, b) => a.start - b.start || a.end - b.end);
      stack(s.list).forEach((row, k) => { s.list[k].row = row; });
      s.reach = [];                                    // the farthest end among this feature and those before it
      s.list.forEach((f, k) => s.reach.push(Math.max(f.end, k ? s.reach[k - 1] : 0)));
    }
    const track = { id: id ?? "file:" + (++this.trackSerial), genome, label, features, bySeq, names, types, n, off: features.length - n,
                    color: TRACK_COLORS[this.tracks.length % TRACK_COLORS.length] };
    this.tracks.push(track);
    return track.id;
  }

  removeTrack(id) {
    this.tracks = this.tracks.filter(t => t.id !== id);
  }

  // The tracks that were saved in this file when it was built (phyloweave view --track).
  async loadTracks() {
    for (const t of this.meta.tracks) {
      const c = await this.getChunk(t.chunk);
      if (c) this.addTrack({ id: t.chunk, genome: c.genome, label: c.label, features: readFeatures(c.format, c.text).features });
    }
  }

  // Features of a track that overlap seq:start-end (0-based, half-open), left to right.
  featuresIn(track, seq, start, end) {
    const s = track.bySeq.get(seq), out = [];
    if (!s) return out;
    let lo = 0, hi = s.list.length;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (s.reach[mid] > start) hi = mid; else lo = mid + 1; }
    for (let k = lo; k < s.list.length && s.list[k].start < end; k++) if (s.list[k].end > start) out.push(s.list[k]);
    return out;
  }

  async init() {
    for (const g of this.genomes) {
      const c = await this.getChunk("genes:" + g.id);
      g.cols = c;
      g.seqs.forEach(([name], i) => { g.seqIndex.set(name, i); g.ranges.push([0, 0]); });
      let at = 0;
      // Gene models can overlap (a long one may span several short ones), so "the first gene
      // that reaches past x" needs the farthest end among each gene and those before it.
      g.reach = new Float64Array(c.seq.length);
      for (let s = 0; s < g.seqs.length; s++) {     // genes are sorted by sequence, then start
        const lo = at;
        for (; at < c.seq.length && c.seq[at] === s; at++) g.reach[at] = Math.max(c.end[at], at > lo ? g.reach[at - 1] : 0);
        g.ranges[s] = [lo, at];
      }
      for (let i = 0; i < c.name.length; i++) {
        this.byName.set(c.name[i], g.k * CODE + i);
        if (!c.prot[i]) continue;
        for (const p of c.prot[i].split(",")) {
          const key = p.toLowerCase(), list = this.byProt.get(key);
          if (list) list.push(g.k * CODE + i); else this.byProt.set(key, [g.k * CODE + i]);
        }
      }
    }
  }

  genome(id) { return this.byId.get(id); }

  gene(gid, i) {
    const g = this.byId.get(gid), c = g.cols, start = c.start[i], ex = c.ex[i];
    const exons = ex ? ex.reduce((out, v, k) => (k % 2 ? out[out.length - 1].push(start + v) : out.push([start + v]), out), []) : null;
    return { genome: gid, i, name: c.name[i], seq: g.seqs[c.seq[i]][0], start, end: c.end[i],
             strand: c.strand[i], kind: c.kind[i], prots: c.prot[i] ? c.prot[i].split(",") : [], exons };
  }

  place(code) {
    const g = this.genomes[Math.floor(code / CODE)], i = code % CODE, c = g.cols;
    return { genome: g.id, seq: g.seqs[c.seq[i]][0], start: c.start[i], end: c.end[i], gene: i,
             label: `${c.name[i]} (${g.label})` };
  }

  // What the text in the Find box means. kind: gene, region, feature, choose or none.
  find(text, topId) {
    text = String(text ?? "").trim();
    const top = this.byId.get(topId) ?? this.genomes[0];
    const none = message => ({ kind: "none", message });
    if (!text) return none("Type a gene, a protein name, or a region such as chr1:1-100,000.");
    if (this.byName.has(text)) return { kind: "gene", ...this.place(this.byName.get(text)), choices: [] };
    const hits = this.byProt.get(text.toLowerCase());
    if (hits) {
      const leads = code => { const g = this.genomes[Math.floor(code / CODE)];
                              return g.cols.prot[code % CODE].split(",")[0].toLowerCase() === text.toLowerCase(); };
      const best = list => [...list].sort((a, b) => leads(b) - leads(a) || a - b);
      const mine = best(hits.filter(code => Math.floor(code / CODE) === top.k));
      if (mine.length)
        return { kind: "gene", ...this.place(mine[0]), choices: mine.slice(1).map(c => this.place(c)) };
      const choices = this.genomes.map(g => best(hits.filter(code => Math.floor(code / CODE) === g.k))[0])
        .filter(code => code !== undefined).map(c => this.place(c));
      return { kind: "choose", choices,
               message: `No gene of ${top.label} matched ${text}. Genomes with a gene that did:` };
    }
    const region = parseRegion(text);
    if (region) {
      const have = this.genomes.filter(g => g.seqIndex.has(region.seq));
      const at = g => ({ genome: g.id, seq: region.seq, start: region.start,
                         end: Math.min(region.end, g.seqs[g.seqIndex.get(region.seq)][1]), gene: null,
                         label: `${region.seq} of ${g.label}` });
      if (!have.length) return none(`No genome of this run has a sequence called ${region.seq}.`);
      if (have.includes(top)) return { kind: "region", ...at(top), choices: [] };
      if (have.length === 1) return { kind: "region", ...at(have[0]), choices: [] };
      return { kind: "choose", choices: have.map(at),
               message: `${top.label} has no sequence called ${region.seq}. Genomes that do:` };
    }
    for (const t of this.tracks) {
      const f = t.names.get(text) ?? t.names.get(text.toLowerCase());
      if (f) return { kind: "feature", genome: t.genome, seq: f.seq, start: f.start, end: f.end, gene: null,
                      choices: [], label: `${text} (${t.label})` };
    }
    if (this.genomes.some(g => g.seqIndex.has(text)))
      return none(`To open part of ${text}, give a region such as ${text}:1-100,000.`);
    return none(`Nothing called "${text}" in this run: no gene, protein, sequence or track feature.`);
  }

  // The genes to show for a region: those it holds, widened evenly to at least minGenes.
  window(gid, seq, start, end, minGenes = 41) {
    const g = this.byId.get(gid), c = g.cols, [lo, hi] = g.ranges[g.seqIndex.get(seq)];
    if (lo === hi) return { genome: gid, seq, i0: lo, i1: lo - 1, mark: { start, end },
                            message: `PhyloWeave found no gene on ${seq}.` };
    const firstFrom = x => { let a = lo, b = hi; while (a < b) { const m = (a + b) >> 1; if (c.start[m] < x) a = m + 1; else b = m; } return a; };
    let i0 = lo;                                    // the first gene that reaches past `start`
    for (let b = hi; i0 < b;) { const m = (i0 + b) >> 1; if (g.reach[m] > start) b = m; else i0 = m + 1; }
    let i1 = firstFrom(end) - 1, message = null;
    const held = i1 - i0 + 1;
    if (held <= 0) { i1 = i0 - 1; message = "There is no gene in this region; these are the nearest."; }
    const need = minGenes - Math.max(0, held);
    if (need > 0) {
      i0 -= Math.ceil(need / 2); i1 += Math.floor(need / 2);
      if (i0 < lo) { i1 += lo - i0; i0 = lo; }
      if (i1 > hi - 1) { i0 = Math.max(lo, i0 - (i1 - hi + 1)); i1 = hi - 1; }
    }
    return { genome: gid, seq, i0, i1, mark: need > 0 ? { start, end } : null, message };
  }

  // The genes of `to` paired with each gene of `from`: Map(gene -> [{i, ks, block}]).
  // from === to gives a genome's own duplicated copies.
  async partners(from, to) {
    const key = from + "|" + to;
    if (this.cache.has(key)) return this.cache.get(key);
    const fwd = new Map(), back = new Map();
    const add = (map, x, y, ks, block) => { const l = map.get(x); const p = { i: y, ks: ks < 0 ? null : ks / 1000, block };
                                             if (l) l.push(p); else map.set(x, [p]); };
    if (from === to) {
      const c = await this.getChunk("dups:" + from);
      if (c) for (let n = 0; n < c.a.length; n++) {
        add(fwd, c.a[n], c.b[n], c.ks[n], c.block[n]);
        add(fwd, c.b[n], c.a[n], c.ks[n], c.block[n]);
      }
      this.cache.set(key, fwd);
      return fwd;
    }
    let c = await this.getChunk(`pairs:${from}.vs.${to}`), flip = false;
    if (!c) { c = await this.getChunk(`pairs:${to}.vs.${from}`); flip = true; }
    if (c) for (let n = 0; n < c.a.length; n++) {
      const x = flip ? c.b[n] : c.a[n], y = flip ? c.a[n] : c.b[n];
      add(fwd, x, y, c.ks[n], c.block[n]);
      add(back, y, x, c.ks[n], c.block[n]);
    }
    this.cache.set(key, fwd);
    this.cache.set(to + "|" + from, back);
    return fwd;
  }
}
