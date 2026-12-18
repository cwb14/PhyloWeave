// Your own features as tracks: BED and GFF3 text to features in 0-based, half-open coordinates
// (BED's own convention; GFF3 counts from 1 and includes the end, so its start loses 1).

const NUMBER = /^\d+$/;
const PART = /^(cds|exon)$/i, SMALL = /^(cds|exon|intron|utr|five_prime_utr|three_prime_utr|start_codon|stop_codon)$/i;

const lines = text => String(text).split(/\r?\n/);

// "bed", "gff3", or null when the file is neither. The name decides; else the first line of data.
export function sniff(fileName, text) {
  const name = String(fileName).toLowerCase().replace(/\.gz$/, "");
  if (name.endsWith(".bed")) return "bed";
  if (name.endsWith(".gff3") || name.endsWith(".gff")) return "gff3";
  if (name.endsWith(".gtf")) return null;
  for (const line of lines(String(text).slice(0, 200000))) {
    if (line.startsWith("##gff-version")) return "gff3";
    if (!line.trim() || line.startsWith("#") || /^(track|browser)\b/.test(line)) continue;
    const tab = line.split("\t");
    if (tab.length >= 8 && NUMBER.test(tab[3]) && NUMBER.test(tab[4])) return /^\s*\w+ "/.test(tab[8] ?? "") ? null : "gff3";
    const any = line.trim().split(/\s+/);
    return any.length >= 3 && NUMBER.test(any[1]) && NUMBER.test(any[2]) ? "bed" : null;
  }
  return null;
}

// BED: columns 1-3 are needed; 4 name, 6 strand, 9 color and 10-12 blocks are used when there.
// A color of 0 or 0,0,0 is what tools write for "no color", so it is taken as none.
export function parseBED(text) {
  const features = [];
  let skipped = 0;
  for (const line of lines(text)) {
    if (!line.trim() || line.startsWith("#") || /^(track|browser)\b/.test(line)) continue;
    const c = line.includes("\t") ? line.split("\t") : line.trim().split(/\s+/);
    if (c.length < 3 || !NUMBER.test(c[1]) || !NUMBER.test(c[2]) || +c[1] > +c[2]) { skipped++; continue; }
    const start = +c[1], end = +c[2], name = c[3] && c[3] !== "." ? c[3] : "";
    let color = null, parts = null;
    const rgb = /^(\d+),(\d+),(\d+)$/.exec(c[8] ?? "");
    if (rgb && rgb.slice(1).some(v => +v > 0) && rgb.slice(1).every(v => +v < 256))
      color = "#" + rgb.slice(1).map(v => (+v).toString(16).padStart(2, "0")).join("");
    if (c.length >= 12 && NUMBER.test(c[9])) {
      const sizes = c[10].split(",").filter(Boolean).map(Number), starts = c[11].split(",").filter(Boolean).map(Number);
      if (sizes.length === +c[9] && starts.length === +c[9] && sizes.length > 1 && [...sizes, ...starts].every(Number.isFinite))
        parts = starts.map((s, k) => [start + s, start + s + sizes[k]]).sort((a, b) => a[0] - b[0]);
    }
    features.push({ seq: c[0], start, end, strand: c[5] === "+" || c[5] === "-" ? c[5] : ".", name, names: name ? [name] : [], type: "", color, parts });
  }
  return { features, skipped };
}

function attributes(text) {
  const out = {};
  for (const pair of String(text ?? "").split(";")) {
    const eq = pair.indexOf("=");
    if (eq < 1) continue;
    let value = pair.slice(eq + 1).trim();
    try { value = decodeURIComponent(value); } catch { /* keep it as written */ }
    out[pair.slice(0, eq).trim()] = value;
  }
  return out;
}

function union(list) {
  const out = [];
  for (const [s, e] of [...list].sort((a, b) => a[0] - b[0] || a[1] - b[1])) {
    const last = out[out.length - 1];
    if (last && s <= last[1]) last[1] = Math.max(last[1], e); else out.push([s, e]);
  }
  return out;
}

// GFF3: lines joined by Parent are one feature, named and typed by its top line; its CDS lines
// (or exon lines when it has no CDS) become its parts. Lines without Parent that share an ID are
// one feature in several pieces. Reading stops at ##FASTA.
export function parseGFF3(text) {
  const recs = [], byId = new Map();
  let skipped = 0;
  for (const line of lines(text)) {
    if (line.startsWith("##FASTA") || line.startsWith(">")) break;
    if (!line.trim() || line.startsWith("#")) continue;
    const c = line.split("\t");
    if (c.length < 8 || !NUMBER.test(c[3]) || !NUMBER.test(c[4]) || +c[3] < 1 || +c[3] > +c[4]) { skipped++; continue; }
    const a = attributes(c[8]);
    const rec = { seq: c[0], type: c[2], start: +c[3] - 1, end: +c[4], strand: c[6] === "+" || c[6] === "-" ? c[6] : ".",
                  id: a.ID ?? "", name: a.Name ?? "", parents: a.Parent ? a.Parent.split(",") : [], kids: [], more: [] };
    recs.push(rec);
    if (rec.id && !byId.has(rec.id)) byId.set(rec.id, rec);
  }
  const tops = [];
  for (const r of recs) {
    let root = r, steps = 0, parent;
    while (steps++ < 20 && (parent = root.parents.map(p => byId.get(p)).find(p => p && p !== root))) root = parent;
    if (root !== r) root.kids.push(r);
    else if (r.id && byId.get(r.id) !== r) byId.get(r.id).more.push(r);      // another piece of a feature already seen
    else tops.push(r);
  }
  const features = tops.filter(r => !r.parents.some(p => byId.get(p) && byId.get(p) !== r)).map(r => {
    const same = r.kids.filter(k => k.seq === r.seq), pieces = [r, ...r.more.filter(m => m.seq === r.seq)];
    const cds = same.filter(k => /^cds$/i.test(k.type)), exons = same.filter(k => PART.test(k.type));
    let parts = union((cds.length ? cds : exons).map(k => [k.start, k.end]));
    if (!parts.length && pieces.length > 1) parts = union(pieces.map(p => [p.start, p.end]));
    const start = Math.min(...pieces.map(p => p.start)), end = Math.max(...pieces.map(p => p.end));
    const names = [r.id, r.name, ...same.filter(k => !SMALL.test(k.type)).flatMap(k => [k.id, k.name])].filter(Boolean);
    return { seq: r.seq, start, end, strand: r.strand, name: r.name || r.id, names: [...new Set(names)], type: r.type, color: null,
             parts: parts.length > 1 ? parts : null };
  });
  return { features, skipped };
}

export function readFeatures(format, text) {
  return format === "bed" ? parseBED(text) : parseGFF3(text);
}

// The genomes that have at least one of the features' sequences.
export function genomesFor(features, meta) {
  const used = new Set(features.map(f => f.seq));
  return meta.genomes.filter(g => g.seqs.some(([name]) => used.has(name))).map(g => g.id);
}

// A row for each feature (answers in the order given): overlapping features get different rows,
// features that only touch share one.
export function stack(features) {
  const order = features.map((_, k) => k).sort((a, b) => features[a].start - features[b].start || features[a].end - features[b].end);
  const ends = [], rows = new Array(features.length);
  for (const k of order) {
    let r = ends.findIndex(e => e <= features[k].start);
    if (r < 0) r = ends.length;
    ends[r] = features[k].end;
    rows[k] = r;
  }
  return rows;
}
