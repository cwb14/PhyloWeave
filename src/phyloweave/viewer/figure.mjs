// The figure: a view (what to show and how) and a run give a list of drawing items in points.
// Nothing here touches the browser, so the page, the SVG file and the PDF all draw the same items.
import { textWidth } from "./metrics.mjs";
import { parseNewick, prune, arrange, tips } from "./tree.mjs";
import { findRows, anchors, ribbons } from "./regions.mjs";
import { LINK, GENES } from "./regions.mjs";
import { formatSpan } from "./coords.mjs";
import { formatRegion } from "./coords.mjs";
import { CODE } from "./run.mjs";
import { TRACK_COLORS } from "./run.mjs";

export const INK = "#1b1f24", GRAY = "#c6cad0", MUTED = "#6b7280", NEUTRAL = "#8a9099";
export const RAMP = ["#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#CC79A7"];
export const ELSEWHERE = ["#BFA3EC", "#42208A"];           // one hue that RAMP does not have
export const VIRIDIS = ["#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"];
export const KIND = { s: "#0072B2", t: "#D55E00", d: "#E69F00", 1: GRAY, "?": GRAY };
export const KIND_NAME = { s: "syntenic duplicate", t: "tandem duplicate", d: "dispersed duplicate", 1: "single copy", "?": "kind not known" };
export const WIDTHS_MM = [89, 120, 180];

const PT = 72 / 25.4;
const H = 6, PITCH = 22, GROUP_GAP = 4, TOP_PAD = 18, M = 4, TREE_W = 30;
const F_NAME = 7, F_ROW = 6, F_KEY = 6, F_LABEL = 6.5;
const DENSE = 300;                                        // more narrow features than this in one track row block are merged
const TICK = 1.4;                                         // a gene narrower than this is a tick, not an arrow
const SHADES = 32;                                        // colors of a ramp used for ticks, so that ticks of one color are one shape
const LIFT = 8;                                           // one level of gene names above another
const LANE = 8.5;                                         // from one line of overlapping genes to the next
const TH = 4, T_PITCH = 5.5, T_TOP = 9, T_GAP = 1.5;      // track features: height, row pitch, first row below the genes, between tracks
const f = v => String(Math.round(v * 100) / 100);

export function ramp(stops, t) {
  t = Math.max(0, Math.min(1, Number.isFinite(t) ? t : 0)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(t)), u = t - i;
  const c = k => Math.round(parseInt(stops[i].slice(1 + 2 * k, 3 + 2 * k), 16) * (1 - u) +
                            parseInt(stops[i + 1].slice(1 + 2 * k, 3 + 2 * k), 16) * u);
  return "#" + [0, 1, 2].map(k => c(k).toString(16).padStart(2, "0")).join("");
}

// The view for what Find returned: the window, its rows, and the settings carried over.
export async function newView(run, hit, old = {}) {
  const w = run.window(hit.genome, hit.seq, hit.start, hit.end, GENES);
  const rows = w.i1 >= w.i0 ? await findRows(run, { genome: hit.genome, seq: hit.seq, i0: w.i0, i1: w.i1 }) : [];
  return {
    top: { genome: hit.genome, seq: hit.seq, start: hit.start, end: hit.end },
    mark: hit.kind === "gene" ? null : { start: hit.start, end: hit.end },
    focal: hit.gene != null ? run.gene(hit.genome, hit.gene).name : null,
    // a run of one genome is about its duplicated regions, so they start open
    rows, at: null, out: [], placed: [], open: run.genomes.length === 1 ? { [hit.genome]: true } : {}, hidden: old.hidden ?? [], swaps: old.swaps ?? [],
    spacing: old.spacing ?? "bp", color: old.color ?? "pos", zoom: 1, pan: 0,
    widthMm: old.widthMm ?? 180, labels: old.labels ?? {}, tracks: old.tracks ?? {},
    message: w.message ?? null, run: run.stamp,
  };
}

function arrow(x0, x1, y, fwd, h = H) {
  const w = x1 - x0, hd = Math.min(h * 0.45, w * 0.45), t = y - h / 2, b = y + h / 2;
  return fwd ? `M${f(x0)},${f(t)}H${f(x1 - hd)}L${f(x1)},${f(y)}L${f(x1 - hd)},${f(b)}H${f(x0)}Z`
             : `M${f(x1)},${f(t)}H${f(x0 + hd)}L${f(x0)},${f(y)}L${f(x0 + hd)},${f(b)}H${f(x1)}Z`;
}
// Text cut to a width, with an ellipsis when it does not fit.
function fit(s, size, width) {
  s = String(s);
  if (textWidth(s, size) <= width) return s;
  while (s.length > 1 && textWidth(s + "\u2026", size) > width) s = s.slice(0, -1);
  return s + "\u2026";
}
// Genes with no partner in the top row that are paired with a gene of another row on the page.
// Genes joined by such pairs, directly or through one another, are one group and share a color. A
// group with a member paired to a gene that goes with the top row takes that gene's place there
// (kin.t); any other group takes the place, from left to right, of its gene in the highest row that
// has one (kin.at, 0 to 1). Genes with no partner on the page get no kin.
async function kinship(run, drawn) {
  const of = new Map(), key = (k, i) => k * CODE + i, root = x => { while (of.get(x).up !== x) x = of.get(x).up = of.get(of.get(x).up).up; return x; };
  for (let j = 1; j < drawn.length; j++) for (let k = 0; k < j; k++) {
    const A = drawn[k], B = drawn[j], pairs = await run.partners(B.row.genome, A.row.genome);
    for (const [i, v] of B.geo) for (const p of pairs.get(i) ?? []) {
      const u = A.geo.get(p.i), x = key(k, p.i), y = key(j, i);
      if (!u || (u.a && v.a) || u === v) continue;
      for (const [w, z] of [[u, x], [v, y]]) if (!w.a && !of.has(z)) of.set(z, { up: z, v: w, k: z === x ? k : j, t: null });
      if (u.a || v.a) { const e = of.get(u.a ? y : x), from = u.a ? k : j; if (!e.t || from < e.t.from) e.t = { t: (u.a ?? v.a).t, from }; }
      else { const a = root(x), b = root(y); if (a !== b) of.get(Math.max(a, b)).up = Math.min(a, b); }       // the highest row's gene leads
    }
  }
  for (const [x, e] of of) {                               // the group's link to the top row nearest to it
    const lead = of.get(root(x));
    if (e.t && (!lead.t || e.t.from < lead.t.from)) lead.t = e.t;
  }
  for (const [x, e] of of) {
    const y = root(x), lead = of.get(y), d = drawn[lead.k], at = d.i1 > d.i0 ? (y % CODE - d.i0) / (d.i1 - d.i0) : 0.5;
    e.v.kin = lead.t ? { t: lead.t.t } : { at: d.dir < 0 ? 1 - at : at };
  }
}
const box = (x0, x1, y0, y1) => `M${f(x0)},${f(y0)}H${f(x1)}V${f(y1)}H${f(x0)}Z`;

export async function figure(view, run) {
  const W = view.widthMm * PT, items = [], inside = [];
  const fig = { w: W, h: 0, items, rows: [], groups: [], track: { x0: M, x1: W - M }, ksMax: null, genes: 0 };
  const text = (role, x, y, s, more = {}) => ({ t: "text", role, x, y, s: String(s), size: F_ROW, anchor: "start", fill: MUTED, ...more });
  if (!view.rows.length) {
    items.push(text("note", M, 14, view.message ?? "PhyloWeave found no gene here."));
    fig.h = 24;
    return fig;
  }
  const top = view.rows[0], tg = run.genome(top.genome), tc = tg.cols;

  // ---- which genomes, in which order, with which rows
  const have = new Map();
  for (const r of view.rows) { const l = have.get(r.genome); if (l) l.push(r); else have.set(r.genome, [r]); }
  const alone = view.rows.length === 1;
  const ids = run.genomes.map(g => g.id).filter(id => id === top.genome || (!alone && !view.hidden.includes(id)));
  let tree = run.meta.tree ? prune(parseNewick(run.meta.tree), new Set(ids)) : null;
  if (tree && !tree.ch.length) tree = null;
  if (tree) tree = arrange(tree, top.genome, view.swaps);
  const order = [...new Set([top.genome, ...(tree ? tips(tree) : []), ...ids])];
  const groups = order.map(id => {
    const all = have.get(id) ?? [];
    return { id, g: run.genome(id), all, shown: view.open[id] ? all : all.slice(0, 1) };
  });

  // ---- columns
  let LW = 0;
  for (const grp of groups) {
    LW = Math.max(LW, textWidth(grp.g.label, F_NAME));
    for (const r of grp.shown) LW = Math.max(LW, textWidth(`${r.seq} 000.00\u2013000.00 Mb`, F_ROW) + 6);
  }
  const tracksOf = id => run.tracks.filter(t => t.genome === id && !view.tracks?.[t.id]?.hide);
  const trackLabel = t => view.tracks?.[t.id]?.label || t.label;
  for (const grp of groups) if (grp.shown.length) for (const t of tracksOf(grp.id)) LW = Math.max(LW, textWidth(trackLabel(t), F_ROW));
  LW = Math.min(LW, 0.42 * W);
  const LX = M + (tree ? TREE_W + 5 : 3), X0 = LX + LW + 5, X1 = W - M, WT = X1 - X0, CX = X0 + WT / 2;
  fig.track = { x0: X0, x1: X1 };

  // ---- one scale for all rows
  const bp = view.spacing !== "order";
  const ppb = WT / Math.max(1, tc.end[top.i1] - tc.start[top.i0]), slot = WT / (top.i1 - top.i0 + 1);
  const topC = (tc.start[top.i0] + tc.end[top.i1]) / 2, topK = (top.i0 + top.i1) / 2;
  let focal = null;
  const code = view.focal ? run.byName.get(view.focal) : undefined;
  if (code !== undefined && Math.floor(code / CODE) === tg.k && tg.seqs[tc.seq[code % CODE]][0] === top.seq) focal = code % CODE;
  // where a gene of the top row lies before zoom and pan
  const topX = t => CX + top.dir * (bp ? ((tc.start[t] + tc.end[t]) / 2 - topC) * ppb : (t - topK) * slot);
  const fx = focal == null ? CX : topX(focal);
  const Z = view.zoom, shift = view.pan * WT;
  const place = x => fx + shift + Z * (x - fx), unplace = x => (x - fx - shift) / Z + fx;

  // the genes of the top row that the other rows line up with: the searched window, or after a
  // drag the stretch on screen
  const at = view.at ?? top, aim = focal != null && focal >= at.i0 && focal <= at.i1 ? focal : null;
  // the pan that leaves the top row where it is when gene t becomes the selected one, and the pan
  // that leaves the middle of the page where it is at another zoom
  fig.panFor = t => (place(topX(t)) - topX(t)) / WT;
  fig.panAt = zoom => (CX - fx - zoom / Z * (CX - fx - shift)) / WT;
  fig.focalShown = focal != null && place(fx) >= X0 && place(fx) <= X1;

  // ---- geometry of every row
  const drawn = [];
  let shownTop = top;
  let y = TOP_PAD;
  const placeholders = [];
  for (const [gi, grp] of groups.entries()) {
    if (gi) y += GROUP_GAP;
    grp.y = y;
    if (!grp.shown.length) { placeholders.push(grp); y += PITCH * 0.7; continue; }
    for (const row of grp.shown) {
      // a gene's gene "in the top row" is one the top row shows: the searched window, and
      // whatever more of the chromosome is on screen after panning or zooming out
      shownTop = drawn.length ? { ...top, i0: Math.min(at.i0, drawn[0].i0), i1: Math.max(at.i1, drawn[0].i1) } : top;
      const g = grp.g, c = g.cols, of = await anchors(run, shownTop, row);
      let ax = CX, cbp = topC, ck = topK;
      if (row.via !== "top") {
        // One gene is drawn right under its match: the copy of the selected gene, or the one whose
        // match is nearest to it. With no selected gene there, the typical pair: each pair asks for
        // the row to be shifted by some amount, and the pair with the median shift is taken, so a
        // gene that moved elsewhere does not pull its row off the page.
        const match = await anchors(run, { ...top, i0: at.i0, i1: at.i1 }, row), all = [];
        for (let i = row.i0; i <= row.i1; i++) {
          const a = match(i);
          if (a) all.push({ i, t: a.t, by: aim != null ? Math.abs(a.t - aim) : topX(a.t) - row.dir * (bp ? (c.start[i] + c.end[i]) / 2 * ppb : i * slot) });
        }
        all.sort((p, q) => p.by - q.by || p.i - q.i);
        const hit = all[aim != null ? 0 : (all.length - 1) >> 1];
        if (hit) { ax = topX(hit.t); cbp = (c.start[hit.i] + c.end[hit.i]) / 2; ck = hit.i; }
        else { cbp = (c.start[row.i0] + c.end[row.i1]) / 2; ck = (row.i0 + row.i1) / 2; }   // matches only off the screen
      }
      const dir = row.dir, [lo, hi] = g.ranges[g.seqIndex.get(row.seq)];
      const xBp = p => place(ax + dir * (p - cbp) * ppb), xK = k => place(ax + dir * (k - ck) * slot);
      let i0, i1;
      if (bp) {
        const a = cbp + dir * (unplace(X0) - ax) / ppb, b = cbp + dir * (unplace(X1) - ax) / ppb, eps = 1e-7 * Math.abs(b - a);
        const w = run.window(row.genome, row.seq, Math.min(a, b) + eps, Math.max(a, b) - eps, 0);
        i0 = w.i0; i1 = w.i1;
      } else {
        const a = ck + dir * (unplace(X0) - ax) / slot, b = ck + dir * (unplace(X1) - ax) / slot;
        i0 = Math.max(lo, Math.ceil(Math.min(a, b) - 0.36 + 1e-9));
        i1 = Math.min(hi - 1, Math.floor(Math.max(a, b) + 0.36 - 1e-9));
      }
      const geo = new Map();
      for (let i = i0; i <= i1; i++) {
        let a, b;
        if (bp) { a = xBp(c.start[i]); b = xBp(c.end[i]); }
        else { const xc = xK(i), hw = 0.36 * slot * Z; a = xc - hw; b = xc + hw; }
        geo.set(i, { x0: Math.min(a, b), x1: Math.max(a, b), fwd: (c.strand[i] === "+") === (dir > 0), a: of(i) });
      }
      // where a position of the sequence is drawn, and which stretch of it is on the page
      let xAt = xBp, from, to;
      if (bp) {
        const a = cbp + dir * (unplace(X0) - ax) / ppb, b = cbp + dir * (unplace(X1) - ax) / ppb;
        from = Math.max(0, Math.min(a, b)); to = Math.max(a, b);
      } else {
        // genes are evenly spaced, so a position is placed between the two gene edges it lies between
        const P = [], X = [];
        for (let i = Math.max(lo, i0 - 1); i <= Math.min(hi - 1, i1 + 1); i++) {
          const xc = xK(i), hw = 0.36 * slot * Z;
          P.push(Math.max(c.start[i], P[P.length - 1] ?? 0), Math.max(c.end[i], c.start[i], P[P.length - 1] ?? 0));
          X.push(xc - dir * hw, xc + dir * hw);
        }
        from = P[0] ?? 0; to = P[P.length - 1] ?? 0;
        xAt = p => {
          if (p <= from) return X[0];
          if (p >= to) return X[X.length - 1];
          let a = 0, b = P.length - 1;
          while (b - a > 1) { const m = (a + b) >> 1; if (P[m] <= p) a = m; else b = m; }
          return P[b] === P[a] ? X[a] : X[a] + (X[b] - X[a]) * (p - P[a]) / (P[b] - P[a]);
        };
      }
      // the line of the sequence: as far as the sequence goes, or to the edge of the page
      const cap = x => Math.max(X0 - 4, Math.min(X1 + 4, x)), reach = 0.36 * slot * Z + 3;
      const ends = bp ? [xBp(0), xBp(g.seqs[g.seqIndex.get(row.seq)][1])]
        : i1 >= i0 ? [i0 > lo ? -dir * 1e9 : xK(i0) - dir * reach, i1 < hi - 1 ? dir * 1e9 : xK(i1) + dir * reach] : null;
      const along = ends && [cap(Math.min(...ends)), cap(Math.max(...ends))];
      // zoomed out: when most genes of the top row are too narrow for an arrow, every gene of the
      // figure is drawn as a tick. The top row decides for all rows, so one figure has one look.
      let narrow = 0;
      for (const v of geo.values()) if (v.x1 - v.x0 < TICK) narrow++;
      const ticky = drawn.length ? drawn[0].ticky : geo.size > 60 && narrow > geo.size / 2;
      // Gene models that overlap on the sequence are drawn on separate lines, the first on the line
      // of the row (to scale only: evenly spaced genes and ticks never hide each other). The selected
      // gene's group and labeled genes are placed first, so they stay on the row's line.
      let lanes = 1;
      for (const v of geo.values()) v.lane = 0;
      if (bp && !ticky) {
        const kept = [], end = [];                 // per line: the genes placed first, and where the last other gene ends
        const first = i => (focal != null && geo.get(i).a?.t === focal) || !!view.labels[c.name[i]];
        const free = (l, i) => (kept[l] ?? []).every(j => c.start[i] >= c.end[j] || c.start[j] >= c.end[i]);
        for (const i of geo.keys()) if (first(i)) {
          let l = 0;
          while (!free(l, i)) l++;
          (kept[l] ??= []).push(i);
          geo.get(i).lane = l;
        }
        for (const i of geo.keys()) if (!first(i)) {          // in order of start
          let l = 0;
          while (c.start[i] < (end[l] ?? 0) || !free(l, i)) l++;
          end[l] = Math.max(end[l] ?? 0, c.end[i]);
          geo.get(i).lane = l;
        }
        lanes = Math.max(kept.length, end.length, 1);
      }
      const deep = (lanes - 1) * LANE;
      // names to write above this row's genes, each on the lowest level where it has room
      const tags = [], levels = [];
      for (const [i, v] of geo) {
        const mine = view.labels[c.name[i]]?.text, mid = (v.x0 + v.x1) / 2;
        const s = mine || (row.via === "top" && i === focal ? (c.prot[i] ? c.prot[i].split(",")[0] : c.name[i]) : null);
        if (!s || mid < X0 || mid > X1) continue;
        const size = mine ? F_LABEL : F_NAME, bold = !mine, shown = fit(s, size, WT - 2), w = textWidth(shown, size, { bold });
        tags.push({ role: mine ? "label" : "focal", s: shown, mid, w, size, bold, x: Math.min(X1 - w / 2, Math.max(X0 + w / 2, mid)) });
      }
      tags.sort((a, b) => a.x - b.x);
      for (const tag of tags) {
        let k = levels.findIndex(end => end + 2 <= tag.x - tag.w / 2);
        if (k < 0) k = levels.length;
        levels[k] = tag.x + tag.w / 2;
        tag.level = k;
      }
      const lift = Math.max(0, levels.length - 1) * LIFT + (levels.length && row.via !== "top" ? 4 : 0);
      y += lift;
      if (row === grp.shown[0]) grp.y = y;
      // tracks under the genes: one block of rows for each track of this genome
      const blocks = [];
      let below = 0;
      for (const track of tracksOf(row.genome)) {
        const feats = to > from ? run.featuresIn(track, row.seq, from, to) : [];
        const rows = feats.reduce((m, ft) => Math.max(m, ft.row + 1), 1);
        blocks.push({ track, feats, y: y + deep + T_TOP + below });
        below += rows * T_PITCH + T_GAP;
      }
      if (below) below += T_TOP - H / 2 - 0.8 - T_GAP + 1;      // so that ribbons start to curve just under the last track row
      below += deep;
      drawn.push({ row, grp, g, c, y, i0, i1, geo, xBp, xAt, dir, along, blocks, below, tags, ticky, first: row === grp.shown[0] });
      fig.rows.push({ genome: row.genome, seq: row.seq, i0, i1, dir, y, via: row.via, below, row: view.rows.indexOf(row), from, to, lanes });
      y += PITCH + below;
    }
  }

  // ---- colors
  let ksMax = 0;
  for (const d of drawn) for (const v of d.geo.values()) if (v.a && v.a.direct && v.a.ks != null && d.row.via !== "top") ksMax = Math.max(ksMax, v.a.ks);
  ksMax = Math.min(2, Math.max(0.1, Math.ceil(ksMax * 10 - 1e-9) / 10));
  fig.ksMax = ksMax;
  // the ramp runs over the stretch of the top row that is on screen, so it keeps its meaning
  // after panning and zooming; a gene whose gene lies off the page takes the color of that edge
  const seen = drawn[0] && drawn[0].i1 >= drawn[0].i0 ? drawn[0] : top, span = Math.max(1, seen.i1 - seen.i0);
  // the color a gene has by the "Color genes by" rule alone: a band of many genes takes this one,
  // so that selecting or coloring one gene never recolors the band of its whole block
  const plainOf = (d, i, v) => {
    if (view.color === "kind") return KIND[d.c.kind[i]] ?? GRAY;
    const shade = d.ticky ? x => Math.round(Math.max(0, Math.min(1, x)) * (SHADES - 1)) / (SHADES - 1) : x => x;
    if (view.color === "ks") return d.row.via === "top" ? NEUTRAL : v.a && v.a.direct && v.a.ks != null ? ramp(VIRIDIS, shade(v.a.ks / ksMax)) : GRAY;
    if (v.a || v.kin?.t != null) return ramp(RAMP, shade(((v.a ?? v.kin).t - seen.i0) / span));
    return v.kin ? ramp(ELSEWHERE, shade(v.kin.at)) : GRAY;
  };
  if (view.color === "pos") await kinship(run, drawn);
  for (const d of drawn) for (const [i, v] of d.geo) {
    v.plain = plainOf(d, i, v);
    v.fill = view.labels[d.c.name[i]]?.color ?? (view.color !== "kind" && v.a && focal != null && v.a.t === focal ? INK : v.plain);
  }

  // ---- ribbons between neighboring rows (under the genes)
  for (let k = 0; k + 1 < drawn.length; k++) {
    const A = drawn[k], B = drawn[k + 1];
    if (A.i1 < A.i0 || B.i1 < B.i0) continue;
    // a ribbon runs straight down behind the tracks of the upper row, then across to the lower row
    const y1 = A.y + H / 2 + 0.8, yb = y1 + A.below, y2 = B.y - H / 2 - 0.8, ym = (yb + y2) / 2;
    const list = await ribbons(run, { ...A.row, i0: A.i0, i1: A.i1 }, { ...B.row, i0: B.i0, i1: B.i1 }, shownTop);
    const rows = `${k}-${k + 1}`, kind = view.color === "kind";
    const link = (x0, x1, p, q) => `M${f(x0)},${f(yb)}C${f(x0)},${f(ym)} ${f(p)},${f(ym)} ${f(p)},${f(y2)}L${f(q)},${f(y2)}C${f(q)},${f(ym)} ${f(x1)},${f(ym)} ${f(x1)},${f(yb)}Z`;
    const one = (r, wide) => {                         // the ribbon of one gene pair
      const a = A.geo.get(r.a), b = B.geo.get(r.b), twist = a.fwd !== b.fwd;
      const grow = v => wide && v.x1 - v.x0 < 0.8 ? [(v.x0 + v.x1) / 2 - 0.4, (v.x0 + v.x1) / 2 + 0.4] : [v.x0, v.x1];
      const [a0, a1] = grow(a), [b0, b1] = grow(b);
      const grp = a.a ? a.a.t : b.a ? b.a.t : null, sel = focal != null && grp === focal;
      const fill = kind ? (sel ? INK : "#9aa1aa") : a.fill === GRAY ? b.fill : a.fill, fo = sel ? 0.55 : r.direct ? 0.32 : 0.14;
      // a pale stem joins the ribbon to a gene that has lines of genes or tracks between them
      const ya = y1 + a.lane * LANE, yt = y2 + b.lane * LANE;
      if (yb - ya > 1) inside.push({ t: "path", stem: true, grp, y0: ya, y1: yb, d: box(a0, a1, ya, yb), fill, fo: fo * 0.3 });
      if (b.lane) inside.push({ t: "path", stem: true, grp, y0: y2, y1: yt, d: box(b0, b1, y2, yt), fill, fo: fo * 0.3 });
      inside.push({ t: "path", ribbon: true, direct: r.direct, twist, grp, rows, pair: [r.a, r.b], y0: yb, y1: y2, fill, fo, d: link(a0, a1, twist ? b1 : b0, twist ? b0 : b1) });
    };
    if (!A.ticky && !B.ticky) { for (const r of list) one(r, false); continue; }
    // zoomed out: one band for each syntenic block (pairs PhyloWeave did not put in a block are
    // joined into a band while they stay within the linking distance in both rows)
    const sets = new Map(), loose = [];
    for (const r of list.sort((u, v) => u.a - v.a || u.b - v.b)) {
      if (r.direct && r.block > 0) { const s = sets.get(r.block); if (s) s.push(r); else sets.set(r.block, [r]); continue; }
      const s = loose.slice(-8).find(l => l[0].direct === r.direct && Math.abs(r.a - l[l.length - 1].a) <= LINK && Math.abs(r.b - l[l.length - 1].b) <= LINK);
      if (s) s.push(r); else loose.push([r]);
    }
    for (const [block, s] of [...[...sets].map(([id, s]) => [id, s]), ...loose.map(s => [null, s])].sort((u, v) => u[1][0].a - v[1][0].a)) {
      const ga = s.map(r => A.geo.get(r.a)), gb = s.map(r => B.geo.get(r.b)), mid = v => (v.x0 + v.x1) / 2;
      const ma = ga.reduce((n, v) => n + mid(v), 0) / s.length, mb = gb.reduce((n, v) => n + mid(v), 0) / s.length;
      const cov = s.reduce((n, _, m) => n + (mid(ga[m]) - ma) * (mid(gb[m]) - mb), 0);
      const twist = s.length > 1 && cov !== 0 ? cov < 0 : ga[0].fwd !== gb[0].fwd;
      const a0 = Math.min(...ga.map(v => v.x0)), a1 = Math.max(...ga.map(v => v.x1)), b0 = Math.min(...gb.map(v => v.x0)), b1 = Math.max(...gb.map(v => v.x1));
      const middle = ga[s.length >> 1], fill = kind ? "#9aa1aa" : middle.plain === GRAY ? gb[s.length >> 1].plain : middle.plain, fo = s[0].direct ? 0.32 : 0.14;
      const tip = `${s.length.toLocaleString("en-US")} gene pair${s.length > 1 ? "s" : ""}` + (block ? ` \u00b7 syntenic block ${block}` : "");
      if (A.below) inside.push({ t: "path", stem: true, y0: y1, y1: yb, d: box(a0, a1, y1, yb), fill, fo: fo * 0.3 });
      inside.push({ t: "path", band: true, direct: s[0].direct, block, n: s.length, twist, rows, y0: yb, y1: y2, fill, fo, tip, d: link(a0, a1, twist ? b1 : b0, twist ? b0 : b1) });
    }
    if (focal != null) for (const r of list) {         // the selected gene stays traceable through the bands
      const a = A.geo.get(r.a), b = B.geo.get(r.b);
      if ((a.a ? a.a.t : b.a ? b.a.t : null) === focal) one(r, true);
    }
  }

  // ---- the typed region, the chromosomes, the genes
  for (const d of drawn) {
    const { c, y: row_y, geo } = d;
    if (d.row.via === "top" && view.mark) {
      let a, b;
      if (bp) { a = d.xBp(view.mark.start); b = d.xBp(view.mark.end); }
      else {
        const inside_ = [...geo.entries()].filter(([i]) => c.end[i] > view.mark.start && c.start[i] < view.mark.end).map(([, v]) => v);
        if (inside_.length) { a = Math.min(...inside_.map(v => v.x0)); b = Math.max(...inside_.map(v => v.x1)); }
      }
      if (a !== undefined)
        inside.push({ t: "path", role: "mark", d: box(Math.min(a, b), Math.max(a, b), row_y - H / 2 - 2.5, row_y + H / 2 + 2.5),
                      fill: "#000", fo: 0.07, x0: Math.min(a, b), x1: Math.max(a, b) });
    }
    if (d.along && d.along[1] - d.along[0] > 0.5)
      inside.push({ t: "path", role: "chromosome", stroke: "#9aa1aa", sw: 0.5, d: `M${f(d.along[0])},${f(row_y)}H${f(d.along[1])}` });
    const ticks = new Map();
    for (const [i, v] of geo) {
      const id = `${d.row.genome}:${i}`, grp = v.a ? v.a.t : null, w = v.x1 - v.x0, ex = c.ex[i];
      const ry = row_y + v.lane * LANE, base = { t: "path", gene: id, grp, x0: v.x0, x1: v.x1, lane: v.lane };
      if (d.ticky && !(focal != null && grp === focal) && !view.labels[c.name[i]]) {
        // every gene is still drawn, as its own tick; ticks of one color share one shape
        const mid = (v.x0 + v.x1) / 2, hw = Math.max(w, 0.5) / 2, e = ticks.get(v.fill) ?? { d: "", n: 0 };
        e.d += box(mid - hw, mid + hw, ry - H / 2, ry + H / 2);
        e.n++;
        ticks.set(v.fill, e);
        continue;
      }
      if (bp && w >= 28 && ex && ex.length > 2) {
        inside.push({ ...base, d: arrow(v.x0, v.x1, ry, v.fwd), fill: v.fill, fo: 0.16, stroke: v.fill, sw: 0.4 });
        for (let e = 0; e < ex.length; e += 2) {
          const a = d.xBp(c.start[i] + ex[e]), b = d.xBp(c.start[i] + ex[e + 1]);
          inside.push({ t: "path", part: "exon", gene: id, grp, x0: Math.min(a, b), x1: Math.max(a, b),
                        d: box(Math.min(a, b), Math.max(a, b), ry - H / 2 + 1, ry + H / 2 - 1), fill: v.fill });
        }
      } else if (w < TICK) {
        const mid = (v.x0 + v.x1) / 2, hw = Math.max(w, d.ticky ? 0.9 : 0.5) / 2;
        inside.push({ ...base, d: box(mid - hw, mid + hw, ry - H / 2, ry + H / 2), fill: v.fill });
      } else {
        inside.push({ ...base, d: arrow(v.x0, v.x1, ry, v.fwd), fill: v.fill, stroke: "#fff", sw: 0.25 });
      }
    }
    for (const [fill, e] of ticks) inside.push({ t: "path", ticks: true, n: e.n, d: e.d, fill });
    // names above the genes: a tick from the gene, the name over it, higher where names would collide
    for (const tag of d.tags) {
      const up = 3 + tag.level * LIFT;
      inside.push({ t: "path", role: tag.role === "focal" ? "focal" : "tick", d: `M${f(tag.mid)},${f(row_y - H / 2 - 1)}v${f(-up)}`, stroke: INK, sw: tag.role === "focal" ? 0.5 : 0.35 });
      inside.push(text(tag.role, tag.x, row_y - H / 2 - 2.2 - up, tag.s, { size: tag.size, anchor: "middle", bold: tag.bold, fill: INK }));
    }
  }

  // ---- your tracks: every feature on its own, in the row it was given
  const typeKey = new Map();
  for (const d of drawn) for (const blk of d.blocks) {
    const t = blk.track, mine = view.tracks?.[t.id]?.color, byType = !mine && t.types.length > 1;
    const typeColor = type => TRACK_COLORS[Math.min(Math.max(0, t.types.indexOf(type)), TRACK_COLORS.length - 1)];
    // when very many features are too narrow to tell apart, those of one color are one shape, and
    // those on the same spot one mark; every feature is still counted
    const dense = blk.feats.reduce((n, ft) => n + (Math.abs(d.xAt(ft.end) - d.xAt(ft.start)) < 0.5 ? 1 : 0), 0) > DENSE, marks = new Map();
    for (const ft of blk.feats) {
      const a = d.xAt(ft.start), b = d.xAt(ft.end), x0 = Math.min(a, b), x1 = Math.max(a, b), w = x1 - x0;
      if (!bp && w === 0) continue;                    // beyond the first or last gene drawn
      const yc = blk.y + ft.row * T_PITCH + TH / 2, y0 = yc - TH / 2, y1 = yc + TH / 2;
      const fill = ft.color ?? mine ?? (byType ? typeColor(ft.type) : t.color);
      if (byType) typeKey.set(typeColor(ft.type) + ft.type, [typeColor(ft.type), t.types.indexOf(ft.type) >= TRACK_COLORS.length - 1 ? "other types" : ft.type]);
      if (dense && w < 0.5) {
        const mid = (x0 + x1) / 2, e = marks.get(fill) ?? { d: "", n: 0, at: new Set() }, spot = ft.row * 1e6 + Math.round(mid * 4);
        if (!e.at.has(spot)) { e.at.add(spot); e.d += box(mid - 0.25, mid + 0.25, y0, y1); }
        e.n++;
        marks.set(fill, e);
        continue;
      }
      const gap = Math.min(0.2, w * 0.15), p0 = x0 + gap, p1 = x1 - gap, fwd = ft.strand === "." ? null : (ft.strand === "+") === (d.dir > 0);
      const base = { t: "path", feat: `${t.id}:${ft.k}`, x0, x1, y0, y1,
                     tip: [ft.name || ft.type || "feature", ft.type && ft.name ? ft.type : null, formatRegion(ft.seq, ft.start, ft.end), ft.strand === "." ? null : ft.strand].filter(Boolean).join(" \u00b7 ") };
      const shape = (q0, q1) => fwd == null || q1 - q0 < 2.5 ? box(q0, q1, y0, y1) : arrow(q0, q1, yc, fwd, TH);
      if (ft.parts && w >= 28) {
        inside.push({ ...base, d: shape(p0, p1), fill, fo: 0.16, stroke: fill, sw: 0.4 });
        for (const [s, e] of ft.parts) {
          const u = d.xAt(s), v = d.xAt(e);
          inside.push({ t: "path", feat: base.feat, part: "block", x0: Math.min(u, v), x1: Math.max(u, v), d: box(Math.min(u, v), Math.max(u, v), y0 + 0.6, y1 - 0.6), fill });
        }
      } else if (w < 0.5) {
        const mid = (x0 + x1) / 2;
        inside.push({ ...base, d: box(mid - 0.25, mid + 0.25, y0, y1), fill });
      } else inside.push({ ...base, d: shape(p0, p1), fill });
    }
    for (const [fill, e] of marks) inside.push({ t: "path", ticks: true, track: t.id, n: e.n, d: e.d, fill });
    items.push(text("track", LX, blk.y + TH / 2 + 2, fit(trackLabel(t), F_ROW, LW), { fill: byType ? MUTED : mine ?? t.color }));
  }

  // ---- tree, names, row labels
  if (tree) {
    let deepest = 0;
    (function depth(n, d0) { n.d = d0 + n.len; deepest = Math.max(deepest, n.d); n.ch.forEach(ch => depth(ch, n.d)); })(tree, -tree.len);
    const tx = d => M + 1 + (deepest ? d / deepest : 1) * (TREE_W - 3), yOf = new Map(groups.map(grp => [grp.id, grp.y]));
    (function put(n) { if (n.ch.length) { n.ch.forEach(put); n.y = (n.ch[0].y + n.ch[n.ch.length - 1].y) / 2; } else n.y = yOf.get(n.name); })(tree);
    (function draw(n) {
      for (const ch of n.ch) {
        // a fork can be flipped on the page, except one that holds the top genome, which stays on top
        items.push({ t: "path", role: "tree", node: tips(n).includes(top.genome) ? null : tips(n).sort().join("|"), stroke: INK, sw: 0.6,
                     d: `M${f(tx(n.d))},${f(n.y)}V${f(ch.y)}H${f(tx(ch.d))}` });
        if (!ch.ch.length && tx(ch.d) + 1.5 < LX - 2.5)
          items.push({ t: "path", role: "leader", stroke: GRAY, sw: 0.5, dash: "0.4 1.6", d: `M${f(tx(ch.d) + 1.5)},${f(ch.y)}H${f(LX - 2.5)}` });
        draw(ch);
      }
    })(tree);
  }
  for (const grp of groups) {
    const rows = drawn.filter(d => d.grp === grp);
    fig.groups.push({ genome: grp.id, shown: grp.shown.length, total: grp.all.length, y: grp.y });
    items.push(text("genome", LX, grp.y - (rows.length ? 1.2 : -2.2), fit(grp.g.label, F_NAME, LW), { size: F_NAME, italic: true, fill: INK }));
    if (!rows.length) items.push(text("note", X0 + 2, grp.y + 2.2, "no matching region"));
    if (rows.length > 1)
      items.push({ t: "path", role: "bracket", stroke: GRAY, sw: 0.5,
                   d: `M${f(LX - 1)},${f(rows[0].y - 4)}h-1.5V${f(rows[rows.length - 1].y + 4 + rows[rows.length - 1].below)}h1.5` });
    for (const d of rows) {
      const span = d.i1 >= d.i0 ? " " + formatSpan(d.c.start[d.i0], d.c.end[d.i1]) : "";
      const where = fit(d.row.seq, F_ROW, LW - textWidth(span, F_ROW) - (d.dir < 0 ? 6 : 0)) + span;
      const ly = d.y + (d.first ? 5.8 : 2.1);
      items.push(text("row", LX, ly, where));
      if (d.dir < 0) {
        const x = LX + textWidth(where, F_ROW) + 2;
        items.push({ t: "path", role: "turned", fill: MUTED, d: `M${f(x)},${f(ly - 2)}l3,-1.8v3.6Z` });
      }
    }
  }
  if (alone)
    items.push(text("note", X0 + 2, y + 1, run.genomes.length > 1 ? "no matching region in the other genomes"
                                                                   : "no duplicated copy of this region was found"));
  if (alone) y += PITCH * 0.6;
  items.push({ t: "clip", x: X0, y: 0, w: WT, h: y, items: inside });

  // ---- key and scale bar
  let ky = y + 2;
  const scale = bp ? (() => {
    const want = 0.25 * WT / (ppb * Z), p = Math.pow(10, Math.floor(Math.log10(want)));
    const len = [5, 2, 1].map(m => m * p).find(v => v <= want), px = len * ppb * Z;
    items.push({ t: "path", role: "scalebar", stroke: INK, sw: 0.8, d: `M${f(X1 - px)},${f(ky - 2)}H${f(X1)}`, x0: X1 - px, x1: X1 });
    items.push(text("scale", X1 - px / 2, ky + 5, len >= 1e6 ? `${len / 1e6} Mb` : len >= 1e3 ? `${len / 1e3} kb` : `${len} bp`,
                    { anchor: "middle", fill: INK }));
    return px;
  })() : (() => {
    const s = "genes evenly spaced";
    items.push(text("scale", X1, ky, s, { anchor: "end" }));
    return textWidth(s, F_KEY);
  })();
  const limit = X1 - scale - 8;
  let kx = M;
  const fits = w => { if (kx > M && kx + w > limit) { kx = M; ky += 8.5; } };
  const swatch = (color, label) => {
    const w = 9 + textWidth(label, F_KEY) + 7;
    fits(w);
    items.push({ t: "path", role: "key", d: box(kx, kx + 6, ky - 4.4, ky), fill: color });
    items.push(text("key", kx + 8.5, ky, label, { fill: INK }));
    kx += w;
  };
  const strip = (stops, label) => {
    const w = 44 + textWidth(label, F_KEY) + 7;
    fits(w);
    for (let s = 0; s < 20; s++) items.push({ t: "path", role: "key", d: box(kx + 2 * s, kx + 2 * s + 2.05, ky - 4.4, ky), fill: ramp(stops, s / 19) });
    items.push(text("key", kx + 42.5, ky, label, { fill: INK }));
    kx += w;
  };
  if (view.color === "kind") for (const k of ["s", "t", "d", "1"]) swatch(KIND[k], KIND_NAME[k]);
  else {
    if (view.color === "ks") { strip(VIRIDIS, `Ks to the top row, 0 to ${ksMax}`); swatch(GRAY, "not paired with it"); }
    else { 
      strip(RAMP, "gene order in the top row");
      if (drawn.some(d => [...d.geo.values()].some(v => !v.a && v.kin?.at != null))) strip(ELSEWHERE, "paired among the other rows only");
      swatch(GRAY, "no partner on this page");
    }
    if (focal != null) swatch(INK, "selected gene");
  }
  for (const [color, label] of typeKey.values()) swatch(color, label);
  fig.h = ky + (bp ? 9 : 5);
  fig.genes = drawn.reduce((n, d) => n + d.geo.size, 0);
  return fig;
}
