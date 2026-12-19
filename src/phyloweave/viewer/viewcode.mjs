// The view code: everything that decides what the figure shows, as one line of text that can be
// kept with a manuscript and pasted back to redraw the figure from the same file.
import { findRows, isOut, chosenBy } from "./regions.mjs";

const PREFIX = "pw1:";                   // 1 = the version of the code's layout
const SPACINGS = ["bp", "order"], COLORINGS = ["pos", "ks", "kind"], VIAS = ["top", "pair", "own"];
const PER_ROW = 7;                       // numbers per row: genome, sequence, first gene, more genes, direction (doubled: turned by hand), via, matched

const isShown = (view, r, first) => (r.genome === view.top.genome || !view.hidden.includes(r.genome)) && (first || !!view.open[r.genome]);

// Names are written once and pointed to by number. Only the rows that are drawn go in: the other
// copies of a closed genome and the rows of a hidden one are found again by complete().
export function encode(view) {
  const names = [], n = s => { let k = names.indexOf(s); if (k < 0) k = names.push(s) - 1; return k; };
  const seen = new Set(), more = new Set(), rows = [];
  for (const r of view.rows) {
    if (isShown(view, r, !seen.has(r.genome))) rows.push(n(r.genome), n(r.seq), r.i0, r.i1 - r.i0, r.turned ? 2 * r.dir : r.dir, VIAS.indexOf(r.via), r.matched ?? 0);
    else more.add(r.genome);
    seen.add(r.genome);
  }
  const each = (o, f) => Object.fromEntries(Object.entries(o ?? {}).map(([k, v]) => [k, f(v)]));
  const body = [view.run ?? 0, names, [n(view.top.genome), n(view.top.seq), view.top.start, view.top.end],
                view.mark ? [view.mark.start, view.mark.end] : 0, view.focal ?? 0, rows, [...more].map(n),
                Object.keys(view.open).filter(g => view.open[g]).map(n), view.hidden.map(n), view.swaps,
                SPACINGS.indexOf(view.spacing), COLORINGS.indexOf(view.color), view.zoom, view.pan, view.widthMm,
                each(view.labels, v => [v.text || 0, v.color || 0]), each(view.tracks, v => [v.label || 0, v.color || 0, v.hide ? 1 : 0]),
                view.message ?? 0];
  // only when the figure was dragged elsewhere or its rows were changed by hand
  const out = view.out ?? [], placed = view.placed ?? [];
  if (view.at || out.length || placed.length)
    body.push(view.at ? [view.at.i0, view.at.i1] : 0, out.flatMap(o => [n(o.genome), n(o.seq), o.i0, o.i1 - o.i0]), placed.map(n));
  let binary = "";
  for (const byte of new TextEncoder().encode(JSON.stringify(body))) binary += String.fromCharCode(byte);
  return PREFIX + btoa(binary).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, "");
}

// The view a code stands for, or null when the text is not a code this version can read. Every part
// is checked, because a code may come from anywhere: a paper, a mail, a link.
export function decode(text) {
  const m = /^pw1:([A-Za-z0-9_-]+)$/.exec(String(text).trim());
  if (!m) return null;
  try {
    const binary = atob(m[1].replace(/-/g, "+").replace(/_/g, "/"));
    const body = JSON.parse(new TextDecoder("utf-8", { fatal: true }).decode(Uint8Array.from(binary, c => c.charCodeAt(0))));
    if (!Array.isArray(body) || (body.length !== 18 && body.length !== 21)) return null;
    const [stamp, names, top, mark, focal, flat, more, open, hidden, swaps, spacing, color, zoom, pan, widthMm, labels, tracks, message, at = 0, cut = [], placed = []] = body;
    const str = s => typeof s === "string" && s.length <= 1000, int = Number.isInteger, within = (k, n) => int(k) && k >= 0 && k < n;
    const list = (a, ok) => Array.isArray(a) && a.every(ok), named = k => within(k, names.length);
    const hex = c => c === 0 || (typeof c === "string" && /^#[0-9a-fA-F]{6}$/.test(c)), maybe = s => s === 0 || str(s);
    const table = (o, ok) => o !== null && typeof o === "object" && !Array.isArray(o) && Object.values(o).every(ok);
    if (!(str(stamp) && list(names, str) && list(top, int) && top.length === 4 && named(top[0]) && named(top[1]) &&
          (mark === 0 || (list(mark, int) && mark.length === 2)) && maybe(focal) && list(flat, int) && flat.length % PER_ROW === 0 &&
          list(more, named) && list(open, named) && list(hidden, named) && list(swaps, str) &&
          within(spacing, SPACINGS.length) && within(color, COLORINGS.length) && Number.isFinite(zoom) && zoom > 0 && zoom <= 1e7 &&
          Number.isFinite(pan) && Number.isFinite(widthMm) && widthMm >= 40 && widthMm <= 400 &&
          table(labels, v => Array.isArray(v) && v.length === 2 && maybe(v[0]) && hex(v[1])) &&
          table(tracks, v => Array.isArray(v) && v.length === 3 && maybe(v[0]) && hex(v[1]) && (v[2] === 0 || v[2] === 1)) && maybe(message) &&
          (at === 0 || (list(at, int) && at.length === 2 && at[0] >= 0 && at[1] >= at[0])) &&
          list(cut, k => int(k) && k >= 0) && cut.length % 4 === 0 && list(placed, named)))
      return null;
    const rows = [];
    for (let k = 0; k < flat.length; k += PER_ROW) {
      const [g, s, i0, span, dir, via, matched] = flat.slice(k, k + PER_ROW);
      if (!(named(g) && named(s) && i0 >= 0 && span >= 0 && [1, -1, 2, -2].includes(dir) && within(via, VIAS.length) && matched >= 0)) return null;
      rows.push({ genome: names[g], seq: names[s], i0, i1: i0 + span, matched, dir: Math.sign(dir), via: VIAS[via], ...(Math.abs(dir) === 2 ? { turned: true } : {}) });
    }
    const out = [];
    for (let k = 0; k < cut.length; k += 4) {
      if (!named(cut[k]) || !named(cut[k + 1])) return null;
      out.push({ genome: names[cut[k]], seq: names[cut[k + 1]], i0: cut[k + 2], i1: cut[k + 2] + cut[k + 3] });
    }
    const pick = (v, keys) => Object.fromEntries(keys.map((key, k) => [key, v[k]]).filter(e => e[1] !== 0));
    const each = (o, keys) => Object.fromEntries(Object.entries(o).map(([k, v]) => [k, keys.at(-1) === "hide" && v[2] ? { ...pick(v, keys), hide: true } : pick(v, keys)]));
    return {
      top: { genome: names[top[0]], seq: names[top[1]], start: top[2], end: top[3] },
      mark: mark === 0 ? null : { start: mark[0], end: mark[1] }, focal: focal === 0 ? null : focal,
      rows, at: at === 0 ? null : { i0: at[0], i1: at[1] }, out, placed: placed.map(k => names[k]),
      open: Object.fromEntries(open.map(k => [names[k], true])), hidden: hidden.map(k => names[k]), swaps,
      spacing: SPACINGS[spacing], color: COLORINGS[color], zoom, pan, widthMm,
      labels: each(labels, ["text", "color"]), tracks: each(tracks, ["label", "color", "hide"]),
      message: message === 0 ? null : message, run: stamp, more: more.map(k => names[k]),
    };
  } catch {
    return null;
  }
}

// Whether a view was made with this run: same file stamp, and every row lies on a sequence it names.
export function belongs(view, run) {
  if (view.run !== run.stamp || run.byId.get(view.top.genome)?.seqIndex.get(view.top.seq) === undefined) return false;
  const [lo, hi] = run.genome(view.top.genome).ranges[run.genome(view.top.genome).seqIndex.get(view.top.seq)];
  if (view.at && (view.at.i0 < lo || view.at.i1 >= hi)) return false;
  return view.rows.every(r => {
    const g = run.byId.get(r.genome), k = g?.seqIndex.get(r.seq);
    return k !== undefined && r.i0 >= g.ranges[k][0] && r.i1 < g.ranges[k][1] && r.i0 <= r.i1;
  });
}

// The rows a code left out, found again from the top row, so that the copies of a genome can still
// be opened and a hidden genome shown.
export async function complete(view, run) {
  const { more, ...v } = view;
  if (more?.length && v.rows.length) {
    const found = await findRows(run, chosenBy(run, v.rows[0], v.at));
    const same = (a, b) => a.genome === b.genome && a.seq === b.seq && a.i0 <= b.i1 && b.i0 <= a.i1;
    v.rows = [...v.rows, ...found.slice(1).filter(r => more.includes(r.genome) && !isOut(v, r) && !v.rows.some(k => same(k, r)))];
  }
  return v;
}
