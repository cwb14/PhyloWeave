// Which regions become rows, which way each row runs, and which genes are joined by ribbons.
// Everything comes from PhyloWeave's own gene pairs; LINK and MIN_MATCH are PhyloWeave's too.

export const LINK = 20;       // genes: partners this close on one sequence are one region
export const GENES = 41;      // genes a search shows: the gene itself and 20 on each side
export const MIN_MATCH = 4;   // genes of the top row a region must match, as a block needs 4 pairs

function note(map, key, value) {
  const set = map.get(key);
  if (set) set.add(value); else map.set(key, new Set([value]));
}

// Group genes of genome g (gene -> the top-row genes it matches) into regions.
function cluster(g, hits) {
  const out = [], genes = [...hits.keys()].sort((a, b) => a - b), seq = g.cols.seq;
  let cur = [];
  const close = () => {
    if (!cur.length) return;
    const tops = new Set(), members = new Map();
    let n = 0, sx = 0, sy = 0, sxy = 0;
    cur.forEach((i, rank) => {
      const set = hits.get(i);
      members.set(i, set);
      let mean = 0;
      for (const t of set) { tops.add(t); mean += t / set.size; }
      n++; sx += rank; sy += mean; sxy += rank * mean;
    });
    // turned when the order along the region runs against the order in the top row
    const dir = n > 1 && sxy - sx * sy / n < 0 ? -1 : 1;
    out.push({ genome: g.id, seq: g.seqs[seq[cur[0]]][0], i0: cur[0], i1: cur[cur.length - 1],
               matched: tops.size, dir, members });
    cur = [];
  };
  for (const i of genes) {
    if (cur.length && (seq[i] !== seq[cur[0]] || i - cur[cur.length - 1] > LINK)) close();
    cur.push(i);
  }
  close();
  return out.filter(r => r.matched >= MIN_MATCH);
}

// The rows for a searched window top = {genome, seq, i0, i1}: the window itself first, then for
// every genome the regions that match it, best first.
export async function findRows(run, top) {
  const rows = [{ genome: top.genome, seq: top.seq, i0: top.i0, i1: top.i1,
                  matched: top.i1 - top.i0 + 1, dir: 1, via: "top" }];
  for (const g of run.genomes) {
    const mine = g.id === top.genome, pairs = await run.partners(top.genome, g.id), hits = new Map();
    for (let t = top.i0; t <= top.i1; t++)
      for (const p of pairs.get(t) ?? [])
        if (!(mine && p.i >= top.i0 && p.i <= top.i1)) note(hits, p.i, t);   // not the window's own tandems
    const direct = cluster(g, hits).map(r => ({ ...r, via: "pair" }));
    let own = [];
    if (!mine && direct.length) {         // copies this genome holds that the top genome is not paired with
      const dups = await run.partners(g.id, g.id), hop = new Map();
      const inside = i => direct.some(r => i >= r.i0 && i <= r.i1);
      for (const r of direct)
        for (const [i, tops] of r.members)
          for (const q of dups.get(i) ?? [])
            if (!inside(q.i)) for (const t of tops) note(hop, q.i, t);
      own = cluster(g, hop).map(r => ({ ...r, via: "own" }));
    }
    const found = [...direct, ...own].sort((a, b) =>
      b.matched - a.matched || (a.via === "own") - (b.via === "own") || a.i0 - b.i0);
    for (const { members, ...row } of found) rows.push(row);
  }
  return rows;
}

const overlap = (a, b) => a.genome === b.genome && a.seq === b.seq && a.i0 <= b.i1 && b.i0 <= a.i1;

// Whether the user took this region out of the figure.
export const isOut = (view, r) => (view.out ?? []).some(o => overlap(o, r));

// The top-row genes that rows are chosen by: those from i0 to i1 (default: the searched window),
// and at least the 41 that a search shows, so that a close-up of two genes has rows too.
export function chosenBy(run, top, at) {
  const { i0, i1 } = at ?? top, c = run.genome(top.genome).cols;
  if (!at || i1 - i0 + 1 >= GENES) return { genome: top.genome, seq: top.seq, i0, i1 };
  const w = run.window(top.genome, top.seq, c.start[i0], c.end[i1], GENES);
  return { genome: top.genome, seq: top.seq, i0: w.i0, i1: w.i1 };
}

// The rows for the stretch of the top row that is on screen, {i0, i1, from, to} (null: the searched
// window), as a search there would choose them: {rows, at, out}; at: the genes on screen, or the
// nearest ones when there are none. The top row itself stays as it is, so
// the page does not move. What the user did to a region (turned, moved, taken out) stays with the
// region for as long as it is on the page.
export async function follow(run, view, shown) {
  const top = view.rows[0], w = shown && (shown.i1 >= shown.i0 ? shown : run.window(top.genome, top.seq, shown.from, shown.to, GENES));
  const at = w ? { i0: w.i0, i1: w.i1 } : null;
  const found = (await findRows(run, chosenBy(run, top, at))).slice(1);
  const out = (view.out ?? []).map(o => {
    const now = found.filter(r => overlap(o, r));
    return { genome: o.genome, seq: o.seq, i0: Math.min(o.i0, ...now.map(r => r.i0)), i1: Math.max(o.i1, ...now.map(r => r.i1)) };
  });
  const old = view.rows.slice(1), rank = r => { const k = old.findIndex(o => overlap(o, r)); return k < 0 ? old.length : k; };
  const rows = found.filter(r => !isOut({ out }, r)).map(r =>
    old.some(o => o.turned && overlap(o, r)) ? { ...r, dir: -r.dir, turned: true } : r);
  for (const id of view.placed ?? []) {                  // rows the user put in order keep that order
    const mine = rows.filter(r => r.genome === id).sort((a, b) => rank(a) - rank(b));
    rows.forEach((r, k) => { if (r.genome === id) rows[k] = mine.shift(); });
  }
  return { rows: [top, ...rows], at, out };
}

// For the genes of one row, their gene of the top row: {t, ks, direct}, or null.
// direct: PhyloWeave paired the two. Otherwise the gene's own-genome copy is paired with t.
// Only genes of the top row count: those from top.i0 to top.i1, the nearest to the middle when
// there are several. (The figure passes the stretch of the top row that is on screen.)
export async function anchors(run, top, row) {
  if (row.via === "top") return i => ({ t: i, ks: null, direct: true });
  const lo = top.i0, hi = top.i1 + 1, mid = (top.i0 + top.i1) / 2;
  const toTop = await run.partners(row.genome, top.genome);
  const own = row.genome === top.genome ? null : await run.partners(row.genome, row.genome);
  const nearest = (best, p) => p.i >= lo && p.i < hi && (!best || Math.abs(p.i - mid) < Math.abs(best.i - mid)) ? p : best;
  const memo = new Map();
  return i => {
    if (memo.has(i)) return memo.get(i);
    let out = null;
    const p = (toTop.get(i) ?? []).reduce(nearest, null);
    if (p) out = { t: p.i, ks: p.ks, direct: true };
    else if (own) {
      let best = null;
      for (const q of own.get(i) ?? []) best = (toTop.get(q.i) ?? []).reduce(nearest, best);
      if (best) out = { t: best.i, ks: null, direct: false };
    }
    memo.set(i, out);
    return out;
  };
}

// Ribbons between two neighboring rows (each {genome, i0, i1, via}): direct where PhyloWeave
// paired the two genes, indirect where both go with the same gene of the top row.
export async function ribbons(run, a, b, top) {
  const out = [], seen = new Set(), same = a.genome === b.genome;
  const pairs = await run.partners(a.genome, b.genome);
  for (let i = a.i0; i <= a.i1; i++)
    for (const p of pairs.get(i) ?? [])
      if (p.i >= b.i0 && p.i <= b.i1 && !(same && p.i === i)) {
        out.push({ a: i, b: p.i, direct: true, block: p.block });
        seen.add(i * 16777216 + p.i);
      }
  const ofA = await anchors(run, top, a), ofB = await anchors(run, top, b), at = new Map();
  for (let j = b.i0; j <= b.i1; j++) {
    const x = ofB(j);
    if (x) { const l = at.get(x.t); if (l) l.push(j); else at.set(x.t, [j]); }
  }
  for (let i = a.i0; i <= a.i1; i++) {
    const x = ofA(i);
    if (!x) continue;
    for (const j of at.get(x.t) ?? [])
      if (!seen.has(i * 16777216 + j) && !(same && i === j)) out.push({ a: i, b: j, direct: false, block: null });
  }
  return out;
}
