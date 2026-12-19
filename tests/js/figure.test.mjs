import test from "node:test";
import assert from "node:assert/strict";
import { writeFileSync } from "node:fs";
import { makeRun, packRun, range } from "./helpers.mjs";
import { figure, newView, GRAY, INK, KIND, RAMP, ELSEWHERE, ramp } from "../../src/phyloweave/viewer/figure.mjs";
import { follow } from "../../src/phyloweave/viewer/regions.mjs";
import { toSVG } from "../../src/phyloweave/viewer/svg.mjs";
import { parseNewick, prune, tipOrder } from "../../src/phyloweave/viewer/tree.mjs";
import { textWidth } from "../../src/phyloweave/viewer/metrics.mjs";
import { parseBED } from "../../src/phyloweave/viewer/tracks.mjs";

const flat = fig => fig.items.flatMap(it => it.t === "clip" ? it.items : [it]);
const genes = fig => flat(fig).filter(it => it.gene && !it.part);
const texts = (fig, role) => flat(fig).filter(it => it.t === "text" && (!role || it.role === role));
const line = (a0, b0, n, step = 1) => range(0, n).map(k => [a0 + k, b0 + step * k, 0.4, 1]);
const close = (a, b, eps = 1e-6) => assert.ok(Math.abs(a - b) < eps, `${a} vs ${b}`);

// A against B (genes twice as far apart, one copy on chr1 and a second on chr2) and C (inverted).
// The partner of A's gene 30 is left out, so B's gene 30 has no gene in the top row.
async function three(extra = {}) {
  const wide = n => range(0, n).map(k => ({ start: 2000 * (k + 1), end: 2000 * (k + 1) + 800,
                                            strand: k % 2 ? "-" : "+", kind: k === 31 ? "t" : "1" }));
  return makeRun({
    genomes: { A: { chr1: 60 }, B: { chr1: wide(60), chr2: wide(30) }, C: { chr1: 60 } },
    pairs: { "A.vs.B": line(5, 5, 50).filter(p => p[0] !== 30), "A.vs.C": line(5, 54, 50, -1) },
    dups: { B: line(20, 70, 12) }, tree: "((A:0.1,B:0.1):0.1,C:0.2);", ...extra });
}
const open = async (run, text, top = "A", more = {}) => ({ ...await newView(run, run.find(text, top)), ...more });

test("the figure is as wide as asked and its text is 6 to 8 points", async () => {
  const run = await three();
  for (const mm of [89, 120, 180]) {
    const fig = await figure(await open(run, "A_30", "A", { widthMm: mm }), run);
    close(fig.w, mm / 25.4 * 72);
    for (const t of texts(fig)) assert.ok(t.size >= 6 && t.size <= 8, `${t.s}: ${t.size}`);
    for (const t of texts(fig)) assert.ok(t.x >= 0 && t.x <= fig.w && t.y <= fig.h, t.s);
  }
});

test("to scale: every row has the same points per base pair, and the scale bar says it", async () => {
  const run = await three(), fig = await figure(await open(run, "A_30"), run);
  const a = genes(fig).find(g => g.gene === "A:30"), b = genes(fig).find(g => g.gene === "B:29");
  close((a.x1 - a.x0) / 600, (b.x1 - b.x0) / 800);
  const bar = flat(fig).find(it => it.role === "scalebar"), label = texts(fig, "scale")[0].s;
  const bp = Number(label.split(" ")[0]) * { bp: 1, kb: 1e3, Mb: 1e6 }[label.split(" ")[1]];
  close((bar.x1 - bar.x0) / ((a.x1 - a.x0) / 600), bp, 1e-3);
  assert.ok(bar.x1 - bar.x0 < 0.3 * (fig.track.x1 - fig.track.x0));
});

test("gene order: genes evenly spaced, no scale bar, and the figure says so", async () => {
  const run = await three(), fig = await figure(await open(run, "A_30", "A", { spacing: "order" }), run);
  assert.equal(flat(fig).filter(it => it.role === "scalebar").length, 0);
  assert.ok(texts(fig).some(t => t.s === "genes evenly spaced"));
  const a = genes(fig).filter(g => g.gene.startsWith("A:")), b = genes(fig).filter(g => g.gene.startsWith("B:"));
  close(a[1].x0 - a[0].x0, b[1].x0 - b[0].x0);
  close(a[0].x1 - a[0].x0, b[0].x1 - b[0].x0);
});

test("every gene on screen is drawn once, and the top row is the searched window", async () => {
  const run = await three(), view = await open(run, "A_30"), fig = await figure(view, run);
  assert.deepEqual([fig.rows[0].i0, fig.rows[0].i1], [view.rows[0].i0, view.rows[0].i1]);
  assert.equal(fig.rows[0].i1 - fig.rows[0].i0 + 1, 41);
  const drawn = genes(fig).map(g => g.gene);
  assert.equal(new Set(drawn).size, drawn.length);
  assert.equal(drawn.length, fig.rows.reduce((n, r) => n + r.i1 - r.i0 + 1, 0));
  for (const g of genes(fig)) assert.ok(g.x1 > fig.track.x0 && g.x0 < fig.track.x1, g.gene);
});

test("a turned row runs right to left", async () => {
  const run = await three(), fig = await figure(await open(run, "A_30"), run);
  const c = fig.rows.find(r => r.genome === "C");
  assert.equal(c.dir, -1);
  const x = i => genes(fig).find(g => g.gene === "C:" + i).x0;
  assert.ok(x(28) > x(30));
  assert.ok(flat(fig).some(it => it.role === "turned"));
});

test("colors: order in the top row, gray without a gene there, black for the selected gene", async () => {
  const run = await three(), view = await open(run, "A_25"), fig = await figure(view, run);
  const fill = id => genes(fig).find(g => g.gene === id).fill;
  assert.equal(fill("A:25"), INK);
  assert.equal(fill("B:25"), INK);                       // its copy in B
  assert.equal(fill("B:30"), GRAY);                      // B's gene 30 has no gene in the top row
  assert.equal(fill("A:20"), fill("B:20"));
  assert.notEqual(fill("A:20"), fill("A:40"));
  assert.ok(![GRAY, INK].includes(fill("A:20")));
  const ks = await figure({ ...view, color: "ks" }, run);
  const kfill = id => genes(ks).find(g => g.gene === id).fill;
  assert.equal(kfill("B:30"), GRAY);
  assert.ok(![GRAY, INK].includes(kfill("B:20")));
  assert.equal(kfill("B:20"), kfill("B:22"));            // the same Ks, the same color
  const kind = await figure({ ...view, color: "kind" }, run);
  assert.equal(genes(kind).find(g => g.gene === "B:31").fill, KIND.t);
  assert.equal(genes(kind).find(g => g.gene === "B:25").fill, KIND["1"]);
});

test("ribbons: paired genes solid, genes joined only through the top row paler, opposite strands crossed", async () => {
  const run = await three(), view = await open(run, "A_25", "A", { open: { B: true } });
  const fig = await figure(view, run);
  assert.deepEqual(fig.rows.map(r => r.genome), ["A", "B", "B", "C"]);
  const rib = flat(fig).filter(it => it.ribbon);
  const direct = rib.find(r => r.direct && r.grp !== 25), indirect = rib.find(r => !r.direct);
  assert.ok(indirect, "B's second copy and C are joined only through A");
  assert.ok(direct.fo > indirect.fo);
  assert.ok(rib.find(r => r.grp === 25).fo > direct.fo);         // the selected gene stands out
  // A's genes are all '+', B's alternate: every second ribbon between them crosses itself
  const ab = rib.filter(r => r.rows === "0-1");
  assert.ok(ab.some(r => r.twist) && ab.some(r => !r.twist));
});

test("a label and a color given by hand are drawn", async () => {
  const run = await three(), view = await open(run, "A_25", "A", { labels: { A_12: { text: "FLC", color: "#aa00aa" } } });
  const fig = await figure(view, run);
  assert.equal(genes(fig).find(g => g.gene === "A:12").fill, "#aa00aa");
  assert.ok(texts(fig, "label").some(t => t.s === "FLC"));
  assert.ok(texts(fig, "focal").some(t => t.s === "chr1p26"));   // the selected gene carries its protein's name
});

test("copies are closed until opened; a hidden genome is not drawn", async () => {
  const run = await three(), view = await open(run, "A_25");
  const closed = await figure(view, run);
  assert.deepEqual(closed.rows.map(r => r.genome), ["A", "B", "C"]);
  assert.deepEqual(closed.groups.find(g => g.genome === "B"), { genome: "B", shown: 1, total: 2,
    y: closed.groups.find(g => g.genome === "B").y });
  const hidden = await figure({ ...view, hidden: ["C"] }, run);
  assert.deepEqual(hidden.rows.map(r => r.genome), ["A", "B"]);
  const cannot = await figure({ ...view, hidden: ["A"] }, run);   // the searched genome always stays
  assert.equal(cannot.rows[0].genome, "A");
});

test("the tree sets the order of the genomes, and swapping a node changes it", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 }, C: { chr1: 60 }, D: { chr1: 60 } },
    pairs: { "A.vs.B": line(5, 5, 50), "A.vs.C": line(5, 5, 50), "A.vs.D": line(5, 5, 50),
             "B.vs.C": line(5, 5, 50), "C.vs.D": line(5, 5, 50) },
    tree: "((A:1,B:1):1,(C:1,D:1):1);" });
  const fromC = await figure(await open(run, "C_30", "C"), run);
  assert.deepEqual(fromC.rows.map(r => r.genome), ["C", "D", "A", "B"]);
  assert.ok(flat(fromC).some(it => it.role === "tree"));
  const swapped = await figure(await open(run, "C_30", "C", { swaps: ["A|B"] }), run);
  assert.deepEqual(swapped.rows.map(r => r.genome), ["C", "D", "B", "A"]);
  const stays = await figure(await open(run, "C_30", "C", { swaps: ["C|D"] }), run);
  assert.equal(stays.rows[0].genome, "C");                       // the searched row stays on top
});

test("without a tree, or for a genome the tree lacks, genomes follow the run", async () => {
  const none = await three({ tree: "" });
  const fig = await figure(await open(none, "B_30", "B"), none);
  assert.deepEqual(fig.rows.map(r => r.genome), ["B", "A"]);     // C is not paired with B here
  assert.equal(flat(fig).filter(it => it.role === "tree").length, 0);
  const part = await three({ tree: "(A:1,B:1);" });
  const fig2 = await figure(await open(part, "A_30"), part);
  assert.deepEqual(fig2.rows.map(r => r.genome), ["A", "B", "C"]);
});

test("a place with nothing to compare draws its row and says so", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60, empty: [] }, B: { chr1: 60 } }, tree: "(A:1,B:1);" });
  const fig = await figure(await open(run, "A_30"), run);
  assert.deepEqual(fig.rows.map(r => r.genome), ["A"]);
  assert.equal(genes(fig).length, 41);
  assert.ok(texts(fig, "note").some(t => /no matching region/.test(t.s)));
  const empty = await figure(await open(run, "empty:1-500"), run);   // a sequence without genes
  assert.equal(genes(empty).length, 0);
  assert.ok(texts(empty, "note").some(t => /no gene/.test(t.s)));
});

test("a typed region is marked on the top row", async () => {
  const run = await three(), view = await open(run, "chr1:30,001-31,000");
  assert.deepEqual(view.mark, { start: 30000, end: 31000 });
  const fig = await figure(view, run), mark = flat(fig).find(it => it.role === "mark");
  const g = genes(fig).find(x => x.gene === "A:29");               // the gene at 30,000-30,600
  close(mark.x0, g.x0);
  assert.ok(mark.x1 > g.x1);
});

test("zooming in opens genes into their exons", async () => {
  const run = await packRun(), view = await newView(run, run.find("A_g000006", "A"));
  const far = await figure(view, run);
  assert.equal(flat(far).filter(it => it.part === "exon").length, 0);
  const near = await figure({ ...view, zoom: 12 }, run);
  const exons = flat(near).filter(it => it.part === "exon" && it.gene === "A:" + run.find("A_g000006", "A").gene);
  assert.equal(exons.length, 2);
  close((exons[0].x1 - exons[0].x0) / 200, (exons[1].x1 - exons[1].x0) / 300);
});

test("names with <, & and quotes do not break the SVG", async () => {
  const run = await packRun(), g = run.find("A_g000006", "A");
  const view = { ...await newView(run, g), labels: { A_g000004: { text: 'a<b&"c', color: null } } };
  run.genome("B").label = 'B <i>&amp; "x"';
  const fig = await figure(view, run);
  const plain = toSVG(fig, {}), live = toSVG(fig, { interactive: true });
  assert.ok(!plain.includes("<script") && !plain.includes("data-id") && !plain.includes("<i>"));
  assert.ok(live.includes('data-id="A:') && live.includes("data-g="));
  assert.ok(plain.includes("a&lt;b&amp;&quot;c"));
  assert.match(plain, /^<svg xmlns="http:\/\/www.w3.org\/2000\/svg"/);
  writeFileSync(process.env.PW_OUT + "/fig.svg", plain);          // parsed as XML by pytest
});

test("the tree is pruned and turned so that a chosen genome comes first", () => {
  const t = parseNewick("((A:1,B:2)0.9:1,(C:1,D:1):1,E:3);");
  assert.deepEqual(tipOrder(t, "C", []), ["C", "D", "A", "B", "E"]);
  assert.deepEqual(tipOrder(prune(t, new Set(["A", "C", "D"])), "D", []), ["D", "C", "A"]);
  assert.deepEqual(tipOrder(t, "A", ["C|D"]), ["A", "B", "D", "C", "E"]);
  assert.equal(prune(t, new Set(["Z"])), null);
  assert.equal(prune(t, new Set(["A", "C"])).ch[0].len, 2);       // lengths add up along a pruned path
});

test("on the page, a fork of the tree can be clicked to flip it, unless it holds the top genome", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 }, C: { chr1: 60 }, D: { chr1: 60 } }, tree: "((A:1,B:1):1,(C:1,D:1):1);",
                              pairs: Object.fromEntries(["B", "C", "D"].map(g => ["A.vs." + g, range(10, 31).map(i => [i, i, 0.5, 1])])) });
  const view = await newView(run, run.find("A_25", "A")), fig = await figure(view, run);
  const page = toSVG(fig, { interactive: true }), file = toSVG(fig, {});
  assert.match(page, /data-node="C\|D"/);
  // the top genome stays on top, so flipping a fork that holds it would change nothing: no handle there
  assert.doesNotMatch(page, /data-node="A\|B"/);
  assert.doesNotMatch(page, /data-node="A\|B\|C\|D"/);
  assert.doesNotMatch(file, /data-node/);
  assert.deepEqual(fig.groups.map(g => g.genome), ["A", "B", "C", "D"]);
  const flipped = await figure({ ...view, swaps: ["C|D"] }, run);
  assert.deepEqual(flipped.groups.map(g => g.genome), ["A", "B", "D", "C"]);
});

test("labels on neighboring genes do not run into each other, and none is cut off", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } }, pairs: { "A.vs.B": range(10, 31).map(i => [i, i, 0.5, 1]) } });
  const view = await newView(run, run.find("A_25", "A")), plain = await figure(view, run);
  view.labels = { A_26: { text: "a rather long label" }, A_27: { text: "another long label" }, A_45: { text: "label at the right edge" },
                  B_25: { text: "a label in the second row" }, B_26: { text: "and its neighbor's label" } };
  const fig = await figure(view, run), all = fig.items.flatMap(it => it.t === "clip" ? it.items : [it]);
  const boxes = all.filter(it => it.t === "text" && (it.role === "label" || it.role === "focal")).map(it => {
    const w = textWidth(it.s, it.size, { bold: it.bold });
    return { s: it.s, x0: it.x - w / 2, x1: it.x + w / 2, y0: it.y - it.size * 0.75, y1: it.y + 1 };
  });
  assert.equal(boxes.length, 6);                       // five labels and the searched gene's name
  for (const a of boxes) for (const b of boxes)
    if (a !== b) assert.ok(a.x1 <= b.x0 || b.x1 <= a.x0 || a.y1 <= b.y0 || b.y1 <= a.y0, `"${a.s}" runs into "${b.s}"`);
  for (const b of boxes) assert.ok(b.x0 >= fig.track.x0 && b.x1 <= fig.track.x1 && b.y0 >= 0, `"${b.s}" is cut off`);
  assert.ok(fig.rows[0].y > plain.rows[0].y, "room was made above the top row");
  assert.ok(fig.rows[1].y - fig.rows[0].y > plain.rows[1].y - plain.rows[0].y, "and above the second row");
});

test("zoomed out to whole blocks: every gene is a tick and each block is one band", async () => {
  // three blocks side by side, the middle one inverted in B; four pairs of block 3 sit apart in B
  const pairs = [...range(0, 700).map(i => [i, i, 0.5, 1]), ...range(710, 1400).map(i => [i, 2109 - i, 0.5, 2]), ...range(1410, 2050).map(i => [i, i, 0.5, 3])];
  const run = await makeRun({ genomes: { A: { chr1: 2100 }, B: { chr1: 2100 }, C: { chr1: 2100 } },
                              pairs: { "A.vs.B": pairs, "A.vs.C": range(0, 2100).map(i => [i, i, 0.8, 1]), "B.vs.C": pairs.map(([a, b, ks, block]) => [b, a, ks, block]) } });
  const view = await newView(run, run.find("chr1:1-2,200,000", "A"));
  assert.deepEqual(view.rows.map(r => [r.genome, r.i0, r.i1]), [["A", 0, 2099], ["B", 0, 2049], ["C", 0, 2099]]);
  const fig = await figure(view, run), items = fig.items.flatMap(it => it.t === "clip" ? it.items : [it]);
  assert.ok(items.length < 5000, `${items.length} items`);
  const ticks = items.filter(it => it.ticks);
  // no gene is left out: two of B's three blocks lie where they do in A, so B lines up with A end to end
  assert.equal(ticks.reduce((n, it) => n + it.n, 0), 3 * 2100);
  assert.equal(items.filter(it => it.gene && !it.part).length, 0);
  assert.equal(items.filter(it => it.ribbon).length, 0);
  const ab = items.filter(it => it.band && it.rows === "0-1"), bc = items.filter(it => it.band && it.rows === "1-2");
  assert.deepEqual(ab.map(it => [it.block, it.n, it.twist, it.direct]), [[1, 700, false, true], [2, 690, true, true], [3, 640, false, true]]);
  assert.equal(bc.length, 3);
  assert.ok(ab[0].fo > 0 && ab[0].fill !== ab[2].fill, "bands carry the color of where they sit in the top row");
  // zoomed in on the same view, genes are arrows again and each pair has its own ribbon
  // (zoom 50 and a pan that brings gene 300 of A, inside block 1, to the middle)
  const near = await figure({ ...view, zoom: 50, pan: 17.85 }, run), close = near.items.flatMap(it => it.t === "clip" ? it.items : [it]);
  assert.equal(close.filter(it => it.band || it.ticks).length, 0);
  const genes = close.filter(it => it.gene && !it.part);
  assert.ok(genes.length > 60 && genes.length < 200, `${genes.length} genes`);
  assert.ok(genes.every(it => it.x1 - it.x0 > 3));
  const [a, b, c] = near.rows, shared = (u, v) => Math.max(0, Math.min(u.i1, v.i1) - Math.max(u.i0, v.i0) + 1);
  assert.ok(a.i0 < 300 && a.i1 > 300 && shared(a, b) > 10);
  // in block 1 gene i of A pairs with gene i of B and of C: one ribbon for each pair that has both genes on the page
  assert.equal(close.filter(it => it.ribbon).length, shared(a, b) + shared(b, c));
});

test("zoomed out, the selected gene keeps its own line through the bands", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 2100 }, B: { chr1: 2100 } }, pairs: { "A.vs.B": range(0, 2100).map(i => [i, i, 0.5, 1]) } });
  const view = { ...await newView(run, run.find("A_1000", "A")), zoom: 0.03 };
  const fig = await figure(view, run), items = fig.items.flatMap(it => it.t === "clip" ? it.items : [it]);
  assert.equal(items.filter(it => it.band).length, 1);
  const own = items.filter(it => it.ribbon);
  assert.equal(own.length, 1);
  assert.equal(own[0].grp, 1000);
  assert.equal(own[0].fill, INK);
});

test("genes take their color from where their gene lies in the top row on screen, also after panning or zooming out", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 400 }, B: { chr1: 400 } }, pairs: { "A.vs.B": line(0, 0, 400) } });
  const view = await newView(run, run.find("A_200", "A"));
  for (const v of [view, { ...view, pan: 1.2 }, { ...view, zoom: 0.5 }]) {
    const fig = await figure(v, run), row = g => genes(fig).filter(it => it.gene.startsWith(g + ":")).sort((a, b) => a.x0 - b.x0);
    const top = row("A").filter(it => it.fill !== INK);
    assert.equal(top[0].fill, "#0072b2");                     // the two ends of the ramp are the two ends of the top row
    assert.equal(top.at(-1).fill, "#cc79a7");
    assert.ok(new Set(top.map(it => it.fill)).size > 15);
    const fills = new Map(row("A").map(it => [it.gene.split(":")[1], it.fill]));
    for (const it of row("B")) if (fills.has(it.gene.split(":")[1])) assert.equal(it.fill, fills.get(it.gene.split(":")[1]));
  }
});

test("a run of one genome opens with the other copies of the region", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60, chr2: 60 } }, dups: { A: line(10, 70, 30) } });
  const fig = await figure(await newView(run, run.find("A_25", "A")), run);
  assert.deepEqual(fig.rows.map(r => r.seq), ["chr1", "chr2"]);
});

test("a row's line runs as far as its sequence: to the edge of the page, or to the end of the sequence", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 200 }, B: { chr1: 200 } }, pairs: { "A.vs.B": line(0, 0, 200) } });
  const ends = it => it.d.match(/^M([-\d.]+),[-\d.]+H([-\d.]+)$/).slice(1).map(Number);
  for (const spacing of ["bp", "order"]) {
    const mid = await figure({ ...(await newView(run, run.find("A_100", "A"))), spacing }, run);
    for (const it of flat(mid).filter(it => it.role === "chromosome")) {
      assert.ok(ends(it)[0] <= mid.track.x0, spacing);          // more of the chromosome lies to both sides
      assert.ok(ends(it)[1] >= mid.track.x1, spacing);
    }
    // the first gene of the sequence, moved a fifth of the page inward
    const edge = await figure({ ...(await newView(run, run.find("A_0", "A"))), spacing, pan: 0.2 }, run);
    const [x0, x1] = ends(flat(edge).find(it => it.role === "chromosome")), first = genes(edge).find(it => it.gene === "A:0");
    assert.ok(x0 > edge.track.x0 && x0 < first.x0 && first.x0 - x0 < 12, spacing);     // the sequence starts here
    assert.ok(x1 >= edge.track.x1, spacing);
  }
});

test("zoomed out, a dense track is a few shapes with every feature counted; a few small features keep their own shape", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 400 } } });
  const bed = (n, at) => range(0, n).map(k => `chr1\t${at(k)}\t${at(k) + 30}\tte${k}`).join("\n");
  const dense = run.addTrack({ genome: "A", label: "TEs", features: parseBED(bed(5000, k => 1000 + 80 * k)).features });
  const out = await figure({ ...(await newView(run, run.find("A_200", "A"))), zoom: 0.1 }, run);
  const merged = flat(out).filter(it => it.ticks && it.track === dense);
  assert.equal(flat(out).filter(it => it.feat).length, 0);
  assert.ok(merged.length >= 1 && merged.length <= 3);
  assert.equal(merged.reduce((n, it) => n + it.n, 0), 5000);
  assert.ok(merged.reduce((n, it) => n + it.d.length, 0) < 150000);       // features on the same spot share one mark
  run.removeTrack(dense);
  run.addTrack({ genome: "A", label: "SNPs", features: parseBED(bed(10, k => 195000 + 1000 * k)).features });
  const near = await figure(await newView(run, run.find("A_200", "A")), run);
  assert.equal(flat(near).filter(it => it.feat && it.tip).length, 10);
});

test("row labels fit their column, and their positions tell the two ends of the row apart", async () => {
  const long = "scaffold_0001234_arrow_pilon_contig_17";
  const run = await makeRun({ genomes: { A: { [long]: 60 }, B: { chr1: 60 } }, pairs: { "A.vs.B": line(10, 10, 31) } });
  const view = await newView(run, run.find("A_25", "A"));
  const narrow = await figure({ ...view, widthMm: 89 }, run);
  for (const t of texts(narrow, "row")) assert.ok(t.x + textWidth(t.s, t.size) <= narrow.track.x0, t.s);
  assert.match(texts(narrow, "row")[0].s, /^scaffold_.*\u2026 6\.0\u201346\.6 kb$/);
  assert.equal(texts(await figure(view, run), "row")[1].s, "chr1 6.0\u201346.6 kb");
  const tiny = await figure({ ...view, zoom: 12 }, run);                   // a few genes: 24.3 to 27.6 kb
  const [a, b] = texts(tiny, "row")[0].s.match(/([\d.]+)\u2013([\d.]+) kb$/).slice(1);
  assert.notEqual(a, b);
});

test("one drawing mode per figure: the top row decides between arrows with gene ribbons and ticks with block bands", async () => {
  // A has a gene every 10 kb, B one every 1 kb, so at A's scale B shows ten times as many genes
  const every = (n, step, len) => range(0, n).map(k => ({ start: step * (k + 1), end: step * (k + 1) + len }));
  const run = await makeRun({ genomes: { A: { chr1: every(60, 10000, 3000) }, B: { chr1: every(600, 1000, 600) } },
                              pairs: { "A.vs.B": range(0, 60).map(k => [k, 10 * k + 9, 0.4, 1]) } });
  const of = (fig, g) => genes(fig).filter(it => it.gene.startsWith(g + ":"));
  // A on top, 41 genes wide enough for arrows: B's 400 narrow genes stay single genes with their own ribbons
  const sparse = await figure(await newView(run, run.find("A_30", "A")), run);
  assert.equal(of(sparse, "A").length, 41);
  assert.ok(of(sparse, "B").length > 350);
  assert.equal(flat(sparse).filter(it => it.ticks || it.band).length, 0);
  assert.ok(flat(sparse).filter(it => it.ribbon).length >= 39);
  // B on top and zoomed out to 400 narrow genes: A's 40 wide genes are ticks too, joined by one band
  const dense = await figure({ ...(await newView(run, run.find("B_309", "B"))), zoom: 0.1 }, run);
  assert.ok(of(dense, "B").length <= 1 && of(dense, "A").length <= 1);         // only the searched gene and its copy
  assert.ok(flat(dense).filter(it => it.ticks).reduce((n, it) => n + it.n, 0) > 400);
  assert.equal(flat(dense).filter(it => it.band).length, 1);
});

test("zoomed out, a block band never takes the black of the selected gene or a gene's own color", async () => {
  // the rows line up on the selected gene, so it is often the middle pair of the band on screen
  const every = n => range(0, n).map(k => ({ start: 1000 * (k + 1), end: 1000 * (k + 1) + 600 }));
  const run = await makeRun({ genomes: { A: { chr1: every(600) }, B: { chr1: every(600) } },
                              pairs: { "A.vs.B": range(0, 600).map(k => [k, k, 0.4, 1]) } });
  for (const k of range(295, 306)) {
    const view = { ...(await newView(run, run.find("A_" + k, "A"))), zoom: 0.1 };
    const bands = flat(await figure(view, run)).filter(it => it.band);
    assert.equal(bands.length, 1);
    assert.match(bands[0].fill, /^#[0-9a-f]{6}$/);
    assert.notEqual(bands[0].fill, "#1b1f24", `selected A_${k}: the band of the whole block is black`);
    // the selected gene itself is still traceable: black in both rows, joined by its own black ribbon
    const own = flat(await figure(view, run)).filter(it => it.ribbon);
    assert.deepEqual(own.map(it => it.fill), ["#1b1f24"]);
    const pink = flat(await figure({ ...view, focal: null, labels: { ["A_" + k]: { color: "#ff00ff" } } }, run)).filter(it => it.band);
    assert.notEqual(pink[0].fill, "#ff00ff", `A_${k} given its own color: the band of the whole block took it`);
  }
});

test("genes that overlap are drawn on separate lines, the selected gene on the row's own line", async () => {
  // A_3 is a long model (16-46 kb) that spans A_4, A_5 and A_6; A_5 and A_6 overlap each other too
  const plain = (from, n) => range(0, n).map(k => ({ start: from + 5000 * k, end: from + 5000 * k + 2000 }));
  const A = [...plain(1000, 3), { start: 16000, end: 46000 }, { start: 18000, end: 20000 }, { start: 24000, end: 27000 },
             { start: 26000, end: 28000 }, ...plain(50000, 20)];
  const run = await makeRun({ genomes: { A: { chr1: A }, B: { chr1: plain(1000, 27) } }, pairs: { "A.vs.B": line(0, 0, 27) } });
  const laneOf = (fig, name) => genes(fig).find(it => it.gene === name).lane;
  const topOf = it => Number(/^M[-\d.]+,([-\d.]+)/.exec(it.d)[1]);                 // the upper edge of a gene's shape
  const fig = await figure(await open(run, "A_5"), run);
  assert.equal(laneOf(fig, "A:5"), 0);                       // the selected gene stays on the line of the row
  assert.equal(laneOf(fig, "A:3"), 1);                       // the long model that spans it
  assert.equal(laneOf(fig, "A:6"), 2);                       // overlaps both
  assert.equal(laneOf(fig, "A:4"), 0);                       // inside the long model, but free on the row's line
  assert.ok(genes(fig).filter(it => !["A:3", "A:6"].includes(it.gene)).every(it => it.lane === 0));
  // no two genes of one line overlap on the page
  for (const g of ["A", "B"]) for (const lane of [0, 1, 2]) {
    const on = genes(fig).filter(it => it.gene.startsWith(g + ":") && it.lane === lane).sort((u, v) => u.x0 - v.x0);
    for (let k = 1; k < on.length; k++) assert.ok(on[k].x0 >= on[k - 1].x1 - 1e-6, `${on[k - 1].gene} and ${on[k].gene} share a line`);
  }
  // each line lies under the one before, and the next row moves down to make room
  const step = topOf(genes(fig).find(it => it.gene === "A:3")) - topOf(genes(fig).find(it => it.gene === "A:5"));
  assert.ok(step >= 7 && step <= 10, `lines ${step} pt apart`);
  close(topOf(genes(fig).find(it => it.gene === "A:6")) - topOf(genes(fig).find(it => it.gene === "A:5")), 2 * step);
  const even = await figure(await open(run, "A_5", "A", { spacing: "order" }), run);
  assert.ok(genes(even).every(it => it.lane === 0));        // evenly spaced genes never overlap
  close((fig.rows[1].y - fig.rows[0].y) - (even.rows[1].y - even.rows[0].y), 2 * step);
  assert.equal(fig.rows[0].lanes, 3);
  assert.equal(fig.rows[1].lanes, 1);
  // a ribbon leaves a gene of an upper line through a pale stem that runs down past the lines under it
  const stems = flat(fig).filter(it => it.stem);
  assert.ok(stems.length >= 20);                             // every paired gene of row A but those on its last line
  // with B on top, ribbons reach A's lower lines through a stem from the top of the row
  const under = await figure(await open(run, "B_5", "B"), run);
  assert.equal(laneOf(under, "A:5"), 0);
  assert.equal(laneOf(under, "A:3"), 1);
  const reach = flat(under).filter(it => it.stem);
  assert.equal(reach.length, 2);                             // to A_3 and A_6, the two genes off the row's line
  close(Math.max(...reach.map(it => it.y1)), topOf(genes(under).find(it => it.gene === "A:6")) - 0.8);
});

test("a row lines up on one of its matches, so it never opens on an empty stretch", async () => {
  // B has the two halves of A's region 400 kb apart, with no gene in between
  const far = range(0, 60).map(k => ({ start: 1000 * (k + 1) + (k < 28 ? 0 : 400000), end: 1000 * (k + 1) + 600 + (k < 28 ? 0 : 400000) }));
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: far } }, pairs: { "A.vs.B": line(0, 0, 60).filter(p => p[0] < 29 || p[0] > 31) } });
  const c = run.genome("A").cols, view = await newView(run, { kind: "region", genome: "A", seq: "chr1", start: c.start[10], end: c.end[50] });
  const fig = await figure(view, run), at = id => genes(fig).find(g => g.gene === id);
  assert.ok(fig.rows[1].i1 - fig.rows[1].i0 > 10);
  const mid = g => (g.x0 + g.x1) / 2;
  close(mid(at("B:28")), mid(at("A:28")), 0.02);                      // half of the matches lie here, right under their partners
});

test("a gene in the middle that moved to the far end does not pull its row off the page", async () => {
  // genes 195-205 of A sit at the start of B's chromosome; the others keep their order
  const at = range(0, 400).map(k => k >= 195 && k <= 205 ? k - 195 : k < 195 ? k + 11 : k);
  const run = await makeRun({ genomes: { A: { chr1: 400 }, B: { chr1: 400 } }, pairs: { "A.vs.B": at.map((b, a) => [a, b, 0.4, 1]) } });
  const fig = await figure(await newView(run, run.find("chr1:1-402,000", "A")), run);
  assert.ok(fig.rows[1].i1 - fig.rows[1].i0 + 1 > 385, `${fig.rows[1].i1 - fig.rows[1].i0 + 1} genes of B on the page`);
});

test("after a drag the rows line up with what the top row shows, and the top row stays where it was dropped", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 300 }, B: { chr1: 150, chr2: 400 } },
                              pairs: { "A.vs.B": [...line(0, 0, 150), ...line(150, 350, 150)] } });
  for (const spacing of ["bp", "order"]) {
    const view = { ...await newView(run, run.find("A_50", "A")), spacing, pan: -4.6 };
    const before = await figure(view, run), next = { ...view, ...await follow(run, view, before.rows[0]) }, after = await figure(next, run);
    assert.ok(!genes(before).some(g => g.gene.startsWith("B:") && g.grp != null), "the case this test is about");
    const top = f => genes(f).filter(g => g.gene.startsWith("A:")).map(g => [g.gene, g.x0, g.x1]);
    assert.deepEqual(top(after), top(before));
    const b = genes(after).filter(g => g.gene.startsWith("B:"));
    assert.ok(b.length > 35 && b.every(g => g.grp != null), spacing);
    for (const g of b) { const a = genes(after).find(x => x.gene === "A:" + g.grp); if (a) close(a.x0, g.x0, 0.02); }
  }
});

test("the key says what a gray gene is", async () => {
  const run = await three(), fig = await figure(await open(run, "A_30"), run);
  assert.ok(texts(fig, "key").some(t => t.s === "no partner on this page"));
});

test("genes paired only among the lower rows share a color of their own; genes with no partner on the page stay gray", async () => {
  // A's genes 20-39 have no partner. B and C are paired all along (C runs the other way), except
  // genes 30-32 of B. D's gene 25 is paired with C's only, its gene 27 with B's gene 12 as well.
  const same = range(0, 60).filter(i => i < 20 || i > 39), run = await makeRun({
    genomes: { A: { chr1: 60 }, B: { chr1: 60 }, C: { chr1: 60 }, D: { chr1: 60 } }, tree: "(((A:1,B:1):1,C:2):1,D:3);",
    pairs: { "A.vs.B": same.map(i => [i, i, 0.4, 1]), "A.vs.C": same.map(i => [i, 59 - i, 0.4, 1]), "A.vs.D": range(5, 15).map(i => [i, i, 0.4, 1]),
             "B.vs.C": range(0, 60).filter(i => i < 30 || i > 32).map(i => [i, 59 - i, 0.4, 1]), "C.vs.D": [[34, 25, 0.5, 2]], "B.vs.D": [[12, 27, 0.5, 2]] } });
  const view = { ...await newView(run, run.find("chr1:1-62,000", "A")), color: "pos" }, fig = await figure(view, run);
  const fill = id => genes(fig).find(g => g.gene === id).fill;
  const at = i => ramp(ELSEWHERE, i / 59), top = i => ramp(RAMP, i / 59);
  assert.equal(fill("B:25"), at(25));                        // placed by the highest row that has it
  assert.equal(fill("C:34"), fill("B:25"));                  // its partner shares it
  assert.equal(fill("D:25"), fill("B:25"));                  // and so does a partner's partner
  assert.notEqual(fill("B:22"), fill("B:38"));               // the color still tells the order
  for (const id of ["B:31", "C:28", "D:40"]) assert.equal(fill(id), GRAY, id);
  assert.equal(fill("B:10"), top(10));                       // genes that go with the top row are as before
  assert.equal(fill("D:27"), top(12));                       // paired with a gene that does: the color of that gene
  const violet = flat(fig).filter(it => it.ribbon && it.fill === at(25));
  assert.ok(violet.length >= 2);                             // the ribbons carry it too
  const keys = f => texts(f, "key").map(t => t.s);
  assert.ok(keys(fig).includes("paired among the other rows only") && keys(fig).includes("no partner on this page"));
  assert.ok(!keys(await figure(await open(await three(), "A_30"), await three())).includes("paired among the other rows only"));
  const ks = await figure({ ...view, color: "ks" }, run);    // Ks to the top row has nothing to say about them
  assert.equal(genes(ks).find(g => g.gene === "B:25").fill, GRAY);
});
