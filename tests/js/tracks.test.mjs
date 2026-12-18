// Your own BED and GFF3 files as tracks: reading them, dirty input, stacking, drawing, searching.
import { test } from "node:test";
import assert from "node:assert/strict";
import { sniff, parseBED, parseGFF3, readFeatures, genomesFor, stack } from "../../src/phyloweave/viewer/tracks.mjs";
import { figure, newView } from "../../src/phyloweave/viewer/figure.mjs";
import { toSVG } from "../../src/phyloweave/viewer/svg.mjs";
import { makeRun, packRun, range } from "./helpers.mjs";

const flat = fig => fig.items.flatMap(it => it.t === "clip" ? it.items : [it]);
const T = "\t";

test("BED counts from 0 and leaves the end out; GFF3 counts from 1 and includes it", () => {
  const bed = parseBED("chr1\t10\t20\n").features[0], gff = parseGFF3("chr1\t.\tgene\t11\t20\t.\t+\t.\tID=g1\n").features[0];
  assert.deepEqual([bed.seq, bed.start, bed.end], ["chr1", 10, 20]);
  assert.deepEqual([gff.seq, gff.start, gff.end], ["chr1", 10, 20]);
  assert.equal(bed.strand, ".");
  assert.equal(gff.strand, "+");
});

test("GFF3 lines joined by Parent are one feature", () => {
  const text = ["##gff-version 3",
    ["chr1", "src", "gene", 101, 900, ".", "-", ".", "ID=gene1;Name=FLC"].join(T),
    ["chr1", "src", "mRNA", 101, 900, ".", "-", ".", "ID=tx1;Parent=gene1"].join(T),
    ["chr1", "src", "CDS", 101, 300, ".", "-", "0", "ID=cds1;Parent=tx1"].join(T),
    ["chr1", "src", "CDS", 601, 900, ".", "-", "0", "ID=cds1;Parent=tx1"].join(T),
    ["chr1", "src", "repeat_region", 2001, 2500, ".", ".", ".", "Name=Copia%3B1"].join(T)].join("\n");
  const { features, skipped } = parseGFF3(text);
  assert.equal(skipped, 0);
  assert.equal(features.length, 2);
  const [gene, te] = features;
  assert.deepEqual([gene.start, gene.end, gene.strand, gene.type, gene.name], [100, 900, "-", "gene", "FLC"]);
  assert.deepEqual(gene.parts, [[100, 300], [600, 900]]);
  for (const n of ["gene1", "FLC", "tx1"]) assert.ok(gene.names.includes(n), n);
  assert.deepEqual([te.start, te.end, te.type, te.name, te.parts], [2000, 2500, "repeat_region", "Copia;1", null]);
});

test("GFF3: children listed before their parent, and exons when there is no CDS", () => {
  const text = [["c", ".", "exon", 1, 10, ".", "+", ".", "Parent=t"].join(T), ["c", ".", "exon", 21, 30, ".", "+", ".", "Parent=t"].join(T),
                ["c", ".", "mRNA", 1, 30, ".", "+", ".", "ID=t;Parent=g"].join(T), ["c", ".", "gene", 1, 30, ".", "+", ".", "ID=g"].join(T),
                ["c", ".", "CDS", 50, 60, ".", "+", ".", "Parent=nobody"].join(T)].join("\n");
  const { features } = parseGFF3(text);
  assert.equal(features.length, 2);
  assert.deepEqual(features[0].parts, [[0, 10], [20, 30]]);
  assert.deepEqual([features[1].type, features[1].start, features[1].end], ["CDS", 49, 60]);   // its parent is not in the file
});

test("BED12 blocks become parts and itemRgb a color", () => {
  const f = parseBED("chr1\t1000\t2000\tmyGene\t0\t+\t1000\t2000\t255,0,0\t2\t100,200\t0,800\n").features[0];
  assert.deepEqual(f.parts, [[1000, 1100], [1800, 2000]]);
  assert.equal(f.color, "#ff0000");
  assert.deepEqual([f.name, f.strand], ["myGene", "+"]);
  assert.equal(parseBED("chr1\t1\t2\tx\t0\t+\t1\t2\t0\n").features[0].color, null);
});

test("dirty input: Windows line ends, blank, comment, track and browser lines, broken lines", () => {
  const text = "browser position chr1:1-100\r\ntrack name=mine\r\n# a comment\r\n\r\nchr1\t10\t20\tok\r\nchr1\t5\r\nchr1\t30\t20\r\nchr1\tten\t20\r\nchr1 40 50 spaces\r\n";
  const { features, skipped } = parseBED(text);
  assert.deepEqual(features.map(f => f.name), ["ok", "spaces"]);
  assert.equal(features[0].end, 20);                   // no stray carriage return
  assert.equal(skipped, 3);
  const g = parseGFF3("##gff-version 3\r\nchr1\t.\tgene\t5\t9\t.\t+\t.\tID=a\r\n\r\nchr1\t.\tgene\t9\t5\t.\t+\t.\tID=b\r\nchr1\t.\tgene\n" +
                      "chr1\t.\tgene\tx\t9\t.\t+\t.\tID=c\r\n##FASTA\r\n>chr1\r\nACGT\r\nchr1\t.\tgene\t1\t2\t.\t+\t.\tID=after\r\n");
  assert.deepEqual(g.features.map(f => f.name), ["a"]);
  assert.equal(g.skipped, 3);
});

test("which format a file is, by its name and else by its lines", () => {
  assert.equal(sniff("te.bed", ""), "bed");
  assert.equal(sniff("te.BED.gz", ""), "bed");
  assert.equal(sniff("genes.gff3", ""), "gff3");
  assert.equal(sniff("genes.gff.gz", ""), "gff3");
  assert.equal(sniff("features.txt", "# x\nchr1\t.\tgene\t11\t20\t.\t+\t.\tID=g1\n"), "gff3");
  assert.equal(sniff("features.txt", "track name=x\nchr1\t10\t20\n"), "bed");
  assert.equal(sniff("notes.txt", "hello there\n"), null);
  assert.equal(sniff("genes.gtf", "chr1\tx\tgene\t11\t20\t.\t+\t.\tgene_id \"g1\";\n"), null);   // GTF is not GFF3
  assert.equal(readFeatures("gff3", "chr1\t.\tgene\t11\t20\t.\t+\t.\tID=g1\n").features.length, 1);
});

test("a track belongs to every genome that has one of its sequences", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 5 }, B: { chr1: 5, chr2: 5 }, C: { scaf: 5 } } });
  assert.deepEqual(genomesFor(parseBED("chr1\t1\t2\n").features, run.meta), ["A", "B"]);
  assert.deepEqual(genomesFor(parseBED("chr2\t1\t2\n").features, run.meta), ["B"]);
  assert.deepEqual(genomesFor(parseBED("chrX\t1\t2\n").features, run.meta), []);
});

test("overlapping features take different rows; abutting ones share a row", () => {
  const f = (start, end) => ({ start, end });
  assert.deepEqual(stack([f(0, 10), f(5, 15)]), [0, 1]);
  assert.deepEqual(stack([f(0, 10), f(10, 20)]), [0, 0]);
  assert.deepEqual(stack([f(0, 100), f(10, 20), f(20, 30), f(15, 40)]), [0, 1, 1, 2]);   // a nested pile
  assert.deepEqual(stack([f(5, 15), f(0, 10)]), [1, 0]);                                  // answers in the order given
});

async function withTrack(format = "bed", text = null) {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": range(10, 31).map(i => [i, 40 - i, 0.5, 1]) } });      // B is inverted
  // A's genes: gene i at 1000*(i+1) .. +600. Three features near A_25 (26,000-26,600); one of B's near B_15.
  text ??= ["chr1\t26050\t26550\tmyGene\t0\t+\t0\t0\t0", "chr1\t26400\t27300\tte<1>\t0\t-\t0\t0\t255,0,0", "chr1\t26550\t26900\tabut\t0\t.",
            "chr9\t1\t50\telsewhere"].join("\n");
  const { features } = readFeatures(format, text);
  return { run, features };
}

test("a track is drawn under the genes of its own genome only, in place", async () => {
  const { run, features } = await withTrack();
  const id = run.addTrack({ genome: "A", label: "Mine & <yours>", features });
  const fig = await figure(await newView(run, run.find("A_25", "A")), run);
  const feats = flat(fig).filter(it => it.feat), rowA = fig.rows[0], rowB = fig.rows[1];
  assert.equal(feats.length, 3);                                           // the one on chr9 is not drawn
  assert.ok(feats.every(it => it.y0 > rowA.y && it.y1 < rowB.y), "between A's genes and B's");
  const gene = flat(fig).find(it => it.gene === "A:25" && !it.part), my = feats.find(it => it.feat === `${id}:0`);
  const ppb = (gene.x1 - gene.x0) / 600;
  assert.ok(Math.abs(my.x0 - (gene.x0 + 50 * ppb)) < 0.01 && Math.abs(my.x1 - (gene.x1 - 50 * ppb)) < 0.01, "50 bp inside the gene on both sides");
  const [a, b, c] = [0, 1, 2].map(k => feats.find(it => it.feat === `${id}:${k}`));
  assert.ok(b.y0 >= a.y1, "the overlapping one sits in the next row");
  assert.equal(c.y0, a.y0);                                                // the abutting one shares the first row
  assert.ok(c.x0 > a.x1 - 0.01, "and stays a separate box");
  assert.equal(b.fill, "#ff0000");                                         // a BED color wins
  assert.notEqual(a.fill, "#ff0000");
  assert.ok(fig.rows[1].y - fig.rows[0].y > 22 + 2 * 4, "the row below moved down to make room");
  const label = fig.items.find(it => it.role === "track");
  assert.equal(label.s, "Mine & <yours>");
  assert.equal(label.fill, a.fill);                                        // the label teaches the color
  const page = toSVG(fig, { interactive: true });
  assert.match(page, /Mine &amp; &lt;yours&gt;/);
  assert.match(page, /<title>te&lt;1&gt;/);
  assert.doesNotMatch(toSVG(fig, {}), /<title>/);
});

test("on a turned row the track is mirrored with the genes", async () => {
  const { run } = await withTrack();
  run.addTrack({ genome: "B", label: "B things", features: parseBED("chr1\t16100\t16300\tleft\t0\t+\nchr1\t16700\t16900\tright\t0\t+").features });
  const fig = await figure(await newView(run, run.find("A_25", "A")), run);
  assert.equal(fig.rows[1].dir, -1);
  const [left, right] = ["left", "right"].map(n => flat(fig).find(it => it.feat && it.tip.startsWith(n)));
  assert.ok(left.x0 > right.x1, "what is left on the chromosome is drawn on the right");
  const gene = flat(fig).find(it => it.gene === "B:15" && !it.part);
  assert.ok(left.x0 > gene.x0 && left.x1 < gene.x1, "inside B_15, which holds it");
  assert.ok(right.x1 < gene.x0, "and the one past the gene's end is on the gene's left");
  assert.ok(left.y0 > fig.rows[1].y, "under B's genes");
});

test("with genes evenly spaced, features keep their place among the genes", async () => {
  const { run, features } = await withTrack();
  const id = run.addTrack({ genome: "A", label: "Mine", features });
  const view = { ...await newView(run, run.find("A_25", "A")), spacing: "order" };
  const fig = await figure(view, run), gene = flat(fig).find(it => it.gene === "A:25" && !it.part), next = flat(fig).find(it => it.gene === "A:26" && !it.part);
  const my = flat(fig).find(it => it.feat === `${id}:0`), te = flat(fig).find(it => it.feat === `${id}:1`);
  assert.ok(my.x0 > gene.x0 && my.x1 < gene.x1, "inside its gene");
  assert.ok(te.x0 > gene.x0 && te.x0 < gene.x1 && te.x1 > next.x0 && te.x1 < next.x1, "from inside one gene into the next");
});

test("GFF3 types get their own colors and a key; gene models are drawn with their parts", async () => {
  const gff = [["chr1", ".", "gene", 26001, 26600, ".", "+", ".", "ID=g;Name=mine"].join(T), ["chr1", ".", "mRNA", 26001, 26600, ".", "+", ".", "ID=t;Parent=g"].join(T),
               ["chr1", ".", "CDS", 26001, 26200, ".", "+", ".", "Parent=t"].join(T), ["chr1", ".", "CDS", 26401, 26600, ".", "+", ".", "Parent=t"].join(T),
               ["chr1", ".", "repeat_region", 27001, 27500, ".", ".", ".", "ID=r1"].join(T)].join("\n");
  const { run, features } = await withTrack("gff3", gff);
  const id = run.addTrack({ genome: "A", label: "Annotation", features });
  const view = { ...await newView(run, run.find("A_25", "A")), zoom: 6 };
  const fig = await figure(view, run), items = flat(fig);
  const gene = items.find(it => it.feat === `${id}:0` && !it.part), te = items.find(it => it.feat === `${id}:1`);
  assert.notEqual(gene.stroke ?? gene.fill, te.fill);
  assert.equal(items.filter(it => it.feat === `${id}:0` && it.part === "block").length, 2);
  const key = fig.items.filter(it => it.role === "key" && it.t === "text").map(it => it.s);
  assert.ok(key.includes("gene") && key.includes("repeat_region"), key.join());
  const one = { ...view, tracks: { [id]: { color: "#123456", label: "Renamed" } } };
  const fig2 = await figure(one, run);
  assert.equal(flat(fig2).find(it => it.feat === `${id}:1`).fill, "#123456");          // one color for the track when the user picks one
  assert.equal(fig2.items.find(it => it.role === "track").s, "Renamed");
  const off = await figure({ ...view, tracks: { [id]: { hide: true } } }, run);
  assert.equal(flat(off).filter(it => it.feat).length, 0);
  const bare = (await withTrack()).run;                                                // the same run with no track
  assert.equal(off.rows[1].y, (await figure(await newView(bare, bare.find("A_25", "A")), bare)).rows[1].y);
});

test("Find takes the name of a feature in a track", async () => {
  const { run, features } = await withTrack();
  assert.equal(run.find("myGene", "A").kind, "none");
  run.addTrack({ genome: "A", label: "Mine", features });
  const hit = run.find("myGene", "B");
  assert.deepEqual([hit.kind, hit.genome, hit.seq, hit.start, hit.end], ["feature", "A", "chr1", 26050, 26550]);
  assert.equal(run.find("MYGENE", "A").kind, "feature");
  const view = await newView(run, hit);
  assert.deepEqual(view.mark, { start: 26050, end: 26550 });
  assert.equal(view.rows[0].genome, "A");
  run.removeTrack(run.tracks[0].id);
  assert.equal(run.find("myGene", "A").kind, "none");
});

test("the tracks saved in the file with --track are read the same way", async () => {
  const run = await packRun(), saved = run.meta.tracks;
  assert.equal(saved.length, 1);
  await run.loadTracks();
  const t = run.tracks[0];
  assert.deepEqual([t.id, t.genome, t.label, t.n], ["track:0", "B", "My TEs", 2]);
  const hit = run.find("te_two", "A");
  assert.deepEqual([hit.kind, hit.genome, hit.start, hit.end], ["feature", "B", 12100, 12500]);
});

test("behind a track a ribbon is only a faint band, so the features stay readable", async () => {
  const { run, features } = await withTrack();
  run.addTrack({ genome: "A", label: "Mine", features });
  const fig = await figure(await newView(run, run.find("A_25", "A")), run), items = flat(fig);
  const ribbon = items.find(it => it.ribbon && it.grp === 25), stem = items.find(it => it.stem && it.grp === 25);
  const lowest = Math.max(...items.filter(it => it.feat).map(it => it.y1));
  assert.ok(stem.fo < ribbon.fo / 2);
  assert.ok(stem.y0 < items.find(it => it.feat).y0 && stem.y1 >= lowest, "the band spans the track rows");
  assert.ok(ribbon.y0 >= lowest, "the ribbon proper starts under them");
  assert.equal(items.filter(it => it.stem).length, items.filter(it => it.ribbon).length);
  const bare = (await withTrack()).run, none = flat(await figure(await newView(bare, bare.find("A_25", "A")), bare));
  assert.equal(none.filter(it => it.stem).length, 0);
});
