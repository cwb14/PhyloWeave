import test from "node:test";
import assert from "node:assert/strict";
import { packRun, makeRun } from "./helpers.mjs";

test("a gene is found by its ID, with its place, exons and proteins", async () => {
  const run = await packRun();
  const hit = run.find("A_g000002", "B");
  assert.equal(hit.kind, "gene");
  assert.deepEqual([hit.genome, hit.seq, hit.start, hit.end], ["A", "chr1", 2000, 2600]);
  const g = run.gene("A", hit.gene);
  assert.deepEqual(g.exons, [[2000, 2200], [2300, 2600]]);
  assert.deepEqual(g.prots, ["P2", "Q2"]);
  assert.equal(g.kind, "s");
  assert.equal(run.gene("B", 0).exons, null);
});

test("a protein name finds its gene in the top genome, in any letter case", async () => {
  const run = await packRun();
  for (const [text, top, name] of [["p4", "A", "A_g000004"], ["P4", "B", "B_g000004"],
                                   ["q2", "A", "A_g000002"]]) {
    const hit = run.find(text, top);
    assert.equal(hit.kind, "gene", text);
    assert.equal(run.gene(hit.genome, hit.gene).name, name);
  }
  const hit = run.find("Q2", "B");                  // only A has a gene that matched Q2
  assert.equal(hit.kind, "choose");
  assert.deepEqual(hit.choices.map(c => c.genome), ["A"]);
  assert.match(hit.message, /B/);
});

test("a protein carried by several genes of the top genome opens the best and lists the rest", async () => {
  const run = await makeRun({ genomes: { A: { chr1: [
    { start: 1000, prot: "X1,FAM" }, { start: 3000, prot: "FAM" }, { start: 5000, prot: "FAM,X3" }] } } });
  const hit = run.find("fam", "A");
  assert.equal(hit.kind, "gene");
  assert.equal(hit.gene, 1);                        // the gene whose best protein it is, first on the chromosome
  assert.deepEqual(hit.choices.map(c => c.gene), [2, 0]);
});

test("a region goes to the top genome when it has the sequence", async () => {
  const run = await packRun();                      // A and B both have a chr1
  let hit = run.find("chr1:1,001-1,600", "B");
  assert.deepEqual([hit.kind, hit.genome, hit.start, hit.end], ["region", "B", 1000, 1600]);
  hit = run.find("chr1:1,001-1,600", "A");
  assert.equal(hit.genome, "A");
  hit = run.find("scaf9:1-500", "B");               // only A has scaf9
  assert.deepEqual([hit.kind, hit.genome], ["region", "A"]);
});

test("a sequence that two other genomes share has to be chosen", async () => {
  const run = await makeRun({ genomes: { A: { a1: 5 }, B: { chr1: 5 }, C: { chr1: 5 } } });
  const hit = run.find("chr1:1-5000", "A");
  assert.equal(hit.kind, "choose");
  assert.deepEqual(hit.choices.map(c => c.genome), ["B", "C"]);
  assert.equal(hit.choices[0].start, 0);
});

test("what cannot be found says so", async () => {
  const run = await packRun();
  for (const text of ["nothing_like_this", "chrZ:1-100", "chr1", ""]) {
    const hit = run.find(text, "A");
    assert.equal(hit.kind, "none", text);
    assert.ok(hit.message.length > 10, text);
  }
  assert.match(run.find("chr1", "A").message, /chr1:1-/);     // shows how to write a region
});

test("a window around one gene holds 41 genes where the chromosome allows", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 100, chr2: 10 } } });
  let w = run.window("A", "chr1", 50000, 50600);    // gene index 49 exactly
  assert.deepEqual([w.i0, w.i1], [29, 69]);
  assert.deepEqual(w.mark, { start: 50000, end: 50600 });
  w = run.window("A", "chr1", 2000, 2600);          // near the start: what exists to the left, the rest to the right
  assert.deepEqual([w.i0, w.i1], [0, 40]);
  w = run.window("A", "chr2", 3000, 3600);          // a short sequence: all of it, never the next sequence
  assert.deepEqual([w.i0, w.i1], [100, 109]);
  w = run.window("A", "chr1", 10000, 80000);        // a region wider than 41 genes opens as typed
  assert.deepEqual([w.i0, w.i1], [9, 78]);
  assert.equal(w.mark, null);
});

test("a region that holds no gene opens on the nearest genes and says so", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 100 } } });
  const w = run.window("A", "chr1", 50700, 50900);  // between two genes
  assert.equal(w.i1 - w.i0 + 1, 41);
  assert.ok(w.i0 <= 49 && w.i1 >= 50);
  assert.match(w.message, /no gene/);
  const far = run.window("A", "chr1", 900000, 900100);        // beyond the last gene
  assert.equal(far.i1, 99);
});

test("partners are the genes the tables pair, with Ks or none", async () => {
  const run = await packRun();
  const ab = await run.partners("A", "B"), ba = await run.partners("B", "A");
  const name = (gid, i) => run.gene(gid, i).name, a = run.find("A_g000003", "A").gene;
  assert.deepEqual(ab.get(a).map(p => [name("B", p.i), p.ks, p.block]), [["B_g000003", 0.3, 1]]);
  const a10 = run.find("A_g000010", "A").gene;
  assert.deepEqual(ab.get(a10).map(p => [name("B", p.i), p.ks, p.block]), [["B_g000008", null, 2]]);
  assert.equal(name("A", ba.get(ab.get(a10)[0].i)[0].i), "A_g000010");
  const aa = await run.partners("A", "A");          // within a genome, both ways round
  const d = run.find("A_d000001", "A").gene;
  assert.equal(name("A", aa.get(d)[0].i), "A_g000003");
  assert.equal(name("A", aa.get(a)[0].i), "A_d000001");
  assert.equal((await run.partners("B", "B")).size, 0);
});

test("a long gene that starts far to the left and reaches into a stretch is one of its genes", async () => {
  // gene 0 runs from 1,000 to 30,000 and spans the short genes 1 to 4; gene 5 lies beyond it
  const genes = [{ start: 1000, end: 30000 }, { start: 2000, end: 2600 }, { start: 5000, end: 5600 }, { start: 9000, end: 9600 },
                 { start: 26000, end: 26600 }, { start: 31000, end: 31600 }];
  const run = await makeRun({ genomes: { A: { chr1: genes } } });
  const held = (start, end) => { const w = run.window("A", "chr1", start, end, 0); return [w.i0, w.i1]; };
  assert.deepEqual(held(20000, 27000), [0, 4]);          // the long gene and gene 4; 1 to 3 lie between them in order
  assert.deepEqual(held(29000, 32000), [0, 5]);          // only the long gene's end and gene 5 are in the stretch
  assert.deepEqual(held(30000, 32000), [5, 5]);          // half-open: the long gene ends at 30,000
  assert.deepEqual(held(100, 900), [0, -1]);             // before every gene
});
