import test from "node:test";
import assert from "node:assert/strict";
import { makeRun, range } from "./helpers.mjs";
import { findRows, ribbons, anchors, LINK, MIN_MATCH } from "../../src/phyloweave/viewer/regions.mjs";

const top = { genome: "A", seq: "chr1", i0: 10, i1: 30 };
const pick = (rows, gid) => rows.filter(r => r.genome === gid && r.via !== "top")
  .map(r => [r.i0, r.i1, r.matched, r.dir, r.via]);
const line = (a0, b0, n, step = 1) => range(0, n).map(k => [a0 + k, b0 + step * k, 0.5, 1]);

test("the linking distance and the smallest row are PhyloWeave's own", () => {
  assert.equal(LINK, 20);
  assert.equal(MIN_MATCH, 4);
});

test("the genes paired with the top row form one region per stretch", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": line(10, 12, 21) } });
  const rows = await findRows(run, top);
  assert.deepEqual(rows[0], { genome: "A", seq: "chr1", i0: 10, i1: 30, matched: 21, dir: 1, via: "top" });
  assert.deepEqual(pick(rows, "B"), [[12, 32, 21, 1, "pair"]]);
});

test("partners more than 20 genes apart are two regions, 20 apart are one", async () => {
  const far = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": [...line(10, 10, 5), ...line(15, 35, 6)] } });
  assert.deepEqual(pick(await findRows(far, top), "B"), [[35, 40, 6, 1, "pair"], [10, 14, 5, 1, "pair"]]);
  const near = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                               pairs: { "A.vs.B": [...line(10, 10, 5), ...line(15, 34, 6)] } });
  assert.deepEqual(pick(await findRows(near, top), "B"), [[10, 39, 11, 1, "pair"]]);
});

test("partners on different sequences are different regions", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 30, chr2: 30 } },
                              pairs: { "A.vs.B": [...line(10, 25, 5), ...line(15, 30, 5)] } });
  assert.deepEqual(pick(await findRows(run, top), "B").map(r => r.slice(0, 2)), [[25, 29], [30, 34]]);
});

test("fewer than four matched genes is not a row", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": line(10, 10, 3) } });
  assert.equal((await findRows(run, top)).length, 1);
  const four = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                               pairs: { "A.vs.B": line(10, 10, 4) } });
  assert.equal((await findRows(four, top)).length, 2);
});

test("only partners of the genes in the top row count", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": line(0, 0, 60) } });
  assert.deepEqual(pick(await findRows(run, top), "B"), [[10, 30, 21, 1, "pair"]]);
});

test("a region that runs the other way is turned", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": line(10, 50, 21, -1) } });
  assert.deepEqual(pick(await findRows(run, top), "B"), [[30, 50, 21, -1, "pair"]]);
});

test("a copy paired only with its own genome's copy is still a row", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": line(10, 10, 11) },
                              dups: { B: line(10, 50, 11, -1) } });
  assert.deepEqual(pick(await findRows(run, top), "B"),
                   [[10, 20, 11, 1, "pair"], [40, 50, 11, -1, "own"]]);
});

test("the top genome's own copy of the region is a row", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60, chr2: 30 } },
                              dups: { A: [...line(10, 65, 8), [12, 13, 0.1, 9]] } });   // and one tandem pair inside the window
  assert.deepEqual(pick(await findRows(run, top), "A"), [[65, 72, 8, 1, "pair"]]);
});

test("a place with no partner anywhere is the top row alone", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } } });
  const rows = await findRows(run, top);
  assert.deepEqual(rows.map(r => r.via), ["top"]);
});

test("ribbons are direct between paired genes and indirect through the top row", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 }, C: { chr1: 60 } },
                              pairs: { "A.vs.B": line(10, 10, 11), "A.vs.C": line(10, 5, 11) },
                              dups: { B: line(10, 40, 11) } });
  const rows = await findRows(run, top), b = rows.filter(r => r.genome === "B"), c = rows.find(r => r.genome === "C");
  const direct = await ribbons(run, rows[0], b[0], rows[0]);
  assert.equal(direct.length, 11);
  assert.ok(direct.every(r => r.direct && r.b === r.a));
  const sibling = await ribbons(run, b[0], b[1], rows[0]);       // the two copies in B
  assert.ok(sibling.length === 11 && sibling.every(r => r.direct && r.b === r.a + 30));
  const across = await ribbons(run, b[1], c, rows[0]);           // B's second copy and C: never paired
  assert.equal(across.length, 11);
  assert.ok(across.every(r => !r.direct && r.b === r.a - 35));
  const none = await ribbons(run, b[1], { ...c, i0: 30, i1: 40 }, rows[0]);
  assert.equal(none.length, 0);
});

test("every gene knows its gene of the top row, and its Ks when the two are paired", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 60, chr2: 30 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": [...line(10, 10, 11), [70, 30, 0.9, 5]] },
                              dups: { B: line(10, 40, 11) } });
  const ofB = await anchors(run, top, { genome: "B" });
  assert.deepEqual(ofB(15), { t: 15, ks: 0.5, direct: true });
  assert.deepEqual(ofB(45), { t: 15, ks: null, direct: false });   // through B's own copy
  assert.equal(ofB(30), null);                                     // paired with another chromosome of A
  assert.equal(ofB(55), null);
  const ofTop = await anchors(run, top, { genome: "A", via: "top" });
  assert.deepEqual(ofTop(12), { t: 12, ks: null, direct: true });  // a gene of the top row is its own
});

test("a copy on the top row's own chromosome is colored by its partner, not by itself", async () => {
  const run = await makeRun({ genomes: { A: { chr1: 90 } }, dups: { A: line(10, 70, 8) } });
  const rows = await findRows(run, top);
  assert.deepEqual(pick(rows, "A"), [[70, 77, 8, 1, "pair"]]);
  const of = await anchors(run, top, rows[1]);
  assert.deepEqual(of(72), { t: 12, ks: 0.5, direct: true });
  assert.equal(of(80), null);
});

test("a gene whose partner lies outside the top row as shown has no gene there", async () => {
  // B's genes 40-44 pair with A's genes 50-54: same chromosome as the top row, but beyond it
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 } },
                              pairs: { "A.vs.B": [...line(10, 10, 21), ...line(50, 40, 5)] } });
  const of = await anchors(run, top, { genome: "B" });
  assert.equal(of(42), null);
  assert.deepEqual(of(12), { t: 12, ks: 0.5, direct: true });
  const wider = await anchors(run, { ...top, i1: 55 }, { genome: "B" });   // after panning the top row that far
  assert.deepEqual(wider(42), { t: 52, ks: 0.5, direct: true });
});
