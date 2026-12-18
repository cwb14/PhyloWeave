// Small runs for tests: the tables of tests/conftest.py's tiny_run (PW_PACK), or a literal.
import { readFileSync } from "node:fs";
import { Run } from "../../src/phyloweave/viewer/run.mjs";

export async function packRun() {
  const pack = JSON.parse(readFileSync(process.env.PW_PACK, "utf8"));
  const run = new Run(pack.meta, async name => pack.chunks[name] ?? null);
  await run.init();
  return run;
}

// spec: { genomes: { A: { chr1: 30, chr2: [{start, end, strand, prot, kind, name}] } },
//         pairs: { "A.vs.B": [[geneOfA, geneOfB, ks, block], ...] }, dups: { A: [[i, j, ks, block]] },
//         tree: "(A,B);" }
// A number n makes n genes of 600 bp, 1 kb apart, named <genome>_<index>, protein <seq>p<k>.
export async function makeRun(spec) {
  const meta = { format: 1, version: "test", genomes: [], tree: spec.tree ?? "", tracks: [], notes: [] };
  const chunks = {};
  for (const [id, seqs] of Object.entries(spec.genomes)) {
    const c = { name: [], seq: [], start: [], end: [], strand: "", kind: "", prot: [], ex: [] };
    const list = [];
    Object.entries(seqs).forEach(([seq, genes], si) => {
      const arr = typeof genes === "number"
        ? Array.from({ length: genes }, (_, k) => ({ start: 1000 * (k + 1) })) : genes;
      const last = arr.length ? arr[arr.length - 1] : { start: 0 };
      list.push([seq, (last.end ?? last.start + 600) + 1000]);
      arr.forEach((g, k) => {
        c.name.push(g.name ?? `${id}_${c.name.length}`);
        c.seq.push(si);
        c.start.push(g.start);
        c.end.push(g.end ?? g.start + 600);
        c.strand += g.strand ?? "+";
        c.kind += g.kind ?? "1";
        c.prot.push(g.prot ?? `${seq}p${k + 1}`);
        c.ex.push(g.ex ?? null);
      });
    });
    chunks["genes:" + id] = c;
    meta.genomes.push({ id, label: spec.labels?.[id] ?? id, seqs: list, n: c.name.length });
  }
  const cols = rows => ({ a: rows.map(r => r[0]), b: rows.map(r => r[1]),
                          ks: rows.map(r => r[2] == null ? -1 : Math.round(r[2] * 1000)),
                          block: rows.map(r => r[3] ?? 1) });
  for (const [k, rows] of Object.entries(spec.pairs ?? {})) chunks["pairs:" + k] = cols(rows);
  for (const [k, rows] of Object.entries(spec.dups ?? {})) chunks["dups:" + k] = cols(rows);
  const run = new Run(meta, async name => chunks[name] ?? null);
  await run.init();
  return run;
}

export const range = (a, b) => Array.from({ length: b - a }, (_, i) => a + i);
