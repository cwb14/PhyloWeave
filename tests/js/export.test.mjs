// Saving the figure (PDF, SVG, PNG resolution) and the view code that redraws it.
import { test } from "node:test";
import assert from "node:assert/strict";
import { writeFileSync } from "node:fs";
import { figure, newView } from "../../src/phyloweave/viewer/figure.mjs";
import { toSVG } from "../../src/phyloweave/viewer/svg.mjs";
import { toPDF } from "../../src/phyloweave/viewer/pdf.mjs";
import { pngDpi } from "../../src/phyloweave/viewer/pdf.mjs";
import { pdfMisses } from "../../src/phyloweave/viewer/pdf.mjs";
import { encode, decode, belongs, complete } from "../../src/phyloweave/viewer/viewcode.mjs";
import { parseBED } from "../../src/phyloweave/viewer/tracks.mjs";
import { makeRun, range } from "./helpers.mjs";

const OUT = process.env.PW_OUT;
const latin1 = bytes => Buffer.from(bytes).toString("latin1");

async function scene() {
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60 }, C: { chr1: 60 } }, tree: "((A:1,B:1):1,C:2);",
                              labels: { A: "Arabidopsis thaliana", B: "Brassica rapa", C: "Raphanus sativus" },
                              pairs: { "A.vs.B": range(10, 31).map(i => [i, 40 - i, 0.4, 1]), "A.vs.C": range(12, 28).map(i => [i, i + 3, 0.9, 1]) } });
  run.addTrack({ genome: "A", label: "My features", features: parseBED("chr1\t26050\t26550\tmine\t0\t+\nchr1\t26400\t27300\tother\t0\t-").features });
  const view = await newView(run, run.find("A_25", "A"));
  view.labels = { A_27: { text: "Caf\u00e9 \u03b2-locus (x)", color: "#cc3311" } };
  return { run, view };
}

test("the view code brings back exactly the same view", async () => {
  const { run, view } = await scene();
  Object.assign(view, { open: { B: true }, hidden: ["C"], swaps: ["A|B"], spacing: "order", color: "ks", zoom: 2.5, pan: -0.125, widthMm: 120,
                        tracks: { "file:1": { label: "Renamed \u2192", color: "#123456" } } });
  const code = encode(view);
  assert.match(code, /^pw1:[A-Za-z0-9_-]+$/);
  const back = await complete(decode("  " + code + "\n"), run);         // pasted with stray spaces
  assert.ok(belongs(back, run));
  const rowsOf = v => v.rows.map(r => [r.genome, r.seq, r.i0, r.i1, r.dir, r.via].join(" ")).sort();
  assert.deepEqual({ ...back, rows: rowsOf(back) }, { ...view, rows: rowsOf(view) });
  const a = await figure(view, run), b = await figure(back, run);
  assert.deepEqual(b.items, a.items);
});

test("the view code holds only the rows that are drawn; the other copies are found again when it is read", async () => {
  // B carries the region twice (chr1 and chr2); only its best copy is drawn until "+1 copy" is pressed
  const run = await makeRun({ genomes: { A: { chr1: 60 }, B: { chr1: 60, chr2: 60 }, C: { chr1: 60 } }, tree: "((A:1,B:1):1,C:2);",
                              pairs: { "A.vs.B": [...range(10, 41).map(i => [i, i, 0.4, 1]), ...range(14, 36).map(i => [i, 60 + i, 0.5, 2])],
                                       "A.vs.C": range(10, 41).map(i => [i, i, 0.9, 3]) } });
  const view = await newView(run, run.find("A_25", "A"));
  assert.equal(view.rows.filter(r => r.genome === "B").length, 2);
  const closed = decode(encode(view));
  assert.equal(closed.rows.filter(r => r.genome === "B").length, 1);
  assert.ok(encode(view).length < encode({ ...view, open: { B: true } }).length);
  const back = await complete(closed, run);
  assert.deepEqual(back.rows.filter(r => r.genome === "B"), view.rows.filter(r => r.genome === "B"));
  assert.deepEqual((await figure(back, run)).items, (await figure(view, run)).items);
  // a row taken out by the user stays out: C's only row, and B's second copy once B is open
  const cut = { ...view, open: { B: true }, rows: view.rows.filter(r => r.genome === "A" || (r.genome === "B" && r.seq === "chr1")) };
  assert.deepEqual((await complete(decode(encode(cut)), run)).rows, cut.rows);
});

test("the view code keeps where the figure was dragged to and what was done to its rows by hand", async () => {
  const { run, view } = await scene();
  assert.equal(JSON.parse(Buffer.from(encode(view).slice(4), "base64url")).length, 18);    // nothing more to say: the code stays short
  const rows = view.rows.map(r => r.genome === "B" ? { ...r, dir: -r.dir, turned: true } : r).filter(r => r.genome !== "C");
  const mine = { ...view, rows, pan: -0.3, at: { i0: 12, i1: 52 }, out: [{ genome: "C", seq: "chr1", i0: 15, i1: 30 }], placed: ["B"] };
  const back = decode(encode(mine));
  assert.ok(belongs(back, run));
  for (const key of ["rows", "at", "out", "placed", "pan"]) assert.deepEqual(back[key], mine[key], key);
  assert.deepEqual((await complete(back, run)).rows, mine.rows);
  assert.equal(belongs({ ...back, at: { i0: 12, i1: 400 } }, run), false);                  // beyond the genes of that sequence
  assert.equal(decode(encode({ ...mine, at: { i0: "1", i1: 2 } })), null);
  assert.equal(decode(encode({ ...mine, out: [{ genome: "C", seq: "chr1", i0: -3, i1: 2 }] })), null);
});

test("a view code cannot carry markup or a crash: colors are #rrggbb, every part is checked, and it names its run", async () => {
  const { run, view } = await scene();
  const evil = '#000"/><image href="x" onerror="alert(1)"/><path d="';
  assert.equal(decode(encode({ ...view, labels: { A_27: { text: "x", color: evil } } })), null);
  assert.equal(decode(encode({ ...view, tracks: { "file:1": { color: evil } } })), null);
  assert.equal(decode(encode({ ...view, run: undefined })), null);
  assert.equal(decode(encode({ ...view, zoom: "2" })), null);
  assert.equal(decode(encode({ ...view, widthMm: 1e9 })), null);
  assert.equal(belongs({ ...decode(encode(view)), run: "another" }, run), false);
  assert.equal(belongs({ ...decode(encode(view)), top: { ...view.top, seq: "nowhere" } }, run), false);
  const fig = await figure(view, run);
  fig.items.push({ t: "path", d: "M0 0", fill: evil });
  const svg = toSVG(fig, { interactive: true });
  assert.doesNotMatch(svg, /<image/);
  assert.match(svg, /fill="#000&quot;/);
});

test("what is not a view code, or is one of another version or another run, is refused", async () => {
  const { run, view } = await scene();
  assert.equal(decode("nonsense"), null);
  assert.equal(decode(""), null);
  assert.equal(decode("pw1:%%%"), null);
  assert.equal(decode("pw1:" + Buffer.from("[1,2]").toString("base64url")), null);
  assert.equal(decode("pw1:" + Buffer.from('{"rows":"no"}').toString("base64url")), null);
  assert.equal(decode(encode(view).replace(/^pw1:/, "pw2:")), null);
  const other = await makeRun({ genomes: { A: { chr1: 12 }, Z: { chr1: 60 } } });
  assert.equal(belongs(decode(encode(view)), other), false);                // made with another run
  assert.equal(belongs({ ...decode(encode(view)), run: other.stamp }, other), false);   // and its genes are not in that run
});

test("the PDF is one page of vectors and text, with the view code inside", async () => {
  const { run, view } = await scene();
  const fig = await figure(view, run), code = encode(view);
  const bytes = toPDF(fig, { code }), pdf = latin1(bytes);
  assert.ok(bytes instanceof Uint8Array);
  assert.ok(pdf.startsWith("%PDF-1.4"));
  assert.ok(pdf.trimEnd().endsWith("%%EOF"));
  assert.match(pdf, new RegExp(`/MediaBox \\[0 0 510\\.24 ${(Math.round(fig.h * 100) / 100).toString().replace(".", "\\.")}\\]`));
  assert.ok(pdf.includes(code), "the view code is in the file");
  assert.match(pdf, /\/BaseFont \/Helvetica\b/);
  assert.match(pdf, /\/BaseFont \/Helvetica-Oblique\b/);
  assert.doesNotMatch(pdf, /FontFile/);                                    // no font is embedded
  assert.match(pdf, /\/ca 0\.32\b/);                                       // ribbons stay see-through
  assert.match(pdf, / re W n/);                                            // the track area is clipped
  // every object is where the table at the end says it is
  const at = +/startxref\s+(\d+)/.exec(pdf)[1];
  assert.ok(pdf.slice(at).startsWith("xref"));
  const offsets = [...pdf.slice(at).matchAll(/(\d{10}) 00000 n/g)].map(m => +m[1]);
  assert.ok(offsets.length >= 8);
  offsets.forEach((o, k) => assert.ok(pdf.slice(o).startsWith(`${k + 1} 0 obj`), `object ${k + 1}`));
  const length = +/\/Length (\d+)/.exec(pdf)[1], s = pdf.indexOf("stream\n") + 7;
  assert.equal(pdf.slice(s + length, s + length + 10), "\nendstream");
  writeFileSync(OUT + "/fig.pdf", bytes);
  const narrow = toPDF(await figure({ ...view, widthMm: 89 }, run), {});
  assert.match(latin1(narrow), /\/MediaBox \[0 0 252\.28 /);
  writeFileSync(OUT + "/fig89.pdf", narrow);
});

test("the SVG file keeps its text as text and holds the view code; nothing of the page comes along", async () => {
  const { run, view } = await scene();
  const fig = await figure(view, run), code = encode(view), svg = toSVG(fig, { code });
  assert.match(svg, /<text [^>]*>Arabidopsis thaliana<\/text>/);
  assert.ok(svg.includes(`<metadata>${code}</metadata>`));
  assert.doesNotMatch(svg, /data-/);
  assert.doesNotMatch(svg, /<script/);
  assert.doesNotMatch(svg, /<title>/);
  assert.match(svg, /width="510\.24pt"/);
  writeFileSync(OUT + "/export.svg", svg);
});

test("a PNG is stamped with its resolution", () => {
  const png = Buffer.from("iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==", "base64");
  const out = pngDpi(new Uint8Array(png), 300);
  assert.equal(out.length, png.length + 21);                              // one pHYs chunk: 9 bytes of data + 12
  assert.equal(latin1(out.slice(37, 41)), "pHYs");
  assert.equal(Buffer.from(out).readUInt32BE(41), 11811);                 // 300 dpi in pixels per meter
  assert.equal(out[49], 1);
  assert.deepEqual(pngDpi(new Uint8Array([1, 2, 3]), 300), new Uint8Array([1, 2, 3]));   // not a PNG: left alone
  writeFileSync(OUT + "/dpi.png", out);
});

test("the PDF writes Greek letters in the Symbol face every reader has, and names what it cannot write", async () => {
  const { run, view } = await scene();
  view.labels.A_27.text = "\u0394flc \u03b1/\u03b2 \u2640";
  const fig = await figure(view, run), pdf = latin1(toPDF(fig, {}));
  assert.match(pdf, /\/BaseFont \/Symbol/);
  assert.match(pdf, /\/F5 [\d.]+ Tf\n<44> Tj\n\/F1 [\d.]+ Tf\n<666c6320> Tj\n\/F5 [\d.]+ Tf\n<61> Tj/);     // Delta is D, alpha is a
  assert.equal(pdfMisses(fig), "\u2640");
  assert.equal(pdfMisses(await figure({ ...view, labels: {} }, run)), "");
});
