// The page: reads the run out of this file, and turns clicks into changes of the view.
import { Run } from "./run.mjs";
import { CODE } from "./run.mjs";
import { figure, newView, KIND_NAME } from "./figure.mjs";
import { follow } from "./regions.mjs";
import { anchors } from "./regions.mjs";
import { toSVG } from "./svg.mjs";
import { formatRegion, formatSpan } from "./coords.mjs";
import { sniff, readFeatures, genomesFor } from "./tracks.mjs";
import { toPDF, pngDpi } from "./pdf.mjs";
import { pdfMisses } from "./pdf.mjs";
import { encode, decode, belongs, complete } from "./viewcode.mjs";

const byId = id => document.getElementById(id);
const state = { run: null, view: null, fig: null, selected: null, query: "", drawing: false, again: false };

function el(tag, props = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) {
    if (k === "on") for (const [ev, fn] of Object.entries(v)) e.addEventListener(ev, fn);
    else if (v === true) e.setAttribute(k, "");
    else if (v !== false && v != null) e.setAttribute(k, v);
  }
  e.append(...kids.filter(k => k != null));
  return e;
}

async function readChunk(name) {
  const tag = document.getElementById("pw:" + name);
  if (!tag) return null;
  const packed = atob(tag.textContent), bytes = new Uint8Array(packed.length);
  for (let i = 0; i < packed.length; i++) bytes[i] = packed.charCodeAt(i);
  const text = await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).text();
  return JSON.parse(text);
}

function fail(message) {
  const box = byId("pw-error");
  box.textContent = message;
  box.hidden = false;
}

function say(message, choices = [], pick = null) {
  const box = byId("pw-msg");
  box.replaceChildren();
  box.hidden = !message;
  if (!message) return;
  box.append(el("span", {}, message));
  for (const c of choices) box.append(el("button", { type: "button", class: "small", on: { click: () => pick(c) } }, c.label));
}

// ---- drawing

async function draw(light = false) {
  if (state.drawing) { state.again = true; return; }
  state.drawing = true;
  try {
    do {
      state.again = false;
      state.fig = await figure(state.view, state.run);
      byId("pw-fig").innerHTML = toSVG(state.fig, { interactive: true });
    } while (state.again);
  } finally { state.drawing = false; }
  if (!light) { rowsPanel(); genePanel(); tracksPanel(); await describe(state.selected); }
  const b = document.body.dataset;
  b.rows = state.fig.rows.length;
  b.genes = state.fig.genes;
  if (!b.ready) performance.mark("pw-drawn");
  b.code = byId("pw-code").value = encode(state.view);
  b.ready = "1";
}

function sync() {
  const v = state.view;
  for (const b of byId("pw-spacing").querySelectorAll("button")) b.setAttribute("aria-pressed", b.dataset.v === v.spacing);
  byId("pw-color").value = v.color;
  byId("pw-width").value = String(v.widthMm);
  byId("pw-top").value = v.top.genome;
}

// ---- finding

async function openHit(hit) {
  const run = state.run;
  state.view = await newView(run, hit, state.view ?? {});
  state.selected = hit.gene != null ? { gid: hit.genome, i: hit.gene } : null;
  const others = hit.choices ?? [];
  say(state.view.message ?? (others.length ? `${others.length} more gene${others.length > 1 ? "s" : ""} of ${run.genome(hit.genome).label} matched this protein:` : ""),
      others, c => openHit({ kind: "gene", ...c, choices: [] }));
  sync();
  await draw();
}

async function go(text, topId = byId("pw-top").value) {
  const hit = state.run.find(text, topId);
  if (hit.kind === "none") { say(hit.message); return false; }
  state.query = text;
  byId("pw-q").value = text;
  if (hit.kind === "choose") {
    say(hit.message, hit.choices, c => openHit({ kind: c.gene != null ? "gene" : "region", ...c, choices: [] }));
    return false;
  }
  await openHit(hit);
  return true;
}

// Another genome on top. The last search is made again when it finds something in that genome (a
// protein, a sequence name both have); otherwise the view opens on the gene of that genome that
// matches the searched gene, or the gene in the middle of the top row.
async function setTop(id) {
  const run = state.run, v = state.view;
  if (!v || id === v.top.genome) return;
  const again = state.query ? run.find(state.query, id) : null;
  if (again && again.genome === id) { await go(state.query, id); return; }
  const top = { ...v.rows[0], ...v.at }, row = v.rows.find(r => r.genome === id && r.via !== "top");
  let best = -1;
  if (row) {
    const of = await anchors(run, top, row), code = v.focal ? run.byName.get(v.focal) : undefined;
    const aim = code !== undefined && Math.floor(code / CODE) === run.genome(top.genome).k && code % CODE >= top.i0 && code % CODE <= top.i1 ? code % CODE : (top.i0 + top.i1) / 2;
    let gap = Infinity;
    for (let i = row.i0; i <= row.i1; i++) {
      const a = of(i);
      if (a && Math.abs(a.t - aim) < gap) { gap = Math.abs(a.t - aim); best = i; }
    }
  }
  if (best < 0) {
    byId("pw-top").value = v.top.genome;
    say(`No region of ${run.genome(id).label} matches the one shown, so it cannot go on top here. Search one of its genes or regions to put it on top.`);
    return;
  }
  await go(run.gene(id, best).name, id);
}

// ---- the line of details under the figure

async function describe(sel) {
  const box = byId("pw-info"), run = state.run;
  if (!sel) { box.replaceChildren(el("span", { class: "dim" }, "Hover or click a gene to read about it.")); return; }
  const g = run.gene(sel.gid, sel.i), top = state.view.rows[0], parts = [el("b", {}, g.name)];
  if (g.prots.length) parts.push(el("span", {}, "matches " + g.prots.slice(0, 4).join(", ") + (g.prots.length > 4 ? ` and ${g.prots.length - 4} more` : "")));
  parts.push(el("span", {}, `${formatRegion(g.seq, g.start, g.end)} (${g.strand})`));
  parts.push(el("span", {}, KIND_NAME[g.kind] ?? ""));
  if (!g.prots.length) {
    // a gene of the duplicated-genes step only: it has copies in its own genome and, by the way
    // it was found, none recorded elsewhere, so no ribbon leads from it to another genome
    const label = run.genome(sel.gid).label, own = (await run.partners(sel.gid, sel.gid)).get(sel.i) ?? [];
    const copies = own.slice(0, 3).map(p => { const o = run.gene(sel.gid, p.i); return `${o.name} (${o.seq}${p.ks != null ? `, Ks ${p.ks.toFixed(2)}` : ""})`; });
    parts.push(el("span", {}, `found only when ${label} was compared with itself, so it has no partner in another genome` +
                              (copies.length ? `; cop${own.length > 1 ? "ies" : "y"} in ${label}: ${copies.join(", ")}${own.length > 3 ? ` and ${own.length - 3} more` : ""}` : "")));
  }
  if (top && sel.t != null) {
    const pairs = (await run.partners(sel.gid, top.genome)).get(sel.i) ?? [], p = pairs.find(x => x.i === sel.t);
    if (p && p.ks != null && sel.gid !== top.genome) parts.push(el("span", {}, `Ks ${p.ks.toFixed(2)} to ${run.genome(top.genome).label}`));
    const counts = [];
    for (const other of run.genomes) {
      if (state.view.hidden.includes(other.id) && other.id !== top.genome) continue;
      const n = ((await run.partners(top.genome, other.id)).get(sel.t) ?? []).length + (other.id === top.genome ? 1 : 0);
      counts.push(`${other.label} ${n}`);
    }
    parts.push(el("span", { class: "dim" }, "copies: " + counts.join(" \u00b7 ")));
  }
  box.replaceChildren(...parts);
}

// ---- side panel: genomes and rows

function rowsPanel() {
  const box = byId("pw-rows"), run = state.run, v = state.view, fig = state.fig;
  box.replaceChildren();
  if (!v.rows.length) return;
  const top = v.rows[0], shown = fig.groups.map(g => g.genome);
  const order = [...shown, ...run.genomes.map(g => g.id).filter(id => !shown.includes(id))];
  const act = fn => async () => { fn(); await draw(); }, place = id => { v.placed = [...new Set([...v.placed, id])]; };
  for (const id of order) {
    const g = run.genome(id), grp = fig.groups.find(x => x.genome === id), isTop = id === top.genome;
    const mine = v.rows.map((r, k) => [r, k]).filter(([r]) => r.genome === id), box_id = "pw-g-" + id;
    const tick = el("input", { type: "checkbox", id: box_id, checked: !v.hidden.includes(id) || isTop, disabled: isTop,
      on: { change: act(() => { v.hidden = tick.checked ? v.hidden.filter(x => x !== id) : [...v.hidden, id]; }) } });
    const head = el("div", { class: "genome" }, tick, el("label", { for: box_id, title: g.label }, g.label));
    if (grp && mine.length > 1) {
      const more = mine.length - 1;
      head.append(el("button", { type: "button", class: "small", on: { click: act(() => { v.open = { ...v.open, [id]: !v.open[id] }; }) } },
                     v.open[id] ? "fewer" : `+${more} ${more > 1 ? "copies" : "copy"}`));
    }
    box.append(head);
    if (!grp) continue;
    const visible = v.open[id] ? mine : mine.slice(0, 1);
    visible.forEach(([r, k], n) => {
      // the stretch the figure shows for this row (the same words as the figure's own label)
      const c = g.cols, shown = fig.rows.find(x => x.row === k), s = shown && shown.i1 >= shown.i0 ? shown : r;
      const where = shown && shown.i1 < shown.i0 ? r.seq : `${r.seq} ${formatSpan(c.start[s.i0], c.end[s.i1])}`;
      const line = el("div", { class: "rowline" }, el("span", { title: where }, where));
      const btn = (label, title, fn, off = false) => line.append(el("button", { type: "button", class: "small", title, disabled: off, on: { click: act(fn) } }, label));
      btn("\u21c4", "Turn this row around", () => { r.dir = -r.dir; r.turned = !r.turned; });
      if (visible.length > 1 && r.via !== "top") {
        btn("\u2191", "Move this row up", () => { const j = visible[n - 1][1]; [v.rows[j], v.rows[k]] = [v.rows[k], v.rows[j]]; place(id); }, n === 0 || visible[n - 1][0].via === "top");
        btn("\u2193", "Move this row down", () => { const j = visible[n + 1][1]; [v.rows[j], v.rows[k]] = [v.rows[k], v.rows[j]]; place(id); }, n === visible.length - 1);
      }
      if (r.via !== "top") btn("\u00d7", "Take this row out of the figure", () => { v.rows.splice(k, 1); v.out = [...v.out, { genome: r.genome, seq: r.seq, i0: r.i0, i1: r.i1 }]; });
      box.append(line);
    });
  }
}

// ---- side panel: the selected gene, its label and color

function genePanel() {
  const box = byId("pw-gene"), sel = state.selected, v = state.view;
  box.replaceChildren();
  if (!sel) { box.append(el("p", { class: "dim" }, "Click a gene.")); return; }
  const g = state.run.gene(sel.gid, sel.i), mine = v.labels[g.name] ?? {};
  const label = el("input", { type: "text", id: "pw-label", value: mine.text ?? "", placeholder: "a label for the figure" });
  const use = el("input", { type: "checkbox", id: "pw-usecolor", checked: !!mine.color });
  const color = el("input", { type: "color", id: "pw-gcolor", value: mine.color ?? "#cc3311" });
  const save = async () => {
    const next = { text: label.value.trim(), color: use.checked ? color.value : null };
    v.labels = { ...v.labels };
    if (next.text || next.color) v.labels[g.name] = next; else delete v.labels[g.name];
    await draw(true);
  };
  label.addEventListener("input", save);
  use.addEventListener("change", save);
  color.addEventListener("input", () => { use.checked = true; save(); });
  box.append(el("p", { class: "dim" }, g.name), el("div", { class: "row" }, label),
             el("div", { class: "row" }, use, el("label", { for: "pw-usecolor" }, "its own color"), color));
}

// ---- saving the figure, and the view code that redraws it

// The file name says what the top row shows, as a region counted from 1.
function saveName(ext) {
  const row = state.fig.rows[0];
  if (!row || row.i1 < row.i0) return "phyloweave_microsynteny." + ext;
  const c = state.run.genome(row.genome).cols;
  return `phyloweave_${row.seq}_${c.start[row.i0] + 1}-${c.end[row.i1]}`.replace(/[^\w.-]+/g, "_") + "." + ext;
}

function download(name, parts, type) {
  const url = URL.createObjectURL(new Blob(parts, { type })), link = el("a", { href: url, download: name });
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 30000);
}

// The figure as a PNG at 300 dots per inch: the SVG drawn onto a canvas of that many pixels.
async function pngBytes(fig) {
  const scale = 300 / 72, image = new Image();
  const url = URL.createObjectURL(new Blob([toSVG(fig, {})], { type: "image/svg+xml" }));
  try {
    await new Promise((done, failed) => { image.onload = done; image.onerror = failed; image.src = url; });
    const canvas = el("canvas", { width: Math.round(fig.w * scale), height: Math.round(fig.h * scale) });
    canvas.getContext("2d").drawImage(image, 0, 0, canvas.width, canvas.height);
    const blob = await new Promise(done => canvas.toBlob(done, "image/png"));
    if (!blob) throw new Error("the figure is too large for a PNG in this browser; save it as PDF or SVG");
    return pngDpi(new Uint8Array(await blob.arrayBuffer()), 300);
  } finally { URL.revokeObjectURL(url); }
}

async function save(kind) {
  const fig = state.fig, code = encode(state.view);
  if (kind === "pdf") {
    download(saveName("pdf"), [toPDF(fig, { code })], "application/pdf");
    const misses = pdfMisses(fig);
    if (misses) say(`The PDF cannot write ${[...misses].join(" ")} and shows ? in its place. The SVG and the PNG keep ${[...misses].length > 1 ? "them" : "it"}.`);
  }
  else if (kind === "svg") download(saveName("svg"), ['<?xml version="1.0" encoding="UTF-8"?>\n', toSVG(fig, { code })], "image/svg+xml");
  else {
    try { download(saveName("png"), [await pngBytes(fig)], "image/png"); }
    catch (e) { say("The PNG could not be made: " + (e?.message ?? "the browser refused") + "."); }
  }
}

// Redraw from a view code; false (with the reason shown) when the text is not one for this file.
async function applyCode(text) {
  const view = decode(text);
  if (!view) { say("That is not a PhyloWeave view code (one starts with pw1:)."); return false; }
  if (!belongs(view, state.run)) { say("This view code was made with another run, or with another version of this file, so it cannot be redrawn here."); return false; }
  state.view = await complete(view, state.run);
  const top = view.rows[0], focal = view.focal ? state.run.byName.get(view.focal) : undefined;
  state.selected = focal !== undefined && top ? { gid: top.genome, i: focal % 16777216, t: focal % 16777216 } : null;
  state.query = "";
  say("");
  sync();
  await draw();
  return true;
}

// ---- your tracks: files dropped on the page or picked, and those saved in this file

async function fileText(file) {
  const head = new Uint8Array(await file.slice(0, 18).arrayBuffer());
  if (!(head[0] === 0x1f && head[1] === 0x8b)) return file.text();
  const unzip = blob => new Response(blob.stream().pipeThrough(new DecompressionStream("gzip")));
  // bgzip (the form tabix needs) is many small gzip files end to end, which a browser does not
  // read as one; each says its own size, so they are read one by one
  if (head[3] & 4 && head[12] === 66 && head[13] === 67) {
    const bytes = new Uint8Array(await file.arrayBuffer()), parts = [];
    for (let at = 0; at + 18 <= bytes.length;) {
      const size = bytes[at + 16] + 256 * bytes[at + 17] + 1;
      parts.push(await unzip(new Blob([bytes.subarray(at, at + size)])).arrayBuffer());
      at += size;
    }
    return new Blob(parts).text();
  }
  return unzip(file).text();
}

async function addFile(file) {
  const run = state.run;
  let text;
  try { text = await fileText(file); } catch { say(`${file.name} could not be read.`); return; }
  const format = sniff(file.name, text);
  if (!format) {
    say(/\.gtf(\.gz)?$/i.test(file.name) ? `${file.name} is a GTF file. The viewer reads BED and GFF3; a tool such as gffread or AGAT turns GTF into GFF3.`
                                          : `${file.name} does not look like a BED or GFF3 file.`);
    return;
  }
  const { features, skipped } = readFeatures(format, text);
  if (!features.length) { say(`${file.name} holds no features that could be read.`); return; }
  const fits = genomesFor(features, run.meta);
  if (!fits.length) {
    say(`No genome of this run has the sequences of ${file.name} (its first is "${features[0].seq}"; this run has names such as "${run.genomes[0].seqs[0][0]}").`);
    return;
  }
  const add = async gid => {
    const id = run.addTrack({ genome: gid, label: file.name.replace(/\.(bed|gff3?)(\.gz)?$/i, ""), features });
    const t = run.tracks.find(x => x.id === id), g = run.genome(gid);
    const count = (n, one, many) => `${n.toLocaleString("en-US")} ${n === 1 ? one : many}`;
    say(`${t.label}: ${count(t.n, "feature", "features")} on ${g.label}` +
        (t.off ? `; ${count(t.off, "more is on a sequence", "more are on sequences")} ${g.label} does not have` : "") +
        (skipped ? `; ${count(skipped, "line", "lines")} could not be read` : "") + ". Feature names can be typed into Find.");
    if (state.view.hidden.includes(gid)) state.view.hidden = state.view.hidden.filter(x => x !== gid);
    await draw();
  };
  if (fits.length === 1) await add(fits[0]);
  else say(`Several genomes have the sequences of ${file.name}. Which one is it for?`, fits.map(id => ({ id, label: run.genome(id).label })), c => add(c.id));
}

function tracksPanel() {
  const box = byId("pw-tracks"), run = state.run, v = state.view;
  box.replaceChildren();
  if (!run.tracks.length) return;
  const set = (id, change) => { v.tracks = { ...v.tracks, [id]: { ...v.tracks[id], ...change } }; };
  for (const t of run.tracks) {
    const mine = v.tracks[t.id] ?? {}, g = run.genome(t.genome);
    const show = el("input", { type: "checkbox", checked: !mine.hide, "aria-label": "Show " + t.label, title: "Show this track",
                               on: { change: async () => { set(t.id, { hide: !show.checked }); await draw(); } } });
    const name = el("input", { type: "text", value: mine.label ?? t.label, "aria-label": "Track label", title: `${t.n.toLocaleString("en-US")} features on ${g.label}`,
                               on: { input: async () => { set(t.id, { label: name.value.trim() }); await draw(true); } } });
    const color = el("input", { type: "color", value: mine.color ?? t.color, "aria-label": "Track color", title: "One color for this track",
                                on: { input: async () => { set(t.id, { color: color.value }); await draw(true); } } });
    const line = el("div", { class: "trackline" }, show, name, color);
    if (t.id.startsWith("file:"))
      line.append(el("button", { type: "button", class: "small", title: "Remove this track", on: { click: async () => { run.removeTrack(t.id); await draw(); } } }, "\u00d7"));
    box.append(line, el("div", { class: "rowline" }, el("span", {}, `${g.label} \u00b7 ${t.n.toLocaleString("en-US")} features`)));
  }
}

// ---- pointer: pan, zoom, hover, select

function wire() {
  const figBox = byId("pw-fig"), v = () => state.view;
  const scale = () => { const svg = figBox.querySelector("svg"); return svg ? svg.clientWidth / state.fig.w : 1; };
  const trackPx = () => (state.fig.track.x1 - state.fig.track.x0) * scale();
  let drag = null, clicked = null;
  figBox.addEventListener("pointerdown", e => { if (e.button === 0) drag = { x: e.clientX, pan: v().pan, moved: false }; });
  addEventListener("pointermove", e => {
    if (!drag) return;
    const dx = e.clientX - drag.x;
    if (Math.abs(dx) > 3) { drag.moved = true; figBox.querySelector("svg")?.classList.add("drag"); }
    if (drag.moved) { v().pan = drag.pan + dx / trackPx(); draw(true); }
  });
  addEventListener("pointerup", async e => {
    if (!drag) return;
    const moved = drag.moved;
    drag = null;
    if (moved) { await settle(); return; }
    const gene = e.target.closest?.("[data-id]"), node = e.target.closest?.("[data-node]");
    if (gene) {
      // a second click right after the first is the end of a double-click: by then the rows have
      // shifted, so what is under the pointer is not what was meant
      if (clicked && Date.now() - clicked.at < 500) return;
      clicked = { sel: pick(gene), at: Date.now() };
      await select(gene);
    }
    else if (node) {
      const key = node.getAttribute("data-node"), s = v().swaps;
      v().swaps = s.includes(key) ? s.filter(k => k !== key) : [...s, key];
      await draw();
    }
  });
  figBox.addEventListener("dblclick", e => {
    // the first click of a double-click has just lined the rows up anew, so the gene may no longer
    // be under the pointer: search the gene that click selected
    const gene = e.target.closest("[data-id]"), sel = clicked && Date.now() - clicked.at < 1000 ? clicked.sel : gene ? pick(gene) : null;
    if (sel) go(state.run.gene(sel.gid, sel.i).name, sel.gid);
  });
  figBox.addEventListener("wheel", e => {
    if (!(e.ctrlKey || e.metaKey)) return;
    e.preventDefault();
    zoom(Math.exp(-e.deltaY * 0.002));
  }, { passive: false });
  const dim = grp => figBox.querySelectorAll("[data-g],[data-id]").forEach(n => {
    n.style.opacity = grp == null || n.getAttribute("data-g") === grp ? "" : "0.18"; });
  figBox.addEventListener("mouseover", e => {
    const gene = e.target.closest("[data-id]");
    if (!gene || drag) return;
    if (gene.hasAttribute("data-g")) dim(gene.getAttribute("data-g"));
    describe(pick(gene));
  });
  figBox.addEventListener("mouseout", e => { if (e.target.closest("[data-id]")) { dim(null); describe(state.selected); } });
}

const pick = node => {
  const [gid, i] = node.getAttribute("data-id").split(":"), t = node.getAttribute("data-g");
  return { gid, i: +i, t: t == null ? null : +t };
};

async function select(node) {
  const sel = pick(node), v = state.view, top = v.rows[0];
  state.selected = sel;
  if (sel.t != null) { v.pan = state.fig.panFor(sel.t); v.focal = state.run.gene(top.genome, sel.t).name; }   // rows line up on this gene's copies
  await draw();
}

function zoom(factor) {
  const v = state.view;
  const next = Math.min(400, Math.max(0.005, v.zoom * factor));
  if (!state.fig.focalShown) v.pan = state.fig.panAt(next);       // zoom where the page is, not at a gene off the page
  v.zoom = next;
  draw();
}

// After the page has moved along the top row: choose the other rows for what it shows now.
async function settle() {
  const v = state.view;
  await draw(true);
  if (v.rows.length) {
    const next = await follow(state.run, v, v.zoom === 1 && v.pan === 0 ? null : state.fig.rows[0]);
    if (state.view !== v) return;                        // another search was made meanwhile
    Object.assign(v, next);
  }
  await draw();
}

// Start afresh from the part of the top row that is on screen: its scale, and every matching row.
async function updateRows() {
  const v = state.view, run = state.run, top = state.fig.rows[0];
  if (!top || top.i1 < top.i0) return;
  const c = run.genome(top.genome).cols, own = { ...v.rows[0], i0: top.i0, i1: top.i1, matched: top.i1 - top.i0 + 1 };
  const next = await follow(run, { rows: [own] }, top);
  state.view = { ...v, ...next, placed: [], zoom: 1, pan: 0, top: { genome: top.genome, seq: top.seq, start: c.start[top.i0], end: c.end[top.i1] } };
  await draw();
}

// ---- start

async function start() {
  if (typeof DecompressionStream === "undefined")
    return fail("This browser is too old to open the file. Use a current version of Chrome, Firefox, Safari or Edge.");
  const meta = JSON.parse(byId("pw-meta").textContent);
  const run = state.run = new Run(meta, readChunk);
  performance.mark("pw-start");                         // marks for the browser's performance tools
  await run.init();
  performance.mark("pw-genes-read");
  await run.loadTracks();
  byId("pw-wait").hidden = true;
  byId("pw-version").textContent = "PhyloWeave " + meta.version;
  for (const g of run.genomes) byId("pw-top").append(el("option", { value: g.id }, g.label));
  byId("pw-about").append(
    el("p", {}, `${run.genomes.length} genome${run.genomes.length > 1 ? "s" : ""}, ${run.genomes.reduce((n, g) => n + g.n, 0).toLocaleString("en-US")} genes. ` +
                "Coordinates are shown as in IGV and samtools: counted from 1, both ends included."),
    el("ul", {}, ...meta.notes.map(n => el("li", {}, n))));

  byId("pw-bar").addEventListener("submit", e => { e.preventDefault(); go(byId("pw-q").value); });
  byId("pw-top").addEventListener("change", () => setTop(byId("pw-top").value));
  for (const b of byId("pw-spacing").querySelectorAll("button"))
    b.addEventListener("click", () => { state.view.spacing = b.dataset.v; state.view.pan = 0; sync(); settle(); });
  byId("pw-color").addEventListener("change", e => { state.view.color = e.target.value; draw(); });
  byId("pw-width").addEventListener("change", e => { state.view.widthMm = +e.target.value; draw(); });
  byId("pw-zin").addEventListener("click", () => zoom(1.6));
  byId("pw-zout").addEventListener("click", () => zoom(1 / 1.6));
  byId("pw-zreset").addEventListener("click", () => { state.view.zoom = 1; state.view.pan = 0; settle(); });
  byId("pw-update").addEventListener("click", updateRows);
  for (const b of byId("pw-save").querySelectorAll("button")) b.addEventListener("click", () => save(b.dataset.f));
  byId("pw-apply").addEventListener("click", () => applyCode(byId("pw-code").value));
  byId("pw-copy").addEventListener("click", async () => {
    const box = byId("pw-code");
    box.select();
    try { await navigator.clipboard.writeText(box.value); } catch { document.execCommand("copy"); }
    byId("pw-copy").textContent = "Copied";
    setTimeout(() => { byId("pw-copy").textContent = "Copy"; }, 1500);
  });
  byId("pw-addtrack").addEventListener("click", () => byId("pw-file").click());
  byId("pw-file").addEventListener("change", async e => { for (const file of [...e.target.files]) await addFile(file); e.target.value = ""; });
  addEventListener("dragover", e => { if (e.dataTransfer?.types?.includes("Files")) { e.preventDefault(); document.body.classList.add("drop"); } });
  addEventListener("dragleave", e => { if (!e.relatedTarget) document.body.classList.remove("drop"); });
  addEventListener("drop", async e => {
    if (!e.dataTransfer?.files?.length) return;
    e.preventDefault();
    document.body.classList.remove("drop");
    for (const file of [...e.dataTransfer.files]) await addFile(file);
  });
  wire();

  const coded = /^#code=(.*)$/.exec(location.hash), asked = /^#find=(.*)$/.exec(location.hash);
  if (coded && await applyCode(decodeURIComponent(coded[1]))) return;
  if (asked && await go(decodeURIComponent(asked[1]))) return;
  if (state.view) return;
  // nothing asked for, or not found: open on a gene from the middle of the first chromosome
  const first = run.genomes.find(g => g.n > 0);
  if (!first) return fail("This run holds no genes.");
  const [lo, hi] = first.ranges.find(([a, b]) => b > a), was = byId("pw-msg").textContent;
  await openHit({ kind: "gene", ...run.place(first.k * 16777216 + ((lo + hi) >> 1)), choices: [] });
  byId("pw-q").value = "";
  say((was ? was + " " : "") + `Showing a gene from the middle of ${run.gene(first.id, (lo + hi) >> 1).seq}. Type a gene, a protein name or a region above.`);
}

if (typeof document !== "undefined") {
  addEventListener("error", e => fail("Something went wrong in the viewer: " + e.message));
  addEventListener("unhandledrejection", e => fail("Something went wrong in the viewer: " + (e.reason?.message ?? e.reason)));
  start();
}
