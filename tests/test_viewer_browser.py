"""The page itself, opened in a headless Chromium.

Skipped where no Chromium is installed. A Chromium installed as a snap reads files only under
the home directory; there, run with --basetemp=$HOME/snap/chromium/common/pwtest.
"""
import base64
import gzip
import json
import re
import shutil
import struct
import subprocess
import zlib
from html import unescape

import pytest

from phyloweave import view


def dom(page: str, find: str, fragment: str | None = None, until: str = 'data-ready="1"') -> str:
    """The page's DOM once it has drawn. Chromium runs the page on simulated time, which can run
    out while an image is still being decoded on a busy machine, so a dump without `until` in it
    is taken again with more time."""
    exe = next((p for p in map(shutil.which, ("chromium-browser", "chromium", "google-chrome",
                                              "chrome")) if p), None)
    if not exe:
        pytest.skip("no Chromium or Chrome to open the page with")
    out = ""
    for budget in (15000, 40000, 90000):
        done = subprocess.run([exe, "--headless", "--no-sandbox", "--disable-gpu",
                               f"--virtual-time-budget={budget}", "--dump-dom",
                               f"file://{page}#{fragment or 'find=' + find}"], capture_output=True,
                              text=True, timeout=300)
        if "ERR_FILE_NOT_FOUND" in done.stderr or "ERR_ACCESS_DENIED" in done.stderr:
            pytest.skip("this Chromium cannot read the test folder; see the top of this file")
        out = done.stdout
        if until in out:
            break
    return out


def body(html: str) -> dict:
    tag = re.search(r"<body[^>]*>", html).group(0)
    return dict(re.findall(r'data-([a-z]+)="([^"]*)"', tag))


def test_page_opens_and_finds_a_gene(tiny_run):
    page = view.build(tiny_run)["path"]
    html = dom(page, "A_g000006")
    state = body(html)
    assert state.get("ready") == "1", re.search(r'id="pw-error"[^>]*>([^<]*)', html).group(0)
    assert state["rows"] == "2"                        # A, and its matching region in B
    assert 'data-id="A:5"' in html                     # A_g000006 is the sixth gene of A
    # all 13 genes of A; of B the copy of the searched gene (B_g000012, the twelfth) and the two
    # genes left of it: B's genes lie 2 kb apart, A's 1 kb, so the rest of B is off the page
    assert state["genes"] == "16"
    assert 'data-id="B:11"' in html and 'data-id="B:8"' not in html
    assert re.search(r'id="pw-error"[^>]*hidden', html)
    assert "A_g000006" in re.search(r'id="pw-info".*?</div>', html, re.S).group(0)


def test_page_says_what_it_cannot_find(tiny_run):
    html = dom(view.build(tiny_run)["path"], "no_such_gene")
    assert "no_such_gene" in re.search(r'id="pw-msg".*?</div>', html, re.S).group(0)
    assert body(html).get("ready") == "1"              # and still shows something to start from


def test_page_draws_a_saved_track_and_finds_its_features(tiny_run, tmp_path):
    bed = tmp_path / "te.bed"                           # BED: 0-based, end left out
    bed.write_text("chr1\t12100\t12500\tte_two\t0\t-\n")
    page = view.build(tiny_run, tracks=[f"B:My TEs={bed}"])["path"]
    html = dom(page, "te_two")
    assert body(html).get("ready") == "1"
    assert 'data-f="track:0:0"' in html                 # the feature is drawn
    assert "<title>te_two · chr1:12,101-12,500 · -</title>" in html   # shown as counted from 1
    assert 'data-id="B:5"' in html                      # under B_g000006 (12,000-12,600), B on top
    assert html.count("My TEs") >= 2                    # named in the figure and in the side panel


DROP = """<script>
(async () => {
  const wait = ms => new Promise(done => setTimeout(done, ms));
  while (document.body.dataset.ready !== "1") await wait(50);
  const bytes = Uint8Array.from(atob("%s"), c => c.charCodeAt(0)), data = new DataTransfer();
  data.items.add(new File([bytes], "mine.bed.gz"));
  window.dispatchEvent(new DragEvent("drop", { dataTransfer: data, bubbles: true, cancelable: true }));
  for (let k = 0; k < 200 && !document.querySelector("#pw-msg button"); k++) await wait(50);
  document.body.dataset.asked = document.getElementById("pw-msg").textContent;
  [...document.querySelectorAll("#pw-msg button")].find(b => b.textContent === "A").click();
  for (let k = 0; k < 200 && !document.querySelector("[data-f]"); k++) await wait(50);
})();
</script>"""


def test_a_gzipped_file_dropped_on_the_page_becomes_a_track(tiny_run, tmp_path):
    """A and B both have a chr1, so the page must ask which genome the file is for."""
    page = view.build(tiny_run)["path"]
    bed = "track name=mine\r\nchr1\t6100\t6400\tmine_1\t0\t+\r\nchr1\tbroken\r\nchrZ\t1\t9\tlost\r\n"
    packed = base64.b64encode(gzip.compress(bed.encode())).decode()
    with open(page) as fh:
        html = fh.read()
    assert html.count("</body>") == 1
    with open(tmp_path / "drop.html", "w") as fh:
        fh.write(html.replace("</body>", DROP % packed + "</body>"))
    html = dom(str(tmp_path / "drop.html"), "A_g000006", until="data-f=")
    state = body(html)
    assert "Which one is it for?" in state["asked"]
    assert 'data-f="file:1:0"' in html                  # mine_1, under A_g000006 (6,000-6,600)
    assert "<title>mine_1 · chr1:6,101-6,400 · +</title>" in html
    note = re.search(r'id="pw-msg".*?</div>', html, re.S).group(0)
    assert "1 feature on A" in note and "1 more is on a sequence A does not have" in note
    assert "1 line could not be read" in note


def bgzip(data: bytes, block: int = 40) -> bytes:
    """The data as bgzip writes it (the form tabix needs): many small gzip files end to end,
    each saying its own size, and an empty one last."""
    out = b""
    for k in [*range(0, len(data), block), None]:
        chunk = b"" if k is None else data[k:k + block]
        squeeze = zlib.compressobj(6, zlib.DEFLATED, -15)
        packed = squeeze.compress(chunk) + squeeze.flush()
        out += struct.pack("<4BI2BH2B2H", 0x1f, 0x8b, 8, 4, 0, 0, 0xff, 6, 66, 67, 2, len(packed) + 25)
        out += packed + struct.pack("<2I", zlib.crc32(chunk), len(chunk))
    return out


def test_a_bgzip_file_dropped_on_the_page_becomes_a_track(tiny_run, tmp_path):
    page = view.build(tiny_run)["path"]
    bed = "".join(f"chr1\t{6100 + 10 * k}\t{6105 + 10 * k}\tsite_{k}\n" for k in range(30))
    data = bgzip(bed.encode())
    assert gzip.decompress(data).decode() == bed and data.count(b"\x1f\x8b\x08\x04") > 10
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "drop.html", "w") as fh:
        fh.write(html.replace("</body>", DROP % base64.b64encode(data).decode() + "</body>"))
    html = dom(str(tmp_path / "drop.html"), "A_g000006", until="data-f=")
    assert html.count('data-f="file:1:') == 30
    assert "30 features on A" in re.search(r'id="pw-msg".*?</div>', html, re.S).group(0)


CONTROLS = """<script>
(async () => {
  const wait = ms => new Promise(done => setTimeout(done, ms));
  const settled = async () => { await wait(80); while (state.drawing) await wait(20); };
  const pick = async (id, value) => { const s = document.getElementById(id); s.value = value; s.dispatchEvent(new Event("change", { bubbles: true })); await settled(); };
  const press = async (sel, n = 0) => { document.querySelectorAll(sel)[n].click(); await settled(); };
  while (document.body.dataset.ready !== "1") await wait(50);
  const out = {}, top = () => state.view.top.genome + " " + document.getElementById("pw-top").value + " " + state.view.focal;
  await pick("pw-top", "B");                            // straight after opening, nothing searched yet
  out.first = top();
  await go("A_g000006", "A");
  await pick("pw-top", "B");                            // after a search by gene name
  out.there = top();
  out.partner = state.fig.rows.length + " " + ((await state.run.partners("B", "A")).get(state.selected.i) ?? []).some(p => state.run.gene("A", p.i).name === "A_g000006");
  await pick("pw-top", "A");
  out.back = top();
  await press(".genome input[type=checkbox]:not(:disabled)");
  out.hidden = state.view.hidden.join() + " " + state.fig.rows.length;
  await press(".genome input[type=checkbox]:not(:disabled)");
  await press("#pw-zin"); await press("#pw-zin");
  out.zoomed = state.view.zoom > 1;
  const before = state.view.rows[0].i1 - state.view.rows[0].i0;
  await press("#pw-update");
  out.updated = state.view.zoom === 1 && state.view.rows[0].i1 - state.view.rows[0].i0 < before;
  await press('#pw-spacing button[data-v="order"]');
  await pick("pw-color", "ks");
  await pick("pw-width", "89");
  out.settings = [state.view.spacing, state.view.color, state.view.widthMm].join();
  const saved = [];
  download = (name, parts, type) => saved.push(name + " " + type + " " + (parts.reduce((n, p) => n + p.length, 0) > 2000));
  for (const kind of ["pdf", "svg", "png"]) await press(`#pw-save button[data-f="${kind}"]`);
  for (let k = 0; k < 200 && saved.length < 3; k++) await wait(50);
  out.saved = saved;
  out.error = document.getElementById("pw-error").hidden ? "" : document.getElementById("pw-error").textContent;
  document.body.dataset.controls = JSON.stringify(out);
})();
</script>"""


def test_the_controls_of_the_page(tiny_run, tmp_path):
    """Top genome, hide, zoom, Update rows, spacing, color, width and the three save buttons."""
    page = view.build(tiny_run)["path"]
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "controls.html", "w") as fh:
        fh.write(html.replace("</body>", CONTROLS + "</body>"))
    out = json.loads(unescape(body(dom(str(tmp_path / "controls.html"), "", until="data-controls="))["controls"]))
    assert out["first"].startswith("B B ")                  # the other genome goes on top, and the menu says so
    assert out["there"].startswith("B B B_g") and out["partner"] == "2 true"     # on the gene that matches the searched one
    assert out["back"] == "A A A_g000006"
    assert out["hidden"] == "B 1"
    assert out["zoomed"] and out["updated"]
    assert out["settings"] == "order,ks,89"
    kinds = [s.split(" ", 1)[1] for s in out["saved"]]
    assert kinds == ["application/pdf true", "image/svg+xml true", "image/png true"]
    assert all(s.startswith("phyloweave_chr1_") for s in out["saved"])
    assert out["error"] == ""


def code_of(v: dict, stamp: str) -> str:
    """A view code as the page writes it: pw1: and URL-safe base64 of a JSON list, in which names
    are written once and pointed to by number, and each drawn row is seven numbers."""
    names = []

    def n(name):
        if name not in names:
            names.append(name)
        return names.index(name)
    flat, seen, more = [], set(), []
    for r in v["rows"]:
        g = r["genome"]
        if (g == v["top"]["genome"] or g not in v["hidden"]) and (g not in seen or v["open"].get(g)):
            flat += [n(g), n(r["seq"]), r["i0"], r["i1"] - r["i0"], r["dir"],
                     ["top", "pair", "own"].index(r["via"]), r["matched"]]
        elif g not in more:
            more.append(g)
        seen.add(g)
    top = v["top"]
    body = [stamp, names, [n(top["genome"]), n(top["seq"]), top["start"], top["end"]],
            [v["mark"]["start"], v["mark"]["end"]] if v["mark"] else 0, v["focal"] or 0, flat,
            [n(g) for g in more], [n(g) for g in v["open"] if v["open"][g]], [n(g) for g in v["hidden"]],
            v["swaps"], ["bp", "order"].index(v["spacing"]), ["pos", "ks", "kind"].index(v["color"]),
            v["zoom"], v["pan"], v["widthMm"],
            {k: [x.get("text") or 0, x.get("color") or 0] for k, x in v["labels"].items()},
            {k: [x.get("label") or 0, x.get("color") or 0, 1 if x.get("hide") else 0] for k, x in v["tracks"].items()},
            v["message"] or 0]
    raw = json.dumps(body, separators=(",", ":"), ensure_ascii=False).encode()
    return "pw1:" + base64.urlsafe_b64encode(raw).decode().rstrip("=")


def view_of(code: str) -> list:
    raw = code[4:] + "=" * (-len(code[4:]) % 4)
    return json.loads(base64.urlsafe_b64decode(raw))


def stamp_of(page: str) -> str:
    """The mark of the run a page holds: the first part of any view code it writes."""
    return view_of(body(dom(page, ""))["code"])[0]


SOME_VIEW = {"top": {"genome": "A", "seq": "chr1", "start": 1000, "end": 12600}, "mark": None, "focal": None,
             "rows": [{"genome": "A", "seq": "chr1", "i0": 0, "i1": 12, "matched": 13, "dir": 1, "via": "top"},
                      {"genome": "B", "seq": "chr1", "i0": 0, "i1": 11, "matched": 10, "dir": -1, "via": "pair"}],
             "open": {}, "hidden": [], "swaps": [], "spacing": "order", "color": "kind", "zoom": 1, "pan": 0,
             "widthMm": 89, "labels": {"A_g000003": {"text": "my gene", "color": None}}, "tracks": {}, "message": None}


def test_a_view_code_in_the_address_redraws_that_view(tiny_run):
    page = view.build(tiny_run)["path"]
    code = code_of(SOME_VIEW, stamp_of(page))
    html = dom(page, "", fragment="code=" + code)
    state = body(html)
    assert state.get("ready") == "1"
    assert view_of(state["code"]) == view_of(code)          # the page shows the same code back
    # evenly spaced: all 13 genes of A, and 9 of B's 12. B is drawn turned around and lines up on its
    # middle pair, gene 5 of both; that gene is the fifth from the left in A but the eighth in B
    assert state["genes"] == "22"
    assert ">my gene</text>" in html and "genes evenly spaced" in html
    assert "tandem duplicate" in html                       # the key of "kind of duplicate"
    assert 'viewBox="0 0 252.28 ' in html                   # 89 mm


def test_a_wrong_view_code_is_refused_with_a_reason(tiny_run):
    page = view.build(tiny_run)["path"]
    html = dom(page, "", fragment="code=pw1:bm9uc2Vuc2U")
    assert "not a PhyloWeave view code" in re.search(r'id="pw-msg".*?</div>', html, re.S).group(0)
    assert body(html).get("ready") == "1"
    elsewhere = {**SOME_VIEW, "rows": [{**SOME_VIEW["rows"][0], "i1": 500}]}     # A has no gene 500
    stamp = stamp_of(page)
    for code in (code_of(elsewhere, stamp), code_of(SOME_VIEW, "another run's mark")):
        html = dom(page, "", fragment="code=" + code)
        assert "another run" in re.search(r'id="pw-msg".*?</div>', html, re.S).group(0)


PNG = """<script>
(async () => {
  const wait = ms => new Promise(done => setTimeout(done, ms));
  while (document.body.dataset.ready !== "1") await wait(50);
  const bytes = await pngBytes(state.fig), look = new DataView(bytes.buffer);
  const image = new Image();                            // read the PNG back to see that it has ink on it
  await new Promise(done => { image.onload = done; image.src = URL.createObjectURL(new Blob([bytes], { type: "image/png" })); });
  const canvas = document.createElement("canvas");
  canvas.width = image.width; canvas.height = image.height;
  const paper = canvas.getContext("2d");
  paper.drawImage(image, 0, 0);
  const dots = paper.getImageData(0, 0, image.width, image.height).data;
  let ink = 0;
  for (let k = 0; k < dots.length; k += 4) if (dots[k] < 200 || dots[k + 1] < 200 || dots[k + 2] < 200) ink++;
  document.body.dataset.png = [look.getUint32(16), look.getUint32(20), String.fromCharCode(...bytes.subarray(37, 41)),
                               look.getUint32(41), Math.round(state.fig.w), Math.round(state.fig.h), ink > 500, saveName("pdf")].join(" ");
})();
</script>"""


def test_the_png_is_the_figure_at_300_dpi(tiny_run, tmp_path):
    page = view.build(tiny_run)["path"]
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "png.html", "w") as fh:
        fh.write(html.replace("</body>", PNG + "</body>"))
    w, h, chunk, per_meter, fig_w, fig_h, ink, name = body(dom(str(tmp_path / "png.html"), "A_g000006", until="data-png="))["png"].split()
    assert abs(int(w) - int(fig_w) * 300 / 72) <= 3 and abs(int(h) - int(fig_h) * 300 / 72) <= 3
    assert int(w) == 2126                                   # 180 mm at 300 dpi
    assert chunk == "pHYs" and per_meter == "11811"
    assert ink == "true"
    assert name == "phyloweave_chr1_1001-15400.pdf"         # what the top row shows: A's genes span 1,001-15,400


def test_side_panel_names_each_row_as_the_figure_does(tiny_run):
    """The list of rows beside the figure must give the stretch the figure shows, not another."""
    html = dom(view.build(tiny_run)["path"], "A_g000006")
    in_figure = re.findall(r'data-role="row"[^>]*>([^<]+)</text>', html)
    in_panel = re.findall(r'<div class="rowline"><span[^>]*>([^<]+)</span>', html)
    assert in_figure == ["chr1 1.0–15.4 kb", "chr1 20.0–24.6 kb"]     # A's 13 genes; B's last three
    assert in_panel == in_figure


DOUBLE = """<script>
(async () => {
  const wait = ms => new Promise(done => setTimeout(done, ms));
  while (document.body.dataset.ready !== "1") await wait(50);
  const spot = document.querySelector('[data-id="B:9"]').getBoundingClientRect();
  const x = spot.x + spot.width / 2, y = spot.y + spot.height / 2;
  const press = () => {                                 // what a browser sends for one click at x, y
    const under = document.elementFromPoint(x, y);
    under.dispatchEvent(new PointerEvent("pointerdown", { bubbles: true, clientX: x, clientY: y, button: 0 }));
    under.dispatchEvent(new PointerEvent("pointerup", { bubbles: true, clientX: x, clientY: y, button: 0 }));
  };
  press();
  await wait(120);                                      // the first click redraws, and rows shift
  document.body.dataset.moved = document.elementFromPoint(x, y).getAttribute("data-id") !== "B:9";
  press();
  document.elementFromPoint(x, y).dispatchEvent(new MouseEvent("dblclick", { bubbles: true, clientX: x, clientY: y }));
  for (let k = 0; k < 100 && state.view.top.genome !== "B"; k++) await wait(50);
  await wait(200);
  document.body.dataset.after = state.view.top.genome + " " + state.view.focal;
})();
</script>"""


def test_double_click_searches_the_gene_first_clicked(tiny_run, tmp_path):
    """The first click of a double-click lines the rows up anew, so the gene moves from under
    the pointer; the double-click must still search that gene, not what is there now."""
    page = view.build(tiny_run)["path"]
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "double.html", "w") as fh:
        fh.write(html.replace("</body>", DOUBLE + "</body>"))
    state = body(dom(str(tmp_path / "double.html"), "A_g000006", until="data-after="))
    assert state["moved"] == "true"                     # the case this test is about
    assert state["after"] == "B B_g000010"


def test_a_gene_found_only_within_its_genome_says_so(tiny_run):
    """A_d000001 comes from comparing A with itself: it has a copy in A and, by construction,
    no partner in B, so it carries no ribbon. The line under the figure must explain that."""
    page = view.build(tiny_run)["path"]
    info = re.search(r'id="pw-info".*?</div>', dom(page, "A_d000001"), re.S).group(0)
    assert "found only when A was compared with itself" in info
    assert "no partner in another genome" in info
    assert "A_g000003" in info and "Ks 0.90" in info        # its copy in A
    plain = re.search(r'id="pw-info".*?</div>', dom(page, "A_g000006"), re.S).group(0)
    assert "compared with itself" not in plain


LAYOUT = """<script>
(async () => {
  while (document.body.dataset.ready !== "1") await new Promise(r => setTimeout(r, 50));
  const box = id => document.getElementById(id).getBoundingClientRect();
  const sheet = box("pw-sheet"), info = box("pw-info"), side = document.querySelector(".side").getBoundingClientRect();
  document.body.dataset.layout = JSON.stringify({ gap: Math.round(info.top - sheet.bottom), sideTaller: side.height > sheet.height + 100,
                                                  left: Math.round(info.left - sheet.left), width: Math.round(info.width - sheet.width) });
})();
</script>"""


def test_the_line_about_a_gene_sits_right_under_the_figure(tiny_run, tmp_path):
    """The side panel is taller than a small figure. The line that describes the gene under the
    mouse must stay just below the figure, not below the side panel, or it is off the screen."""
    page = view.build(tiny_run)["path"]
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "layout.html", "w") as fh:
        fh.write(html.replace("</body>", LAYOUT + "</body>"))
    out = json.loads(unescape(body(dom(str(tmp_path / "layout.html"), "A_g000006", until="data-layout="))["layout"]))
    assert out["sideTaller"]                                 # the case that matters: a figure of two rows
    assert 0 <= out["gap"] <= 16, out
    assert out["left"] == 0 and out["width"] == 0, out       # as wide as the figure, and under it


DRAG = """<script>
(async () => {
  const wait = ms => new Promise(done => setTimeout(done, ms));
  const settled = async () => { await wait(80); while (state.drawing) await wait(20); };
  while (document.body.dataset.ready !== "1") await wait(50);
  const out = {}, fig = document.getElementById("pw-fig"), c = state.run.genome("A").cols;
  const send = (kind, x) => fig.querySelector("svg").dispatchEvent(new PointerEvent(kind, { bubbles: true, clientX: x, clientY: 5, button: 0 }));
  const drag = async dx => { send("pointerdown", 500); send("pointermove", 500 + dx / 2); send("pointermove", 500 + dx); await settled();
                             out.during = row("B"); send("pointerup", 500 + dx); await settled(); };
  const row = g => { const r = state.fig.rows.find(r => r.genome === g); return r ? r.seq + " " + (r.i1 - r.i0 + 1) : "none"; };
  const middle = () => { const r = state.fig.rows[0]; return (r.from + r.to) / 2; };
  const paired = () => document.querySelectorAll('#pw-fig [data-id^="B:"][data-g]').length;
  const press = async sel => { document.querySelector(sel).click(); await settled(); };
  const spot = id => { const b = document.querySelector(`[data-id="${id}"]`).getBoundingClientRect(); return b.x + b.width / 2; };
  await go("A_150", "A");
  out.start = [row("B"), paired() > 30];
  const w = (state.fig.track.x1 - state.fig.track.x0) * fig.querySelector("svg").clientWidth / state.fig.w;
  for (let k = 0; k < 6; k++) await drag(-0.8 * w);      // along A from gene 150 to about gene 345
  const there = middle();
  out.dragged = [row("B"), paired() > 30, there > 330000 && there < 360000];
  await press("#pw-zin"); await press("#pw-zin"); await press("#pw-zin");
  out.zoomed = [Math.abs(middle() - there) < 2000, paired() > 3];      // zooms where you are, not at the searched gene
  const r = state.fig.rows[0], id = "A:" + (r.i0 + 2), x = spot(id), node = document.querySelector(`[data-id="${id}"]`);
  for (const kind of ["pointerdown", "pointerup"]) node.dispatchEvent(new PointerEvent(kind, { bubbles: true, clientX: x, clientY: 5, button: 0 }));
  await settled();
  out.clicked = [state.view.focal === c.name[r.i0 + 2], Math.abs(spot(id) - x) < 1];   // the clicked gene stays under the pointer
  await go("A_150", "A");
  await drag(-5 * w);                                    // one long drag
  out.long = [row("B"), paired() > 30];
  await press("#pw-zreset");
  out.reset = [row("B"), paired() > 30, Math.abs(middle() - 151300) < 2000];
  await drag(-5 * w);
  await press('#pw-spacing button[data-v="order"]');     // spacing starts again from the searched gene
  out.spacing = [row("B"), paired() > 30];
  await press('#pw-spacing button[data-v="bp"]');
  document.querySelector('.rowline button[title^="Take this row"]').click(); await settled();
  await drag(-0.2 * w);
  out.cut = row("B");
  await press("#pw-update");
  out.updated = row("B").split(" ")[0];
  out.error = document.getElementById("pw-error").hidden ? "" : document.getElementById("pw-error").textContent;
  document.body.dataset.drag = JSON.stringify(out);
})();
</script>"""


def test_dragging_finds_the_matching_regions_again(long_run, tmp_path):
    """Drag from A's gene 150, whose match is on B's chr1, to genes whose match is on B's chr2."""
    page = view.build(long_run)["path"]
    with open(page) as fh:
        html = fh.read()
    with open(tmp_path / "drag.html", "w") as fh:
        fh.write(html.replace("</body>", DRAG + "</body>"))
    out = json.loads(unescape(body(dom(str(tmp_path / "drag.html"), "A_150", until="data-drag="))["drag"]))
    assert out["error"] == ""
    assert out["start"][0].startswith("chr1 ") and out["start"][1]
    assert out["dragged"][0].startswith("chr2 ") and out["dragged"][1:] == [True, True], out
    assert out["zoomed"] == [True, True], out
    assert out["clicked"] == [True, True], out
    assert out["long"][0].startswith("chr2 ") and out["long"][1], out
    assert out["reset"][0].startswith("chr1 ") and out["reset"][1:] == [True, True], out
    assert out["spacing"][0].startswith("chr1 ") and out["spacing"][1], out
    assert out["cut"] == "none"                             # a row taken out stays out
    assert out["updated"] == "chr1"                         # until the rows are asked for again
