"""The viewer's own logic (JavaScript), tested with Node on the hand-made run of conftest.py."""
import json
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import pytest

from phyloweave import view

HERE = os.path.dirname(os.path.abspath(__file__))


def node():
    exe = shutil.which("node")
    if not exe:
        pytest.skip("Node is not installed (needed only for these tests)")
    major = int(subprocess.run([exe, "--version"], capture_output=True, text=True).stdout
                .lstrip("v").split(".")[0])
    if major < 18:
        pytest.skip("Node 18 or later is needed for these tests")
    return exe


@pytest.fixture
def js(tiny_run, tmp_path):
    """Run Node on tests/js with the hand-made run; returns the folder the tests wrote into."""
    track = tmp_path / "te.gff3"                        # two features of B, GFF3 (1-based, closed)
    track.write_text("##gff-version 3\n"
                     "chr1\t.\trepeat_region\t4101\t4500\t.\t+\t.\tID=te_one\n"
                     "chr1\t.\trepeat_region\t12101\t12500\t.\t-\t.\tID=te_two\n")
    pack = view.collect(tiny_run)
    view.add_tracks(pack, [f"B:My TEs={track}"])
    with open(tmp_path / "pack.json", "w") as fh:
        json.dump(pack, fh)
    done = subprocess.run([node(), "--test", os.path.join(HERE, "js")], capture_output=True,
                          text=True, cwd=os.path.dirname(HERE),
                          env={**os.environ, "PW_PACK": str(tmp_path / "pack.json"),
                               "PW_OUT": str(tmp_path)})
    assert done.returncode == 0, (done.stdout[-6000:] + done.stderr[-2000:])
    return tmp_path


def test_viewer_logic(js):
    assert os.path.exists(js / "pack.json")


def test_figure_svg_is_well_formed(js):
    import xml.etree.ElementTree as ET
    root = ET.parse(js / "fig.svg").getroot()
    assert root.tag == "{http://www.w3.org/2000/svg}svg"
    texts = ["".join(t.itertext()) for t in root.iter("{http://www.w3.org/2000/svg}text")]
    assert 'a<b&"c' in texts and 'B <i>&amp; "x"' in texts          # shown as typed, not as markup


def tool(name):
    if not shutil.which(name):
        pytest.skip(f"{name} (poppler) is not installed")
    return name


def test_figure_pdf_opens_with_its_text_size_and_ink(js):
    """The PDF is hand-written by the viewer; poppler must read it as an ordinary PDF."""
    pdf = str(js / "fig.pdf")
    done = subprocess.run([tool("pdftotext"), pdf, "-"], capture_output=True, text=True)
    assert done.returncode == 0 and not done.stderr.strip(), done.stderr
    for label in ("Arabidopsis thaliana", "Brassica rapa", "Raphanus sativus", "chr1p26",
                  "My features", "gene order in the top row", "kb"):
        assert label in done.stdout, label
    assert "Café β-locus (x)" in done.stdout              # é from Helvetica, β from Symbol
    assert "–" in done.stdout                             # the en dash of "chr1 0.01–0.05 Mb"
    info = subprocess.run([tool("pdfinfo"), pdf], capture_output=True, text=True)
    assert not info.stderr.strip(), info.stderr
    assert re.search(r"Pages:\s+1\b", info.stdout)
    assert re.search(r"Page size:\s+510\.24 x ", info.stdout)          # 180 mm
    assert re.search(r"Subject:\s+pw1:", info.stdout)
    assert re.search(r"Page size:\s+252\.28 x ",                       # 89 mm
                     subprocess.run(["pdfinfo", str(js / "fig89.pdf")], capture_output=True,
                                    text=True).stdout)
    subprocess.run([tool("pdftoppm"), "-r", "60", "-png", pdf, str(js / "page")], check=True)
    from PIL import Image
    page = Image.open(next(js.glob("page*.png"))).convert("RGB")
    assert abs(page.width - 425) <= 1                                   # 510.24 pt at 60 dpi
    colors = {c for _, c in page.getcolors(maxcolors=1 << 24)}
    assert (255, 255, 255) in colors and len(colors) > 50               # white paper with ink on it


def test_png_resolution_stamp_is_read_as_300_dpi(js):
    from PIL import Image
    dpi = Image.open(js / "dpi.png").info["dpi"]
    assert round(dpi[0]) == 300 and round(dpi[1]) == 300


def test_exported_svg_is_well_formed_and_carries_the_view_code(js):
    root = ET.parse(js / "export.svg").getroot()
    ns = "{http://www.w3.org/2000/svg}"
    assert root.find(ns + "metadata").text.startswith("pw1:")
    assert any(t.text == "Brassica rapa" for t in root.iter(ns + "text"))
