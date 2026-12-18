"""The microsynteny viewer file: what is packed into it, and the command that builds it."""
import os
import shutil

import pytest

from phyloweave import view
from test_pipeline import table


def built(run, **kw):
    info = view.build(run, **kw)
    return view.read_pack(info["path"]), info


def genes_of(pack, gid):
    g = pack["chunks"]["genes:" + gid]
    seqs = [s[0] for s in next(x for x in pack["meta"]["genomes"] if x["id"] == gid)["seqs"]]
    return g, {name: (seqs[g["seq"][i]], g["start"][i], g["end"][i], g["strand"][i])
               for i, name in enumerate(g["name"])}


def test_pack_matches_the_tables(tiny_run):
    pack, info = built(tiny_run)
    assert info["path"] == os.path.join(tiny_run, "microsynteny.html")
    meta = pack["meta"]
    assert meta["format"] == 1 and [g["id"] for g in meta["genomes"]] == ["A", "B"]
    assert meta["genomes"][0]["seqs"] == [["chr1", 30000], ["scaf9", 2000]]
    assert meta["tree"] == "(A:0.1,B:0.2);"
    g, at = genes_of(pack, "A")
    for row in table(os.path.join(tiny_run, "duplicates", "A.genes.tsv")):     # BED coordinates
        assert at[row["gene"]] == (row["seq"], int(row["start"]), int(row["end"]), row["strand"])
    assert g["start"] == sorted(g["start"])                    # along the chromosome
    i = g["name"].index("A_g000002")
    assert g["ex"][i] == [0, 200, 300, 600]                    # exons, relative to the gene start
    assert g["prot"][i] == "P2,Q2" and g["kind"][i] == "s"
    d = g["name"].index("A_d000001")                           # found only in the self-comparison
    assert g["ex"][d] is None and g["prot"][d] == "" and g["kind"][d] == "s"
    assert g["kind"][g["name"].index("A_g000004")] == "t"
    assert g["kind"][g["name"].index("A_g000005")] == "d"
    assert g["kind"][g["name"].index("A_g000001")] == "1"
    b = pack["chunks"]["genes:B"]
    p = pack["chunks"]["pairs:A.vs.B"]
    got = {(g["name"][x], b["name"][y]): (ks, blk)
           for x, y, ks, blk in zip(p["a"], p["b"], p["ks"], p["block"])}
    want = {(r["gene_a"], r["gene_b"]): int(r["block"])
            for r in table(os.path.join(tiny_run, "synteny", "A.vs.B.anchors.tsv"))}
    assert {k: v[1] for k, v in got.items()} == want
    assert got[("A_g000003", "B_g000003")][0] == 300           # Ks 0.3, kept as thousandths
    assert got[("A_g000010", "B_g000008")][0] == -1            # no Ks for this pair
    dup = pack["chunks"]["dups:A"]
    assert {(g["name"][x], g["name"][y]) for x, y in zip(dup["a"], dup["b"])} == {
        ("A_g000002", "A_g000011"), ("A_g000003", "A_d000001")}
    assert info["genes"] == 25 and info["pairs"] == 12


def test_run_without_gene_models_still_builds(tiny_run):
    pack, _ = built(tiny_run)
    b = pack["chunks"]["genes:B"]
    assert all(e is None for e in b["ex"])
    assert b["prot"][0] == "P1"                                # the lead protein of genes.tsv
    assert pack["meta"]["genomes"][1]["seqs"] == [["chr1", 24600]]      # the end of its last gene
    assert any("B" in note and "whole" in note for note in pack["meta"]["notes"])
    assert not any(note.startswith("A:") for note in pack["meta"]["notes"])


def test_run_without_duplicates_or_tree_still_builds(tiny_run):
    shutil.rmtree(os.path.join(tiny_run, "duplicates"))
    os.remove(os.path.join(tiny_run, "tree", "species_tree.nwk"))
    pack, info = built(tiny_run)
    assert set(pack["chunks"]["genes:A"]["kind"]) == {"?"}
    assert "dups:A" not in pack["chunks"] and pack["meta"]["tree"] == ""
    assert "A_d000001" not in pack["chunks"]["genes:A"]["name"] and info["genes"] == 24


def test_missing_pair_file_is_noted_not_fatal(tiny_run):
    os.remove(os.path.join(tiny_run, "synteny", "A.vs.B.anchors.tsv"))
    pack, _ = built(tiny_run)
    assert "pairs:A.vs.B" not in pack["chunks"]
    assert any("A" in n and "B" in n and "pairs" in n for n in pack["meta"]["notes"])


def test_labels(tiny_run):
    pack, _ = built(tiny_run)
    assert [g["label"] for g in pack["meta"]["genomes"]] == ["A", "B"]
    evil = "x</script><b>"
    pack, _ = built(tiny_run, names={"A": "Alpha one", "B": evil})
    assert [g["label"] for g in pack["meta"]["genomes"]] == ["Alpha one", evil]
    html = open(os.path.join(tiny_run, "microsynteny.html")).read()
    assert "</script><b>" not in html                          # a label cannot end the data block
    pack, _ = built(tiny_run)                                  # a rebuild keeps the labels it finds
    assert [g["label"] for g in pack["meta"]["genomes"]] == ["Alpha one", evil]


def test_genomes_subset(tiny_run):
    pack, _ = built(tiny_run, ids=["A"])
    assert sorted(pack["chunks"]) == ["dups:A", "genes:A"]
    assert [g["id"] for g in pack["meta"]["genomes"]] == ["A"]


def test_view_command(tiny_run, tmp_path):
    from phyloweave.cli import main
    out = str(tmp_path / "v.html")
    assert main(["view", tiny_run, "-o", out, "--genomes", "B,A"]) == 0
    assert [g["id"] for g in view.read_pack(out)["meta"]["genomes"]] == ["A", "B"]   # run order
    names = tmp_path / "names.tsv"
    names.write_text("A\tAlpha\n")
    bed = tmp_path / "te.bed"
    bed.write_text("track name=x\nchr1\t100\t200\tTE1\n")
    assert main(["view", tiny_run, "-o", out, "--names", str(names),
                 "--track", f"B:My TEs={bed}"]) == 0
    pack = view.read_pack(out)
    assert pack["meta"]["genomes"][0]["label"] == "Alpha"
    assert pack["meta"]["tracks"] == [{"genome": "B", "label": "My TEs", "chunk": "track:0"}]
    assert pack["chunks"]["track:0"] == {"genome": "B", "label": "My TEs", "format": "bed",
                                         "text": bed.read_text()}
    for args, said in ((["view", str(tmp_path / "nowhere")], "not a finished PhyloWeave run"),
                       (["view", tiny_run, "--track", f"Z:x={bed}"], "'Z'"),
                       (["view", tiny_run, "--track", f"A:x={tmp_path / 'none.bed'}"], "none.bed"),
                       (["view", tiny_run, "--track", "nonsense"], "GENOME:LABEL=FILE"),
                       (["view", tiny_run, "--genomes", "A,Q"], "'Q'")):
        with pytest.raises(SystemExit) as err:
            main(args)
        assert said in str(err.value), args
    bad = tmp_path / "other.gff3"
    bad.write_text("##gff-version 3\nchrX\t.\tgene\t1\t9\t.\t+\t.\tID=g\n")
    with pytest.raises(SystemExit) as err:
        main(["view", tiny_run, "--track", f"B:x={bad}"])
    assert "chrX" in str(err.value)


def test_file_is_offline(tiny_run):
    html = open(view.build(tiny_run)["path"]).read()
    for needle in ('src="http', "src='http", 'href="http', "url(http", "@import", "fetch("):
        assert needle not in html, needle
    assert html.lstrip().startswith("<!DOCTYPE html>")


def test_run_ends_with_the_viewer(finished_run):
    pack = view.read_pack(os.path.join(finished_run, "microsynteny.html"))
    assert [g["id"] for g in pack["meta"]["genomes"]] == list("ABCDO")
    assert all(e is not None for e in pack["chunks"]["genes:A"]["ex"][:5])
    log = open(os.path.join(finished_run, "phyloweave.log")).read()
    assert "microsynteny.html" in log.rstrip().splitlines()[-1]      # the closing line points to it


def test_viewer_failure_does_not_fail_the_run(finished_run, dataset, tmp_path, monkeypatch):
    from test_pipeline import _run
    out = tmp_path / "copy"
    shutil.copytree(finished_run, out)

    def broken(*a, **k):
        raise RuntimeError("no room")
    monkeypatch.setattr(view, "build", broken)
    _run(dataset, out, "ABCDO", "--outgroup", "O", "--identity")
    log = open(out / "phyloweave.log").read()
    assert "warning" in log and "no room" in log and f"phyloweave view {out}" in log
    assert "Done." in log.rstrip().splitlines()[-1]             # the run still ends as a finished run


def test_viewer_modules_share_one_script_without_clashing_names():
    """The modules are joined into one script, so no two may declare the same top-level name."""
    import re
    here = os.path.join(os.path.dirname(view.__file__), "viewer")
    seen = {}
    for name in view.MODULES:
        path = os.path.join(here, name + ".mjs")
        if not os.path.exists(path):
            continue
        for line in open(path):
            if re.match(r"(?:export )?(?:const|let) ", line):       # may declare several names
                found = re.findall(r"(?:const |let |, )([A-Za-z_$][\w$]*) = ", line)
            else:
                found = re.findall(r"^(?:export )?(?:async )?(?:function\*?|class) ([A-Za-z_$][\w$]*)", line)
            for word in found:
                assert word not in seen, f"{word} is declared in {seen[word]} and {name}"
                seen[word] = name
    assert "Run" in seen and "figure" in seen
    assert all(os.path.exists(os.path.join(here, m + ".mjs")) for m in ("coords", "run", "regions", "figure", "svg", "app"))


def test_view_command_says_plainly_what_is_wrong(tiny_run, tmp_path):
    """Bad input ends with one line that names the problem, never with a traceback."""
    def refused(*args):
        with pytest.raises(SystemExit) as err:
            view.main([str(tiny_run), "-o", str(tmp_path / "v.html"), *args])
        return str(err.value)
    binary = tmp_path / "binary.bed"
    binary.write_bytes(b"chr1\t10\t20\t\xff\xfe\n")
    assert "not a text file" in refused("--track", f"A:x={binary}")
    assert "names.tsv does not exist" in refused("--names", str(tmp_path / "names.tsv"))
    with pytest.raises(SystemExit) as err:
        view.main([str(tiny_run), "-o", str(tmp_path / "no_such_folder" / "v.html")])
    assert "no_such_folder does not exist" in str(err.value)
    broken = tmp_path / "broken"
    shutil.copytree(tiny_run, broken)
    os.remove(broken / "genes" / "B.genes.tsv")
    with pytest.raises(SystemExit) as err:
        view.main([str(broken)])
    assert "genes/B.genes.tsv" in str(err.value) and "finished" in str(err.value)


def test_view_command_takes_spaces_in_its_lists_and_tables(tiny_run, tmp_path):
    spaced = tmp_path / "spaced.bed"
    spaced.write_text("chr1 100 200 one\nchr1 300 400 two\n")          # BED may be space-separated
    out = tmp_path / "v.html"
    assert view.main([str(tiny_run), "-o", str(out), "--genomes", "A, B", "--track", f"A:x={spaced}"]) == 0
    pack = view.read_pack(str(out))
    assert [g["id"] for g in pack["meta"]["genomes"]] == ["A", "B"]
    assert pack["chunks"]["track:0"]["text"].count("\n") == 2


def test_a_copy_written_elsewhere_keeps_the_display_names(tiny_run, tmp_path):
    names = tmp_path / "names.tsv"
    names.write_text("A\tArabidopsis thaliana\n")
    view.main([str(tiny_run), "--names", str(names)])                  # the run's own file
    view.main([str(tiny_run), "-o", str(tmp_path / "copy.html")])      # a copy, no --names given
    labels = {g["id"]: g["label"] for g in view.read_pack(str(tmp_path / "copy.html"))["meta"]["genomes"]}
    assert labels["A"] == "Arabidopsis thaliana"
