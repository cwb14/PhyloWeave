"""End-to-end run on synthetic genomes with a known history (see conftest.py)."""
import os
import re

import pytest

from conftest import DECOY_GENE, GENES_PER_CHROM, INVERSION

from phyloweave import newick


def table(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh]


def genes_at(run, gid):
    """gene name -> (seq, start, end, strand); BED is 0-based half-open."""
    out = {}
    with open(os.path.join(run, "genes", gid + ".bed")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[3]] = (f[0], int(f[1]), int(f[2]), f[5])
    return out


def test_every_planted_gene_is_found_exactly(finished_run, dataset):
    """Gene coordinates must match the planted ones to the base on both strands
    (BED: 0-based half-open; the stop codon is part of the gene)."""
    for gid in "ABCDO":
        found = {(s, a, b, st) for s, a, b, st in genes_at(finished_run, gid).values()}
        for chrom, genes in dataset["truth"][gid].items():
            for name, start, end, strand in genes:
                assert (chrom, start, end, strand) in found, (gid, name)


def test_gene_free_sequence_has_no_genes_and_no_blocks(finished_run):
    for gid in "ABCDO":
        assert all(seq != "empty" for seq, *_ in genes_at(finished_run, gid).values())
    for row in table(os.path.join(finished_run, "synteny", "A.vs.B.blocks.tsv")):
        assert "empty" not in (row["seq_a"], row["seq_b"])


def test_collinear_genomes_give_one_block_per_chromosome(finished_run):
    blocks = table(os.path.join(finished_run, "synteny", "A.vs.C.blocks.tsv"))
    assert sorted((b["seq_a"], b["seq_b"], b["orientation"]) for b in blocks) == [
        ("chr1", "chr1", "+"), ("chr2", "chr2", "+")]
    assert sum(int(b["n_anchors"]) for b in blocks) == 2 * GENES_PER_CHROM


def test_inversion_is_recovered(finished_run, dataset):
    """Genes inside the planted inversion of genome B run in reverse order against A."""
    a, b = genes_at(finished_run, "A"), genes_at(finished_run, "B")
    anchors = table(os.path.join(finished_run, "synteny", "A.vs.B.anchors.tsv"))
    truth_a = dataset["truth"]["A"]["chr1"]
    lo, hi = truth_a[INVERSION[0]][1], truth_a[INVERSION[1] - 1][2]
    inside = sorted((a[r["gene_a"]][1], b[r["gene_b"]][1]) for r in anchors
                    if a[r["gene_a"]][0] == "chr1" and lo <= a[r["gene_a"]][1] < hi)
    assert len(inside) == INVERSION[1] - INVERSION[0]
    assert [y for _, y in inside] == sorted((y for _, y in inside), reverse=True)
    outside = sorted((a[r["gene_a"]][1], b[r["gene_b"]][1]) for r in anchors
                     if a[r["gene_a"]][0] == "chr1" and a[r["gene_a"]][1] >= hi)
    assert [y for _, y in outside] == sorted(y for _, y in outside)


def test_decoy_paralog_is_not_called_syntenic(finished_run, dataset):
    d = genes_at(finished_run, "D")
    start = next(g for g in dataset["truth"]["D"]["chr2"] if g[0] == "decoy")[1]
    decoy = [name for name, (seq, s, _, _) in d.items() if seq == "chr2" and s == start]
    assert len(decoy) == 1
    for other in "ABC":
        for row in table(os.path.join(finished_run, "synteny", f"{other}.vs.D.anchors.tsv")):
            assert row["gene_b"] != decoy[0]
    # the true copy of that gene is still paired
    true = dataset["truth"]["D"]["chr1"][DECOY_GENE]
    name = next(n for n, (seq, s, _, _) in d.items() if seq == "chr1" and s == true[1])
    assert any(r["gene_b"] == name
               for r in table(os.path.join(finished_run, "synteny", "A.vs.D.anchors.tsv")))


def test_orthogroups_are_single_copy_and_complete(finished_run):
    rows = table(os.path.join(finished_run, "orthogroups.tsv"))
    full = [r for r in rows if r["single_copy"] == "yes" and r["n_genomes"] == "5"]
    assert len(full) == 2 * GENES_PER_CHROM


def test_ks_follows_the_tree(finished_run):
    ks = {(r["genome_a"], r["genome_b"]): float(r["ks_median"])
          for r in table(os.path.join(finished_run, "pairs.tsv"))}
    assert ks[("A", "B")] < ks[("A", "C")] < ks[("A", "O")]
    assert ks[("C", "D")] < ks[("B", "D")]
    assert 0.01 < ks[("A", "B")] < 0.15


def test_species_tree_matches_the_true_history(finished_run):
    with open(os.path.join(finished_run, "tree", "species_tree.nwk")) as fh:
        tree = newick.parse(fh.read())
    clades = {frozenset(n.leaf_names()) for n in tree.walk() if n.children}
    assert frozenset("AB") in clades and frozenset("CD") in clades
    assert frozenset("ABCD") in clades                      # rooted on the outgroup O
    assert sorted(len(c.leaf_names()) for c in tree.children) == [1, 4]
    support = table(os.path.join(finished_run, "tree", "branch_support.tsv"))
    assert all(float(r["support"]) > 0.9 for r in support)
    # the two other groupings of every branch, the more frequent first; the three shares add up
    for r in support:
        shares = [float(r[k]) for k in ("quartet_support", "alt1_quartet_support", "alt2_quartet_support")]
        assert abs(sum(shares) - 1) < 0.01 and shares[1] >= shares[2]
    ab = next(r for r in support if r["clade"] == "A,B")
    assert {ab["alt1_clade"], ab["alt2_clade"]} == {"A,C,D", "B,C,D"}


def test_identity_orders_pairs_like_ks(finished_run):
    ident = {(r["genome_a"], r["genome_b"]): float(r["nt_identity"])
             for r in table(os.path.join(finished_run, "pairs.tsv")) if r["nt_identity"] != "NA"}
    assert ident[("A", "B")] > ident[("A", "C")]
    win = table(os.path.join(finished_run, "identity", "A.vs.B.windows.tsv"))
    assert win and all(r["seq"] in ("chr1", "chr2") for r in win)


def test_figures_and_summaries_exist(finished_run):
    for name in ("phyloweave.pdf", "phyloweave.png", "ks.pdf", "ks.png", "identity.pdf",
                 "genomes.tsv", "pairs.tsv", "orthogroups.tsv", "phyloweave.log",
                 os.path.join("dotplots", "A.vs.B.png"), os.path.join("circles", "A.pdf"),
                 os.path.join("circles", "O.png")):
        p = os.path.join(finished_run, name)
        assert os.path.getsize(p) > 0, name


def test_summary_tables_name_proteins_and_block_ks(finished_run, dataset):
    """proteins.tsv: every protein with the gene it found in each genome. Blocks between genomes
    carry the median Ks of their gene pairs. genomes.tsv counts the proteins that found a gene."""
    import statistics
    rows = table(os.path.join(finished_run, "proteins.tsv"))
    with open(dataset["proteins"]) as fh:
        names = [line[1:].split()[0] for line in fh if line.startswith(">")]
    assert [r["protein"] for r in rows] == names
    found = [r for r in rows if r["n_genomes"] != "0"]
    assert len(found) == 2 * GENES_PER_CHROM and len(rows) - len(found) == 5    # five exist in no genome
    genes = genes_at(finished_run, "A")
    assert all(r["A"] in genes and r["orthogroups"].startswith("OG") for r in found)
    counts = {r["genome"]: int(r["proteins_found"]) for r in table(os.path.join(finished_run, "genomes.tsv"))}
    assert counts == {g: 2 * GENES_PER_CHROM for g in "ABCDO"}
    ks = {}
    for r in table(os.path.join(finished_run, "ks", "A.vs.C.ks.tsv")):
        ks.setdefault(r["block"], []).append(float(r["Ks"]))
    for b in table(os.path.join(finished_run, "synteny", "A.vs.C.blocks.tsv")):
        assert abs(float(b["ks_median"]) - statistics.median(ks[b["block"]])) < 1e-5


def test_rerun_resumes_without_recomputing(finished_run, dataset):
    from phyloweave.cli import main
    g = dataset["genomes"]
    stamp = os.path.getmtime(os.path.join(finished_run, "work", "miniprot", "A.gff"))
    tree_stamp = os.path.getmtime(os.path.join(finished_run, "tree", "species_tree.nwk"))
    blocks_stamp = os.path.getmtime(os.path.join(finished_run, "synteny", "A.vs.B.blocks.tsv"))
    main(["-g", g["A"], g["B"], g["C"], g["D"], g["O"], "-p", dataset["proteins"],
          "-o", finished_run, "-t", "2", "--outgroup", "O", "--identity"])
    assert os.path.getmtime(os.path.join(finished_run, "work", "miniprot", "A.gff")) == stamp
    assert os.path.getmtime(os.path.join(finished_run, "tree", "species_tree.nwk")) == tree_stamp
    assert os.path.getmtime(os.path.join(finished_run, "synteny", "A.vs.B.blocks.tsv")) == blocks_stamp


def _run(dataset, out, ids, *extra):
    from phyloweave.cli import main
    main(["-g", *[dataset["genomes"][i] for i in ids], "-p", dataset["proteins"],
          "-o", str(out), "-t", "2", *extra])


def test_two_genomes_give_synteny_and_ks_without_a_tree(finished_run, dataset, tmp_path):
    out = tmp_path / "two"
    _run(dataset, out, "AB")
    assert len(table(out / "pairs.tsv")) == 1
    assert (out / "phyloweave.png").stat().st_size > 0
    assert not (out / "tree" / "species_tree.nwk").exists()


def test_three_genomes_give_a_tree(finished_run, dataset, tmp_path):
    out = tmp_path / "three"
    _run(dataset, out, "ABO", "--outgroup", "O")
    tree = newick.parse((out / "tree" / "species_tree.nwk").read_text())
    assert sorted(leaf.name for leaf in tree.leaves()) == ["A", "B", "O"]
    assert sorted(sorted(c.leaf_names()) for c in tree.children) == [["A", "B"], ["O"]]


def test_adding_a_genome_reuses_finished_work(finished_run, dataset, tmp_path):
    out = tmp_path / "grow"
    _run(dataset, out, "ABC")
    stamp = os.path.getmtime(out / "work" / "miniprot" / "A.gff")
    _run(dataset, out, "ABCD")
    assert os.path.getmtime(out / "work" / "miniprot" / "A.gff") == stamp
    tree = newick.parse((out / "tree" / "species_tree.nwk").read_text())
    assert sorted(leaf.name for leaf in tree.leaves()) == ["A", "B", "C", "D"]
    assert len(table(out / "pairs.tsv")) == 6


def test_bad_input_stops_before_any_work(dataset, tmp_path):
    import pytest
    from phyloweave.cli import main
    g = dataset["genomes"]
    for args in (["-g", g["A"], g["A"], "-p", dataset["proteins"]],               # same ID twice
                 ["-g", g["A"], str(tmp_path / "nope.fa"), "-p", dataset["proteins"]],
                 ["-g", g["A"], g["B"], "-p", dataset["proteins"], "--outgroup", "Z"]):
        with pytest.raises(SystemExit) as err:
            main([*args, "-o", str(tmp_path / "bad")])
        assert err.value.code not in (0, None)
    assert not (tmp_path / "bad" / "genes").exists()


def test_an_output_directory_is_not_reused_with_other_proteins(finished_run, dataset, tmp_path):
    import pytest
    from phyloweave.cli import main
    other = tmp_path / "other.faa"
    other.write_text(">x\n" + "MKV" * 40 + "\n")
    g = dataset["genomes"]
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], g["B"], g["C"], g["D"], g["O"], "-p", str(other), "-o", finished_run])
    assert err.value.code not in (0, None)


def _subset_proteins(dataset, tmp_path, n):
    out = tmp_path / "few.faa"
    seqs = list(dataset["protein_seqs"].items())[:n]
    out.write_text("".join(f">{name}\n{seq}\n" for name, seq in seqs))
    return str(out)


def test_no_syntenic_block_still_finishes(finished_run, dataset, tmp_path):
    """Three genes cannot make a block (four pairs are needed): tables say so, nothing crashes."""
    from phyloweave.cli import main
    g = dataset["genomes"]
    out = tmp_path / "none"
    main(["-g", g["A"], g["B"], "-p", _subset_proteins(dataset, tmp_path, 3), "-o", str(out), "-t", "2"])
    row = table(out / "pairs.tsv")[0]
    assert row["blocks"] == "0" and row["syntenic_gene_pairs"] == "0"


def test_changed_genome_is_refused_and_force_starts_over(finished_run, dataset, tmp_path):
    """Same file size, other content (chr1 reverse-complemented): the old results must not be
    reused; --force must give the same answer as a fresh run."""
    import pytest
    import shutil
    from conftest import revcomp
    from phyloweave.cli import main
    g = dataset["genomes"]
    a = tmp_path / "A.fa"
    shutil.copy(g["A"], a)
    out = tmp_path / "run"
    args = ["-g", str(a), g["B"], g["C"], "-p", dataset["proteins"], "-o", str(out), "-t", "2"]
    main(args)
    before = genes_at(out, "A")
    records = a.read_text().split(">")[1:]
    head, _, body = records[0].partition("\n")
    assert head.split()[0] == "chr1"
    records[0] = head + "\n" + revcomp(body.replace("\n", "")) + "\n"
    a.write_text("".join(">" + r for r in records))
    with pytest.raises(SystemExit) as err:
        main(args)
    assert err.value.code not in (0, None)
    main(args + ["--force"])
    after = genes_at(out, "A")
    assert after != before
    fresh = tmp_path / "fresh"
    main(["-g", str(a), g["B"], g["C"], "-p", dataset["proteins"], "-o", str(fresh), "-t", "2"])
    assert after == genes_at(fresh, "A")
    assert (out / "synteny" / "A.vs.B.blocks.tsv").read_text() == \
        (fresh / "synteny" / "A.vs.B.blocks.tsv").read_text()
    assert (out / "tree" / "species_tree.nwk").read_text() == \
        (fresh / "tree" / "species_tree.nwk").read_text()


def test_bad_files_are_refused_with_a_reason(dataset, tmp_path, capsys):
    import pytest
    from phyloweave.cli import main
    g = dataset["genomes"]
    dup = tmp_path / "Dup.fa"
    dup.write_text(open(g["A"]).read().replace(">chr2", ">chr1"))
    star = tmp_path / "bad+name.fa"
    star.write_text(open(g["A"]).read())
    cases = [(["-g", g["B"], str(dup), "-p", dataset["proteins"]], "two sequences are named"),
             (["-g", g["B"], dataset["proteins"], "-p", dataset["proteins"]], "nucleotide"),
             (["-g", g["A"], g["B"], "-p", g["A"]], "protein"),
             (["-g", g["B"], str(star), "-p", dataset["proteins"]], "rename the file")]
    for k, (args, word) in enumerate(cases):
        with pytest.raises(SystemExit) as err:
            main([*args, "-o", str(tmp_path / f"bad{k}"), "-t", "2"])
        assert err.value.code not in (0, None)
        assert word in str(err.value.code) + capsys.readouterr().err


def test_terminal_stop_in_proteins_does_not_mark_genes_broken(finished_run, dataset, tmp_path):
    from phyloweave.cli import main
    star = tmp_path / "star.faa"
    star.write_text("".join(f">{n}\n{s}*\n" for n, s in dataset["protein_seqs"].items()))
    g = dataset["genomes"]
    out = tmp_path / "star"
    main(["-g", g["A"], g["B"], "-p", str(star), "-o", str(out), "-t", "2"])
    ref = {r["genome"]: r for r in table(os.path.join(finished_run, "genomes.tsv"))}
    for r in table(out / "genomes.tsv"):
        assert r["intact_genes"] == ref[r["genome"]]["intact_genes"]


def test_chromosome_labels_can_be_left_off(finished_run, tmp_path):
    from phyloweave import plot
    ids = [r["genome"] for r in table(os.path.join(finished_run, "genomes.tsv"))]
    run = plot.Run(finished_run, ids, {})
    assert plot.weave(run, str(tmp_path / "with"))["chromosome_labels"] > 0
    assert plot.weave(run, str(tmp_path / "without"), chr_labels=False)["chromosome_labels"] == 0
    assert (tmp_path / "without.pdf").stat().st_size > 0


def _ultrametric(ids, path):
    """A caterpillar tree of the IDs with every tip at the same depth, as NEXUS like the
    *.timetree.nex of IQ-TREE."""
    t, h = f"({ids[0]}:1,{ids[1]}:1)", 1
    for g in ids[2:]:
        t, h = f"({t}:1,{g}:{h + 1})", h + 1
    path.write_text(f"#NEXUS\nBegin trees;\ntree 1 = {t};\nEnd;\n")
    return str(path)


def test_time_tree_replaces_the_substitution_tree_in_the_figure(finished_run, dataset, tmp_path):
    from phyloweave import plot
    ids = [r["genome"] for r in table(os.path.join(finished_run, "genomes.tsv"))]
    run = plot.Run(finished_run, ids, {})
    assert plot.weave(run, str(tmp_path / "subst"))["tree_unit"] == "subst. per site"
    dated = _ultrametric(ids, tmp_path / "dated.timetree.nex")
    info = plot.weave(run, str(tmp_path / "dated"), time_tree=dated)
    assert info["tree_unit"] == "million years" and info["rows"][0] == ids[0]
    assert (info["root_age"], info["intervals"], info["given_ages"]) == (len(ids) - 1, 0, 0)
    assert (tmp_path / "dated.pdf").stat().st_size > 0
    # with the intervals of IQ-TREE's dating: one bar per split, a diamond at the given age
    t, h = f"({ids[0]}[&date=0]:1,{ids[1]}[&date=0]:1)", 1
    for g in ids[2:]:
        note = f'[&date="-{h}",CI_date="{{-{h + 0.5},-{h - 0.5}}}"]'
        t, h = f"({t}{note}:1,{g}[&date=0]:{h + 1})", h + 1
    nex = tmp_path / "ci.timetree.nex"
    nex.write_text(f'#NEXUS\nBegin trees;\ntree 1 = {t}[&date="-{h}",CI_date="{{-{h},-{h}}}"];'
                   f"\nEnd;\n")
    info = plot.weave(run, str(tmp_path / "ci"), time_tree=str(nex))
    assert (info["root_age"], info["intervals"], info["given_ages"]) == (h, len(ids) - 2, 1)


def test_time_tree_with_other_genomes_or_undated_is_refused(dataset, tmp_path):
    import pytest
    from phyloweave.cli import main
    g = dataset["genomes"]
    undated = tmp_path / "undated.nwk"
    undated.write_text("(A:0.1,B:0.3);\n")
    cases = [(_ultrametric(["A", "Bogus"], tmp_path / "bad.nex"), ["missing: B", "Bogus"]),
             (str(undated), ["not all at the same age"])]
    for k, (tree_file, words) in enumerate(cases):
        with pytest.raises(SystemExit) as err:
            main(["-g", g["A"], g["B"], "-p", dataset["proteins"], "-o", str(tmp_path / f"x{k}"),
                  "--time-tree", tree_file])
        assert all(w in str(err.value.code) for w in words)
        assert not (tmp_path / f"x{k}" / "work" / "miniprot").exists()


def _fasta(path):
    from phyloweave.util import read_fasta
    return list(read_fasta(str(path)))


def test_standardize_renames_reverses_and_reorders(dataset, tmp_path):
    """From genome A: F has chr1 reversed and renamed, chr2 broken in two with one piece reversed
    (a fission); U has chr1 joined to half of chr2 (a fusion). Standardized against A, F must
    come back as A, and a second run on the standardized files must find nothing left to do."""
    import gzip
    from conftest import revcomp
    from phyloweave.cli import main
    a = dataset["sequences"]["A"]
    g19, g20 = sorted(dataset["truth"]["A"]["chr2"], key=lambda g: g[1])[19:21]
    cut = (g19[2] + g20[1]) // 2

    def write(path, records, opener=open):
        with opener(path, "wt") as out:
            for name, seq in records:
                out.write(f">{name} test\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")

    write(tmp_path / "A.fa", a.items())
    write(tmp_path / "F.fa", [("p2", revcomp(a["chr2"][cut:])), ("empty", a["empty"]),
                              ("scafX", revcomp(a["chr1"])), ("p1", a["chr2"][:cut])])
    write(tmp_path / "U.fa.gz", [("big", a["chr1"] + a["chr2"][:cut]), ("rest", a["chr2"][cut:]),
                                 ("empty", a["empty"])], gzip.open)
    out = tmp_path / "run"
    main(["-g", str(tmp_path / "A.fa"), str(tmp_path / "F.fa"), str(tmp_path / "U.fa.gz"),
          "-p", dataset["proteins"], "-o", str(out), "-t", "2", "--standardize"])
    rows = {(r["genome"], r["sequence"]): r for r in table(out / "chromosomes.tsv")}
    assert rows[("A", "chr1")]["standard_name"] == "chr1" and rows[("A", "chr1")]["reversed"] == "no"
    f = rows[("F", "scafX")]
    assert (f["standard_name"], f["reversed"], f["match_share"], f["opposite_share"]) == ("chr1", "yes", "1.0", "1.0")
    assert (rows[("F", "p1")]["standard_name"], rows[("F", "p1")]["reversed"]) == ("chr2_a", "no")
    assert (rows[("F", "p2")]["standard_name"], rows[("F", "p2")]["reversed"]) == ("chr2_b", "yes")
    assert rows[("F", "empty")]["standard_name"] == "empty" and rows[("F", "empty")]["syntenic_genes"] == "0"
    big = rows[("U", "big")]
    assert big["standard_name"] == "chr1" and big["reversed"] == "no"
    assert abs(float(big["match_share"]) - 40 / 60) < 0.01          # the fusion shows in the share
    assert rows[("U", "rest")]["standard_name"] == "chr2"

    std = out / "standardized"
    assert _fasta(std / "A.fa") == list(a.items())                  # the reference is unchanged
    f_std = _fasta(std / "F.fa")
    assert [n for n, _ in f_std] == ["chr1", "chr2_a", "chr2_b", "empty"]
    seq = dict(f_std)
    assert seq["chr1"] == a["chr1"] and seq["chr2_a"] + seq["chr2_b"] == a["chr2"]
    assert seq["empty"] == a["empty"]
    assert [n for n, _ in _fasta(std / "U.fa.gz")] == ["chr1", "chr2", "empty"]
    with gzip.open(std / "U.fa.gz", "rt") as fh:
        assert fh.readline().startswith(">chr1 original=big reversed=no")

    again = tmp_path / "again"
    main(["-g", str(std / "A.fa"), str(std / "F.fa"), str(std / "U.fa.gz"),
          "-p", dataset["proteins"], "-o", str(again), "-t", "2"])
    for r in table(again / "chromosomes.tsv"):
        assert r["reversed"] == "no" and r["standard_name"] == r["sequence"], r


def _polyploid_files(dataset, tmp_path):
    """H: an allopolyploid in one file (the chromosomes of A and of C). P: a genome doubled
    within its own lineage (the chromosomes of D and a copy 0.2% diverged from them)."""
    import random
    seqs = dataset["sequences"]
    rng = random.Random(11)

    def drift(seq):
        return "".join(rng.choice("ACGT") if rng.random() < 0.002 else b for b in seq)

    def write(path, records):
        with open(path, "w") as out:
            for name, seq in records:
                out.write(f">{name}\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")

    h = [("a1", seqs["A"]["chr1"]), ("a2", seqs["A"]["chr2"]), ("c1", seqs["C"]["chr1"]),
         ("c2", seqs["C"]["chr2"]), ("junk", seqs["A"]["empty"])]
    write(tmp_path / "H.fa", h)
    write(tmp_path / "P.fa", [("d1", seqs["D"]["chr1"]), ("d2", seqs["D"]["chr2"]),
                              ("e1", drift(seqs["D"]["chr1"])), ("e2", drift(seqs["D"]["chr2"]))])
    return h


def test_unsplit_polyploids_keep_their_genes_and_are_described(dataset, tmp_path):
    """Both polyploids stay in the tree as one tip, built from gene trees with two copies.
    P's copies sit together: it is placed with C, its closest relative here, and nothing is
    said. H's copies sit apart, next to A and next to C: the run must say so."""
    import json
    from phyloweave import newick
    from phyloweave.cli import main
    _polyploid_files(dataset, tmp_path)
    g = dataset["genomes"]
    out = tmp_path / "run"
    main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "H.fa"), str(tmp_path / "P.fa"),
          "-p", dataset["proteins"], "-o", str(out), "-t", "4", "--outgroup", "O"])
    stats = json.load(open(out / "work" / "tree_stats.json"))["stats"]
    assert stats["status"] == "ok" and stats["orthogroups_used"] >= 70
    assert stats["orthogroups_with_copies"] >= 70
    dup = {r["genome"]: r for r in table(out / "tree" / "duplicated_genes.tsv")}
    h, p = dup["H"], dup["P"]
    assert int(h["apart_two_ancestries"]) > 0.9 * int(h["gene_trees"]) and h["next_to"] == "A + C"
    assert int(p["together"]) > 0.9 * int(p["with_copies"]) > 30
    assert int(dup["A"]["with_copies"]) == 0
    text = (out / "phyloweave.log").read_text()
    assert "note: H looks like an allopolyploid or hybrid given as one file" in text
    assert "most often A and C" in text
    assert "note: P:" not in text
    tree = newick.parse((out / "tree" / "species_tree.nwk").read_text())
    clades = [set(n.leaf_names()) - {"H"} for n in tree.walk() if not n.is_leaf]
    assert {"A", "B"} in clades and {"C", "P"} in clades
    # H stands for one ancestry, so its tip is as close to that relative as the copies are
    leaf = {n.name: n for n in tree.leaves()}
    near = "A" if leaf["H"].parent is leaf["A"].parent else "C"
    assert leaf["H"].parent is leaf[near].parent and f"closest to {near}" in text
    assert leaf["H"].length + leaf[near].length < 0.01
    rows = {r["genome"]: r for r in table(out / "genomes.tsv")}
    assert int(rows["P"]["genes_in_tree"]) >= 70 and int(rows["H"]["genes_in_tree"]) >= 70
    # a table for --subgenomes is suggested for H: each chromosome with the parent it came from
    from phyloweave.pipeline import read_subgenomes
    assert read_subgenomes(str(out / "subgenomes_suggested.tsv")) == {
        "H": {"a1": "A", "a2": "A", "c1": "C", "c2": "C"}}
    assert "subgenomes_suggested.tsv" in text and "H: 4 sequences" in text
    evidence = table(out / "subgenomes_evidence.tsv")
    assert {r["genome"] for r in evidence} == {"H"}
    assert all(float(r["ks_median"]) < 0.01 for r in evidence if r["placed"] == "yes")


def test_subgenomes_table_equals_separate_files(dataset, tmp_path):
    """H divided by --subgenomes must give exactly what two separate files give: each
    subgenome next to its parent, the unlisted sequence left out."""
    import pytest
    from phyloweave.cli import main
    h = _polyploid_files(dataset, tmp_path)
    g = dataset["genomes"]
    (tmp_path / "sub.tsv").write_text("genome\tsequence\tsubgenome\n# the allopolyploid\n"
                                      "H\ta1\tx\nH\ta2\tx\nH\tc1\ty\nH\tc2\ty\n")
    common = ["-p", dataset["proteins"], "-t", "4", "--outgroup", "O"]
    out = tmp_path / "table"
    # a table with a mistake stops the run, and the corrected table then works in the same place
    (tmp_path / "typo.tsv").write_text("H\ta1\tx\nH\ta2\tx\nH\tc1\ty\nH\tc_2\ty\n")
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "H.fa"), *common, "-o", str(out),
              "--subgenomes", str(tmp_path / "typo.tsv")])
    assert "c_2" in str(err.value.code)
    main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "H.fa"), *common, "-o", str(out),
          "--subgenomes", str(tmp_path / "sub.tsv")])
    for name, keep in (("H_x", ("a1", "a2")), ("H_y", ("c1", "c2"))):
        with open(tmp_path / f"{name}.fa", "w") as fh:
            for seq_name, seq in h:
                if seq_name in keep:
                    fh.write(f">{seq_name}\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")
    files = tmp_path / "files"
    main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "H_x.fa"), str(tmp_path / "H_y.fa"),
          *common, "-o", str(files)])
    for name in ("orthogroups.tsv", "pairs.tsv", "genomes.tsv", "chromosomes.tsv",
                 "tree/species_tree.nwk", "tree/branch_support.tsv"):
        assert (out / name).read_text() == (files / name).read_text(), name
    clades = [set(r["clade"].split(",")) for r in table(out / "tree" / "branch_support.tsv")]
    assert {"A", "H_x"} in clades and {"C", "H_y"} in clades
    assert "1 other sequences left out" in (out / "phyloweave.log").read_text()
    assert "note:" not in (out / "phyloweave.log").read_text()

    # a subgenome is not mixed up with another genome of the same name: H_x was the A
    # chromosomes; the same name given the C chromosomes is refused in this output directory
    (tmp_path / "swap").mkdir()
    (tmp_path / "swap" / "H_x.fa").write_text((tmp_path / "H_y.fa").read_text())
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "swap" / "H_x.fa"), *common,
              "-o", str(out)])
    assert "H_x had other contents" in str(err.value.code)
    (tmp_path / "swap.tsv").write_text("H\tc1\tx\nH\tc2\tx\nH\ta1\ty\nH\ta2\ty\n")
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], g["B"], g["C"], g["O"], str(tmp_path / "H.fa"), *common, "-o", str(files),
              "--subgenomes", str(tmp_path / "swap.tsv")])
    assert "had other contents" in str(err.value.code)

    (tmp_path / "bad.tsv").write_text("H\ta1\tx\nH\tnot_there\ty\n")
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], str(tmp_path / "H.fa"), *common[:4], "-o", str(tmp_path / "bad"),
              "--subgenomes", str(tmp_path / "bad.tsv")])
    assert "not_there" in str(err.value.code)
    (tmp_path / "bad2.tsv").write_text("Z\ta1\tx\n")
    with pytest.raises(SystemExit) as err:
        main(["-g", g["A"], str(tmp_path / "H.fa"), *common[:4], "-o", str(tmp_path / "bad2"),
              "--subgenomes", str(tmp_path / "bad2.tsv")])
    assert "'Z'" in str(err.value.code)


def test_polyploid_with_one_parent_missing_is_not_called_a_relative_of_the_outgroup(dataset, tmp_path):
    """H holds the chromosomes of A and of C, and C is not in the run. In a gene tree without a
    root the C copies sit next to the outgroup O. With --outgroup O the run must say that
    they have no close relative, and the tip must stand for those copies, outside A and B."""
    from phyloweave import newick
    from phyloweave.cli import main
    _polyploid_files(dataset, tmp_path)
    g = dataset["genomes"]
    out = tmp_path / "run"
    main(["-g", g["A"], g["B"], g["O"], str(tmp_path / "H.fa"), "-p", dataset["proteins"],
          "-o", str(out), "-t", "4", "--outgroup", "O"])
    h = {r["genome"]: r for r in table(out / "tree" / "duplicated_genes.tsv")}["H"]
    assert int(h["apart_two_ancestries"]) > 0.5 * int(h["gene_trees"])
    assert h["next_to"] == "A + no close relative"
    text = (out / "phyloweave.log").read_text()
    assert "most often A and no close relative" in text
    assert "stands for the copies that have no close relative in this run" in text
    tree = newick.parse((out / "tree" / "species_tree.nwk").read_text())
    leaf = {n.name: n for n in tree.leaves()}
    assert leaf["A"].parent is leaf["B"].parent and leaf["H"].parent is leaf["A"].parent.parent
    # H's own branch is that of the C lineage: far longer than that of A, whose copy it is not
    assert leaf["H"].length > 2 * leaf["A"].length


# ---------------------------------------------------------------- duplicated genes

def _doubled_genome(path, proteins):
    """One genome with a known past: the first 25 of chr1's 40 genes sit on chr2 as diverged
    copies in the same order (a genome doubling), chr3 holds a tandem pair, and one chr3 gene
    has a lone copy at the end of chr2. Returns name -> [(seq, start, end)]."""
    import random
    from conftest import SENSE, _build, _mutate_cds, _random_dna, translate
    rng = random.Random(11)

    def gap():
        return ("spacer", _random_dna(rng, rng.randint(500, 1200)))

    cds = {f"{c}_g{i:02d}": "ATG" + "".join(rng.choice(SENSE) for _ in range(199))
           for c, n in (("chr1", 40), ("chr3", 30)) for i in range(n)}
    parts = {c: [gap()] for c in ("chr1", "chr2", "chr3")}

    def put(chrom, name, seq):
        parts[chrom].extend([("gene", name, rng.choice("+-"), seq), gap()])

    for name, seq in cds.items():
        put(name[:4], name, seq)
        if name == "chr3_g10":
            put("chr3", name, _mutate_cds(rng, seq, 0.1))
    for i in range(25):
        put("chr2", f"chr1_g{i:02d}", _mutate_cds(rng, cds[f"chr1_g{i:02d}"], 0.6))
    put("chr2", "chr3_g20", _mutate_cds(rng, cds["chr3_g20"], 0.6))
    where = {}
    with open(path, "w") as out:
        for c, p in parts.items():
            seq, genes = _build(p)
            out.write(f">{c}\n{seq}\n")
            for name, start, end, _ in genes:
                where.setdefault(name, []).append((c, start, end))
    with open(proteins, "w") as out:
        for name, seq in cds.items():
            out.write(f">{name}\n{translate(seq)}\n")
    return where


def test_one_genome_gives_its_duplicated_genes(finished_run, tmp_path):
    """The proteins are the genome's own, so each finds its own gene first; the diverged copies
    must still be found, at the planted coordinates (0-based, half-open)."""
    from phyloweave.cli import main
    where = _doubled_genome(tmp_path / "W.fa", tmp_path / "own.faa")
    out = tmp_path / "w"
    args = ["-g", str(tmp_path / "W.fa"), "-p", str(tmp_path / "own.faa"), "-o", str(out), "-t", "4"]
    main(args)
    genes = table(out / "duplicates" / "W.genes.tsv")
    kind = {(r["seq"], int(r["start"]), int(r["end"])): r["kind"] for r in genes}
    assert len(kind) == len(genes) == sum(len(v) for v in where.values())
    for name, places in where.items():
        want = ("tandem" if name == "chr3_g10" else "dispersed" if name == "chr3_g20"
                else "syntenic" if len(places) == 2 else "single")
        assert [kind[p] for p in places] == [want] * len(places), name
    blocks = table(out / "duplicates" / "W.blocks.tsv")
    assert [(b["seq_a"], b["seq_b"], b["gene_pairs"]) for b in blocks] == [("chr1", "chr2", "25")]
    pairs = {(r["seq_a"], int(r["start_a"]), r["seq_b"], int(r["start_b"]))
             for r in table(out / "duplicates" / "W.pairs.tsv")}
    assert pairs == {(a[0], a[1], b[0], b[1]) for a, b in
                     (where[f"chr1_g{i:02d}"] for i in range(25))}
    row = table(out / "genomes.tsv")[0]
    assert (row["syntenic_duplicates"], row["tandem_duplicates"], row["dispersed_duplicates"]) \
        == ("50", "2", "2")
    for name in ("phyloweave.pdf", "ks.pdf", os.path.join("dotplots", "W.vs.W.png")):
        assert os.path.getsize(out / name) > 0, name
    assert not (out / "circles").exists()              # the circle is the main figure here
    kinds = ("syntenic_duplicates", "tandem_duplicates", "dispersed_duplicates", "single_genes")
    assert sum(int(row[k]) for k in kinds) == int(row["genes_compared_with_self"]) == len(genes)
    known = genes_at(str(out), "W")                     # the ordinary genes are all here, unmoved
    here = {r["gene"]: (r["seq"], int(r["start"]), int(r["end"]), r["strand"]) for r in genes}
    assert all(here[name] == place for name, place in known.items())
    assert not (out / "work" / "duplicates" / "W").exists()            # large files are gone
    stamp = os.path.getmtime(out / "duplicates" / "W.genes.tsv")
    main(args)                                                          # nothing is redone
    assert os.path.getmtime(out / "duplicates" / "W.genes.tsv") == stamp


def test_undoubled_genomes_have_no_duplicate_blocks(finished_run, dataset):
    for gid in "ABCDO":
        assert table(os.path.join(finished_run, "duplicates", f"{gid}.blocks.tsv")) == []
    kinds = [r["kind"] for r in table(os.path.join(finished_run, "duplicates", "D.genes.tsv"))]
    assert kinds.count("dispersed") == 2 and kinds.count("single") == len(kinds) - 2  # the decoy


def test_ks_figure_of_many_genomes_has_a_page_per_split(finished_run, tmp_path):
    """More than 8 genomes: the matrix first, then one row per split of the tree."""
    import shutil
    from phyloweave import plot
    run_dir = tmp_path / "copy"
    shutil.copytree(finished_run, run_dir)
    run = plot.Run(str(run_dir), list("ABCDO"), {})
    old, plot.MAX_KS_ROWS = plot.MAX_KS_ROWS, 5
    try:
        plot.ks_figure(run, str(run_dir / "many"), list("ABCDO"))
    finally:
        plot.MAX_KS_ROWS = old
    assert len(re.findall(rb"/Type /Page\b", (run_dir / "many.pdf").read_bytes())) == 2
    assert (run_dir / "many.png").exists() and (run_dir / "many_splits.png").exists()


@pytest.mark.parametrize("main, older, gray", [(0.3, 1.5, True), (1.5, 3.5, False)])
def test_circle_sets_older_blocks_apart_only_below_saturation(tmp_path, monkeypatch,
                                                              main, older, gray):
    from phyloweave import plot
    for d in ("work/genes", "genes", "duplicates"):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "work/genes/F.sizes.tsv").write_text("c1\t100000\nc2\t100000\n")
    bed, pairs, blocks = [], ["h"], ["h"]
    for i in range(10):
        ks = older if i == 9 else main + 0.01 * i
        for k in range(5):
            s = 10000 * i + 1000 * k
            bed += [f"{c}\t{s}\t{s + 500}\t{c}_{i}_{k}\t0\t+" for c in ("c1", "c2")]
            pairs.append(f"c1_{i}_{k}\tc1\t{s}\t{s + 500}\tc2_{i}_{k}\tc2\t{s}\t{s + 500}"
                         f"\t{i + 1}\t0.9\t0.1\t{ks}")
        blocks.append(f"{i + 1}\tc1\t{10000 * i}\t{10000 * i + 4500}\tc2\t{10000 * i}"
                      f"\t{10000 * i + 4500}\t+\t5\t{ks}")
    (tmp_path / "genes/F.bed").write_text("\n".join(bed) + "\n")
    (tmp_path / "duplicates/F.genes.tsv").write_text("h\n")
    (tmp_path / "duplicates/F.pairs.tsv").write_text("\n".join(pairs) + "\n")
    (tmp_path / "duplicates/F.blocks.tsv").write_text("\n".join(blocks) + "\n")
    text = []
    monkeypatch.setattr(plot, "_save", lambda fig, stem: (
        text.extend(t.get_text() for t in fig.axes[0].texts), plot.plt.close(fig)))
    plot.circle(plot.Run(str(tmp_path), ["F"], {}), "F", "unused")
    assert any(t.startswith("gray: older") for t in text) == gray


def test_genome_in_many_pieces_is_drawn_with_its_duplicates(tmp_path):
    """No piece holds 1% of the duplicated genes; the circle and dotplot still show blocks."""
    from phyloweave import plot
    n = 130
    for d in ("work/genes", "genes", "duplicates"):
        (tmp_path / d).mkdir(parents=True)
    seqs = [f"s{i}" for i in range(2 * n)]
    (tmp_path / "work/genes/F.sizes.tsv").write_text("".join(f"{s}\t10000\n" for s in seqs))
    bed, pairs, blocks = [], ["h"], ["h"]
    for i in range(n):
        a, b = seqs[2 * i], seqs[2 * i + 1]
        for k in range(5):
            x, y, s, e = f"{a}_{k}", f"{b}_{k}", 1000 * k, 1000 * k + 500
            bed += [f"{a}\t{s}\t{e}\t{x}\t0\t+", f"{b}\t{s}\t{e}\t{y}\t0\t+"]
            pairs.append(f"{x}\t{a}\t{s}\t{e}\t{y}\t{b}\t{s}\t{e}\t{i + 1}\t0.9\t0.1\t0.5")
        blocks.append(f"{i + 1}\t{a}\t0\t4500\t{b}\t0\t4500\t+\t5\t0.5")
    (tmp_path / "genes/F.bed").write_text("\n".join(bed) + "\n")
    (tmp_path / "duplicates/F.genes.tsv").write_text("h\n")
    (tmp_path / "duplicates/F.pairs.tsv").write_text("\n".join(pairs) + "\n")
    (tmp_path / "duplicates/F.blocks.tsv").write_text("\n".join(blocks) + "\n")
    run = plot.Run(str(tmp_path), ["F"], {})
    assert len(plot._drawn_seqs(run, "F", ["F"])) == plot.MAX_SEQS
    plot.circle(run, "F", str(tmp_path / "circle"))
    plot.dotplot(run, "F", "F", str(tmp_path / "dots"))
    assert (tmp_path / "circle.png").exists() and (tmp_path / "dots.png").exists()


def test_ks_figure_without_a_tree_and_without_leftovers(finished_run, tmp_path):
    """Many genomes but no tree: the duplicates still get their page. Fewer genomes later:
    the figures of the earlier run are gone."""
    import shutil
    import numpy as np
    from phyloweave import plot
    run_dir = tmp_path / "copy"
    shutil.copytree(finished_run, run_dir)
    (run_dir / "tree" / "species_tree.nwk").unlink()
    run = plot.Run(str(run_dir), list("ABCDO"), {})
    run.own_ks = lambda g: np.linspace(0.2, 0.6, 50) if g == "A" else np.array([])
    old, plot.MAX_KS_ROWS = plot.MAX_KS_ROWS, 5
    try:
        plot.ks_figure(run, str(run_dir / "ks"), list("ABCDO"))
    finally:
        plot.MAX_KS_ROWS = old
    assert (run_dir / "ks_splits.png").exists()
    plot.ks_figure(run, str(run_dir / "ks"), ["B"])             # nothing to draw
    assert not any((run_dir / f).exists() for f in ("ks.pdf", "ks.png", "ks_splits.png"))


def test_splits_page_lines_up_with_its_tree():
    """Every genome's duplicates sit level with its name, also when it has none; splits are
    numbered by age, with the same numbers in the tree and beside their rows."""
    import numpy as np
    from phyloweave import newick, plot
    ids = ["A", "B", "C", "D"]
    tree = newick.parse("(((A:1,B:1):1,C:2):1,D:3);")
    rng = np.random.default_rng(1)
    level = {frozenset("AB"): 0.1, frozenset("AC"): 0.3, frozenset("BC"): 0.3}
    data = {(a, b): rng.normal(level.get(frozenset((a, b)), 0.8), 0.02, 200)
            for i, a in enumerate(ids) for b in ids[i + 1:]}
    own = {g: rng.normal(0.5, 0.02, 200) for g in "ABD"}                # none in C

    class Run:
        def label(self, g):
            return "genome " + g
    plot._style()
    fig = plot._ks_splits(Run(), ids, data, own, tree)
    fig.canvas.draw()
    upper, lower, tax = fig.axes

    def height(text):                      # on the page, whatever coordinates the text uses
        box = text.get_window_extent()
        return (box.y0 + box.y1) / 2
    names = {t.get_text(): height(t) for t in tax.texts if t.get_text().startswith("genome")}
    for i, g in enumerate(ids):
        row = upper.transAxes.transform((0, (len(ids) - 1 - i + 0.3) / len(ids)))[1]
        assert abs(names["genome " + g] - row) < 1.5
    assert upper.get_xlim() == lower.get_xlim()
    rows = [t.get_text() for t in lower.texts]
    sides = [t for t in rows if "|" in t]
    assert sides == ["genome A | genome B", "genome A +1 | genome C", "genome A +2 | genome D"]
    numbers = {t.get_text(): t.xy[1] for t in tax.texts if t.get_text().isdigit()}
    assert numbers == {"1": 0.5, "2": 1.25, "3": 2.125}
    assert [t for t in rows if t.isdigit()] == ["1", "2", "3"]
    plot.plt.close(fig)


# ---------------------------------------------------------------- gene models as GFF3

def test_run_writes_gene_gff3(finished_run):
    from phyloweave import loci
    for gid in "ABCDO":
        seqs, genes = loci.read_gff3(os.path.join(finished_run, "genes", gid + ".gff3"))
        bed = genes_at(finished_run, gid)
        assert set(genes) == set(bed)
        for name, (exons, proteins) in genes.items():
            assert (exons[0][0], exons[-1][1]) == bed[name][1:3]
            assert proteins
        with open(os.path.join(finished_run, "work", "genes", gid + ".sizes.tsv")) as fh:
            sizes = {f[0]: int(f[1]) for f in (line.split("\t") for line in fh)}
        assert seqs == sizes                              # every sequence, genes or not


def test_rerun_of_an_older_run_adds_the_gff3(finished_run, dataset, tmp_path):
    import shutil
    out = tmp_path / "older"
    shutil.copytree(finished_run, out)
    os.remove(out / "genes" / "B.gff3")                   # a run made before the file existed
    stamp = os.path.getmtime(out / "work" / "miniprot" / "B.gff")
    _run(dataset, out, "ABCDO", "--outgroup", "O", "--identity")
    assert os.path.getsize(out / "genes" / "B.gff3") > 0
    assert os.path.getmtime(out / "work" / "miniprot" / "B.gff") == stamp


@pytest.mark.parametrize("missing, said", [
    (("alignments_split", "alignments_cut", "alignments_dropped"), "before version 1.5"),   # as 1.4 wrote it
    (("alignments_split",), "before version 1.6")])                                          # as 1.5 did
def test_a_run_of_an_older_version_keeps_its_way_of_building_genes(finished_run, dataset, tmp_path,
                                                                   capsys, missing, said):
    """Genes of one output directory are all built the same way: an older directory goes on
    without the rules that came later, also for a genome whose genes are built now."""
    import json
    import shutil
    out = tmp_path / "older"
    shutil.copytree(finished_run, out)
    stats_path = out / "work" / "genes" / "stats.json"
    stats = json.loads(stats_path.read_text())
    assert all(s["alignments_cut"] == s["alignments_split"] == 0 for s in stats.values())
    for s in stats.values():                                           # the rules ran, nothing to do
        for key in missing:
            del s[key]
    del stats["B"]                                                     # B's genes are built again
    stats_path.write_text(json.dumps(stats))
    before = genes_at(finished_run, "B")
    _run(dataset, out, "ABCDO", "--outgroup", "O", "--identity")
    new = json.loads(stats_path.read_text())["B"]
    assert not set(missing) & set(new) and ("alignments_cut" in new) == (len(missing) == 1)
    assert genes_at(out, "B") == before
    assert said in capsys.readouterr().err
