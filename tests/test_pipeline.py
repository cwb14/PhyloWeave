"""End-to-end run on synthetic genomes with a known history (see conftest.py)."""
import os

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


def test_identity_orders_pairs_like_ks(finished_run):
    ident = {(r["genome_a"], r["genome_b"]): float(r["nt_identity"])
             for r in table(os.path.join(finished_run, "pairs.tsv")) if r["nt_identity"] != "NA"}
    assert ident[("A", "B")] > ident[("A", "C")]
    win = table(os.path.join(finished_run, "identity", "A.vs.B.windows.tsv"))
    assert win and all(r["seq"] in ("chr1", "chr2") for r in win)


def test_figures_and_summaries_exist(finished_run):
    for name in ("phyloweave.pdf", "phyloweave.png", "ks.pdf", "ks.png", "identity.pdf",
                 "genomes.tsv", "pairs.tsv", "orthogroups.tsv", "phyloweave.log",
                 os.path.join("dotplots", "A.vs.B.png")):
        p = os.path.join(finished_run, name)
        assert os.path.getsize(p) > 0, name


def test_rerun_resumes_without_recomputing(finished_run, dataset):
    from phyloweave.cli import main
    g = dataset["genomes"]
    stamp = os.path.getmtime(os.path.join(finished_run, "work", "miniprot", "A.gff"))
    tree_stamp = os.path.getmtime(os.path.join(finished_run, "tree", "species_tree.nwk"))
    main(["-g", g["A"], g["B"], g["C"], g["D"], g["O"], "-p", dataset["proteins"],
          "-o", finished_run, "-t", "2", "--outgroup", "O", "--identity"])
    assert os.path.getmtime(os.path.join(finished_run, "work", "miniprot", "A.gff")) == stamp
    assert os.path.getmtime(os.path.join(finished_run, "tree", "species_tree.nwk")) == tree_stamp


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
    for args in (["-g", g["A"], "-p", dataset["proteins"]],                       # one genome
                 ["-g", g["A"], g["A"], "-p", dataset["proteins"]],               # same ID twice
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
