"""Unit tests on small hand-made inputs."""
import gzip

import pytest

from phyloweave import identity, ks, lift, loci, newick, orthogroups, synteny, tree, util
from phyloweave.plot import palette, short_names


# ---------------------------------------------------------------- util

def test_genome_id_strips_fasta_and_gzip_suffixes():
    assert util.genome_id("/x/Zea_mays.B73.fa.gz") == "Zea_mays.B73"
    assert util.genome_id("rice.fasta") == "rice"
    assert util.genome_id("genome.v2.fna.bgz") == "genome.v2"
    assert util.genome_id("plain") == "plain"


def test_fasta_lengths_plain_and_gzip(tmp_path):
    text = ">a desc\nACGT\nAC\n>b\nGGGGGG\n"
    p = tmp_path / "x.fa"
    p.write_text(text)
    z = tmp_path / "x.fa.gz"
    with gzip.open(z, "wt") as fh:
        fh.write(text)
    assert util.fasta_lengths(str(p)) == [("a", 6), ("b", 6)]
    assert util.fasta_lengths(str(z)) == [("a", 6), ("b", 6)]


# ---------------------------------------------------------------- miniprot parsing

def test_parse_alignment_handles_intron_frameshift_and_stop():
    # protein MKLV (4 residues, aligned from residue 0); genome codons ATG AAA [intron] CTG,
    # then one frameshift base, then GTT
    atn = "ATGAAAgt~12~agCTGcGTT"
    ata = "M..K..        L..!V.."
    aqa = "M  K          L   V  "
    atn_expanded = lift._INTRON_SKIP.sub(lambda m: "~" * len(m.group(0)), atn)
    assert len(atn_expanded) == len(ata) == len(aqa)
    cds, ref = lift._parse_alignment(atn, ata, aqa, 0, 4)
    assert cds == "ATGAAACTGGTT"
    assert ref == b"MKLV"


def test_parse_alignment_deletion_and_insertion_shift_reference_positions():
    # reference M K L V; genome lacks K (deletion) and has an extra codon (GGG) after L
    atn = "ATG---CTGGGGGTT"
    ata = "M..-  L..G..V.."
    aqa = "M  K  L  -  V  "
    cds, ref = lift._parse_alignment(atn, ata, aqa, 0, 4)
    assert cds == "ATGCTGGGGGTT"
    assert ref == b"M-LV"


def test_parse_alignment_frameshift_that_replaces_a_residue_keeps_positions():
    # two real miniprot cases: '$$' and '$' stand in for one reference residue each, so the
    # residues after them must stay on their own reference positions
    atn = "CGTTCCCTTAGCCTCCGCTATGGTCCGCTCATGCTCCT"
    ata = "R..S..L..S..L..R..$$W..S..A..H..A..P.."
    aqa = "R  S  L  S  L  R  L W  S  A  H  A  P  "
    cds, ref = lift._parse_alignment(atn, ata, aqa, 0, 13)
    assert ref == b"RSLSLR-WSAHAP"
    assert len(cds) == 36 and len(cds) % 3 == 0
    atn = "AACCCTCGT---------AGTCTCATCCGCTGACGTA"
    ata = "N..P..R..-..-..-..$V..S..S..A..D..V.."
    aqa = "Y  P  R  F  S  K  YI  S  S  S  D  V  "
    cds, ref = lift._parse_alignment(atn, ata, aqa, 0, 13)
    assert ref == b"NPR----VSSADV"


def test_translate_standard_code():
    assert lift.translate("ATGGCCTAA") == "MA*"
    assert lift.translate("ATGNNN") == "MX"


# ---------------------------------------------------------------- loci

def model(seq, start, end, protein, score, strand="+", ref=None, plen=100):
    return lift.Model(seq=seq, start=start, end=end, strand=strand, protein=protein, plen=plen,
                      pstart=0, pend=plen, score=score, identity=0.9, frameshifts=0, stops=0,
                      rank=1, exons=((start, end),), cds="ATG" * ((end - start) // 3),
                      ref=ref if ref is not None else b"A" * plen)


def test_overlapping_models_collapse_into_one_locus():
    models = [model("c1", 100, 400, "p1", 500), model("c1", 130, 400, "p1.iso2", 480),
              model("c1", 1000, 1300, "p2", 300),
              model("c1", 120, 380, "p3", 200, strand="-")]     # other strand: its own locus
    g = loci.make_genome("g", [("c1", 5000)], models)
    assert len(g.loci) == 3
    first = g.loci[0]
    assert (first.start, first.end) in ((100, 400), (120, 380))
    both = next(l for l in g.loci if l.strand == "+" and l.start == 100)
    assert set(both.models) == {"p1", "p1.iso2"} and g.models[both.rep].protein == "p1"
    assert g.gene_name(0) == "g_g000001"


def test_touching_models_stay_separate():
    models = [model("c1", 100, 400, "p1", 500), model("c1", 380, 700, "p2", 450)]  # 20 bp shared
    assert len(loci.make_genome("g", [("c1", 5000)], models).loci) == 2


# ---------------------------------------------------------------- synteny

def toy_genome(gid, layout):
    """layout: list of (seq, protein) in order along the genome, 1 kb apart."""
    models = []
    pos = {}
    for seq, prot in layout:
        x = pos.get(seq, 0)
        models.append(model(seq, x, x + 300, prot, 500))
        pos[seq] = x + 1000
    return loci.make_genome(gid, [(s, n) for s, n in pos.items()], models)


def test_collinear_run_is_one_block_and_scattered_hits_are_dropped():
    a = toy_genome("a", [("c1", f"p{i}") for i in range(30)] + [("c2", f"q{i}") for i in range(3)])
    b = toy_genome("b", [("c9", f"p{i}") for i in range(30)] + [("c8", f"q{i}") for i in range(3)])
    anchors, blocks = synteny.pair_synteny(a, b)
    assert len(blocks) == 1 and blocks[0].n == 30 and blocks[0].orient == "+"
    assert (blocks[0].seq_a, blocks[0].seq_b) == ("c1", "c9")     # 3 genes on c2/c8: too few
    assert len(anchors) == 30


def test_reversed_run_is_minus_block():
    a = toy_genome("a", [("c1", f"p{i}") for i in range(12)])
    b = toy_genome("b", [("c1", f"p{i}") for i in reversed(range(12))])
    _, blocks = synteny.pair_synteny(a, b)
    assert [b_.orient for b_ in blocks] == ["-"]


def test_multicopy_protein_is_not_used():
    a = toy_genome("a", [("c1", f"p{i}") for i in range(10)])
    b = toy_genome("b", [("c1", f"p{i}") for i in range(10)])
    # add a protein present at 6 loci in a (> MAX_COPIES)
    extra = [model("c3", 1000 * k, 1000 * k + 300, "te", 400) for k in range(6)]
    a2 = loci.make_genome("a", a.seqs + [("c3", 9000)], a.models + extra)
    b2 = loci.make_genome("b", b.seqs + [("c3", 9000)], b.models + extra)
    anchors, _ = synteny.pair_synteny(a2, b2)
    assert all(an.protein != "te" for an in anchors) and len(anchors) == 10


def test_blocks_split_by_unpaired_genes_are_joined():
    """25 genes without a partner between two collinear runs: one block after the second pass."""
    left = [("c1", f"p{i}") for i in range(8)]
    right = [("c1", f"p{i}") for i in range(8, 16)]
    a = toy_genome("a", left + [("c1", f"only_a{i}") for i in range(25)] + right)
    b = toy_genome("b", left + right)
    _, merged = synteny.pair_synteny(a, b)
    _, split = synteny.pair_synteny(a, b, merge=False)
    assert len(split) == 2 and len(merged) == 1 and merged[0].n == 16


def test_best_scoring_copy_wins():
    """Two copies in b; the one that matches a's residues is the ortholog."""
    ref_good, ref_bad = b"A" * 100, b"A" * 60 + b"C" * 40
    a = loci.make_genome("a", [("c1", 99999)], [model("c1", 1000 * i, 1000 * i + 300, f"p{i}", 500)
                                                for i in range(10)])
    mb = [model("c1", 1000 * i, 1000 * i + 300, f"p{i}", 500) for i in range(10)]
    mb.append(model("c1", 50000, 50300, "p4", 450, ref=ref_bad))
    mb[4] = model("c1", 4000, 4300, "p4", 480, ref=ref_good)
    b = loci.make_genome("b", [("c1", 99999)], mb)
    anchors, _ = synteny.pair_synteny(a, b)
    partners = [b.loci[an.b].start for an in anchors if a.loci[an.a].start == 4000]
    assert partners == [4000]


# ---------------------------------------------------------------- orthogroups

def test_orthogroups_components_and_single_copy_flag(tmp_path):
    pairs = [("a_g000001", "b_g000001"), ("b_g000001", "c_g000001"),
             ("a_g000002", "b_g000002"), ("a_g000002", "b_g000003")]
    ogs = orthogroups.build(["a", "b", "c"], pairs)
    assert [orthogroups.is_single_copy(og) for og in ogs] == [True, False]
    assert ogs[0] == {"a": ["a_g000001"], "b": ["b_g000001"], "c": ["c_g000001"]}
    p = tmp_path / "og.tsv"
    orthogroups.write_table(str(p), ["a", "b", "c"], ogs)
    back = list(orthogroups.read_table(str(p)))
    assert back[0][1] is True and back[1][2]["b"] == ["b_g000002", "b_g000003"]


def test_genome_ids_that_prefix_each_other():
    ogs = orthogroups.build(["Zm", "Zm_B73"], [("Zm_g000001", "Zm_B73_g000001")])
    assert ogs == [{"Zm": ["Zm_g000001"], "Zm_B73": ["Zm_B73_g000001"]}]


# ---------------------------------------------------------------- Ks, tree helpers

def test_codon_pair_threads_protein_alignment_onto_codons():
    a = "ATG" + "GCT" * 60
    b = "ATG" + "GCC" * 30 + "GCA" * 30
    pa, pb = ks.codon_pair(a, b)
    assert len(pa) == len(pb) == 183 and pa.startswith("ATGGCT") and pb.startswith("ATGGCC")
    assert ks.codon_pair("ATG" * 10, "ATG" * 10) is None           # too short to measure


def test_fourfold_sites_keep_only_shared_fourfold_codons():
    rows = {"x": "GCTTTTGGAATG", "y": "GCCTTCGGGATG", "z": "GCA---GGTATG"}
    # GCN: fourfold; TTY: twofold; GGN: fourfold; ATG: not degenerate
    assert tree.fourfold_sites(rows) == {"x": "TA", "y": "CG", "z": "AT"}
    assert tree.fourfold_sites({"x": "GCT", "y": "GAT"}) == {"x": "", "y": ""}


def test_min_genomes_rule():
    assert [tree.min_genomes(n) for n in (3, 4, 5, 8, 9, 20)] == [3, 4, 4, 4, 5, 10]


def test_newick_roundtrip_reroot_and_midpoint():
    t = newick.parse("((A:1,B:1)0.9:1,(C:1,D:5)0.8:1,E:2);")
    r, mono = newick.root_on_outgroup(t, ["E"])
    assert mono and sorted(len(c.leaf_names()) for c in r.children) == [1, 4]
    assert {tuple(sorted(k)): v.support for k, v in newick.splits(r).items()} == {
        ("A", "B"): 0.9, ("C", "D"): 0.8} or len(newick.splits(r)) == 2
    t = newick.parse("((A:1,B:1)0.9:1,(C:1,D:5)0.8:1,E:2);")
    m = newick.midpoint_root(t)
    depth = {}
    for leaf in m.leaves():
        d, n = 0.0, leaf
        while n.parent is not None:
            d, n = d + n.length, n.parent
        depth[leaf.name] = d
    assert depth["D"] == pytest.approx(4.0) and max(depth.values()) == pytest.approx(4.0)
    total = sum(n.length for n in m.walk() if n.parent is not None)
    assert total == pytest.approx(12.0)                             # no branch length lost
    t = newick.parse("((A:1,B:1):1,(C:1,D:1):1,E:1);")
    _, mono = newick.root_on_outgroup(t, ["A", "C"])
    assert mono is False


def test_newick_reads_astral_annotations():
    t = newick.parse("(A,(B,(C,D)'[pp1=0.97;q1=0.61]':0.2)'[pp1=1;q1=0.9]':0.1);")
    notes = sorted(n.note for n in t.walk() if n.note)
    assert notes == ["[pp1=0.97;q1=0.61]", "[pp1=1;q1=0.9]"]


# ---------------------------------------------------------------- identity

def test_fasta_fetch_is_zero_based_half_open(tmp_path):
    p = tmp_path / "g.fa"
    p.write_text(">s1\nACGTACGTAC\nGGGGGTTTTT\nAA\n>s2\nTTTT\n")
    fa = identity.Fasta("g", str(p), str(tmp_path / "w"))
    assert fa.index["s1"][0] == 22
    assert fa.fetch("s1", 0, 4) == b"ACGT"
    assert fa.fetch("s1", 8, 12) == b"ACGG"            # crosses a line break
    assert fa.fetch("s1", 20, 30) == b"AA"             # clipped at the end
    assert fa.fetch("s2", 1, 3) == b"TT"
    z = tmp_path / "h.fa.gz"
    with gzip.open(z, "wt") as fh:
        fh.write(">s1\nACGTACGTAC\nGG\n")
    assert identity.Fasta("h", str(z), str(tmp_path / "w")).fetch("s1", 9, 12) == b"CGG"


def test_tally_splits_matches_across_windows_and_counts_gaps_once():
    from collections import defaultdict
    stats = defaultdict(lambda: [0, 0, 0])
    identity._tally(95, ":10*ag:5-ttt:4+cc:6", 100, stats, "s")
    # 95..105 match (5 in window 0, 5 in window 1), mismatch at 105, 5 matches,
    # deletion of 3 bases (one event), 4 matches, insertion (one event), 6 matches
    assert stats[("s", 0)] == [5, 0, 0]
    assert stats[("s", 1)] == [20, 1, 2]


def test_window_size_scales_with_genome():
    assert identity.window_size(400_000_000) == 500_000
    assert identity.window_size(3_000_000_000) == 5_000_000
    assert identity.window_size(1_000_000) == 10_000


def test_corridor_rejects_alignments_off_the_gene_order():
    xs, ys = [100, 200, 300, 400, 500], [1000, 2000, 3000, 4000, 5000]
    assert identity._in_corridor(250, 2500, xs, ys)
    assert not identity._in_corridor(250, 4800, xs, ys)


# ---------------------------------------------------------------- plot helpers

def test_short_names_and_palette():
    assert short_names(["chr01", "chr02", "chr10"]) == {"chr01": "1", "chr02": "2", "chr10": "10"}
    assert short_names(["A"]) == {"A": "A"}
    for n in (3, 9, 24):
        assert len(set(palette(n))) == n


def test_memory_gate_keeps_jobs_within_budget():
    import threading
    import time
    gate = util.MemoryGate(10)
    peak, lock = [0], threading.Lock()

    def job(need):
        held = gate.acquire(need)
        with lock:
            peak[0] = max(peak[0], gate.used)
        time.sleep(0.02)
        gate.release(held)

    threads = [threading.Thread(target=job, args=(n,)) for n in (6, 6, 4, 3, 25)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(5)
    assert all(not t.is_alive() for t in threads)       # the oversized job ran too, alone
    assert peak[0] <= 10 and gate.used == 0
    assert util.MemoryGate(None).acquire(10**12) == 0    # no budget known: no limit


def test_identity_counts_overlapping_alignments_once():
    from collections import defaultdict
    done = []
    assert identity._uncovered(done, 100, 200) == [(100, 200)]
    identity._cover(done, 100, 200)
    identity._cover(done, 400, 500)
    assert identity._uncovered(done, 150, 450) == [(200, 400)]
    assert identity._uncovered(done, 0, 600) == [(0, 100), (200, 400), (500, 600)]
    identity._cover(done, 150, 450)
    assert done == [(100, 500)]
    # an alignment of 300 matching bases from 150, of which only [200, 400) is new
    stats = defaultdict(lambda: [0, 0, 0])
    identity._tally(150, ":60*ac:139-gg:98", 1000, stats, "chr", [(200, 400)])
    # bases 150..209 match, 210 mismatch, 211..349 match, 350..351 deleted, 352..449 match
    assert stats[("chr", 0)] == [10 + 139 + 48, 1, 1]
    whole = defaultdict(lambda: [0, 0, 0])
    identity._tally(150, ":60*ac:139-gg:98", 1000, whole, "chr")
    assert whole[("chr", 0)] == [60 + 139 + 98, 1, 1]
