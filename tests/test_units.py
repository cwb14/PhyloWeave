"""Unit tests on small hand-made inputs."""
import dataclasses
import gzip
import os

import pytest

from phyloweave import (copies, identity, ks, lift, loci, newick, orthogroups, paralogs, synteny, tree,
                        util)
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


# ---------------------------------------------------------------- introns that hold a gene

# protein MKLVSR on three coding parts; the codon of L is split by the first intron (C | TG)
SPLIT = ("ATGAAAC" + "gt~10~ag" + "TGGTT" + "gt~10~ag" + "TCTCGT",
         "M..K..L" + " " * 8 + "..V.." + " " * 8 + "S..R..",
         "M  K  L" + " " * 8 + "  V  " + " " * 8 + "S  R  ")


def split_model(strand="+"):
    exons = ((100, 107), (200, 205), (300, 306)) if strand == "+" else ((100, 106), (200, 205), (300, 307))
    return lift.Model(seq="c1", start=100, end=exons[-1][1], strand=strand, protein="p", plen=6,
                      pstart=0, pend=6, score=600, identity=1.0, frameshifts=0, stops=0, rank=1,
                      exons=exons, cds="ATGAAACTGGTTTCTCGT", ref=b"MKLVSR")


def test_trim_keeps_whole_codons_of_the_chosen_coding_parts():
    m = lift.trim(split_model(), SPLIT, 0, 0)            # the first coding part alone
    assert (m.cds, m.ref, m.pstart, m.pend) == ("ATGAAA", b"MK----", 0, 2)
    assert (m.exons, m.start, m.end) == (((100, 106),), 100, 106)      # the stray C of L is left out
    assert (m.score, m.identity) == (200, 1.0)           # 2 of the 6 identical residues are kept
    m = lift.trim(split_model(), SPLIT, 1, 2)            # the other two
    assert (m.cds, m.ref, m.pstart, m.pend) == ("GTTTCTCGT", b"---VSR", 3, 6)
    assert (m.exons, m.start, m.end) == (((202, 205), (300, 306)), 202, 306)


def test_trim_reads_a_minus_strand_gene_from_its_far_end():
    m = lift.trim(split_model("-"), SPLIT, 2, 2)         # last on the genome, first in the protein
    assert (m.cds, m.ref, m.exons, m.start, m.end) == ("ATGAAA", b"MK----", ((301, 307),), 301, 307)
    m = lift.trim(split_model("-"), SPLIT, 0, 1)
    assert (m.cds, m.pstart, m.pend, m.exons) == ("GTTTCTCGT", 3, 6, ((100, 106), (200, 203)))


def test_trim_counts_frameshifts_and_stops_of_the_kept_part_only():
    lines = ("ATGTAAAAAcCTG" + "gt~10~ag" + "GTTcTCT",
             "M..*..K..!L.." + " " * 8 + "V..!S..",
             "M  K  K   L  " + " " * 8 + "V   S  ")
    m = lift.Model(seq="c1", start=0, end=115, strand="+", protein="p", plen=6, pstart=0, pend=6,
                   score=60, identity=0.8, frameshifts=2, stops=1, rank=1,
                   exons=((0, 13), (100, 107)), cds="", ref=b"")
    first, second = lift.trim(m, lines, 0, 0), lift.trim(m, lines, 1, 1)
    assert (first.frameshifts, first.stops, second.frameshifts, second.stops) == (1, 1, 1, 0)
    assert first.identity == pytest.approx(9 / 13) and first.ref == b"M-KL--"


def test_trim_refuses_lines_that_do_not_fit_the_model():
    two_parts = dataclasses.replace(split_model(), exons=((100, 107), (200, 205)))
    with pytest.raises(ValueError):
        lift.trim(two_parts, SPLIT, 0, 0)


def test_trim_counts_aligned_bases_as_miniprot_does():
    # miniprot prints one codon past the end of the alignment (TTT here, no residue under it)
    # and counts a frameshift that stands in for a codon ($$) as three bases
    lines = ("ATGAAA" + "gt~10~ag" + "CTGTTT", "M..K.." + " " * 8 + "L..F..", "M  K  " + " " * 8 + "L     ")
    m = lift.Model(seq="c1", start=0, end=106, strand="+", protein="p", plen=3, pstart=0, pend=3,
                   score=30, identity=1.0, frameshifts=0, stops=0, rank=1,
                   exons=((0, 6), (100, 106)), cds="", ref=b"")
    assert lift.trim(m, lines, 1, 1).identity == 1.0                  # L alone: 3 of 3 bases
    lines = ("ATGcgTGG" + "gt~10~ag" + "GCT", "M..$$W.." + " " * 8 + "A..", "M  L W  " + " " * 8 + "A  ")
    m = dataclasses.replace(m, plen=4, pend=4, exons=((0, 8), (100, 103)))
    assert lift.trim(m, lines, 0, 0).identity == pytest.approx(6 / 9)  # M and W of M, L, W


# 104 alanines; the 4 bases of the middle coding part are the ends of two codons split by introns
TINY = tuple(a + gap + b + gap + c for (a, b, c), gap in (
    (("GCT" * 60 + "G", "CTGC", "T" + "GCT" * 42), "gt~9~ag"),
    (("A.." * 60 + "A", "..A.", "." + "A.." * 42), " " * 7),
    (("A  " * 60 + "A", "  A ", " " + "A  " * 42), " " * 7)))


def tiny_model():
    return lift.Model(seq="c1", start=100, end=10127, strand="+", protein="pA", plen=104, pstart=0,
                      pend=104, score=1040, identity=1.0, frameshifts=0, stops=0, rank=1,
                      exons=((100, 281), (5000, 5004), (10000, 10127)), cds="GCT" * 104,
                      ref=b"A" * 104)


def test_trim_gives_nothing_for_a_part_without_a_whole_codon_and_drops_such_a_part_at_an_edge():
    m = tiny_model()
    assert lift.trim(m, TINY, 1, 1) is None
    whole = lift.trim(m, TINY, 0, 2)
    assert (whole.exons, whole.cds, whole.ref) == (m.exons, m.cds, m.ref)
    assert lift.trim(m, TINY, 0, 1).exons == ((100, 281), (5000, 5002))      # 61 codons
    # without the first two bases of the middle part, what is left of it starts a codon that
    # ends past the cut: the part goes
    lines = tuple(x[:181 + 7] + x[181 + 7 + 2:] for x in TINY)
    short = dataclasses.replace(m, exons=((100, 281), (5002, 5004), (10000, 10127)))
    cut = lift.trim(short, lines, 0, 1)
    assert (cut.exons, len(cut.cds), cut.pend, cut.end) == (((100, 280),), 180, 60, 280)


def test_a_part_without_a_whole_codon_does_not_stop_the_cut():
    m = tiny_model()
    b = aligned("c1", [(2000, 2300)], "pB", 500)
    c = aligned("c1", [(7000, 7300)], "pC", 500)
    models, cut, dropped = loci.cut_nested([m, b[0], c[0]], {"c1": 0}, 0, fetcher((m, TINY), b, c))
    assert (len(cut), len(dropped)) == (1, 0)
    assert (models[0].exons, models[0].pend) == (((100, 280),), 60)       # 60 of 104 residues


def aligned(seq, exons, protein, score, strand="+"):
    """A gene model whose protein is all alanine, and the alignment lines miniprot would write."""
    n = [(e - s) // 3 for s, e in exons]
    order = n if strand == "+" else n[::-1]
    m = lift.Model(seq=seq, start=exons[0][0], end=exons[-1][1], strand=strand, protein=protein,
                   plen=sum(n), pstart=0, pend=sum(n), score=score, identity=1.0, frameshifts=0,
                   stops=0, rank=1, exons=tuple(exons), cds="GCT" * sum(n), ref=b"A" * sum(n))
    lines = tuple(("gt~9~ag" if kind == "atn" else " " * 7).join(unit * k for k in order)
                  for kind, unit in (("atn", "GCT"), ("ata", "A.."), ("aqa", "A  ")))
    return m, lines


def fetcher(*pairs):
    lines = {lift.alignment_key(m): ln for m, ln in pairs}
    return lambda keys: {k: lines[k] for k in keys}


def test_an_alignment_is_cut_at_an_intron_that_holds_another_gene():
    far = aligned("c1", [(100, 400), (5000, 5090)], "pA", 600)       # last part lies past gene pB
    inside = aligned("c1", [(2000, 2300)], "pB", 500)
    models, cut, dropped = loci.cut_nested([far[0], inside[0]], {"c1": 0}, 0, fetcher(far, inside))
    assert (cut, dropped) == ({lift.alignment_key(far[0])}, set())    # named as they were read
    assert [(m.protein, m.exons, m.start, m.end) for m in models] == [
        ("pA", ((100, 400),), 100, 400), ("pB", ((2000, 2300),), 2000, 2300)]
    assert models[0].ref == b"A" * 100 + b"-" * 30 and len(models[0].cds) == 300
    assert models[0].score == 462 and models[1] is inside[0]           # 600 * 100 / 130


def test_a_cut_alignment_that_covers_under_half_of_its_protein_is_dropped():
    thirds = aligned("c1", [(100, 250), (5000, 5150), (9000, 9150)], "pA", 600)
    b = aligned("c1", [(2000, 2300)], "pB", 500)
    c = aligned("c1", [(7000, 7300)], "pC", 500)
    models, cut, dropped = loci.cut_nested([thirds[0], b[0], c[0]], {"c1": 0}, 0, fetcher(thirds, b, c))
    assert (cut, dropped) == (set(), {lift.alignment_key(thirds[0])})
    assert [m.protein for m in models] == ["pB", "pC"]


def test_an_intron_is_left_alone_unless_a_whole_gene_lies_in_it():
    host = aligned("c1", [(100, 400), (5000, 5300)], "pA", 600)
    edge = aligned("c1", [(4900, 5100)], "pB", 500, strand="-")      # reaches into the second part
    models, cut, dropped = loci.cut_nested([host[0], edge[0]], {"c1": 0}, 0, fetcher(host, edge))
    assert (cut, dropped) == (set(), set()) and models[0] is host[0] and models[1] is edge[0]


def test_cutting_goes_on_until_no_intron_holds_a_gene():
    a = aligned("c1", [(100, 400), (5000, 5300)], "pA", 900)
    c = aligned("c1", [(2000, 2300), (8000, 8090)], "pC", 700)       # ends past pA: not inside it yet
    d = aligned("c1", [(6000, 6300)], "pD", 500)
    models, cut, dropped = loci.cut_nested([a[0], c[0], d[0]], {"c1": 0}, 0, fetcher(a, c, d))
    assert (len(cut), len(dropped)) == (2, 0)
    assert [m.exons for m in models] == [((100, 400),), ((2000, 2300),), ((6000, 6300),)]


def test_an_alignment_without_its_lines_stays_as_it_is():
    far = aligned("c1", [(100, 400), (5000, 5090)], "pA", 600)
    inside = aligned("c1", [(2000, 2300)], "pB", 500)
    models, cut, dropped = loci.cut_nested([far[0], inside[0]], {"c1": 0}, 0, lambda keys: {})
    assert (cut, dropped) == (set(), set()) and models[0] is far[0]


def test_the_wider_search_cuts_its_own_alignments_and_leaves_known_genes_alone():
    host = aligned("c1", [(100, 400), (5000, 5300)], "p1", 900)       # known, with a long intron
    known2 = aligned("c1", [(9000, 9300)], "p2", 800)
    g = loci.make_genome("g", [("c1", 20000)], [host[0], known2[0]])
    nested = aligned("c1", [(2000, 2300)], "p2", 300)                 # a copy inside the known intron
    stitched = aligned("c1", [(7000, 7300), (12000, 12090)], "p1", 400)   # joined across gene p2
    wide = paralogs.widen(g, [nested[0], stitched[0]], fetcher(nested, stitched))
    assert [(wide.gene_name(l.idx), l.start, l.end) for l in wide.loci] == [
        ("g_g000001", 100, 5300), ("g_d000001", 2000, 2300), ("g_d000002", 7000, 7300),
        ("g_g000002", 9000, 9300)]


def test_the_wider_search_does_not_bring_back_an_alignment_that_was_cut_or_dropped():
    """The second search finds the main alignments again, as they were before the cut."""
    a = aligned("c1", [(100, 400), (5000, 5450)], "pA", 1000)
    t = aligned("c1", [(100, 400)], "pT", 400)
    r = aligned("c1", [(4500, 4710), (5000, 5240)], "pR", 700)
    inner = aligned("c1", [(4520, 4691)], "pG", 500)                 # in pA's intron until pA is cut
    lost = aligned("c1", [(12000, 12150), (15000, 15150), (19000, 19150)], "pL", 300)
    x = aligned("c1", [(13000, 13300)], "pX", 500)
    y = aligned("c1", [(17000, 17300)], "pY", 500)
    every = [a, t, r, inner, lost, x, y]
    kept, cut, dropped = loci.cut_nested([m for m, _ in every], {"c1": 0}, 0, fetcher(*every))
    assert (cut, dropped) == ({lift.alignment_key(a[0])}, {lift.alignment_key(lost[0])})
    g = loci.make_genome("g", [("c1", 20000)], kept, recut=cut | dropped)
    assert [(l.start, l.end, sorted(l.models)) for l in g.loci] == [
        (100, 400, ["pT"]), (4500, 5240, ["pA", "pG", "pR"]), (13000, 13300, ["pX"]),
        (17000, 17300, ["pY"])]
    wide = paralogs.widen(g, [m for m, _ in every], fetcher(*every))
    assert [(wide.gene_name(l.idx), l.start, l.end, sorted(l.models)) for l in wide.loci] == [
        ("g_g000001", 100, 400, ["pT"]), ("g_g000002", 4500, 5240, ["pA", "pG", "pR"]),
        ("g_g000003", 13000, 13300, ["pX"]), ("g_g000004", 17000, 17300, ["pY"])]


# ---------------------------------------------------------------- two copies in one alignment

def _random_protein(rng, n):
    return "M" + "".join(rng.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(n - 1))


def _gene_dna(rng, protein, lengths, change=0.0):
    """A gene of `protein` in coding parts of the given numbers of residues, a share `change` of
    the residues replaced. (sequence, coding parts on it, 0-based half-open)"""
    from conftest import SYN
    seq, exons, at = "", [], 0
    for k, n in enumerate(lengths):
        if k:
            seq += "GTAAGT" + "".join(rng.choice("ACGT") for _ in range(80)) + "TTTTTTTTCTTTTGCAG"
        res = [rng.choice("ACDEFGHIKLNPQRSTVWY") if rng.random() < change else a
               for a in protein[at:at + n]]
        exons.append((len(seq), len(seq) + 3 * n))
        seq += "".join(rng.choice(SYN[a]) for a in res)
        at += n
    return seq + "TAA", exons


def _joined_gene(strand, parts, change=0.1, score=1500, between=None, seed=11):
    """Two copies of a gene 3 kb apart, the second with a share `change` of its residues changed,
    and the alignment that takes its first two coding parts from one and its last two from the
    other. `between`: which of the first copy's last two parts stay in the intron of that
    alignment; the second copy's first two are then gone. (proteins, sequence, coding parts of both
    copies with their stop codon, which miniprot counts in, the alignment)"""
    import random
    from conftest import revcomp
    rng = random.Random(seed)
    protein, dna = _random_protein(rng, 300), lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    one, a = _gene_dna(rng, protein, parts)
    two, b = _gene_dna(rng, protein, parts, change)
    left, gap = dna(1000), dna(3000)
    seq = left + one + gap + two + dna(1000)
    a = [(s + 1000, e + 1000) for s, e in a]
    b = [(s + 4000 + len(one), e + 4000 + len(one)) for s, e in b]
    if between is not None:
        for s, e in [x for k, x in enumerate(a) if k > 1 and k not in between] + b[:2]:
            seq = seq[:s] + dna(e - s) + seq[e:]
    a[-1], b[-1] = (a[-1][0], a[-1][1] + 3), (b[-1][0], b[-1][1] + 3)
    if strand == "-":
        seq, n = revcomp(seq), len(seq)
        a, b = [sorted((n - e, n - s) for s, e in x) for x in (a, b)]
        exons = b[:2] + a[2:]
    else:
        exons = a[:2] + b[2:]
    m = aligned("c1", exons, "pA", score, strand)[0]
    return {"pA": protein}, {"c1": seq}, a, b, m


def _reader(seqs):
    return lambda spans: {(c, s, e): seqs[c][s:e] for c, s, e in spans}


@pytest.mark.parametrize("strand", "+-")
def test_an_alignment_across_two_copies_becomes_two_genes(strand):
    proteins, seqs, a, b, m = _joined_gene(strand, (60, 90, 90, 60))
    out, joined, spare, _ = copies.split_joined([m], {"c1": 0}, 0, proteins, _reader(seqs), 20000, 0.5, 2)
    assert joined == {lift.alignment_key(m)} and spare == []
    assert sorted(x.exons for x in out) == sorted([tuple(a), tuple(b)])
    assert {(x.protein, x.strand, x.plen, x.pstart, x.pend) for x in out} == {("pA", strand, 300, 0, 300)}
    first = max(out, key=lambda x: x.score)
    assert first.exons == tuple(a) and first.identity == 1.0    # the better copy, read like any alignment
    assert lift.translate(first.cds) == proteins["pA"] and first.ref == proteins["pA"].encode()


def test_the_weaker_copy_is_set_aside_when_it_is_under_the_margin_of_the_search():
    """The search that finds the genes keeps matches near the best of their protein; a copy split
    off must pass the same margin, and is handed to the wider search otherwise."""
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), change=0.25)
    out, joined, spare, _ = copies.split_joined([m], {"c1": 0}, 0, proteins, _reader(seqs), 20000, 0.95, 2)
    assert [x.exons for x in out] == [tuple(a)] and len(joined) == 1
    assert [x.exons[1:3] for x, _ in spare] == [tuple(b[1:3])]


def test_a_gene_with_a_long_intron_is_not_split():
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), between=())
    out, joined, spare, _ = copies.split_joined([m], {"c1": 0}, 0, proteins, _reader(seqs), 20000, 0.5, 2)
    assert out == [m] and not joined and not spare


def test_a_fragment_of_the_gene_in_its_intron_does_not_split_it():
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 100, 50), between=(3,))
    out, joined, spare, _ = copies.split_joined([m], {"c1": 0}, 0, proteins, _reader(seqs), 20000, 0.5, 2)
    assert out == [m] and not joined and not spare


def test_known_genes_and_alternative_proteins_of_a_gene_are_not_tested():
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60))
    read = []

    def reader(spans):
        read.extend(spans)
        return _reader(seqs)(spans)
    out, joined, _, _ = copies.split_joined([m], {"c1": 0}, 1, proteins, reader, 20000, 0.5, 2)
    assert out == [m] and not joined and not read
    better = model("c1", m.start, m.end, "pB", 9000)          # one coding part over the whole place
    out, joined, _, _ = copies.split_joined([better, m], {"c1": 0}, 0, proteins, reader, 20000, 0.5, 2)
    assert out == [better, m] and not joined


def _settle(models, pairs, proteins, seqs, margin=0.5):
    return copies.settle(models, {"c1": 0}, 0, fetcher(*pairs),
                         (proteins, _reader(seqs), 20000, margin, 2))


def test_copies_are_split_before_introns_are_cut():
    """A gene of another kind between the two copies: cutting alone would keep half of one copy."""
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60))
    far = aligned("c1", list(m.exons), "pA", 1500)
    between = aligned("c1", [(3000, 3300)], "pB", 500)
    models, joined, cut, dropped, aside = _settle([far[0], between[0]], [far, between], proteins, seqs)
    assert (joined, cut, dropped, aside) == ({lift.alignment_key(far[0])}, set(), set(), [])
    assert sorted(x.exons for x in models) == sorted([tuple(a), tuple(b), ((3000, 3300),)])
    models, joined, cut, _, _ = copies.settle([far[0], between[0]], {"c1": 0}, 0, fetcher(far, between))
    assert not joined and cut == {lift.alignment_key(far[0])}      # as version 1.5 built genes
    assert models[0].exons == m.exons[2:]


def test_what_is_left_of_a_cut_alignment_can_be_cut_again_later():
    """Its --aln lines are those of the whole alignment, so a later call needs that one."""
    far = aligned("c1", [(100, 700), (2000, 2300), (5000, 5090)], "pA", 600)
    b, c = aligned("c1", [(3000, 3300)], "pB", 500), aligned("c1", [(1000, 1300)], "pC", 500)
    origin, order = {}, {"c1": 0}
    models, cut, _ = loci.cut_nested([far[0], b[0]], order, 0, fetcher(far, b), origin)
    assert models[0].exons == ((100, 700), (2000, 2300)) and cut == {lift.alignment_key(far[0])}
    models, cut, _ = loci.cut_nested(models + [c[0]], order, 0, lambda keys: {}, origin)
    assert models[0].exons == ((100, 700),) and cut == {lift.alignment_key(far[0])}


def test_the_wider_search_takes_the_copies_set_aside_and_splits_its_own_alignments():
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), change=0.25)
    pair, split = aligned("c1", list(m.exons), "pA", 1500), (proteins, _reader(seqs), 20000, 0.5, 2)
    models, joined, cut, dropped, aside = _settle([m], [pair], proteins, seqs, margin=0.95)
    g = loci.make_genome("g", [("c1", len(seqs["c1"]))], models, recut=joined, aside=aside)
    assert [(l.start, l.end) for l in g.loci] == [(a[0][0], a[-1][1])]
    wide = paralogs.widen(g, [m], fetcher(pair), split)            # finds the joined one again
    assert [(wide.gene_name(l.idx), l.start) for l in wide.loci] == [
        ("g_g000001", a[0][0]), ("g_d000001", aside[0][0].start)]
    other = aligned("c1", [(1, 100)], "pZ", 100)                   # a main search that missed pA
    g = loci.make_genome("g", [("c1", len(seqs["c1"]))], [other[0]])
    wide = paralogs.widen(g, [m], fetcher(pair), split)
    assert [wide.gene_name(l.idx) for l in wide.loci] == ["g_g000001", "g_d000001", "g_d000002"]


def test_genes_are_split_on_the_genome_file_itself(tmp_path):
    """Through the function of the pipeline: GFF (1-based, closed) and gzipped genome in, tables out."""
    from phyloweave import pipeline
    proteins, seqs, a, b, m = _joined_gene("-", (60, 90, 90, 60))
    atn, ata, aqa = aligned("c1", list(m.exons), "pA", 1500, "-")[1]
    s, e, n = m.start, m.end, len(seqs["c1"])
    tag = "ID=MP1;Rank=1;Identity=1.0000;Positive=1.0000;Target=pA 1 300"
    (tmp_path / "g.gff").write_text("\n".join(
        [f"##PAF\tpA\t300\t0\t300\t-\tc1\t{n}\t{s}\t{e}\t900\t900\t0\tAS:i:1500\tfs:i:0\tst:i:0",
         f"##ATN\t{atn}", f"##ATA\t{ata}", f"##AQA\t{aqa}", f"c1\tminiprot\tmRNA\t{s + 1}\t{e}\t1500\t-\t.\t{tag}"]
        + [f"c1\tminiprot\tCDS\t{x + 1}\t{y}\t.\t-\t0\tParent=MP1" for x, y in reversed(m.exons)]) + "\n")
    with gzip.open(tmp_path / "g.fa.gz", "wt") as fh:
        fh.write(f">c1\n{util.wrap(seqs['c1'])}\n")
    (tmp_path / "p.faa").write_text(f">pA\n{proteins['pA']}\n")
    (tmp_path / "sizes").write_text(f"c1\t{n}\n")
    out = pipeline._build_genome(("g", str(tmp_path / "sizes"), str(tmp_path / "g.gff"), str(tmp_path / "g.pkl"),
                                  str(tmp_path), True, (str(tmp_path / "g.fa.gz"), str(tmp_path / "p.faa"), 2)))
    assert out[3:] == (1, 1, 1, {"alignments_cut": 0, "alignments_dropped": 0, "alignments_split": 1})
    rows = [r.split("\t") for r in (tmp_path / "genes" / "g.genes.tsv").read_text().splitlines()[1:]]
    assert [r[:6] for r in rows] == [["g_g000001", "c1", str(a[0][0]), str(a[-1][1]), "-", "pA"]]
    g = loci.Genome.load(str(tmp_path / "g.pkl"))                  # the weaker copy waits for the wider search
    assert [x.start for x, _ in g.aside] == [b[0][0]] and g.recut == {lift.alignment_key(m)}
    # the same file as the wider search of a genome whose main search missed the gene
    loci.make_genome("g", [("c1", n)], []).save(str(tmp_path / "none.pkl"))
    found = []
    for split in (None, (str(tmp_path / "g.fa.gz"), str(tmp_path / "p.faa"))):
        paralogs.analyze(("g", str(tmp_path / "none.pkl"), str(tmp_path / "g.gff"), str(tmp_path / "dup"),
                          str(tmp_path / "work"), 2, True, split))
        found.append([r.split("\t")[:4] for r in (tmp_path / "dup.genes.tsv").read_text().splitlines()[1:]])
    (s1, e1), (s2, e2) = sorted((x[0][0], x[-1][1]) for x in (a, b))
    assert found[0] == [["g_d000001", "c1", str(m.start), str(m.end)]]
    assert found[1] == [["g_d000001", "c1", str(s1), str(e1)], ["g_d000002", "c1", str(s2), str(e2)]]


def _split(models, proteins, seqs, margin=0.5, known=0, read=None):
    return copies.split_joined(models, {"c1": 0}, known, proteins, read or _reader(seqs), 20000, margin, 2)


@pytest.mark.parametrize("strand", "+-")
def test_the_copy_in_the_intron_must_hold_half_of_one_side_of_the_protein(strand):
    """The intron keeps residues 230-300 only: under half of either side (0-90 and 90-300), though
    the two placements cover half of the protein each, lie apart and score more together."""
    proteins, seqs, a, b, m = _joined_gene(strand, (30, 60, 140, 70), between=(3,))
    assert _split([m], proteins, seqs)[0] == [m]
    proteins, seqs, a, b, m = _joined_gene(strand, (30, 60, 70, 140), between=(3,))    # 160-300: over half
    assert len(_split([m], proteins, seqs)[0]) == 2


def test_both_copies_cover_half_of_the_protein_and_score_more_than_the_joined_alignment():
    proteins, seqs, a, b, m = _joined_gene("+", (90, 90, 60, 60), between=(2, 3))     # the second: 120 of 300
    assert _split([m], proteins, seqs)[0] == [m]
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), score=1_000_000)
    assert _split([m], proteins, seqs)[0] == [m]


def test_a_copy_on_the_other_strand_does_not_count():
    from conftest import revcomp
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), between=())
    whole = _joined_gene("+", (60, 90, 90, 60))
    gene = whole[1]["c1"][whole[2][0][0]:whole[2][-1][1]]
    seq = seqs["c1"]
    at = a[-1][1] + 200
    put = lambda dna: {"c1": seq[:at] + dna + seq[at + len(gene):]}
    assert at + len(gene) < b[0][0]
    assert _split([m], proteins, put(revcomp(gene)))[0] == [m]
    assert len(_split([m], proteins, put(gene))[0]) == 2             # the same copy on the gene's strand


def _array(n, gap=2500):
    """n equal copies of a gene in a row: (proteins, sequence, coding parts of each)."""
    import random
    rng = random.Random(5)
    protein, dna = _random_protein(rng, 300), lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    seq, parts = dna(1000), []
    for k in range(n):
        one, ex = _gene_dna(rng, protein, (60, 60, 60, 60, 60), 0.03 * k)
        ex[-1] = (ex[-1][0], ex[-1][1] + 3)
        parts.append([(s + len(seq), e + len(seq)) for s, e in ex])
        seq += one + dna(gap)
    return {"pA": protein}, {"c1": seq}, parts


def test_a_single_copy_in_the_intron_is_not_made_into_two():
    """The joined alignment has 120 residues on each side of one whole copy. Both placements take
    that copy: there is one gene here, not two."""
    proteins, seqs, p = _array(3)
    seq = seqs["c1"]
    for s, e in p[0][2:] + p[2][:3]:
        seq = seq[:s] + "A" * (e - s) + seq[e:]
    m = aligned("c1", p[0][:2] + p[2][3:], "pA", 1000)[0]
    m = dataclasses.replace(m, plen=300, pend=300)
    assert _split([m], proteins, {"c1": seq})[0] == [m]


def test_a_third_copy_between_the_two_does_not_hide_them():
    proteins, seqs, p = _array(3)
    m = aligned("c1", p[0][:2] + p[2][2:], "pA", 1400)[0]
    out = _split([m], proteins, seqs)[0]
    assert len(out) == 2 and {x.exons for x in out} < {tuple(x) for x in p}


def test_the_best_copy_is_kept_whatever_it_is_paired_with():
    """Copy 2 is the perfect one; copies 1 and 3 have lost a part each. The pair of the two best
    scores that leaves copy 2 out, or one that gives it a partner it overlaps, is not taken."""
    proteins, seqs, p = _array(3)
    good = seqs["c1"][p[0][0][0]:p[0][-1][1]]                       # _array makes copy 1 the perfect one
    seq = seqs["c1"][:p[1][0][0]] + good + seqs["c1"][p[1][-1][1]:]
    s, e = p[0][4]
    seq = seq[:s] + "A" * (e - s) + seq[e:]
    m = aligned("c1", p[0][:2] + p[2][2:], "pA", 1400)[0]
    out = _split([m], proteins, {"c1": seq})[0]
    assert max(out, key=lambda x: x.score).exons == tuple(p[1])


def test_short_first_and_last_parts_of_the_copies_are_kept():
    """13 residues at either end; a search that lists weak matches as well can leave them out."""
    for strand in "+-":
        for seed in (1, 5):
            proteins, seqs, a, b, m = _joined_gene(strand, (13, 137, 137, 13), seed=seed)
            assert {x.exons for x in _split([m], proteins, seqs)[0]} == {tuple(a), tuple(b)}


def test_every_joined_alignment_of_a_gene_is_split_and_the_genome_is_read_once():
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60))
    proteins["pB"] = proteins["pA"]
    second, reads = dataclasses.replace(m, protein="pB", score=1490), []

    def read(spans):
        reads.append(spans)
        return _reader(seqs)(spans)
    out, joined, _, _ = _split([m, second], proteins, seqs, read=read)
    assert len(joined) == 2 and len(reads) == 1
    assert sorted((x.protein, x.exons) for x in out) == sorted(
        (p, tuple(x)) for p in ("pA", "pB") for x in (a, b))


def test_the_margin_is_taken_against_alignments_that_are_not_joined_themselves():
    """The second pA alignment owes its score to joining two copies; it is hidden behind pB."""
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60), change=0.03)
    hidden = dataclasses.replace(m, seq="c2", score=3000)
    front = dataclasses.replace(m, seq="c2", score=4000, protein="pB")
    out, joined, aside, _ = _split([m, hidden, front], proteins, seqs, margin=0.9)     # pB has no sequence
    assert not aside and {x.exons for x in out if x.seq == "c1"} == {tuple(a), tuple(b)}


def test_introns_too_short_for_a_second_copy_are_not_tested():
    m = aligned("c1", [(0, 90), (1000, 1810)], "pA", 900)[0]          # 30 and 270 residues of 300
    assert copies._long_introns(m) == [(90, 1000, 90, 810)]           # 360 bases needed (half less 30), 910 there
    m = aligned("c1", [(0, 90), (440, 1250)], "pA", 900)[0]
    assert copies._long_introns(m) == []                              # 350 there
    assert [copies.max_intron(n) for n in (10**6, 10**8, 10**10)] == [10000, 36001, 300000]


def test_a_copy_split_off_is_cut_at_a_gene_in_its_own_intron():
    """Its --aln lines come from the splitting, not from the miniprot file."""
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60))
    far, tiny = aligned("c1", list(m.exons), "pA", 1500), aligned("c1", [(a[0][1] + 5, a[0][1] + 95)], "pT", 90)
    models, joined, cut, _, _ = _settle([far[0], tiny[0]], [far, tiny], proteins, seqs)
    assert len(joined) == len(cut) == 1
    assert sorted(x.exons for x in models if x.protein == "pA") == [tuple(a[1:]), tuple(b)]


def test_an_alignment_that_comes_to_the_front_after_a_cut_is_split_too():
    """pX lies over the first copy and reaches on across pD. Cut there, it scores less than the
    joined alignment of pA, which then represents the gene."""
    proteins, seqs, a, b, m = _joined_gene("+", (60, 90, 90, 60))
    far = aligned("c1", list(m.exons), "pA", 1500)
    x = aligned("c1", [a[0], a[1], (9000, 9330)], "pX", 1800)
    d = aligned("c1", [(7600, 7900)], "pD", 400)
    models, joined, cut, _, _ = _settle([far[0], x[0], d[0]], [far, x, d], proteins, seqs)
    assert joined == {lift.alignment_key(far[0])} and cut == {lift.alignment_key(x[0])}
    assert {tuple(a), tuple(b)} <= {y.exons for y in models}


def test_copies_set_aside_pass_the_margin_of_the_wider_search_and_its_cut():
    whole = aligned("c1", [(100, 1000)], "pA", 1000)
    weak = aligned("c1", [(3000, 3900)], "pA", 490)
    good = aligned("c1", [(5000, 5600), (8000, 8300)], "pA", 510)
    inside = aligned("c1", [(6500, 6800)], "pB", 300)
    g = loci.make_genome("g", [("c1", 20000)], [whole[0]], aside=[weak, good])
    wide = paralogs.widen(g, [inside[0]], fetcher(inside))
    assert [(wide.gene_name(l.idx), l.start, l.end) for l in wide.loci] == [
        ("g_g000001", 100, 1000), ("g_d000001", 5000, 5600), ("g_d000002", 6500, 6800)]


def test_genome_spans_are_read_zero_based_half_open(tmp_path):
    with gzip.open(tmp_path / "g.fa.gz", "wt") as fh:
        fh.write(">c1 x\nACGTAC\nGTTT\n>c2\nGGGCCC\n")
    got = copies.read_spans(str(tmp_path / "g.fa.gz"), {("c1", 4, 8), ("c1", 5, 10), ("c2", 0, 3)})
    assert got == {("c1", 4, 8): "ACGT", ("c1", 5, 10): "CGTTT", ("c2", 0, 3): "GGG"}


MINIPROT_GFF = """##gff-version 3
##PAF\tpA\t130\t0\t130\t+\tc1\t20000\t100\t5090\t390\t390\t0\tAS:i:600\tms:i:600\tnp:i:130\tfs:i:0\tst:i:0\tda:i:0\tdo:i:0\tcg:Z:130M\tcs:Z::130
##ATN\t{atn_a}
##ATA\t{ata_a}
##AAS\t
##AQA\t{aqa_a}
c1\tminiprot\tmRNA\t101\t5090\t600\t+\t.\tID=MP000001;Rank=1;Identity=1.0000;Positive=1.0000;Target=pA 1 130
c1\tminiprot\tCDS\t101\t400\t500\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=pA 1 100
c1\tminiprot\tCDS\t5001\t5090\t100\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=pA 101 130
##PAF\tpB\t100\t0\t100\t+\tc1\t20000\t2000\t2300\t300\t300\t0\tAS:i:500\tms:i:500\tnp:i:100\tfs:i:0\tst:i:0\tda:i:0\tdo:i:0\tcg:Z:100M\tcs:Z::100
##ATN\t{atn_b}
##ATA\t{ata_b}
##AAS\t
##AQA\t{aqa_b}
c1\tminiprot\tmRNA\t2001\t2300\t500\t+\t.\tID=MP000002;Rank=1;Identity=1.0000;Positive=1.0000;Target=pB 1 100
c1\tminiprot\tCDS\t2001\t2300\t500\t+\t0\tParent=MP000002;Rank=1;Identity=1.0000;Target=pB 1 100
"""


def test_genes_built_from_a_miniprot_file_have_no_intron_that_holds_a_gene(tmp_path):
    """From the file to the gene tables. The GFF is 1-based and closed, the tables 0-based, half-open."""
    from phyloweave import pipeline
    (_, a), (_, b) = (aligned("c1", [(100, 400), (5000, 5090)], "pA", 600),
                      aligned("c1", [(2000, 2300)], "pB", 500))
    gff = tmp_path / "g.gff"
    gff.write_text(MINIPROT_GFF.format(atn_a=a[0], ata_a=a[1], aqa_a=a[2],
                                       atn_b=b[0], ata_b=b[1], aqa_b=b[2]))
    (tmp_path / "sizes").write_text("c1\t20000\n")
    key = ("pA", "c1", 100, 5090, "+")
    assert lift.alignments(str(gff), {key}) == {key: a}
    out = pipeline._build_genome(("g", str(tmp_path / "sizes"), str(gff), str(tmp_path / "g.pkl"),
                                  str(tmp_path), True, None))
    assert out == ("g", 20000, 1, 2, 2, 2, {"alignments_cut": 1, "alignments_dropped": 0})
    assert loci.Genome.load(str(tmp_path / "g.pkl")).recut == {key}
    rows = [r.split("\t") for r in (tmp_path / "genes" / "g.genes.tsv").read_text().splitlines()[1:]]
    assert [r[:8] for r in rows] == [
        ["g_g000001", "c1", "100", "400", "+", "pA", "1.0000", "0.769"],
        ["g_g000002", "c1", "2000", "2300", "+", "pB", "1.0000", "1.000"]]
    cds = [ln.split("\t")[3:5] for ln in (tmp_path / "genes" / "g.gff3").read_text().splitlines()
           if "\tCDS\t" in ln]
    assert cds == [["101", "400"], ["2001", "2300"]]
    # in an output directory begun before the rule, genes are built as they were then
    out = pipeline._build_genome(("g", str(tmp_path / "sizes"), str(gff), str(tmp_path / "g.pkl"),
                                  str(tmp_path), False, None))
    assert out == ("g", 20000, 1, 2, 2, 2, {})
    rows = [r.split("\t") for r in (tmp_path / "genes" / "g.genes.tsv").read_text().splitlines()[1:]]
    assert [r[:4] for r in rows] == [["g_g000001", "c1", "100", "5090"], ["g_g000002", "c1", "2000", "2300"]]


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


# ---------------------------------------------------------------- duplicated genes

def test_two_tandem_arrays_are_not_a_block():
    """4 x 4 copies of one family in two places: one duplicated gene, not four."""
    layout = [("c1", "fam")] * 4 + [("c1", f"x{i}") for i in range(5)] + [("c2", "fam")] * 4
    g = toy_genome("g", layout)
    kind, group = paralogs.classify(g)
    assert kind == ["tandem"] * 4 + ["single"] * 5 + ["tandem"] * 4
    assert paralogs.self_synteny(g, group) == ([], [])


def test_triplicated_region_gives_all_three_pairs():
    g = toy_genome("g", [(c, f"p{i}") for c in ("c1", "c2", "c3") for i in range(10)])
    _, group = paralogs.classify(g)
    anchors, blocks = paralogs.self_synteny(g, group)
    assert sorted((b.seq_a, b.seq_b, b.n) for b in blocks) == [
        ("c1", "c2", 10), ("c1", "c3", 10), ("c2", "c3", 10)]
    assert all(a.a < a.b for a in anchors)
    assert paralogs.covered(blocks) == 3 * (9 * 1000 + 300)      # overlapping blocks count once


def test_wider_search_keeps_gene_names_and_names_new_copies():
    g = toy_genome("g", [("c1", "p1"), ("c1", "p2")])
    new = model("c1", 1000, 1300, "p1", 300)            # p1's weaker match on p2's gene
    copy = model("c1", 5000, 5300, "p2", 300)           # a copy seen only now
    wide = paralogs.widen(g, [new, copy])
    assert [wide.gene_name(i) for i in range(3)] == ["g_g000001", "g_g000002", "g_d000001"]
    assert set(wide.loci[1].models) == {"p1", "p2"}


def test_a_longer_weak_match_does_not_swallow_known_genes():
    """A high-scoring match across two known genes joins one of them and moves neither."""
    g = toy_genome("g", [("c1", "p1"), ("c1", "p2")])
    wide = paralogs.widen(g, [model("c1", 0, 1300, "long", 5000)])
    assert [(wide.gene_name(l.idx), l.start, l.end) for l in wide.loci] == [
        ("g_g000001", 0, 300), ("g_g000002", 1000, 1300)]


def test_ks_peak_ignores_the_tail_and_small_samples():
    import numpy as np
    rng = np.random.default_rng(1)
    v = np.r_[rng.normal(0.4, 0.06, 2000), rng.uniform(0.4, 4, 1500)]
    assert abs(ks.peak(v) - 0.4) < 0.04 and np.median(v) > 0.45
    assert ks.peak(v[:10]) is None
    assert ks.peak(np.zeros(100)) == 0.0
    assert ks.peak(np.abs(rng.normal(0, 0.01, 3000))) < 0.005      # a peak at zero stays there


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


def test_revcomp_keeps_case_and_ambiguity_codes():
    from phyloweave.standardize import revcomp
    assert revcomp("ACGTacgtNnRY") == "RYnNacgtACGT"
    assert revcomp(revcomp("GATTACAnnnKMSWBDHV")) == "GATTACAnnnKMSWBDHV"


def test_suffixes_run_past_z():
    from phyloweave.standardize import _suffix
    assert [_suffix(k) for k in (0, 1, 25, 26, 27)] == ["a", "b", "z", "aa", "ab"]


def test_match_genome_names_orients_and_leaves_strays_alone():
    """Reference chrA, chrB. Target: x = chrB reversed; y1, y2 = two pieces of chrA (a fission);
    'chrA' = a stray scaffold that happens to carry a reference name; z = no genes."""
    from phyloweave.standardize import match_genome
    ref_seqs = [("chrA", 10_000), ("chrB", 10_000)]
    ref_genes = {f"a{i}": ("chrA", 100 * i) for i in range(100)}
    ref_genes.update({f"b{i}": ("chrB", 100 * i) for i in range(100)})
    seqs = [("x", 10_000), ("chrA", 500), ("y2", 5_000), ("y1", 5_000), ("z", 900)]
    genes, anchors = {}, []
    for i in range(100):
        genes[f"x{i}"] = ("x", 9_900 - 100 * i)
        anchors.append((f"b{i}", f"x{i}"))
        piece = "y1" if i < 50 else "y2"
        genes[f"y{i}"] = (piece, 100 * (i % 50))
        anchors.append((f"a{i}", f"y{i}"))
    genes["s0"] = ("chrA", 10)                      # one gene: under 1% of 201 syntenic genes
    anchors.append(("b3", "s0"))
    blocks = [("chrB", "x", 0, 10_000, "-"), ("chrA", "y1", 0, 5_000, "+"),
              ("chrA", "y2", 0, 3_000, "+"), ("chrA", "y2", 3_000, 5_000, "-"),
              ("chrB", "chrA", 0, 100, "+")]
    rows = match_genome(ref_seqs, ref_genes, seqs, genes, anchors, blocks)
    by = {r["sequence"]: r for r in rows}
    assert [r["sequence"] for r in rows] == ["y1", "y2", "x", "chrA", "z"]     # reference order
    assert (by["x"]["standard_name"], by["x"]["reversed"], by["x"]["opposite_share"]) == ("chrB", "yes", 1.0)
    assert (by["y1"]["standard_name"], by["y2"]["standard_name"]) == ("chrA_a", "chrA_b")
    assert (by["y2"]["reversed"], by["y2"]["opposite_share"]) == ("no", 0.4)   # an inversion inside
    assert by["chrA"]["placed"] is False and by["chrA"]["reference_sequence"] == "chrB"
    assert by["chrA"]["standard_name"] == "chrA"    # no new name is 'chrA' here, so it keeps its own
    assert by["z"]["syntenic_genes"] == 0 and by["z"]["reference_sequence"] == "NA"
    # the same stray scaffold must give way when a chromosome takes the name 'chrB'
    seqs2 = [(("chrB" if s == "chrA" else s), n) for s, n in seqs]
    genes2 = {g: (("chrB" if s == "chrA" else s), m) for g, (s, m) in genes.items()}
    blocks2 = [(r, ("chrB" if s == "chrA" else s), a, b, o) for r, s, a, b, o in blocks]
    by2 = {r["sequence"]: r for r in match_genome(ref_seqs, ref_genes, seqs2, genes2, anchors, blocks2)}
    assert by2["x"]["standard_name"] == "chrB" and by2["chrB"]["standard_name"] == "chrB_unmatched"


def _pattern(text, min_support=0.0):
    from phyloweave.tree import GeneTree
    names = [x for x in text.replace("(", " ").replace(")", " ").replace(",", " ").replace(";", " ").split()]
    genome_of = {n.split(":")[0]: n[0] for n in names if n[0].isalpha()}
    return GeneTree(text, genome_of, min_support).copy_pattern()


def test_copy_pattern_tells_the_kinds_of_duplicate_apart():
    """Genes are named genome letter + copy number; O and X are single-copy relatives."""
    # copies of H are each other's closest relatives
    assert _pattern("((H1:1,H2:1):1,A1:1,(C1:1,O1:1):1);") == {"H": ("together", None)}
    # an allopolyploid: one copy with A, one with C
    assert _pattern("((H1:1,A1:1):1,(H2:1,C1:2):1,O1:1);") == {"H": ("two", (("A",), ("C",)))}
    # the same, read from a tree written with another root
    assert _pattern("(A1:1,H1:1,((H2:1,C1:2):1,O1:1):1);") == {"H": ("two", (("A",), ("C",)))}
    # a duplication shared by P and Q: each copy of one next to a copy of the other
    shared = _pattern("((P1:1,Q1:1):1,(P2:1,Q2:1):1,O1:1);")
    assert shared == {"P": ("shared", None), "Q": ("shared", None)}
    # three allopolyploids that share subgenomes two by two: every one has two ancestries
    tri = _pattern("((N1:1,J1:1):1,(N2:1,K1:1):1,((J2:1,K2:1):1,O1:1):1);")
    assert tri == {"N": ("two", (("J",), ("K",))), "J": ("two", (("N",), ("K",))),
                   "K": ("two", (("N",), ("J",)))}
    # a hexaploid with three ancestries, and a tandem pair that counts as one copy
    hexa = _pattern("(((W1:1,W4:1):1,A1:1):1,(W2:1,B1:1):1,((W3:1,D1:1):1,O1:1):1);")
    assert hexa == {"W": ("two", (("A",), ("B",), ("D",)))}
    # the genomes next to a copy are listed closest first, by branch length
    assert _pattern("((H1:1,(X1:9,A1:1):1):1,(H2:1,C1:1):1,O1:1);") == {"H": ("two", (("A", "X"), ("C",)))}


def test_copy_pattern_reads_only_supported_branches():
    """P, Q and R share a duplication and are too close to resolve: the two unsupported
    pairings (P1 with Q1, P2 with R2) must not be read as two ancestries."""
    text = "(((P1:1,Q1:1)0.4:0.01,R1:1)1:5,((P2:1,R2:1)0.5:0.01,Q2:1)1:5,O1:1);"
    assert _pattern(text)["P"] == ("two", (("Q",), ("R",)))
    assert _pattern(text, 0.95) == {g: ("shared", None) for g in "PQR"}
    # supported branches still count, and distances are kept when a branch is removed
    allo = "(((H1:1,A1:1)1:1,B1:1)0.3:1,(H2:1,C1:2)0.99:1,O1:1);"
    assert _pattern(allo, 0.95) == {"H": ("two", (("A",), ("C",)))}
    # removing a branch must not change distances, however the tree happens to be written:
    # A is closer to H1 (0.020) than B is (0.023), on both sides of the unsupported branch
    for text in ("(((H1:0.01,A1:0.01)0.6:0.002,B1:0.011)1:0.05,(H2:0.01,C1:0.01)1:0.05,O1:0.1);",
                 "(H1:0.01,A1:0.01,(B1:0.011,((H2:0.01,C1:0.01)1:0.05,O1:0.1)1:0.05)0.6:0.002);"):
        assert _pattern(text, 0.95) == {"H": ("two", (("A", "B"), ("C",)))}
    # copies joined only by an unsupported branch are not called together
    assert _pattern("((H1:1,H2:1)0.5:1,A1:1,(C1:1,O1:1)1:1);", 0.95) == {"H": ("shared", None)}


def test_closest_copy_follows_branch_lengths():
    from phyloweave.tree import GeneTree
    t = GeneTree("((H1:1,A1:1):1,(H2:1,C1:2):1,O1:1);", {})
    assert t.closest(["H1", "H2"], ["A1"]) == ("H1", "A1")
    assert t.closest(["H1", "H2"], ["C1"]) == ("H2", "C1")
    assert t.closest(["H1", "H2"], ["A1", "C1"]) == ("H1", "A1")
    assert t.closest(["H1", "H2"], ["missing"]) is None


def test_subgenome_table_is_read_and_checked(tmp_path):
    import pytest
    from phyloweave.pipeline import read_subgenomes
    good = tmp_path / "s.tsv"
    good.write_text("\ufeffgenome\tsequence\tsubgenome\r\n# note\n\nH\tchr1\tA\nH chr2 C\nK\tc1\tx\n",
                    encoding="utf-8")
    assert read_subgenomes(str(good)) == {"H": {"chr1": "A", "chr2": "C"}, "K": {"c1": "x"}}
    for text, word in (("H\tchr1\n", "three columns"), ("H\tchr1\tA\nH\tchr1\tC\n", "two subgenomes"),
                       ("# nothing\n", "empty")):
        bad = tmp_path / "bad.tsv"
        bad.write_text(text)
        with pytest.raises(SystemExit) as err:
            read_subgenomes(str(bad))
        assert word in str(err.value.code)


def test_local_pp_reproduces_astral_and_survives_large_counts():
    """Reference values are ASTRAL-Pro's own (pp1, pp2, pp3 for the quartet counts f1, f2, f3)."""
    from phyloweave.tree import _astral_supports, local_pp
    for f, pp in (((10, 5.875, 8.875), (0.531278, 0.137708, 0.331014)),
                  ((3, 1, 2), (0.579487, 0.153846, 0.266667))):
        for k in range(3):
            rest = [f[j] for j in range(3) if j != k]
            assert abs(local_pp(f[k], *rest) - pp[k]) < 2e-5
    assert abs(local_pp(0, 0, 0) - 1 / 3) < 1e-12 and abs(local_pp(5000, 5000, 0) - 0.5) < 1e-9
    # two frequent alternatives among thousands of gene trees: ASTRAL-Pro writes nan here
    assert local_pp(4856.17, 4642.33, 96.6667) > 0.999999
    assert local_pp(4642.33, 4856.17, 96.6667) < 1e-50
    text = ("((A,B)'[f1=4856.17;f2=4642.33;f3=96.6667;localPP=-nan;pp1=-nan;pp2=-nan;pp3=-nan;"
            "q1=0.506106;q2=0.48382;q3=0.0100745]':1,(C,D)'[f1=3;f2=1;f3=2;localPP=0.579487;"
            "pp1=0.579487;pp2=0.153846;pp3=0.266667;q1=0.5;q2=0.17;q3=0.33]':1,E);")
    _, info = _astral_supports(text)
    by_size = {tuple(sorted(side)): v for side, v in info.items()}
    assert by_size[("C", "D")] == (0.579487, 0.5)
    other = next(v for side, v in by_size.items() if side != ("C", "D"))
    assert other[0] > 0.999999 and other[1] == 0.506106


def test_the_two_other_groupings_of_a_branch_come_with_their_shares():
    """ASTRAL-Pro's q2 joins the first child of its node with the node's sister, q3 the second
    child (checked by counting the three groupings in the gene trees of real runs)."""
    from phyloweave import newick
    from phyloweave.tree import _alternative_clades, _astral_alternatives
    text = ("((((A,B)'[q1=0.5;q2=0.4;q3=0.1]':1,C)'[q1=0.9;q2=0.02;q3=0.08]':1,D)'[q1=0.7]':1,E);")
    alt = _astral_alternatives(text)
    # branches are named as newick.splits names them: the side without the first genome
    assert alt == {frozenset("CDE"): ((0.4, frozenset("BDE")), (0.1, frozenset("BC"))),
                   frozenset("DE"): ((0.02, frozenset("CE")), (0.08, frozenset("CD")))}
    # written as the clade that would stand in the tree instead, the more frequent one first
    for text in ("((((A,B),C),D),E);", "(E,(D,(C,(B,A))));"):
        tree = newick.parse(text)
        assert _alternative_clades(newick.mrca(tree, ["A", "B"]), alt[frozenset("CDE")]) == [
            (0.4, ["A", "C"]), (0.1, ["B", "C"])]
        assert _alternative_clades(newick.mrca(tree, ["A", "B", "C"]), alt[frozenset("DE")]) == [
            (0.08, ["C", "D"]), (0.02, ["A", "B", "D"])]
    # the same branch seen from the other side, in a tree rooted on A
    tree = newick.parse("(A,(B,(C,(D,E))));")
    assert _alternative_clades(newick.mrca(tree, ["C", "D", "E"]), alt[frozenset("CDE")]) == [
        (0.4, ["B", "D", "E"]), (0.1, ["B", "C"])]


def test_a_tree_made_before_the_other_groupings_gets_them_from_its_own_files(tmp_path):
    """A run made with 1.6 has the support table without the four columns, and ASTRAL-Pro's tree
    with the shares in its work folder: the columns are added without building the tree again."""
    from phyloweave.tree import add_alternatives
    out, work = tmp_path / "tree", tmp_path / "work"
    out.mkdir(), work.mkdir()
    (out / "species_tree.nwk").write_text("((((A:1,B:1)1:1,C:1)1:1,D:1)1:1,E:1);\n")
    old = ("clade\tsupport\tquartet_support\tbranch_length\n"
           "A,B\t1.000\t0.500\t1.000000\nA,B,C\t1.000\t0.900\t1.000000\n")
    table = out / "branch_support.tsv"
    table.write_text(old)
    add_alternatives(str(out), str(work))                      # no tree of ASTRAL-Pro: nothing to add
    assert table.read_text() == old
    (work / "astral.nwk").write_text(
        "((((A,B)'[q1=0.5;q2=0.4;q3=0.1]':1,C)'[q1=0.9;q2=0.02;q3=0.08]':1,D)'[q1=0.7]':1,E);\n")
    add_alternatives(str(out), str(work))
    assert table.read_text() == (
        "clade\tsupport\tquartet_support\tbranch_length\talt1_clade\talt1_quartet_support"
        "\talt2_clade\talt2_quartet_support\n"
        "A,B\t1.000\t0.500\t1.000000\tA,C\t0.400\tB,C\t0.100\n"
        "A,B,C\t1.000\t0.900\t1.000000\tC,D\t0.080\tA,B,D\t0.020\n")
    stamp = os.stat(table).st_mtime_ns
    add_alternatives(str(out), str(work))                      # already there: left alone
    assert os.stat(table).st_mtime_ns == stamp


def test_a_branch_whose_sister_is_not_known_gets_no_other_groupings():
    from phyloweave.tree import _astral_alternatives
    # children of the root: which of the other two groups is the sister cannot be told
    assert _astral_alternatives("((A,B)'[q1=0.5;q2=0.4;q3=0.1]':1,(C,D)'[q1=0.5;q2=0.4;q3=0.1]':1,E);") == {}
    # three children, or no shares written
    assert _astral_alternatives("(((A,B,C)'[q1=0.5;q2=0.4;q3=0.1]':1,D):1,E,F);") == {}
    assert _astral_alternatives("(((A,B)'[pp1=1;q1=0.9]':1,C):1,D,E);") == {}


def test_species_tree_steps_ignore_where_the_tree_is_rooted():
    """ASTRAL writes its tree rooted on one genome; the nearest relative must not depend on it."""
    from phyloweave import newick
    from phyloweave.tree import _leaf_distances, _links
    want = {"A": 2, "C": 3, "X": 4, "Y": 4}
    for text in ("((H,(C,(X,Y))),A);", "((H,A),C,(X,Y));", "(A,(H,(C,(X,Y))));"):
        topo = newick.parse(text)
        leaf = next(x for x in topo.leaves() if x.name == "H")
        assert _leaf_distances(leaf, _links(topo), by_length=False) == want


def test_split_job_reports_a_sequence_without_name(tmp_path):
    from phyloweave.pipeline import _split_job
    fa = tmp_path / "H.fa"
    fa.write_text(">a1\nACGT\n>\nACGT\n")
    parts = {"x": ("H_x", str(tmp_path / "H_x.fa"))}
    out = _split_job(("H", str(fa), {"a1": "x"}, parts, str(tmp_path / "H.key"), ["k"]))
    assert "no name" in out[3] and not (tmp_path / "H_x.fa").exists()


def test_tree_of_an_older_version_is_built_again(tmp_path, monkeypatch):
    """A finished output directory of version 1.0 must not keep its tree on a rerun."""
    import json
    import pytest
    from phyloweave import pipeline, tree
    cfg = pipeline.Config(genomes=[("A", "a.fa"), ("B", "b.fa"), ("C", "c.fa")], proteins="p.faa",
                          outdir=str(tmp_path))
    (tmp_path / "work").mkdir()
    stats = tmp_path / "work" / "tree_stats.json"
    stats.write_text(json.dumps({"key": {"ids": ["A", "B", "C"], "outgroup": []},
                                 "stats": {"status": "ok"}}))

    def called(*args, **kwargs):
        raise RuntimeError("tree built")
    monkeypatch.setattr(tree, "build", called)
    with pytest.raises(RuntimeError, match="tree built"):
        pipeline.stage_tree(cfg)
    stats.write_text(json.dumps({"key": {"ids": ["A", "B", "C"], "outgroup": [],
                                         "method": tree.CACHE_VERSION}, "stats": {"status": "ok"}}))
    assert pipeline.stage_tree(cfg) == {"status": "ok"}


# ---------------------------------------------------------------- chronogram

DATED_NEXUS = """#NEXUS
Begin trees;
tree 1 = (((A[&date=0]:10,B[&date=0]:10)1[&date="-10",CI_height={8,12},CI_date="{-12,-8}"]:20,C[&date=0]:30)1[&date="-30",CI_height={30,30},CI_date="{-30,-30}"]:20,D[&date=0]:50)[&date="-50"];
End;
"""


def test_chronogram_reads_ages_and_intervals_and_draws(tmp_path):
    from phyloweave import chronogram
    nex = tmp_path / "dated.timetree.nex"
    nex.write_text(DATED_NEXUS)
    dates = tmp_path / "dates.tsv"
    dates.write_text("A,C\t-30\n")
    tree, age = chronogram.read(str(nex))
    assert age[id(newick.mrca(tree, ["A", "B"]))] == (10.0, 8.0, 12.0)
    assert age[id(tree)] == (50.0, None, None)
    # a split whose age was given has an interval of no width: found without the date file
    from phyloweave.plot import given_ages
    assert given_ages(tree, age) == {id(newick.mrca(tree, ["A", "C"]))}
    assert chronogram.draw(str(nex), str(tmp_path / "plain"))["fixed"] == 1
    info = chronogram.draw(str(nex), str(tmp_path / "chrono"), chronogram.read_dates(str(dates)))
    assert (info["tips"], info["root_age"], info["fixed"]) == (4, 50.0, 1)
    assert (tmp_path / "chrono.pdf").stat().st_size > 0
    assert (tmp_path / "chrono.png").stat().st_size > 0


def test_tree_file_reads_newick_and_iqtree_nexus(tmp_path):
    nex = tmp_path / "dated.timetree.nex"
    nex.write_text(DATED_NEXUS)
    t = newick.read_file(str(nex))
    assert sorted(t.leaf_names()) == ["A", "B", "C", "D"]
    assert newick.tip_depths(t) == {"A": 50.0, "B": 50.0, "C": 50.0, "D": 50.0}
    nwk = tmp_path / "t.nwk"
    nwk.write_text("((A:1,B:2):1,C:3);\n")
    assert newick.tip_depths(newick.read_file(str(nwk))) == {"A": 2.0, "B": 3.0, "C": 3.0}
    with pytest.raises(ValueError, match="not all at the same age"):
        newick.ages(newick.read_file(str(nwk)))
    nwk.write_text("((A:1,B:1):2,C:3);\n")           # a dated tree without intervals
    t = newick.read_file(str(nwk))
    assert sorted(newick.ages(t).values(), key=lambda v: v[0]) == [(0.0, None, None)] * 3 + [
        (1.0, None, None), (3.0, None, None)]


# ---------------------------------------------------------------- gene models as GFF3

def _model(seq, exons, strand, protein, score):
    return lift.Model(seq=seq, start=exons[0][0], end=exons[-1][1], strand=strand,
                      protein=protein, plen=10, pstart=0, pend=10, score=score, identity=1.0,
                      frameshifts=0, stops=0, rank=1, exons=exons, cds="ATG", ref=b"M")


def test_gene_gff3_is_one_based_closed_and_round_trips(tmp_path):
    # BED-style (0-based, half-open) exons 10-20 and 30-45 are bases 11-20 and 31-45 in GFF3
    exons = ((10, 20), (30, 45))
    g = loci.make_genome("G", [("chr1", 5000), ("chr2", 300)],
                         [_model("chr1", exons, "-", "P1", 90), _model("chr1", exons, "-", "P2", 80)])
    path = str(tmp_path / "G.gff3")
    loci.write_gff3(g, path)
    text = open(path).read()
    assert text.startswith("##gff-version 3\n")
    assert "##sequence-region chr1 1 5000\n" in text and "##sequence-region chr2 1 300\n" in text
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
    assert [(r[2], r[3], r[4], r[6]) for r in rows] == [
        ("gene", "11", "45", "-"), ("mRNA", "11", "45", "-"),
        ("CDS", "31", "45", "-"), ("CDS", "11", "20", "-")]       # a '-' gene is read from its right end
    assert rows[0][8] == "ID=G_g000001;proteins=P1,P2"
    assert rows[1][8] == "ID=G_g000001.1;Parent=G_g000001"
    assert [r[7] for r in rows[2:]] == ["0", "0"]                 # 15 bases, then phase 0 again
    assert all(r[8].endswith("Parent=G_g000001.1") for r in rows[2:])
    seqs, genes = loci.read_gff3(path)
    assert seqs == {"chr1": 5000, "chr2": 300}
    assert genes == {"G_g000001": (exons, ["P1", "P2"])}


def test_gene_gff3_escapes_protein_names_and_gives_the_reading_phase(tmp_path):
    # GFF3 reserves ; = & , and % in its last column: such characters are written as %XX
    exons = ((10, 20), (30, 46))
    names = ["sp|P1;x=1", "a,b", "50%&more"]
    g = loci.make_genome("G", [("chr1", 5000)],
                         [_model("chr1", exons, "+", p, 90 - k) for k, p in enumerate(names)])
    path = str(tmp_path / "G.gff3")
    loci.write_gff3(g, path)
    rows = [line.split("\t") for line in open(path).read().splitlines() if not line.startswith("#")]
    assert rows[0][8] == "ID=G_g000001;proteins=sp|P1%3Bx%3D1,a%2Cb,50%25%26more"
    # 10 coding bases come first, so the next part starts 2 bases before a codon begins
    assert [(r[3], r[4], r[7]) for r in rows[2:]] == [("11", "20", "0"), ("31", "46", "2")]
    assert loci.read_gff3(path)[1] == {"G_g000001": (exons, names)}


# ---------------------------------------------------------------- subgenomes of an unsplit polyploid

def _unsplit_run(root, next_to="P + Q", two=60):
    """A finished run in which genome H was given as one file. The genes of s1 are close to P
    and far from Q, those of s2 the other way round. s3 has three gene pairs with each. s4 has
    its pairs with P and too few with Q for a median. s5 has most pairs with P but is closer
    to Q: the number of pairs and Ks disagree."""
    for sub in ("tree", "genes", "ks"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    (root / "tree" / "duplicated_genes.tsv").write_text(
        "genome\tgene_trees\twith_copies\ttogether\tapart_shared\tapart_two_ancestries\tapart_other"
        "\tnext_to\tnext_to_trees\n"
        f"H\t100\t80\t5\t5\t{two}\t0\t{next_to}\t50\n"
        "P\t100\t3\t3\t0\t0\t0\tNA\t0\nQ\t100\t2\t2\t0\t0\t0\tNA\t0\n")
    where = [("s1", 80), ("s2", 80), ("s3", 5), ("s4", 50), ("s5", 80)]
    # (sequence, relative): (every gene or every second one has a pair, Ks of the pairs)
    spec = {("s1", "P"): (1, 0.01), ("s1", "Q"): (2, 0.10), ("s2", "P"): (2, 0.10), ("s2", "Q"): (1, 0.01),
            ("s3", "P"): (2, 0.10), ("s3", "Q"): (2, 0.10), ("s4", "P"): (1, 0.01), ("s4", "Q"): (4, 0.10),
            ("s5", "P"): (1, 0.10), ("s5", "Q"): (2, 0.01)}
    bed, k = [], 0
    for seq, n in where:
        for i in range(n):
            k += 1
            bed.append(f"{seq}\t{1000 * i}\t{1000 * i + 600}\tH_g{k:06d}\t900\t+")
    (root / "genes" / "H.bed").write_text("\n".join(bed) + "\n")
    for rel in "PQ":
        rows, k = ["gene_a\tgene_b\tblock\tKa\tKs\tKa_Ks\taligned_bp"], 0
        for seq, n in where:
            step, base = spec[seq, rel]
            for i in range(n):
                k += 1
                if i % step == 0:
                    rows.append(f"H_g{k:06d}\t{rel}_g{k:06d}\t1\t0.001\t{base + 0.001 * (i % 5):.5f}\t0.1\t600")
        (root / "ks" / f"H.vs.{rel}.ks.tsv").write_text("\n".join(rows) + "\n")
    return str(root)


def test_sequences_of_an_unsplit_allopolyploid_go_with_the_closer_relative(tmp_path):
    from phyloweave import subgenomes
    from phyloweave.pipeline import read_subgenomes
    run = _unsplit_run(tmp_path)
    assert subgenomes.suggest(run, ["H", "P", "Q"]) == {"H": (3, 2)}       # placed, not placed
    # the table is one that --subgenomes reads as it is. A sequence goes with the relative that
    # has most of its gene pairs and the lowest median Ks; s3 has too few pairs, and on s5 the
    # two disagree
    assert read_subgenomes(str(tmp_path / "subgenomes_suggested.tsv")) == {
        "H": {"s1": "P", "s2": "Q", "s4": "P"}}
    with open(tmp_path / "subgenomes_evidence.tsv") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows[0] == ["genome", "sequence", "relative", "gene_pairs", "ks_median", "placed"]
    assert rows[1:] == [["H", "s1", "P", "80", "0.01200", "yes"], ["H", "s1", "Q", "40", "0.10200", "no"],
                        ["H", "s2", "P", "40", "0.10200", "no"], ["H", "s2", "Q", "80", "0.01200", "yes"],
                        ["H", "s3", "P", "3", "0.10200", "no"], ["H", "s3", "Q", "3", "0.10200", "no"],
                        ["H", "s4", "P", "50", "0.01200", "yes"], ["H", "s4", "Q", "13", "0.10200", "no"],
                        ["H", "s5", "P", "80", "0.10200", "no"], ["H", "s5", "Q", "40", "0.01200", "no"]]


def test_no_subgenome_table_without_two_ancestries_and_two_relatives_in_the_run(tmp_path):
    from phyloweave import subgenomes
    from phyloweave.tree import NO_RELATIVE
    for k, (next_to, two) in enumerate((("P + Q", 40),                    # under half of the gene trees
                                        (f"{NO_RELATIVE} + P", 60),       # one ancestry has no relative here
                                        ("P + P", 60))):                  # both next to the same genome
        run = _unsplit_run(tmp_path / str(k), next_to, two)
        stale = tmp_path / str(k) / "subgenomes_suggested.tsv"
        stale.write_text("H\ts1\tP\n")                                    # left by an earlier run
        assert subgenomes.suggest(run, ["H", "P", "Q"]) == {}
        assert not stale.exists() and not (tmp_path / str(k) / "subgenomes_evidence.tsv").exists()
    run = _unsplit_run(tmp_path / "early")                                # a table without these columns
    (tmp_path / "early" / "tree" / "duplicated_genes.tsv").write_text(
        "genome\tgene_trees\twith_copies\ttogether\tapart\nH\t100\t80\t5\t75\n")
    assert subgenomes.suggest(run, ["H", "P", "Q"]) == {}
    run = _unsplit_run(tmp_path / "pair")                                 # fewer than three genomes: no tree
    (tmp_path / "pair" / "tree" / "duplicated_genes.tsv").unlink()
    assert subgenomes.suggest(run, ["H", "P"]) == {}


# ---------------------------------------------------------------- tables keyed by protein, block Ks

def test_proteins_table_lists_the_genes_each_protein_found_in_every_genome(tmp_path):
    from phyloweave import pipeline
    (tmp_path / "genes").mkdir()
    a = loci.make_genome("A", [("chr1", 5000)], [
        _model("chr1", ((10, 40),), "+", "P1", 90), _model("chr1", ((10, 40),), "+", "P2", 80),
        _model("chr1", ((100, 130),), "+", "P1", 85)])            # P1 found a second gene
    b = loci.make_genome("B", [("chr1", 5000)], [_model("chr1", ((10, 40),), "-", "P2", 90)])
    loci.write_gff3(a, str(tmp_path / "genes" / "A.gff3"))
    loci.write_gff3(b, str(tmp_path / "genes" / "B.gff3"))
    (tmp_path / "orthogroups.tsv").write_text(
        "orthogroup\tn_genomes\tsingle_copy\tA\tB\nOG1\t2\tyes\tA_g000001\tB_g000001\n")
    faa = tmp_path / "p.faa"
    faa.write_text(">P1 flowering locus C [Arabidopsis thaliana]\nMK\n>P2\tkinase;\tATP=binding \nMK\n"
                   ">P3\nMK\n")
    cfg = pipeline.Config(genomes=[("A", "a.fa"), ("B", "b.fa")], proteins=str(faa),
                          outdir=str(tmp_path))
    assert pipeline.write_proteins(cfg) == {"A": 2, "B": 1}       # proteins with a gene, per genome
    with open(tmp_path / "proteins.tsv") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows == [["protein", "description", "n_genomes", "orthogroups", "A", "B"],
                    ["P1", "flowering locus C [Arabidopsis thaliana]", "1", "OG1", "A_g000001,A_g000002", ""],
                    ["P2", "kinase; ATP=binding", "2", "OG1", "A_g000001", "B_g000001"],
                    ["P3", "", "0", "", "", ""]]


def test_blocks_between_genomes_get_their_median_ks(tmp_path):
    from phyloweave.pipeline import add_block_ks
    blocks, ks = tmp_path / "A.vs.B.blocks.tsv", tmp_path / "A.vs.B.ks.tsv"
    head = "block\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\torientation\tn_anchors"
    blocks.write_text(head + "\n1\tchr1\t0\t900\tchr1\t0\t900\t+\t5\n2\tchr1\t2000\t2900\tchr2\t0\t900\t-\t4\n")
    ks.write_text("gene_a\tgene_b\tblock\tKa\tKs\tKa_Ks\taligned_bp\n" + "".join(
        f"A_g{k}\tB_g{k}\t1\t0.01\t{v}\t0.1\t600\n" for k, v in enumerate((0.1, 0.5, 0.2, 0.3))))
    add_block_ks(str(blocks), str(ks))
    rows = [line.rstrip("\n").split("\t") for line in open(blocks)]
    assert rows[0] == head.split("\t") + ["ks_median"]
    assert [r[-1] for r in rows[1:]] == ["0.25000", "NA"]          # no pair of block 2 has a Ks
    assert [r[:9] for r in rows[1:]] == [["1", "chr1", "0", "900", "chr1", "0", "900", "+", "5"],
                                         ["2", "chr1", "2000", "2900", "chr2", "0", "900", "-", "4"]]
    # a second call finds the column and leaves the file alone
    stamp = os.stat(blocks).st_mtime_ns
    add_block_ks(str(blocks), str(ks))
    assert os.stat(blocks).st_mtime_ns == stamp


def test_dotplot_adds_the_pairs_reached_through_a_duplicate(tiny_run):
    """A_g000002 pairs with B_g000002 and has the syntenic duplicate A_g000011: that copy and
    B_g000002 are a further pair, never one of the direct pairs."""
    from phyloweave import plot
    run = plot.Run(tiny_run, ["A", "B"], {})
    assert plot.further_pairs(run, "A", "B") == {("A_g000011", "B_g000002"), ("A_d000001", "B_g000003")}
    assert plot.further_pairs(run, "B", "A") == {("B_g000002", "A_g000011"), ("B_g000003", "A_d000001")}
