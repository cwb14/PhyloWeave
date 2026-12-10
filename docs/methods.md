# How PhyloWeave works

For readers who want to know what happens between the FASTA files and the figure. Every fixed setting is listed at the end with its reason; none of them was tuned to make a benchmark come out right.

## 1. Genes

The proteins you supply are aligned to each genome with miniprot (`-I --outn 5 --outs 0.95 --outc 0.5`). An alignment gives a gene position, the coding sequence in frame (frameshift bases and stop codons are left out), and the amino acid the genome encodes at every position of the reference protein.

Several proteins usually align to the same gene (isoforms, paralogs, family members). Alignments on the same strand whose coding bases overlap by at least half of the shorter one are collapsed into one **gene**: the best-scoring alignment represents it, and the others are remembered as alternative proteins for that gene. Genes are named `<genome>_g000001`, numbered along the genome.

A protein that aligns to more than four places in a genome is treated as a multi-copy family (often transposon-derived) and is not used to pair genes. This is why no transposon screen of the protein set is needed.

## 2. Syntenic orthologs

Two genes in two genomes are candidate orthologs when the same reference protein aligned to both. Each candidate pair is scored by the number of identical amino acids at shared reference positions (at least 30 positions). A pair is kept when its score is within 1% of the best score of both genes (reciprocal best, ties kept).

Kept pairs are chained into blocks the way MCScan does: pairs within 20 genes of each other in both genomes are linked, and a block needs at least 4 pairs. A second pass repeats the linking while counting only genes that already sit in a block. It joins blocks that were split by genes without a partner (lineage-specific genes, pseudogenes, transposon fragments), and it cannot create a new pair. Small inversions (up to about 40 genes, twice the linking distance) stay inside the block they interrupt; larger ones become their own block with orientation `-`.

## 3. Orthogroups

Genes joined by syntenic pairs, in any pair of genomes, form an orthogroup. An orthogroup with at most one gene per genome is single-copy. Orthogroups with two genes from one genome (tandem duplicates, retained whole-genome duplicates) are reported but not used for the tree.

## 4. Ks

For every syntenic pair the two proteins are aligned (global, BLOSUM62, gap open 10, extend 0.5, free end gaps), the alignment is threaded back onto the codons, and KaKs_Calculator estimates Ka and Ks with the Yang and Nielsen (2000) method. Pairs with fewer than 50 aligned codons are skipped. Identical sequences are reported as Ks = 0, not dropped.

## 5. Species tree

Single-copy orthogroups present in at least half of the genomes (never fewer than four) are used. For each one: protein alignment with MAFFT, codon alignment trimmed with trimAl (`-gappyout`), gene tree with IQ-TREE (`GTR+G`, aBayes branch support).

With four or more genomes the species tree is estimated from the gene trees with weighted ASTRAL (hybrid weighting), which is consistent when gene trees disagree because of incomplete lineage sorting. Branch lengths are then fitted by maximum likelihood (`GTR+G`, topology fixed) on the fourfold-degenerate sites of all genes, so they are in substitutions per neutral site. With three genomes there is only one possible unrooted tree and only the branch lengths are estimated. With two genomes no tree is made.

Each internal branch gets two numbers in `tree/branch_support.tsv`:

- **support**: ASTRAL's local posterior probability, the confidence that the branch is real.
- **quartet_support**: the share of gene-tree quartets that agree with the branch. One third means the gene trees carry no signal for it; values well below 1 with high support mean real conflict among genes (incomplete lineage sorting or gene flow), not a weak branch.

The tree is rooted on `--outgroup`. Without it the tree is midpoint-rooted, which is only a display choice, and the log says so.

Branch lengths are not years. See [Dating the tree](#dating-the-tree).

## 6. Nucleotide identity (`--identity`)

The syntenic regions of two genomes are aligned with minimap2 (`-x asm20`). An alignment counts only if it lies between the same syntenic genes in both genomes, so a transposon that aligns to a copy elsewhere is ignored. Identity is matches / (matches + mismatches + gaps), each gap counted once whatever its length, summed in windows along the first genome of the pair. The window is the genome size divided by 500, rounded down to 1, 2 or 5 × 10^k (minimum 10 kb).

Identity is measured on the bases that align. As genomes diverge, less of the non-coding sequence aligns and what remains is the conserved part, so identity is an upper bound on genome-wide similarity. `pairs.tsv` therefore reports the aligned share next to it. A stricter minimap2 preset would align less and report a higher identity (measured on a 9.7-Mb block of *Arabidopsis thaliana* chromosome 4 against *A. lyrata*: asm5 96.3% over 0.6 Mb, asm10 93.8% over 3.4 Mb, asm20 91.4% over 6.1 Mb), which is why the most permissive preset is used.

## Dating the tree

PhyloWeave reports divergence in substitutions, not in years. Years need one number the genomes do not hold: a substitution rate, or the known age of at least one split. With either, there are two routes.

**From Ks, one pair at a time.** Age = Ks / (2 × rate), with the rate in synonymous substitutions per site per year. A median Ks of 0.14 at a rate of 7 × 10⁻⁹ is 10 million years. The medians are in `pairs.tsv`. Gene copies begin to diverge in the ancestral population, before the species split, so recent splits come out somewhat too old.

**From the tree, all splits at once.** IQ-TREE, which is installed with PhyloWeave, can date the tree from known split ages (least-squares dating, [To et al. 2016](https://doi.org/10.1093/sysbio/syv068)). Write each known split as two genomes that span it, a tab, and its age as a negative number. Here the split between *Arabidopsis* and *Brassica* is set to 25 million years as an example:

```
Athaliana,Brapa	-25
```

```bash
iqtree -s results/tree/fourfold_sites.fa -te results/tree/species_tree.nwk -m GTR+G \
  --date splits.tsv --date-tip 0 --date-ci 100 -o Athaliana --prefix dated
```

`-o` takes the genomes you gave to `--outgroup`; without an outgroup leave it out and the root is placed by the dating itself. The dated tree is `dated.timetree.nex`, with an age and an interval for every split, and opens in FigTree. This takes seconds.

Two things to keep in mind. The intervals reflect the noise in the branch lengths, not the uncertainty of the ages you entered. And the method expects lineages to evolve at broadly similar rates; when they clearly do not (annuals against trees, for example), give the same two files to a relaxed-clock program such as MCMCtree.

## Reruns

Each step writes its results once and reuses them when the same command is run again, so an interrupted run resumes and a genome can be added without redoing the others. Input files are recognized by their content: if a genome or the protein file has changed since the output directory was made, PhyloWeave stops and asks for a new directory or `--force`, which starts over.

## Fixed settings

| Setting | Value | Reason |
|---|---|---|
| miniprot `--outs` | 0.95 | Report alignments scoring at least 95% of the protein's best, so near-equal copies (homeologs, recent duplicates) are found and diverged paralogs are not. |
| miniprot `--outc` | 0.5 | At least half of the protein must align. Drops fragments and single-domain hits. |
| miniprot `--outn` | 5 | One more than the copy limit below, so a protein at the limit is recognized as multi-copy and left out whole instead of being truncated. |
| miniprot `-I` | on | Maximum intron size scaled to genome size (miniprot's own rule), so alignments do not run across neighboring genes in compact genomes. |
| Copies per protein | 4 | Covers an octoploid given as one file. Proteins at more places are families or transposons. |
| Same-gene overlap | 50% | Majority rule: most of the shorter coding sequence lies inside the other. |
| Compared residues | ≥ 30 | Below that an identity is not meaningful. |
| Reciprocal-best margin | 0.99 | The conventional C-score. |
| Chaining distance, block size | 20 genes, 4 pairs | MCScan defaults. |
| Aligned codons for Ks and trees | ≥ 50 | Shorter alignments give unstable estimates. |
| Orthogroup occupancy | ≥ 50% of genomes, ≥ 4 | Majority rule; four is the smallest informative gene tree. |
| Gene-tree model | GTR+G | One general model. Model selection per gene costs far more than it changes in a summary tree. |
| minimap2 preset (`--identity`) | `asm20` | The most permissive assembly preset (see section 6). |
| Genomes aligned at once | as many as fit in 80% of free memory, at 14 bytes per genome base each | miniprot keeps an index of the whole genome in memory (measured: 12.9 bytes per base on a 4.4-Gb genome). |
| Figures: sequences drawn | ≥ 1% of a genome's syntenic genes, at most 40 | Keeps unplaced scaffolds out of the picture. All sequences stay in the tables. |

## Known limits

- **The protein set decides what can be found.** A gene with no homolog among the proteins is invisible. Proteins from the same family or order work well; a distant reference still gives the tree and the blocks but fewer genes.
- **Polyploids.** Give each subgenome as its own FASTA. A polyploid given as one file is handled (up to four copies per gene), but its two subgenomes then share one row in the figure and its duplicated genes drop out of the tree.
- **Genes are not an annotation.** The gene models are protein alignments: no UTRs, no alternative isoforms, no genes absent from the protein set.
- **Fragmented assemblies.** Blocks cannot span contig breaks, and a contig with fewer than four syntenic genes carries no block.
- **Deep divergence.** Ks above about 2 is saturated, and fourfold sites saturate in the same range, so long branches are underestimated.
- **Scale tested.** Up to 11 genomes in one run, and genomes up to 4.4 Gb, on Linux. Every pair of genomes is compared, so the work grows with the square of the number of genomes.

## Not included

Things PhyloWeave leaves to you or to other tools:

- **Dates.** No time axis is drawn. [Dating the tree](#dating-the-tree) shows how to get one.
- **Getting the genomes.** PhyloWeave starts from FASTA files on disk. It does not download assemblies or choose among several assemblies of a species.
- **Rewriting assemblies.** Chromosomes are never renamed, reordered or reverse-complemented in your files. The figure orders and flips them for display only (`*` marks a flipped one). `synteny/*.blocks.tsv` shows which chromosome matches which, and in which orientation.
- **Hand-set figure layout.** Which sequences are drawn, and their order and direction, are chosen automatically, and the rows follow the tree. To leave a sequence out, remove it from the FASTA. The PDFs are vector files with editable text for final touches.
- **BUSCO.** Genes come only from the proteins given with `-p`. No BUSCO gene set is used and no completeness score is reported.
- **Other kinds of tree.** One method is used. For a concatenation tree, the alignments are in `tree/alignments/` and the neutral sites in `tree/fourfold_sites.fa`.
- **Options for the fixed settings.** The values in the table above cannot be changed from the command line.
