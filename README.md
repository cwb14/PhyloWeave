# PhyloWeave

**Synteny, Ks and a species tree straight from genome assemblies. No gene annotation needed.**

Give PhyloWeave a set of genome FASTA files and the proteins of one related species. One command finds the genes, the syntenic orthologs between every pair of genomes, how diverged they are, and how the genomes are related, and draws it all in one figure.

![Brassica genomes and subgenomes: species tree next to chromosomes joined by synteny ribbons](docs/img/brassica.png)

*The three diploid Brassica genomes (A, B, C), the six subgenomes of their three allotetraploids, radish and Arabidopsis. Each subgenome groups with its diploid parent. Colors follow the chromosomes of the top genome, so a color that changes chromosome is a rearrangement. `*` marks a chromosome drawn reversed.*

## What you get

- **Genes** in every genome, placed by aligning the proteins you supply.
- **Syntenic orthologs and blocks** for every pair of genomes (the riparian plot above, plus dotplots).
- **Ks** of every syntenic gene pair, to date divergences and duplications.
- **Duplicated genes** inside each genome, sorted into whole-genome, tandem and dispersed copies.
- **A species tree** from syntenic genes, with support and gene-tree conflict for each branch.
- **A gene lookup table**: every protein you supplied with the genes it found in each genome.
- **Nucleotide identity** along chromosomes (optional, `--identity`).
- **A [microsynteny viewer](#microsynteny-viewer)**: one HTML file to look up any gene or region across all genomes and save it as a figure.

Polyploids are welcome, [split into subgenomes or not](#polyploids).

## Install

```bash
git clone https://github.com/cwb14/PhyloWeave.git
cd PhyloWeave
mamba env create -f environment.yml
mamba activate phyloweave
pip install .
```

Tested on Linux. Everything comes from conda-forge and bioconda.

## Run

```bash
phyloweave -g genomes/*.fa -p relative_proteins.faa -o results -t 32
```

One genome is enough if its [duplicated genes](#duplicated-genes) are all you want.

- `-g` genome assemblies (plain or gzipped). The file name becomes the genome's name, so `Oryza_sativa.fa` is shown as "Oryza sativa".
- `-p` proteins of one annotated species, ideally from the same family. The annotation of one of the genomes you are comparing works well.
- `--outgroup Amborella` roots the tree on that genome. Without it the tree is rooted at its midpoint.
- `--identity` adds nucleotide identity along chromosomes.
- `--names names.tsv` (genome name, display name) changes the labels in the figures.
- `--no-chr-labels` leaves the chromosome names off the main figure.
- `--time-tree dated.timetree.nex` draws a dated tree in the main figure, on a time axis with the interval of every split (see [Dating the tree](docs/methods.md#dating-the-tree)).
- `--standardize` also writes a copy of every genome with its chromosomes named, oriented and ordered like those of the first genome.
- `--subgenomes table.tsv` divides a polyploid into its subgenomes (see [Polyploids](#polyploids)).

The first genome you list goes on top of the figure and sets the ribbon colors. Rerun the same command to resume an interrupted run or to add genomes; finished steps are reused.

## Try it

A 1-Mb region of four *Arabidopsis* genomes ships with the repo. It runs in about a minute:

```bash
phyloweave -g example/genomes/*.fa.gz -p example/proteins.faa.gz -o example_out --outgroup Arabidopsis_thaliana --identity
```

## Microsynteny viewer

Every run also writes `microsynteny.html`. Double-click it to look at any gene or region next to its counterparts in every genome. No server, no internet, nothing to install.

![The microsynteny viewer: the FLC region of Arabidopsis above its regions in three Brassica genomes, genes as arrows joined by ribbons](docs/img/microsynteny.png)

*The gene* FLC *(AT5G10140) of* Arabidopsis *and its region in three* Brassica *genomes, from the run above. All five matching regions of* B. rapa *are open; the other genomes show their best match. Ribbons join syntenic genes, and the searched gene is black.*

- **Find** a gene, a protein of your `-p` file (`AT5G10140`) or a region (`chr5:3,170,000-3,180,000`).
- **Compare.** One row per genome, further copies one click away. Color genes by position, Ks or kind of duplicate. Zoom out to whole syntenic blocks.
- **Add your own tracks.** Drop a BED or GFF3 file on the page (transposons, your own annotation, QTL intervals). Its feature names become searchable.
- **Save the figure** as PDF, SVG or PNG (300 dpi) at journal column width. A code stored in the PDF and SVG redraws the same figure later.

The Brassica file (11 genomes, 418,761 genes) is 29 MB and opens in 2 seconds. `phyloweave view results` makes the file for a run from an older version and can store tracks in it. [Viewer guide](docs/viewer.md)

## Duplicated genes

Every genome is also compared with itself, and its duplications are drawn around a circle in `circles/`. Given one genome, that is the main figure:

<img src="docs/img/maize.png" width="480" alt="Maize against itself: chromosomes around a circle, joined by ribbons where they carry the same genes in the same order">

*Maize alone, with sorghum proteins. Each ribbon joins two regions that carry the same genes in the same order, the two copies left by maize's [ancient tetraploidy](https://doi.org/10.1073/pnas.1101368108). Gray ribbons are older rounds of duplication.*

| Kind | What it is |
|---|---|
| `syntenic` | The copy sits among the same neighbors elsewhere in the genome: a whole-genome or large segmental duplication |
| `tandem` | The copy is at most 20 genes away |
| `dispersed` | The copy is anywhere else |
| `single` | No copy found |

In `ks.pdf` the duplicates of each genome (orange) share an axis with the splits between genomes (blue). A duplication peak to the right of a split is older than that split, so both lineages inherited it.

One genome cannot tell you whether its two halves came from one species or two. Add relatives, and PhyloWeave [checks for that](#polyploids).

## Polyploids

A polyploid can be given in three ways.

| You give | You get |
|---|---|
| One FASTA per subgenome | A row in the figure and a tip in the tree for each subgenome |
| One FASTA and `--subgenomes table.tsv` | The same, from a three-column table |
| One FASTA | One row and one tip. Its duplicated genes still build the tree, and PhyloWeave tells you when the copies [come from two different ancestors](docs/methods.md#duplicated-genes-treeduplicated_genestsv). If both parents are in the run, it also writes the table for you |

The table has three columns: genome name, sequence name, subgenome.

```
Brassica_napus  chrA01  A
Brassica_napus  chrA02  A
Brassica_napus  chrC01  C
```

The subgenomes are then called `Brassica_napus_A` and `Brassica_napus_C`, and the syntenic pairs between them are homoeologs. Sequences you do not list are left out.

**No table yet?** Run the polyploid as one FASTA together with its two diploid parents, or close relatives of them. When its gene copies come from two ancestors, PhyloWeave writes `subgenomes_suggested.tsv`: every chromosome with the parent that most of its genes pair with and are closest to. Check it against `subgenomes_evidence.tsv` (gene pairs and median Ks to each parent), then run again with `--subgenomes results/subgenomes_suggested.tsv` and a new `-o`.

## Outputs

Start with `phyloweave.pdf`. Every figure is saved as PDF (vector) and PNG (300 dpi).

| File | What it is |
|---|---|
| `phyloweave.pdf` | Species tree, chromosomes to scale, synteny ribbons between genomes |
| `microsynteny.html` | The [microsynteny viewer](#microsynteny-viewer): open it in a browser |
| `circles/` | Each genome's [duplicated blocks](#duplicated-genes). With one genome, this is `phyloweave.pdf` |
| `ks.pdf` | Ks between genomes and within each genome. With more than 8 genomes: a heatmap, then the distributions beside the tree |
| `dotplots/` | Genome against genome, and each genome against itself, colored by Ks. Beyond 8 genomes, only neighbors in the main figure are compared |
| `identity.pdf` | Nucleotide identity along chromosomes (`--identity`) |
| `genomes.tsv` | Per genome: size, genes found, how many of your proteins found a gene, and how many genes are duplicated |
| `pairs.tsv` | Per pair: syntenic gene pairs, blocks, share of each genome inside blocks, median and peak Ks |
| `orthogroups.tsv` | Syntenic orthologs across all genomes, one row per group |
| `proteins.tsv` | One row per protein of your `-p` file: its description, the genes it found in each genome, and their orthogroup. Look a gene up here by the name you know |
| `chromosomes.tsv` | Every chromosome matched to a chromosome of the first genome, and whether it runs the same way |
| `tree/` | Species tree (`species_tree.nwk`), branch support with the two competing groupings of every branch, gene trees and alignments |
| `duplicates/` | Per genome: the kind and copies of every gene, its syntenic pairs with Ks, and the duplicated blocks |
| `synteny/`, `ks/`, `genes/` | Gene pairs and blocks, each block with its median Ks; Ka and Ks of every pair; gene positions, proteins and coding sequences, and the gene models as `genes/<genome>.gff3` (1-based, as GFF3 is) |
| `standardized/` | The genomes with matching chromosome names and directions (`--standardize`) |
| `subgenomes_suggested.tsv` | A table for `--subgenomes`, written when a genome looks like an [allopolyploid given as one file](#polyploids) and both parents are in the run |

Coordinates in all tables are 0-based, half-open, as in BED. The GFF3 files and the viewer count from 1.

| `ks.pdf`, page 1 | `ks.pdf`, page 2 | `dotplots/` |
|---|---|---|
| ![Median Ks between every pair of Brassica genomes](docs/img/ks.png) | ![Species tree with the Ks distribution of the duplicates in each genome beside its name, over the Ks distribution of each numbered split](docs/img/ks_splits.png) | ![Dotplot of cabbage against radish, colored by Ks, with the further copies left by the Brassica genome triplication in gray](docs/img/dotplot.png) |

**Reading the results**

- **Ribbons.** A ribbon that keeps its color and chromosome is conserved synteny. A color that moves to another chromosome is a translocation or fusion. A crossed ribbon is an inversion.
- **Ks.** Synonymous substitutions per site between two gene copies. Larger means older: age = Ks / (2 × substitution rate per year). Use the peak for dates, or the median when the peak is at zero. Above about 2, Ks no longer tells ages apart. Comparing Ks between lineages (is this duplication older than that split?) assumes they evolve at similar rates; the tip-to-root lengths in the tree show whether they do.
- **Dotplots.** A diagonal is a syntenic block. Diagonals at a clearly higher Ks are older duplicates. Gray dots are further copies: between two genomes PhyloWeave pairs each gene with its best syntenic match, and the gray dots add the pairs reached through a duplicate inside either genome. After a genome triplication, two of the three copies are often gray.
- **Tree branches.** *support* is the confidence that a branch is real (values below 0.95 are printed on the figure). *quartet_support* is the share of genes that agree with it. High support with low quartet support is a real branch on which many genes disagree, as after rapid speciation or hybridization. `alt1` and `alt2` in `tree/branch_support.tsv` are the two other ways to join the groups that meet at the branch, with the share of genes behind each. Rapid speciation alone leaves the two about equal; one clearly ahead of the other points to gene flow or hybridization, or to old duplicates taken for orthologs. Branch lengths are substitutions, not years; [one more command](docs/methods.md#dating-the-tree) dates the tree.
- **Chromosomes.** A `match_share` near 1 is a one-to-one homolog of the reference chromosome. A low value is a rearranged chromosome.
- **Identity** counts only the bases that align, so read it with `nt_aligned_share` in `pairs.tsv`.

## How well it works

| Check | Result |
|---|---|
| Genes, against the TAIR10 annotation of *A. thaliana* | 99.1% of 27,444 genes at the right place |
| Genes of *B. rapa* and *B. oleracea* found with *A. thaliana* proteins (another genus), against their public annotations | 72% and 67% of the annotated genes, 86% and 81% with the copies found in the [search for duplicates](#duplicated-genes). 96% and 95% of the genes found match an annotated gene |
| Synteny, against MCScan on 26 genome pairs (plants, a fungus, fish, oyster) | 98.7% of the gene pairs are also MCScan's, in fewer and longer blocks |
| Trees of Brassica (11 genomes) and of 8 grasses | Every Brassica subgenome sits beside its diploid parent; the accepted grass tree. Full support on every branch |
| Five allopolyploids, each given as one file | All five recognized, with the right two parents. All 82 of their chromosomes go to the right parent in the suggested `--subgenomes` table |
| Duplicated genes of *A. thaliana* and *B. rapa* | 107 and 551 blocks; 1 to 2 when the gene order is shuffled |

| Run | Threads | Time |
|---|---|---|
| Maize alone (2.2 Gb) | 64 | 7 min |
| 11 Brassica, radish and Arabidopsis genomes (120 to 526 Mb) | 96 | 28 min |
| 4 Aegilops genomes (4.0 to 4.4 Gb each) | 56 | 28 min |

These times are from a busy shared server. Plan for at least 13 GB of memory per Gb of your largest genome. [All checks and run times](docs/methods.md#checks-and-run-times)

**Know the limits**

- A gene is found only if your protein set has a homolog of it. With proteins of another genus, expect about seven in ten of a genome's own genes; `proteins_found` in `genomes.tsv` counts how many of your proteins found a gene. Proteins of a second, closer species in the same file find more genes but a noisier set: in one test on *B. rapa*, adding *B. oleracea* proteins to those of *A. thaliana* raised the annotated genes found from 72% to 90%, and lowered the share of the genes found that match an annotated gene from 96% to 85%.
- Between two genomes, each gene is paired with its best syntenic match. The other copies left by a whole-genome duplication are in `duplicates/` of the genome that holds them, and gray in the dotplots.
- The gene models are protein alignments, not an annotation: no UTRs, no isoforms.
- Blocks cannot cross contig breaks, so chromosome-scale assemblies work best.
- An allopolyploid given as one file gets one tip, which shows only one of its two ancestries.
- Tested with up to 11 genomes in one run.

[How it works](docs/methods.md) has every step, every fixed setting with its reason, and how to date the tree.

## Citing

A paper is not out yet; please cite this repository. PhyloWeave runs these programs, so please cite them too:

- miniprot: Li (2023) *Bioinformatics* 39:btad014. [doi:10.1093/bioinformatics/btad014](https://doi.org/10.1093/bioinformatics/btad014)
- MAFFT: Katoh & Standley (2013) *Mol Biol Evol* 30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- trimAl: Capella-Gutiérrez et al. (2009) *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
- IQ-TREE 3: Wong et al. (2026) *Mol Biol Evol* 43:msag117. [doi:10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117)
- ASTRAL-Pro: Zhang et al. (2020) *Mol Biol Evol* 37:3292–3307. [doi:10.1093/molbev/msaa139](https://doi.org/10.1093/molbev/msaa139), from the ASTER package: Zhang et al. (2025) *Mol Biol Evol* 42:msaf172. [doi:10.1093/molbev/msaf172](https://doi.org/10.1093/molbev/msaf172)
- KaKs_Calculator 2.0: Wang et al. (2010) *Genomics Proteomics Bioinformatics* 8:77–80. [doi:10.1016/S1672-0229(10)60008-3](https://doi.org/10.1016/S1672-0229%2810%2960008-3)
- minimap2 (`--identity`): Li (2018) *Bioinformatics* 34:3094–3100. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)

The block chaining follows MCScan: Tang et al. (2008) *Science* 320:486–488. [doi:10.1126/science.1153917](https://doi.org/10.1126/science.1153917)

## License

MIT
