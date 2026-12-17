# PhyloWeave

**Synteny, Ks and a species tree straight from genome assemblies. No gene annotation needed.**

Give PhyloWeave a set of genome FASTA files and the proteins of one related species. One command finds the genes, the syntenic orthologs between every pair of genomes, how diverged they are, and how the genomes are related, and draws it all in one figure.

![Brassica genomes and subgenomes: species tree next to chromosomes joined by synteny ribbons](docs/img/brassica.png)

*The three diploid Brassica genomes (A, B, C), the six subgenomes of their three allotetraploids, radish and Arabidopsis. Each subgenome groups with its diploid parent. Colors follow the chromosomes of the top genome, so a color that changes chromosome is a rearrangement. `*` marks a chromosome drawn reversed. 11 genomes, 16 minutes on 96 threads.*

## What you get

- **Genes** in every genome, placed by aligning the proteins you supply.
- **Syntenic orthologs and blocks** for every pair of genomes (the riparian plot above, plus dotplots).
- **Ks** of every syntenic gene pair, to date divergences and duplications.
- **Duplicated genes** inside each genome, sorted into whole-genome, tandem and dispersed copies.
- **A species tree** from syntenic genes, with support and gene-tree conflict for each branch.
- **Nucleotide identity** along chromosomes (optional, `--identity`).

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

## Duplicated genes

Every genome is also compared with itself, and its duplications are drawn around a circle in `circles/`. Given one genome, that is the main figure:

<img src="docs/img/maize.png" width="480" alt="Maize against itself: chromosomes around a circle, joined by ribbons where they carry the same genes in the same order">

*Maize alone, with sorghum proteins. Each ribbon joins two regions that carry the same genes in the same order, the two copies left by maize's [ancient tetraploidy](https://doi.org/10.1073/pnas.1101368108). Gray ribbons are older rounds of duplication. 7 minutes on 64 threads.*

| Kind | What it is |
|---|---|
| `syntenic` | The copy sits among the same neighbors elsewhere in the genome: a whole-genome or large segmental duplication |
| `tandem` | The copy is at most 20 genes away |
| `dispersed` | The copy is anywhere else |
| `single` | No copy found |

In `ks.pdf` the duplicates of each genome (orange) share an axis with the splits between genomes (blue). A duplication peak to the right of a split is older than that split, so both lineages inherited it.

One genome cannot tell you whether its two halves came from one species or two. Add relatives, and PhyloWeave [checks for that](#polyploids). The pairs between two subgenomes given separately are their homoeologs.

## Polyploids

A polyploid can be given in three ways.

| You give | You get |
|---|---|
| One FASTA per subgenome | A row in the figure and a tip in the tree for each subgenome |
| One FASTA and `--subgenomes table.tsv` | The same, from a three-column table |
| One FASTA | One row and one tip. Its duplicated genes still build the tree, and PhyloWeave tells you when the copies come from two different ancestors |

The table has three columns: genome name, sequence name, subgenome.

```
Brassica_napus  chrA01  A
Brassica_napus  chrA02  A
Brassica_napus  chrC01  C
```

The subgenomes are then called `Brassica_napus_A` and `Brassica_napus_C`. Sequences you do not list are left out.

## Outputs

Start with `phyloweave.pdf`. Every figure is saved as PDF (vector) and PNG (300 dpi).

| File | What it is |
|---|---|
| `phyloweave.pdf` | Species tree, chromosomes to scale, synteny ribbons between genomes |
| `ks.pdf` | Ks between genomes and within each genome, as distributions. With more than 8 genomes, page 1 is a heatmap of all pairs and page 2 the tree with the distributions: each genome's own duplicates beside its name, and below them one row per numbered split (if a tree was built) |
| `circles/` | Per genome: its [duplicated blocks](#duplicated-genes) joined by ribbons. With one genome, this is `phyloweave.pdf` |
| `dotplots/` | Dotplots colored by Ks: every pair up to 8 genomes, neighbors in the figure beyond that, and each genome against itself |
| `identity.pdf` | Nucleotide identity along chromosomes (`--identity`) |
| `genomes.tsv` | Per genome: size, genes found, genes used for the tree, and how many are of each [kind](#duplicated-genes). The kinds add up to `genes_compared_with_self`, which is more than `genes` because diverged copies are included |
| `pairs.tsv` | Per pair: syntenic gene pairs, blocks, share of each genome inside blocks, median and peak Ks |
| `orthogroups.tsv` | Syntenic orthologs across all genomes, one row per group |
| `chromosomes.tsv` | Every chromosome matched to a chromosome of the first genome, and whether it runs the same way |
| `standardized/` | The genomes rewritten to those names and orientations (`--standardize`) |
| `tree/species_tree.nwk`, `tree/branch_support.tsv` | The tree and its support values |
| `tree/duplicated_genes.tsv` | Per genome: how often its duplicated genes sit together or apart in the gene trees |
| `duplicates/` | Per genome: the kind and copies of every gene, its syntenic pairs with Ka and Ks, and the duplicated blocks |
| `synteny/` | Gene pairs (`*.anchors.tsv`) and blocks (`*.blocks.tsv`) per genome pair |
| `ks/` | Ka, Ks and Ka/Ks of every syntenic gene pair |
| `genes/` | Gene positions (BED), proteins and coding sequences per genome |

Coordinates in all tables are 0-based, half-open, as in BED.

| `ks.pdf`, page 1 | `ks.pdf`, page 2 | `dotplots/` |
|---|---|---|
| ![Median Ks between every pair of Brassica genomes](docs/img/ks.png) | ![Species tree with the Ks distribution of the duplicates in each genome beside its name, over the Ks distribution of each numbered split](docs/img/ks_splits.png) | ![Dotplot of cabbage against radish, colored by Ks](docs/img/dotplot.png) |

**Reading the results**

- **Ribbons.** A ribbon that keeps its color and chromosome is conserved synteny. A color that moves to another chromosome is a translocation or fusion, a crossed ribbon is an inversion.
- **Ks.** Synonymous substitutions per site between two gene copies. Larger means an older split: age = Ks / (2 × substitution rate per year). Above about 2 it is saturated and no longer informative. Date from the peak of the distribution: old duplicates pull the median up. When two genomes are so close that the peak is at zero, use the median.
- **Dotplots.** A diagonal is a syntenic block. Pieces at a clearly higher Ks than the main diagonals are older duplicates, for example from an ancient whole-genome duplication.
- **Tree branches** carry two numbers in `branch_support.tsv`. *support* is the confidence that the branch is real (0 to 1; values below 0.95 are printed on the figure). *quartet_support* is the share of genes that agree with it. High support with low quartet support means the branch is real but many genes tell a different story, as expected after rapid speciation or hybridization. Branch lengths are substitutions per neutral site, not years. With one known split age, [one more command](docs/methods.md#dating-the-tree) turns them into dates ([example](docs/methods.md#dating-the-tree)).
- **Duplicated genes in the tree** (`tree/duplicated_genes.tsv`). Copies of a gene that sit *together* in a gene tree arose within that genome's own lineage (tandem duplicates, an autopolyploid). Copies that sit *apart*, next to different genomes, came from different ancestors. When most of a genome's genes do that, it is an allopolyploid or hybrid given as one file. The log says so and names the relatives. Its one tip then stands for only one of the two ancestries and can distort the tree around it. Split it with `--subgenomes` to see both.
- **Chromosome table.** `match_share` is the share of a chromosome's syntenic genes that lie on the reference chromosome it is matched to. Near 1 is a one-to-one homolog; a low value is a rearranged chromosome, named after its best match. `--standardize` never touches your files, but a reversed chromosome has new coordinates, so standardize before you annotate.
- **Identity** is measured on the bases that align, and diverged sequence aligns less. Read it together with `nt_aligned_share` in `pairs.tsv`.

## How well it works

| Check | Result |
|---|---|
| Genes: *A. thaliana* proteins placed on the *A. thaliana* genome, against the TAIR10 annotation | 99.1% of 27,444 genes at the annotated place and strand; 95.6% with the exact coding span |
| Synteny: against MCScan (JCVI) on 26 genome pairs from plants, a fungus, fish and oyster | Same gene pairs (98.7% of PhyloWeave's pairs are also MCScan's) in fewer, longer blocks: 53 vs 77 blocks per pair, spanning 97.0% vs 94.5% of the genome (medians) |
| Tree: 9 Brassica genomes and subgenomes, radish, Arabidopsis | A, B and C genomes each form one group, and every subgenome sits with its diploid parent. All branches have support 1.0 |
| Tree: 8 grasses (two each of *Oryza*, *Brachypodium* and *Poa*, plus *Digitaria* and *Saccharum*) | The accepted grass tree. All branches have support 1.0 |
| Polyploids given as one file: *Brassica napus*, *B. juncea*, *B. carinata*, *Poa annua* and *Aegilops geniculata* (8.6 Gb), each with its diploid parents | All five reported as allopolyploids, with the right two parents named. Their gene copies sit next to different genomes in 56 to 96% of gene trees, against at most 4% in every other genome. *B. napus* is in 19,309 gene trees, 17,199 of them with two or more of its genes |
| Duplicated genes: against MCScan (JCVI) on *A. thaliana* and *B. rapa*, each against itself | 88 and 94% of MCScan's pairs lie in PhyloWeave's blocks; 92 and 89% the other way round |
| Duplicated genes: the same two genomes with their gene order shuffled (5 times) | 1 to 2 blocks on average, against 107 and 551 in the real order |
| Duplicated genes: 8 grasses | Every genome peaks at Ks 0.84 to 0.97, above every split between them (0.60 at most), as expected of the [genome duplication older than the cereals](https://doi.org/10.1073/pnas.0307901101) |
| Duplicated genes: 9 Brassica genomes and subgenomes, and radish | All peak at Ks 0.31 to 0.33: one shared event, older than the splits among them (0.16 at most) and younger than their split from Arabidopsis (0.39) |
| `--subgenomes`: *B. napus* divided by a table, against its A and C subgenomes given as two files | Identical genes, gene pairs, orthogroups, Ks and tree |
| Ks: against ParaAT + KaKs_Calculator on 6 Arabidopsis pairs | Medians agree within 0.001 |

| Run | Threads | Time |
|---|---|---|
| Bundled example (4 × 1 Mb), with `--identity` | 8 | 1 min |
| 4 Arabidopsis genomes (120 to 225 Mb), with `--identity` | 32 | 26 min |
| Maize alone (2.2 Gb) | 64 | 7 min |
| 8 grass genomes (0.26 to 1.1 Gb) | 96 | 13 min |
| 11 Brassica genomes (120 to 526 Mb) | 96 | 28 min |
| 4 Aegilops genomes (4.0 to 4.4 Gb each) | 56 | 28 min |

Times are from a shared server under heavy load; a free machine is faster.

Memory is set by the protein alignment: about 13 GB per Gb of genome, for each genome aligned at the same time. PhyloWeave aligns only as many genomes side by side as fit in the free memory. `--identity` needs about 0.7 GB per thread.

**Know the limits**

- A gene is found only if the protein set has a homolog of it. Proteins from a distant relative still give the tree and the blocks, from fewer genes.
- The gene models are protein alignments, not an annotation: no UTRs, no isoforms.
- Blocks cannot cross contig breaks, so chromosome-scale assemblies give the best figures.
- A polyploid given as one FASTA is one row in the figure and one tip in the tree. An allopolyploid has two ancestries, so one tip shows only one of them and can pull its parent lineages together in the tree; `--subgenomes` shows both. PhyloWeave does not work out which chromosome belongs to which subgenome.
- Genes with more than four copies in a genome are left out of the tree.
- Tested with up to 11 genomes in one run. Every pair of genomes is compared, so run time grows with the square of the number of genomes.

[How it works](docs/methods.md) lists every step and every fixed setting with its reason, shows how to date the tree, and says what is not included.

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
