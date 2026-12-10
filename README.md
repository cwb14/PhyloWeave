# PhyloWeave

**Synteny, Ks and a species tree straight from genome assemblies. No gene annotation needed.**

Give PhyloWeave a set of genome FASTA files and the proteins of one related species. One command finds the genes, the syntenic orthologs between every pair of genomes, how diverged they are, and how the genomes are related, and draws it all in one figure.

![Brassica genomes and subgenomes: species tree next to chromosomes joined by synteny ribbons](docs/img/brassica.png)

*The three diploid Brassica genomes (A, B, C), the six subgenomes of their three allotetraploids, radish and Arabidopsis. Each subgenome groups with its diploid parent. Colors follow the chromosomes of the top genome, so a color that changes chromosome is a rearrangement. `*` marks a chromosome drawn reversed. 11 genomes, 8 minutes on 144 threads.*

## What you get

- **Genes** in every genome, placed by aligning the proteins you supply.
- **Syntenic orthologs and blocks** for every pair of genomes (the riparian plot above, plus dotplots).
- **Ks** of every syntenic gene pair, to date divergences and duplications.
- **A species tree** from single-copy syntenic genes, with support and gene-tree conflict for each branch.
- **Nucleotide identity** along chromosomes (optional, `--identity`).

Polyploids are welcome: give each subgenome as its own FASTA.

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

- `-g` genome assemblies (plain or gzipped). The file name becomes the genome's name, so `Oryza_sativa.fa` is shown as "Oryza sativa".
- `-p` proteins of one annotated species, ideally from the same family. The annotation of one of the genomes you are comparing works well.
- `--outgroup Amborella` roots the tree on that genome. Without it the tree is rooted at its midpoint.
- `--identity` adds nucleotide identity along chromosomes.
- `--names names.tsv` (genome name, display name) changes the labels in the figures.

The first genome you list goes on top of the figure and sets the ribbon colors. Rerun the same command to resume an interrupted run or to add genomes; finished steps are reused.

## Try it

A 1-Mb region of four *Arabidopsis* genomes ships with the repo. It runs in about a minute:

```bash
phyloweave -g example/genomes/*.fa.gz -p example/proteins.faa.gz -o example_out --outgroup Arabidopsis_thaliana --identity
```

## Outputs

Start with `phyloweave.pdf`. Every figure is saved as PDF (vector) and PNG (300 dpi).

| File | What it is |
|---|---|
| `phyloweave.pdf` | Species tree, chromosomes to scale, synteny ribbons |
| `ks.pdf` | Ks of syntenic gene pairs, per genome pair |
| `dotplots/` | Dotplots colored by Ks: every pair up to 8 genomes, neighbors in the figure beyond that |
| `identity.pdf` | Nucleotide identity along chromosomes (`--identity`) |
| `genomes.tsv` | Per genome: size, genes found, genes used for the tree |
| `pairs.tsv` | Per pair: syntenic gene pairs, blocks, share of each genome inside blocks, median Ks |
| `orthogroups.tsv` | Syntenic orthologs across all genomes, one row per group |
| `tree/species_tree.nwk`, `tree/branch_support.tsv` | The tree and its support values |
| `synteny/` | Gene pairs (`*.anchors.tsv`) and blocks (`*.blocks.tsv`) per genome pair |
| `ks/` | Ka, Ks and Ka/Ks of every syntenic gene pair |
| `genes/` | Gene positions (BED), proteins and coding sequences per genome |

Coordinates in all tables are 0-based, half-open, as in BED.

| `ks.pdf` | `dotplots/` |
|---|---|
| ![Median Ks between every pair of Brassica genomes](docs/img/ks.png) | ![Dotplot of cabbage against radish, colored by Ks](docs/img/dotplot.png) |

**Reading the results**

- **Ribbons.** A ribbon that keeps its color and chromosome is conserved synteny. A color that moves to another chromosome is a translocation or fusion, a crossed ribbon is an inversion.
- **Ks.** Synonymous substitutions per site between two gene copies. Larger means an older split: age = Ks / (2 × substitution rate per year). Above about 2 it is saturated and no longer informative.
- **Dotplots.** A diagonal is a syntenic block. Pieces at a clearly higher Ks than the main diagonals are older duplicates, for example from an ancient whole-genome duplication.
- **Tree branches** carry two numbers in `branch_support.tsv`. *support* is the confidence that the branch is real (0 to 1; values below 0.95 are printed on the figure). *quartet_support* is the share of genes that agree with it. High support with low quartet support means the branch is real but many genes tell a different story, as expected after rapid speciation or hybridization. Branch lengths are substitutions per neutral site, not years. With one known split age, [one more command](docs/methods.md#dating-the-tree) turns them into dates.
- **Identity** is measured on the bases that align, and diverged sequence aligns less. Read it together with `nt_aligned_share` in `pairs.tsv`.

## How well it works

| Check | Result |
|---|---|
| Genes: *A. thaliana* proteins placed on the *A. thaliana* genome, against the TAIR10 annotation | 99.1% of 27,444 genes at the annotated place and strand; 95.6% with the exact coding span |
| Synteny: against MCScan (JCVI) on 26 genome pairs from plants, a fungus, fish and oyster | Same gene pairs (98.7% of PhyloWeave's pairs are also MCScan's) in fewer, longer blocks: 53 vs 77 blocks per pair, spanning 97.0% vs 94.5% of the genome (medians) |
| Tree: 9 Brassica genomes and subgenomes, radish, Arabidopsis | A, B and C genomes each form one group, and every subgenome sits with its diploid parent. All branches have support 1.0 |
| Tree: 8 grasses (two each of *Oryza*, *Brachypodium* and *Poa*, plus *Digitaria* and *Saccharum*) | The accepted grass tree. All branches have support 1.0 |
| Ks: against ParaAT + KaKs_Calculator on 6 Arabidopsis pairs | Medians agree within 0.001 |

| Run | Threads | Time |
|---|---|---|
| Bundled example (4 × 1 Mb), with `--identity` | 8 | under 1 min |
| 4 Arabidopsis genomes (120 to 225 Mb), with `--identity` | 32 | 17 min |
| 8 grass genomes (0.26 to 1.1 Gb) | 96 | 6 min |
| 11 Brassica genomes (120 to 526 Mb) | 144 | 8 min |
| 4 Aegilops genomes (4.0 to 4.4 Gb each) | 56 | 12 min |

Memory is set by the protein alignment: about 13 GB per Gb of genome, for each genome aligned at the same time. PhyloWeave aligns only as many genomes side by side as fit in the free memory. `--identity` needs about 0.7 GB per thread.

**Know the limits**

- A gene is found only if the protein set has a homolog of it. Proteins from a distant relative still give the tree and the blocks, from fewer genes.
- The gene models are protein alignments, not an annotation: no UTRs, no isoforms.
- Blocks cannot cross contig breaks, so chromosome-scale assemblies give the best figures.
- A polyploid given as one FASTA still works, but its subgenomes share one row and its duplicated genes are left out of the tree.
- Tested with up to 11 genomes in one run. Every pair of genomes is compared, so run time grows with the square of the number of genomes.

[How it works](docs/methods.md) lists every step and every fixed setting with its reason, shows how to date the tree, and says what is not included.

## Citing

A paper is not out yet; please cite this repository. PhyloWeave runs these programs, so please cite them too:

- miniprot: Li (2023) *Bioinformatics* 39:btad014. [doi:10.1093/bioinformatics/btad014](https://doi.org/10.1093/bioinformatics/btad014)
- MAFFT: Katoh & Standley (2013) *Mol Biol Evol* 30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- trimAl: Capella-Gutiérrez et al. (2009) *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
- IQ-TREE 3: Wong et al. (2026) *Mol Biol Evol* 43:msag117. [doi:10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117)
- Weighted ASTRAL: Zhang & Mirarab (2022) *Mol Biol Evol* 39:msac215. [doi:10.1093/molbev/msac215](https://doi.org/10.1093/molbev/msac215)
- KaKs_Calculator 2.0: Wang et al. (2010) *Genomics Proteomics Bioinformatics* 8:77–80. [doi:10.1016/S1672-0229(10)60008-3](https://doi.org/10.1016/S1672-0229%2810%2960008-3)
- minimap2 (`--identity`): Li (2018) *Bioinformatics* 34:3094–3100. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)

The block chaining follows MCScan: Tang et al. (2008) *Science* 320:486–488. [doi:10.1126/science.1153917](https://doi.org/10.1126/science.1153917)

## License

MIT
