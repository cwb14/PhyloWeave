# How PhyloWeave works

For readers who want to know what happens between the FASTA files and the figure. Every fixed setting is listed at the end with its reason; none of them was tuned to make a benchmark come out right.

## 1. Genes

The proteins you supply are aligned to each genome with miniprot (`-I --outn 5 --outs 0.95 --outc 0.5`). An alignment gives a gene position, the coding sequence in frame (frameshift bases and stop codons are left out), and the amino acid the genome encodes at every position of the reference protein.

Several proteins usually align to the same gene (isoforms, paralogs, family members). Alignments on the same strand whose coding bases overlap by at least half of the shorter one are collapsed into one **gene**: the best-scoring alignment represents it, and the others are remembered as alternative proteins for that gene. Genes are named `<genome>_g000001`, numbered along the genome.

An aligner can join a gene to a piece of its neighbor, or of a copy further along, across a false intron tens of kilobases long. Two rules undo this.

**Two copies joined in one alignment are split** (new in 1.6). Where copies of a gene lie near each other, an alignment can start in one and end in the next. It is told from a gene with a long intron by the genome alone. First, at least half of the coding part on one side of the intron is found a second time inside the intron, where the protein is searched for again. Second, two alignments that do not cross the intron and do not overlap, each covering at least half of the protein, together score more than the one that crosses it. The better-scoring copy then takes the place of the joined one. The other copy becomes a gene too if it scores at least 95% of the best alignment of its protein, the same limit as for every alignment (`--outs`). Most score less; they are handed to the wider search of section 6 and appear among the genes found there. The alignment that represents a gene is the one tested, again after each split.

In *B. rapa* this splits 270 alignments. The copy that takes the place of the joined one agrees better with the public annotation than the joined one did in 220 cases, about as well in 25 and worse in 25. *B. oleracea*, which played no part in choosing the rule, gives 236, 51 and 51 of 338. With *A. thaliana* proteins on their own genome, 20 of 27,446 genes changed (by this rule, the cut below, or both): 12 match their protein better than before and 8 worse. Those 8 are the cost: a real gene that spans a second copy of itself is split as well. Copies joined where the intron keeps too little of the second one are missed. In the run of 11 Brassica genomes, 0.34% of the syntenic gene pairs were lost and as many were new; the species tree stayed the same.

**An intron that holds another gene is cut** (new in 1.5). The joined parts need not be copies, and a model like this lies across every gene between them. After the splitting, no alignment therefore keeps an intron in which a whole other gene lies. The alignment is cut at that intron; the part that covers most of the protein is kept if it still covers at least half of it, the filter every alignment passes, and otherwise the alignment is dropped. A cut can leave another gene wholly inside an intron, so genes are built and alignments checked again until none is left. In *B. rapa*, 66 of the 74 genes that version 1.5 cut this way were cut at an intron that the public annotation of the same assembly lacks, and 8 at one it has.

The cut has two costs. A real gene with another gene inside an intron is cut short, or lost if no part covers half of the protein. With *A. thaliana* proteins on their own genome, where nearly every such intron is real, it changed 32 of 27,446 genes, and one of them disappeared into the gene whose first exon it shares. And a gene that was cut has fewer residues to compare, so a longer copy can take its place as the best match (section 2): in the run of 11 Brassica genomes, 0.15% of the syntenic gene pairs were lost and 0.08% were new.

A protein that aligns to more than four places in a genome is treated as a multi-copy family (often transposon-derived) and is not used to pair genes. This is why no transposon screen of the protein set is needed.

## 2. Syntenic orthologs

Two genes in two genomes are candidate orthologs when the same reference protein aligned to both. Each candidate pair is scored by the number of identical amino acids at shared reference positions (at least 30 positions). A pair is kept when its score is within 1% of the best score of both genes (reciprocal best, ties kept).

Kept pairs are chained into blocks the way MCScan does: pairs within 20 genes of each other in both genomes are linked, and a block needs at least 4 pairs. A second pass repeats the linking while counting only genes that already sit in a block. It joins blocks that were split by genes without a partner (lineage-specific genes, pseudogenes, transposon fragments), and it cannot create a new pair. Small inversions (up to about 40 genes, twice the linking distance) stay inside the block they interrupt; larger ones become their own block with orientation `-`.

A gene is paired with its best match, so the tables between two genomes do not list every copy. Where one genome has been duplicated since the split, or both carry copies of an older duplication, the other copies are found within each genome (section 6). In the run of 11 Brassica genomes, 36% of the 19,153 *A. thaliana* genes with a *B. rapa* partner have a further syntenic copy in *B. rapa*, left by its genome triplication, that is not listed with them. The dotplot of two genomes draws these further pairs in gray (new in 1.7): pairs reached from a listed pair through a syntenic duplicate inside either genome. They have no Ks of their own.

Each block carries the median Ks of its gene pairs (`ks_median` in `synteny/<a>.vs.<b>.blocks.tsv`, new in 1.7; added once Ks is known). Most blocks lie at the Ks of the split. A block at a clearly higher Ks pairs copies of an older duplication, kept where the nearer copy was lost or not found: between *B. rapa* and *B. nigra*, 37 of 131 blocks, with 0.7% of the gene pairs, lie above Ks 0.25, at the triplication (0.31) and not at the split (0.16). PhyloWeave gives the number and does not label such blocks. A rule on position alone (a block lying inside a larger one in both genomes) marked 36 of these 37 but also 5 others, and 40 of 42 with 11 others between *B. oleracea* and radish.

## 3. Orthogroups

Genes joined by syntenic pairs, in any pair of genomes, form an orthogroup. An orthogroup with at most one gene per genome is single-copy. Orthogroups with several genes from one genome (tandem duplicates, retained whole-genome duplicates, the two subgenomes of a polyploid given as one file) are used for the tree too, as long as no genome has more than four genes in them.

Orthogroups follow the pairs, so they do not treat the copies of an old duplication alike. Two copies share an orthogroup where a tie or a third genome joins them, and otherwise the copy that is not the best match starts an orthogroup of its own, without the genomes that split off before the duplication. In the Brassica run, 1,380 of the 22,835 orthogroups with a *B. rapa* gene lack *A. thaliana* although a triplication copy of their *B. rapa* gene sits in an orthogroup that has it. Read an orthogroup as genes that are each other's best syntenic matches, not as every descendant of one ancestral gene.

### Looking up a gene (`proteins.tsv`)

`proteins.tsv` (new in 1.7) has one row per protein of the `-p` file, in file order: its name, the rest of its FASTA header as `description`, the number of genomes in which it found a gene, the orthogroups of those genes, and one column per genome with the genes. A protein found a gene when one of its alignments was kept for that gene (section 1), so a row holds near-equal copies (homeologs, recent duplicates) and not diverged ones; those are in `duplicates/`. A gene found by several proteins is in each of their rows. The *FLC* protein of *A. thaliana* (AT5G10140) has the three *B. rapa* copies in its row, on A02, A03 and A10, all in one orthogroup.

`proteins_found` in `genomes.tsv` is the number of proteins with a gene in that genome. With *A. thaliana* proteins it is 99.9% of the 27,444 proteins in *A. thaliana* itself and 90.5 to 90.9% in the Brassica genomes and radish. It counts the reference's genes that were found. Genes the reference lacks are not counted anywhere; the check against public annotations below measures them.

## 4. Ks

For every syntenic pair the two proteins are aligned (global, BLOSUM62, gap open 10, extend 0.5, free end gaps), the alignment is threaded back onto the codons, and KaKs_Calculator estimates Ka and Ks with the Yang and Nielsen (2000) method. Pairs with fewer than 50 aligned codons are skipped. Identical sequences are reported as Ks = 0, not dropped.

`pairs.tsv` gives the median and the peak: the highest point of a smoothed distribution (Gaussian kernel, Silverman's bandwidth, Ks up to 2, at least 30 pairs). Fast genes and old duplicates form a long tail to the right that raises the median and leaves the peak in place. Between rice and *Brachypodium*, for example, the peak is 0.48 and the median 0.65.

Ks grows with time at the rate of the lineages compared. Reading a duplication as older or younger than a split from their Ks assumes similar rates on both sides. Lineages differ: from tip to root, the branch lengths of the species tree differ up to 1.5-fold in the Brassica run (0.20 to 0.31) and in the run of 8 grasses (0.22 to 0.36). Where a duplication and a split lie close in Ks, check the gene trees (`tree/duplicated_genes.tsv`) before ordering them.

`ks.pdf` shows one distribution per genome pair and one for the duplicates within each genome (section 6). With more than 8 genomes it has two pages: a heatmap of the medians, and the species tree with the distributions. The duplicates of each genome are level with its name in the tree. Below them, each numbered split has a row, youngest first, that pools all genome pairs the split separates. Its label names one genome from each side and counts the others: `B. rapa +2 | B. napus C +2` separates two groups of three.

## 5. Species tree

Orthogroups present in at least half of the genomes (never fewer than four), with at most four genes in any genome, are used. For each one: protein alignment with MAFFT, codon alignment trimmed with trimAl (`-gappyout`), gene tree with IQ-TREE (`GTR+G`, aBayes branch support). The tips of a gene tree are genes, so a genome can appear in it more than once.

With four or more genomes the species tree is estimated from the gene trees with ASTRAL-Pro, which is consistent when gene trees disagree because of incomplete lineage sorting and when they hold duplicated genes: it scores only the parts of a gene tree that reflect speciation. Branch lengths are then fitted by maximum likelihood (`GTR+G`, topology fixed) on fourfold-degenerate sites, so they are in substitutions per neutral site. With three genomes there is only one possible unrooted tree and only the branch lengths are estimated. With two genomes no tree is made.

Each internal branch gets two numbers in `tree/branch_support.tsv`:

- **support**: ASTRAL's local posterior probability, the confidence that the branch is real. For some branches with two frequent alternatives among thousands of gene trees, ASTRAL-Pro returns no number. PhyloWeave then computes the same quantity from the quartet counts ASTRAL-Pro reports (Sayyari and Mirarab 2016, [doi:10.1093/molbev/msw079](https://doi.org/10.1093/molbev/msw079)).
- **quartet_support**: the share of gene-tree quartets that agree with the branch. One third means the gene trees carry no signal for it; values well below 1 with high support mean real conflict among genes (incomplete lineage sorting or gene flow), not a weak branch.

Four groups meet at an internal branch, two on each side, and they can be joined in three ways. The tree shows one. The table names the other two (new in 1.7), the more frequent first:

- **alt1_clade**, **alt2_clade**: the group of genomes that would stand in the tree in place of `clade`, one half of the clade joined with the clade's sister. For a branch at the root, where no side is the sister, the smaller side of the grouping is written.
- **alt1_quartet_support**, **alt2_quartet_support**: the share of gene-tree quartets for each. The three shares of a branch add up to 1.

Incomplete lineage sorting alone gives the two alternatives equal shares. A clear difference between them points to gene flow or hybridization between the groups the larger one joins, to old duplicates taken for orthologs, or to a polyploid given as one file. Radish in the Brassica run is an example: it sits beside the B genomes in 48% of quartets and beside the A and C genomes in 36%, while the grouping without radish, B with A and C, has 17%. PhyloWeave gives the shares and no test, because neighboring genes share their history and gene trees are not independent draws. The shares are ASTRAL-Pro's (`q2`, `q3`); which grouping each stands for was confirmed by counting the three groupings in the gene trees, on the four branches of the test runs where the two shares differ clearly. The columns are `NA` for a branch without shares from ASTRAL-Pro.

The tree is rooted on `--outgroup`. Without it the tree is midpoint-rooted, which is only a display choice, and the log says so.

Branch lengths are not years. See [Dating the tree](#dating-the-tree).

### Duplicated genes (`tree/duplicated_genes.tsv`)

For every gene tree that holds several genes of one genome, PhyloWeave records how those copies sit. The gene tree is read without a root, and only its branches with support of at least 0.95 are read.

| Column | Meaning |
|---|---|
| `gene_trees`, `with_copies` | Gene trees that hold the genome, and those that hold several of its genes. A gene tree needs four genes, so with three genomes only orthogroups with a duplicated gene have one |
| `together` | The copies form one group. They arose within the genome's own lineage: tandem duplicates, an autopolyploid, or a polyploid whose parents have no closer relative in the run |
| `apart_two_ancestries` | The copies sit apart and next to different genomes: they came from different ancestors |
| `apart_shared` | The copies sit apart and next to the same genomes: a duplication those genomes share, such as an older whole-genome duplication, or copies whose place the gene tree does not resolve |
| `apart_other` | Apart, in a way that is neither |
| `next_to`, `next_to_trees` | For `apart_two_ancestries`, the genomes most often closest to the copies, and in how many trees |

A genome with `apart_two_ancestries` in more than half of its gene trees is named in the log as an allopolyploid or hybrid given as one file, with the two relatives its copies most often sit next to. Where another such genome is the closest one, the closest genome with a single ancestry is named instead. Copies whose lineage has no relative in the run sit next to the outgroup in a tree without a root; with `--outgroup` they are reported as `no close relative`. ASTRAL-Pro still places the genome, but one tip cannot show two ancestries.

One gene per genome goes into the branch-length alignment. An orthogroup is used when no genome has copies that sit apart, so that paralogs are never compared. Copies that sit together count as one gene, the copy with the most aligned bases. A genome with two ancestries is the exception. It does not rule an orthogroup out, and it is represented only where its copies sit apart, by the copy that goes with its nearest relative in the species tree: the copy next to that relative in the gene tree, or the closest one by branch length where the gene tree does not show it. Its tip therefore stands for one ancestry, the one the log names.

### Subgenomes (`--subgenomes`)

The table (genome ID, sequence name, subgenome; tabs or spaces; `#` lines ignored) is applied before anything else: each listed genome is written as one FASTA per subgenome under `work/subgenomes/`, named `<genome>_<subgenome>`, and every later step treats these as separate genomes. The result is the same as giving the subgenomes as separate files. Sequences of a listed genome that are not in the table are left out, and the log counts them. A sequence name that is not in the genome stops the run.

**A suggested table** (`subgenomes_suggested.tsv`, new in 1.7). When a genome is reported as carrying two ancestries and the two relatives named for it are genomes of the run with one ancestry each, PhyloWeave writes the table. A subgenome is closer to the lineage it came from, so its genes have a lower Ks to that relative, and more of them pair with it: with the other relative a gene pairs only where its counterpart in the other subgenome is not the better match. A sequence goes with the relative that has the most syntenic gene pairs with it, if that relative also has the lower median Ks. A median counts from 30 gene pairs on, and the relative a sequence goes with needs that many. A sequence with fewer, or on which the two disagree, is left out of the table. `subgenomes_evidence.tsv` gives the gene pairs and the median Ks of every sequence to each relative. The log names both files. The subgenomes are named after the relatives; rename them in the third column as you like. To use the table, run again with `--subgenomes` and a new output directory.

The suggestion needs both parents, or close relatives of both, in the run. Without them nothing is written. It is made for two ancestries and has not been tried on a polyploid with three, where only the two relatives named can be told apart. Chromosomes that exchanged segments between subgenomes are placed whole, by the majority of their genes.

## 6. Duplicated genes (`duplicates/`)

Each genome is compared with itself. The search in section 1 keeps only near-best matches, so a protein leads to its gene and not to that gene's diverged copies; with proteins of the same species it finds almost none. The proteins are therefore aligned a second time, keeping matches that score at least half of the best (`-p 0.3 -N 9 --outn 9 --outs 0.5 --outc 0.5`). Genes found only in this search are named `<genome>_d000001` and appear in `duplicates/` only; genes already known keep their names and positions, and all other results come from the first search. The matches added here follow the rules of section 1: none joins two copies, and none keeps an intron that holds a whole gene, known or new. In `genomes.tsv`, `genes_compared_with_self` counts both, and the four kinds add up to it.

Two genes that carry the same protein are copies. Each gene gets the first kind that fits:

1. **syntenic**: it lies in a block of copies in the same order, found as in section 2. Two differences: a pair needs 70% of the best score of either gene, not 99%, because a genome can hold several rounds of duplication and 99% would keep only the youngest; and tandem copies count as one gene, so that two tandem arrays of one family are not a block. Proteins with more than eight copies are not used to find blocks.
2. **tandem**: a copy lies within 20 genes on the same chromosome.
3. **dispersed**: a copy lies anywhere else.
4. **single**: no copy was found.

| File | Holds |
|---|---|
| `<genome>.genes.tsv` | Every gene with its position, kind and syntenic copies |
| `<genome>.pairs.tsv` | Every syntenic pair with both positions, block, Ka and Ks |
| `<genome>.blocks.tsv` | Every block with its two regions, gene pairs and median Ks |

The median Ks of the blocks separates rounds of duplication better than single pairs do. In maize the blocks gather near 0.28 (the maize tetraploidy) and near 1.8 (older rounds), with few in between. These medians lie above the peak of the single pairs (0.17 in maize) because each block holds some fast genes; compare blocks with blocks, and use the peak for dates. In the circle drawn for each genome, blocks above twice the Ks of the main round are gray. If that limit is above Ks 2, as in the grasses, Ks cannot tell old blocks from older ones and all are colored.

PhyloWeave does not name a duplication event or fit a number of events to the Ks distribution. It does not say from one genome whether a polyploid is an auto- or an allopolyploid: that needs relatives, and [section 5](#duplicated-genes-treeduplicated_genestsv) uses them.

## 7. Nucleotide identity (`--identity`)

The syntenic regions of two genomes are aligned with minimap2 (`-x asm20`). An alignment counts only if it lies between the same syntenic genes in both genomes, so a transposon that aligns to a copy elsewhere is ignored. Identity is matches / (matches + mismatches + gaps), each gap counted once whatever its length, summed in windows along the first genome of the pair. The window is the genome size divided by 500, rounded down to 1, 2 or 5 × 10^k (minimum 10 kb).

Identity is measured on the bases that align. As genomes diverge, less of the non-coding sequence aligns and what remains is the conserved part, so identity is an upper bound on genome-wide similarity. `pairs.tsv` therefore reports the aligned share next to it. A stricter minimap2 preset would align less and report a higher identity (measured on a 9.7-Mb block of *Arabidopsis thaliana* chromosome 4 against *A. lyrata*: asm5 96.3% over 0.6 Mb, asm10 93.8% over 3.4 Mb, asm20 91.4% over 6.1 Mb), which is why the most permissive preset is used.

## 8. Chromosomes matched to the reference (`chromosomes.tsv`, `--standardize`)

The first genome you list is the reference. Every sequence of every other genome is matched to the reference chromosome that holds most of its syntenic gene partners. `chromosomes.tsv` reports, per sequence:

- `reference_sequence` and `match_share`: the matched reference chromosome and the share of the sequence's syntenic genes that lie on it. A fused or translocated chromosome has a share well below 1.
- `opposite_share`: the share of its syntenic bases, within blocks shared with that reference chromosome, that run in the opposite direction. Near 1 is a chromosome assembled the other way round; a value in between is a large inversion inside it. Inversions that stay inside a block (up to about 40 genes, see section 2) are not counted.
- `standard_name` and `reversed`: what `--standardize` does with it.

`--standardize` writes `standardized/<genome>.fa` (gzipped if the input was). A sequence is treated as a chromosome when it carries at least 1% of its genome's syntenic genes, the same rule that decides what is drawn. Each chromosome gets the name of its reference chromosome, is reverse-complemented when more than half of its syntenic bases run the other way, and is written in reference order. Two chromosomes that match the same reference chromosome (a fission, or the two copies in an unsplit polyploid) get `_a`, `_b` in their order along it. Every other sequence follows unchanged, under its own name, or as `<name>_unmatched` if a chromosome has just been given that name. Headers keep the old name (`>chr1 original=scaffold_12 reversed=yes`), soft-masking is kept, and your input files are never modified.

Standardizing is meant for genomes whose chromosomes correspond one-to-one to the reference, such as accessions of a species or close relatives. Between rearranged genomes every chromosome still gets its best match, and `match_share` says how good it is. A reversed chromosome has new coordinates (position p becomes length − 1 − p, counting from 0), so an existing annotation no longer fits it.

## 9. Microsynteny viewer (`microsynteny.html`)

`microsynteny.html` is written at the end of every run, and by `phyloweave view OUTDIR` for any finished run. It holds, compressed, the position, strand, kind and proteins of every gene, the coding exons (from `genes/<genome>.gff3`), every syntenic gene pair between genomes and within each genome with its Ks and block, and the tree. It holds no sequence. The page draws from these tables only, so what it shows is what the tables say. [How to use it](viewer.md)

`genes/<genome>.gff3` (new in 1.4) gives each gene as `gene`, `mRNA` and `CDS` lines, 1-based and inclusive as GFF3 requires. The `proteins` attribute lists the proteins that found the gene, best first. For a run made before 1.4, `phyloweave view` takes the gene models from the run's `work/` folder; if that is gone, genes are drawn without exons.

**The window.** A searched gene opens with 20 genes on each side. A typed region opens as typed and is marked; with fewer than 41 genes it is widened to 41, so the coordinates of one gene behave like its name.

**Rows.** For every gene in the window, the page looks up its syntenic partners in each genome. Partners on one sequence that lie within 20 genes of each other form a region (the chaining distance of section 2), and a region with at least 4 genes that match the window (the block size of section 2) becomes a row. A second kind of row comes from within the other genome: regions that hold syntenic duplicates of a row's genes (section 6) but that PhyloWeave did not pair with the top genome directly, as for an older duplication. Rows of a genome are ordered by the number of matching genes, and the first is shown. A row is turned when the order of its genes runs against the top row (negative covariance of gene ranks). Rows stay as chosen while panning and zooming; **Update rows** chooses them again.

**Which top-row gene a gene goes with.** Its syntenic partner among the top row's genes on screen; with several, the nearest to the middle. Without one, the partner of one of its own syntenic duplicates. This sets the gene's color (the color ramp runs over the stretch of the top row on screen, so it is rescaled by panning and zooming), and two genes in neighboring rows that go with the same top-row gene are joined by a faint ribbon. Strong ribbons are gene pairs straight from `synteny/` (two genomes) or `duplicates/` (one genome).

**Overlapping genes.** To scale, gene models that overlap on the sequence go on separate lines: the selected gene's copies and labeled genes first, then the others in order of start, each on the first line where it overlaps nothing. With genes evenly spaced, and in ticks, there is one line.

**Zoomed out.** When the top row shows more than 60 genes, most of them narrower than 1.4 pt, every row is drawn as ticks, one per gene, and the gene pairs of one block (`block` in the tables) are drawn as one band; pairs outside blocks are joined while they stay within 20 genes in both rows. A band takes the color of its middle gene pair; the selected gene keeps its own black ribbon on top of the bands. Both thresholds are drawing choices. A track with more than 300 features narrower than 0.5 pt on screen is drawn the same way: those features become thin marks, one per feature, with marks on the same spot drawn once.

**Tracks** are read in the browser. BED is taken as 0-based, half-open and GFF3 as 1-based, inclusive. A BED color of `0` or `0,0,0` is read as no color, since that is what tools write when none was set.

**View code.** The code holds the rows that are drawn, the settings and a mark of the run (its genome names and gene counts). A code made with another run is refused, and every part of a code is checked before it is used, since a code can arrive in a link.

**Figures.** PDF, SVG and PNG are made from one list of shapes, so they agree with each other and with the screen. The PDF uses the standard Helvetica faces, and Symbol for Greek letters, and embeds no font; a character these faces lack is written as `?` and reported on the page. Text is measured with Helvetica's published character widths, which Arial shares.

## Dating the tree

PhyloWeave reports divergence in substitutions, not in years. Years need one number the genomes do not hold: a substitution rate, or the known age of at least one split. With either, there are two routes.

**From Ks, one pair at a time.** Age = Ks / (2 × rate), with the rate in synonymous substitutions per site per year. A Ks of 0.14 at a rate of 7 × 10⁻⁹ is 10 million years. Use `ks_peak` in `pairs.tsv`, or `ks_median` when two genomes are so close that the peak is at zero. The peak of a genome's own duplicates (`duplicate_ks_peak` in `genomes.tsv`) dates a whole-genome duplication the same way. Gene copies begin to diverge in the ancestral population, before the species split, so recent splits come out somewhat too old.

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

**Choosing the split ages.** Take them from a published dated tree of the group, ideally one built from nuclear genes. Fix the deepest splits outside the clade you study, and compare the ages the dating gives the rest with those of the same source. Published ages differ between studies, mostly through their fossils, so a second published set shows how far your dates can move. An allopolyploid given as one file stands for one of its two ancestries, so its split from a relative dates that ancestry, not the species.

**Drawing it.** This writes `chronogram.pdf` and `chronogram.png`, with each split at its age, its interval as a bar and a diamond where you gave the age (a split with an interval of no width; `--dates` also marks splits given as a range):

```bash
python -m phyloweave.chronogram dated.timetree.nex -o chronogram --dates splits.tsv
```

**In the main figure.** Rerun the same `phyloweave` command with `--time-tree dated.timetree.nex`. Only the figures are redrawn. The main figure then shows the dated tree on a time axis, drawn as in the chronogram: each split at its age, its interval as a bar and a diamond where you gave the age. The axis reads million years ago, so give the ages in million years as above. Use the `.nex` file; the branch lengths in `dated.timetree.nwk` are in substitutions.

![The Brassica figure with a dated tree: splits at their ages, intervals as bars, a diamond at the age that was given](img/brassica_dated.png)

*The Brassica figure of the README drawn this way. The only age given is the example above, 25 million years for the split from* Arabidopsis *(diamond); all others follow from it. It shows what to expect, not a dating study: choose your own split ages.*

## Reruns

Each step writes its results once and reuses them when the same command is run again, so an interrupted run resumes and a genome can be added without redoing the others. Input files are recognized by their content: if a genome, the protein file or the `--subgenomes` table has changed since the output directory was made, PhyloWeave stops and asks for a new directory or `--force`, which starts over. A subgenome counts as changed when it holds other sequences than before. An output directory made with version 1.0 gets its tree built again; everything else in it is reused. One begun with an older version goes on building its genes without the rules of section 1 that came later (the cut in 1.5, the split in 1.6), so that everything in it rests on genes built the same way; the log says so, and `--force` or a new directory applies them. The tables and columns that are new in 1.7 (`proteins.tsv`, the median Ks of blocks, the other groupings of tree branches, the suggested `--subgenomes` table) and the gray pairs in the dotplots are added to an older run when its command is run again; they are read from what the run already holds, and nothing is computed again.

## Fixed settings

| Setting | Value | Reason |
|---|---|---|
| miniprot `--outs` | 0.95 | Report alignments scoring at least 95% of the protein's best, so near-equal copies (homeologs, recent duplicates) are found and diverged paralogs are not. |
| miniprot `--outc` | 0.5 | At least half of the protein must align. Drops fragments and single-domain hits. |
| miniprot `--outn` | 5 | One more than the copy limit below, so a protein at the limit is recognized as multi-copy and left out whole instead of being truncated. |
| miniprot `-I` | on | Maximum intron size scaled to genome size (miniprot's own rule), so alignments do not run across neighboring genes in compact genomes. |
| Copies per protein | 4 | Covers an octoploid given as one file. Proteins at more places are families or transposons. |
| Same-gene overlap | 50% | Majority rule: most of the shorter coding sequence lies inside the other. |
| Joined copies: second copy of the part on one side of the intron | ≥ 50% of it, found inside the intron | Majority rule, as for the two limits around it. |
| Joined copies: each of the two alignments that replace the joined one | ≥ 50% of the protein; together a higher score | The filter every alignment passes (`--outc`). The score has no margin to choose: two genes are the better reading when they explain more than one. |
| Joined copies: miniprot `-k` | 5 | Seed length for stretches of a few kb. The default, 6, is made for whole genomes and takes ten times as long here; with 5, about 7% more joined copies were found in *B. rapa* and *B. oleracea*, as often confirmed by the annotation. |
| Intron that holds a whole other gene | cut there; the kept part covers ≥ 50% of the protein | Nine in ten such introns in *B. rapa* are absent from its public annotation (see Checks). The kept part passes the same filter as every alignment (`--outc`). |
| Score of a cut alignment | scaled by the share of its identical residues that is kept | A heuristic: miniprot's score cannot be divided between the parts. It only ranks the alignments of one gene. |
| Compared residues | ≥ 30 | Below that an identity is not meaningful. |
| Reciprocal-best margin | 0.99 | The conventional C-score. |
| Chaining distance, block size | 20 genes, 4 pairs | MCScan defaults. |
| Aligned codons for Ks and trees | ≥ 50 | Shorter alignments give unstable estimates. |
| Orthogroup occupancy | ≥ 50% of genomes, ≥ 4 | Majority rule; four is the smallest informative gene tree. |
| Genes per genome in a tree orthogroup | ≤ 4 | The copy limit above. |
| Genome reported as having two ancestries | > 50% of its gene trees | Majority rule. |
| Suggested `--subgenomes` table: sequence placed | with the relative that has the most gene pairs, at least 30, and the lower median Ks | Two lines of evidence that must agree. 30 is the number a Ks peak needs; a relative with fewer pairs has no median to set against it. No margin is asked of either: the evidence table gives both. |
| Gene-tree branches read for duplicated genes | support ≥ 0.95 | The conventional level. Closely related genomes are joined in a random order in many gene trees. |
| Duplicated genes: miniprot `--outs` | 0.5 | Majority rule: at least half of the protein's best score. The limit on rough matches (`-p 0.3`) lies below it, so that it decides. |
| Duplicated genes: score margin | 0.7 | The usual C-score when several rounds of duplication are wanted. |
| Duplicated genes: copies per protein | 8 | Three rounds of genome doubling. |
| Ks peak | Ks ≤ 2, ≥ 30 pairs | Above 2 it is saturated; fewer pairs give a ragged distribution. |
| Circle: older blocks in gray | > 2 × the main round, if that is at most Ks 2 | A drawing choice, made where the rounds lie apart in maize, *Brassica* and *Arabidopsis*. All blocks are in the table. |
| Gene-tree model | GTR+G | One general model. Model selection per gene costs far more than it changes in a summary tree. |
| minimap2 preset (`--identity`) | `asm20` | The most permissive assembly preset (see section 7). |
| Genomes aligned at once | as many as fit in 80% of free memory, at 14 bytes per genome base each | miniprot keeps an index of the whole genome in memory (measured: 12.9 bytes per base on a 4.4-Gb genome). |
| Figures: sequences drawn | ≥ 1% of a genome's syntenic genes, at most 40 | Keeps unplaced scaffolds out of the picture. All sequences stay in the tables. |
| `--standardize`: sequences renamed | ≥ 1% of a genome's syntenic genes | The same rule: a chromosome, not a stray scaffold. |
| `--standardize`: reversed | > 50% of syntenic bases run the other way | Majority rule. |
| Viewer: genes beside a searched gene | 20 on each side | The chaining distance: far enough to see the block the gene sits in. |
| Viewer: a region becomes a row | partners within 20 genes, ≥ 4 matching genes | The chaining distance and block size above. |
| Viewer: ticks and bands | > 60 genes in the top row, most under 1.4 pt wide | A drawing choice: below that width an arrow no longer shows its direction. |
| Viewer: track features as marks | > 300 features under 0.5 pt wide | A drawing choice: below that width a feature is thinner than the thinnest line that prints. |

## Checks and run times

| Check | Result |
|---|---|
| Genes: *A. thaliana* proteins placed on the *A. thaliana* genome, against the TAIR10 annotation | 99.1% of 27,444 genes at the annotated place and strand; 95.5% with the exact coding span |
| Genes: *A. thaliana* proteins on *B. rapa* and *B. oleracea* (Ks to *A. thaliana* 0.39 at the peak), against the coding genes of the public annotations of the same assemblies (RefSeq GCF_000309985.3 and GCF_000695525.1) | 29,305 of 40,793 (71.8%) and 66.9% of 42,414 annotated genes have a PhyloWeave gene on the same strand that shares at least half of the shorter coding sequence; 86.4% and 81.1% counting genes found only by the wider search of section 6. Of PhyloWeave's genes, 96.4% and 95.0% match an annotated gene |
| Genes: joined copies that were split, against the public annotations of the same *B. rapa* and *B. oleracea* assemblies (RefSeq GCF_000309985.3 and GCF_000695525.1) | The gene now agrees better in 220 of 270 and 236 of 338, worse in 25 and 51; at least 95% of its coding bases match in 121 and 135, before in 3 and 1 |
| Genes: introns of at least 2 kb that hold a whole other gene, before the cut of section 1, against the public annotation of the same *B. rapa* assembly (RefSeq GCF_000309985.3) | 15 of 161 are in the annotation, against 582 of 1,012 that hold none |
| Synteny: against MCScan (JCVI) on 26 genome pairs from plants, a fungus, fish and oyster | Same gene pairs (98.7% of PhyloWeave's pairs are also MCScan's) in fewer, longer blocks: 53 vs 77 blocks per pair, spanning 97.0% vs 94.5% of the genome (medians) |
| Tree: 9 Brassica genomes and subgenomes, radish, Arabidopsis | A, B and C genomes each form one group, and every subgenome sits with its diploid parent. All branches have support 1.0 |
| Tree: 8 grasses (two each of *Oryza*, *Brachypodium* and *Poa*, plus *Digitaria* and *Saccharum*) | The accepted grass tree. All branches have support 1.0 |
| Polyploids given as one file: *Brassica napus*, *B. juncea*, *B. carinata*, *Poa annua* and *Aegilops geniculata* (8.6 Gb), each with its diploid parents | All five reported as allopolyploids, with the right two parents named. Their gene copies sit next to different genomes in 56 to 96% of gene trees, against at most 4% in every other genome. *B. napus* is in 19,309 gene trees, 17,199 of them with two or more of its genes |
| Duplicated genes: against MCScan (JCVI) on *A. thaliana* and *B. rapa*, each against itself | 88 and 94% of MCScan's pairs lie in PhyloWeave's blocks; 92 and 89% the other way round |
| Duplicated genes: the same two genomes with their gene order shuffled (5 times) | 1 to 2 blocks on average, against 107 and 551 in the real order |
| Duplicated genes: 8 grasses | Every genome peaks at Ks 0.84 to 0.97, above every split between them (0.60 at most), as expected of the [genome duplication older than the cereals](https://doi.org/10.1073/pnas.0307901101) |
| Duplicated genes: 9 Brassica genomes and subgenomes, and radish | All peak at Ks 0.31 to 0.33: one shared event, older than the splits among them (0.18 at most) and younger than their split from Arabidopsis (0.39) |
| Suggested `--subgenomes` table: the same five polyploids, whose chromosome names give the subgenome | All 82 chromosomes placed, each with the right parent (19, 18, 17, 14 and 14). Median Ks to the right parent 0.000 to 0.030, to the other 0.054 to 0.187; 67 to 94% of a chromosome's gene pairs are with the right parent |
| Tree: the two other groupings of a branch, against counts of the three groupings in the gene trees themselves | The same grouping is the more frequent one on all four branches where the two shares differ clearly (three in the Brassica run, one in *Poa*) |
| `--subgenomes`: *B. napus* divided by a table, against its A and C subgenomes given as two files | Identical genes, gene pairs, orthogroups, Ks and tree |
| Ks: against ParaAT + KaKs_Calculator on 6 Arabidopsis pairs | Medians agree within 0.001 |
| Viewer: *FLC* region of the 11 Brassica genomes, every copy open (51 rows), against the run's tables | The 1,178 genes and 134 direct ribbons drawn are exactly the genes and gene pairs in the tables |

The checks on split copies and those on the 11 Brassica genomes (tree, Ks, viewer) were measured with version 1.6, as were the genes found with proteins of another genus; the suggested table and the other groupings with 1.7, on the tables of earlier runs; the two other checks on genes with 1.5; and the rest before either rule of section 1 existed.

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

## Known limits

- **The protein set decides what can be found.** A gene with no homolog among the proteins is invisible. Proteins from the same family or order work well; a distant reference still gives the tree and the blocks but fewer genes. With proteins of another genus of the same family, about 70% of the genes in a genome's own annotation were found (see Checks). About half of the others are copies that only the wider search of section 6 finds; the rest were found by neither search.
- **Polyploids given as one file.** The genome is one row in the figure and one tip in the tree. For an allopolyploid that tip shows one of its two ancestries, and its branch length rests on the genes kept in two copies. Such a tip also pulls its parent lineages toward each other: with the three Brassica allotetraploids given as one file each, radish moved from beside the B genomes to outside all Brassica genomes, on a branch of nearly zero length. When the tree matters, split the polyploid. An allopolyploid that has lost most of its duplicates is not recognized as one and is treated like a diploid. Genes with more than four copies in a genome are left out, so an octoploid is the limit.
- **Genes are not an annotation.** The gene models are protein alignments: no UTRs, no alternative isoforms, no genes absent from the protein set. A gene with another gene inside one of its introns is cut short or lost (section 1). Long introns that hold no gene are kept as aligned, and many are not real: in *B. rapa* only 18 of the 54 longer than 10 kb are in the public annotation (of 102 before copies were split).
- **Fragmented assemblies.** Blocks cannot span contig breaks, and a contig with fewer than four syntenic genes carries no block.
- **Deep divergence.** Ks above about 2 is saturated, and fourfold sites saturate in the same range, so long branches are underestimated.
- **The viewer shows PhyloWeave's tables.** It does not read genomes, read alignments or signal tracks, and it draws no sequence identity between genes.
- **Scale tested.** Up to 11 genomes in one run, and genomes up to 8.6 Gb, on Linux. Every pair of genomes is compared, so the work grows with the square of the number of genomes.

## Not included

Things PhyloWeave leaves to you or to other tools:

- **Dates.** PhyloWeave does not date the tree. [Dating the tree](#dating-the-tree) shows how, and how to draw the result.
- **Getting the genomes.** PhyloWeave starts from FASTA files on disk. It does not download assemblies or choose among several assemblies of a species.
- **Converting annotations.** `--standardize` rewrites the genome sequences only. A GFF or BED that belongs to a reversed chromosome is not converted.
- **Hand-set figure layout.** Which sequences are drawn, and their order and direction, are chosen automatically, and the rows follow the tree. To leave a sequence out, remove it from the FASTA. The PDFs are vector files with editable text for final touches.
- **BUSCO.** Genes come only from the proteins given with `-p`. No BUSCO gene set is used and no completeness score is reported.
- **Assigning chromosomes to subgenomes without the parents.** PhyloWeave suggests the `--subgenomes` table only for an allopolyploid whose two parents, or close relatives of them, are in the run. Otherwise the assignment comes from you.
- **Every copy of a gene between two genomes.** Each gene is paired with its best syntenic match (section 2). Orthogroups that hold all copies of an old duplication, and blocks labeled as older than the split, are not made.
- **A list of rearrangements.** Inverted and translocated blocks are in the tables, but a block boundary can also come from the assembly or the chaining: of 54 inverted regions against *B. rapa* found in three assemblies of the C genome, 15 were in all three.
- **Other kinds of tree.** One method is used. For a concatenation tree, the neutral sites are in `tree/fourfold_sites.fa` (one row per genome) and the codon alignments in `tree/alignments/` (one row per gene, so a genome can have several).
- **Options for the fixed settings.** The values in the table above cannot be changed from the command line.
