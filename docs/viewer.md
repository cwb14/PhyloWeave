# The microsynteny viewer

Every run writes `microsynteny.html`: one file that holds the genes, syntenic gene pairs, Ks and tree of the run. Open it in a browser by double-clicking it. It needs no server and no internet, so it can be mailed to a collaborator or attached to a paper.

![The page, showing the FLC region of Arabidopsis and three Brassica genomes](img/microsynteny.png)

## Find

Type one of these into the box and press Enter.

| You type | You get |
|---|---|
| A PhyloWeave gene, `Brapa_g003287` | That gene with 20 genes on each side |
| A protein of your `-p` file, `AT5G10140` | The gene of the top genome that this protein found. Other genes it found there are offered as buttons |
| A region, `chr5:3,170,000-3,180,000` | The region, marked by a pale band. A region with fewer than 41 genes is widened to 41 |
| The name of a feature in one of [your tracks](#your-tracks) | That feature, marked the same way |

**Top genome** is the genome searched for protein and sequence names, and the first row of the figure. A gene of any genome can be typed whatever the top genome is. Choosing another top genome redraws the figure with that genome's matching region on top.

A link can open the file on a search: `microsynteny.html#find=AT5G10140`.

## Rows

Each genome is drawn as one row: its region with the most genes matching the top row. Genomes follow the species tree.

- `+2 copies` opens the other matching regions of that genome (homeologs, older duplicates). The arrows beside a copy move it up or down, `×` takes it out of the figure. In a run of one genome the copies start open.
- `⇄` turns a row around. A row that runs opposite to the top row is turned for you and marked `◄`.
- Untick a genome to leave it out. Click a fork of the tree to flip it; the top genome stays on top.
- Click a gene to select it: the rows line up on its copies and the line under the figure gives its name, proteins, position, kind, Ks and number of copies per genome. Double-click a gene to search it, which puts its genome on top.
- Drag to pan. When you let go, the rows are chosen again for what the top row now shows, as a search there would choose them, so you can follow a chromosome from one syntenic region to the next. Rows you turned, moved or took out stay that way.
- Zoom with the buttons or Ctrl/⌘ and the mouse wheel. Zooming keeps the rows. **Update rows** chooses them afresh for what is on screen and brings back rows you took out. **Reset** returns to the place last searched or updated.
- Without a selected gene on screen, each row is placed so that its typical (median) match lies right under its partner in the top row.

Gene models that overlap on the sequence are drawn on separate lines under the row's line, so none hides another; the selected gene stays on the row's line. Zoomed in, genes show their coding exons. Zoomed out far enough, every gene is a tick and every syntenic block is one band, so a whole chromosome can be viewed. The whole figure switches at once, when the top row shows more than 60 genes too narrow for arrows.

## Reading the figure

- **Gene color.** *Order in the top row* gives each top-row gene a color along a ramp that runs from the left to the right edge of the top row as shown, and every gene in the other rows the color of the top-row gene it goes with. Genes paired with each other in the lower rows but with no gene of the top row are violet, light to dark along the highest row that has them. Gray genes have no partner on the page. *Ks to the top row* and *Kind of duplicate* (syntenic, tandem, dispersed, single) are the other choices.
- **Black** is the selected gene and its copies.
- **Genes named `_d`** (`Brapa_d000123`) were found only when a genome was compared with itself, in the duplicated-genes step. They have copies in their own genome (open them with `+1 copy`) and no partner in another genome, so no ribbon leads from them to another genome. The line under the figure says so and names the copies.
- **Ribbons** join genes in neighboring rows. A strong ribbon is a gene pair in PhyloWeave's tables. A faint ribbon joins two genes that PhyloWeave did not pair with each other but that both go with the same gene of the top row.
- **A crossed ribbon** joins two genes that point in opposite directions as drawn, so the gene is inverted in one of the two rows.
- **The line of a row** runs as far as its sequence does, so a row that stops short of the edge has reached the end of its chromosome or contig.
- **Spacing.** *To scale* draws all rows at one scale (see the scale bar). *Gene order* gives every gene the same width, which helps where gene density differs between genomes.

## Your tracks

Drop a BED or GFF3 file on the page, plain, gzipped or bgzipped (or use **Add a BED or GFF3 file**). The track is drawn under the genes of every row of its genome.

- The track goes to the genome that has its sequence names. If several genomes do, the page asks which.
- Overlapping features are stacked, never merged. Features with a strand are arrows. Zoomed out, when hundreds of features are too narrow to tell apart, each is a thin mark.
- **BED**: columns 1 to 3 are needed. Name (4), strand (6), color (9) and blocks (10 to 12) are used when present.
- **GFF3**: lines joined by `Parent` are one feature, so a gene with its mRNA and CDS lines is drawn as one gene model. Features are colored by type (column 3) when the file has several types. GTF is not read; `gffread` or AGAT converts it.
- Feature names (BED column 4; GFF3 `ID` and `Name`) can be typed into Find. This is how to search by the gene names of your own annotation.
- Each track can be renamed, recolored or hidden in the side panel, and a dropped track removed.

A dropped track lasts until the page is closed. To keep tracks in the file, build it with them:

```bash
phyloweave view results --track Brapa:Transposons=brapa_te.gff3 --track Brapa:QTL=qtl.bed
```

## Save the figure

**PDF**, **SVG** and **PNG** save what the figure shows, without the page around it.

- Width is 89, 120 or 180 mm (one column, one and a half, two). Text is 6 to 8 pt at that width.
- PDF and SVG are vector files with editable text (Helvetica/Arial). PNG is 300 dpi.
- The PDF uses the fonts every PDF reader has and embeds none. It writes Western European and Greek letters; any other character (♀, for example) becomes `?` there, and the page says so. SVG and PNG keep every character.
- A gene can be given a label and its own color (**Selected gene**).

**View code.** The line starting with `pw1:` in the side panel records everything about the current view (about 700 characters for the figure above). Paste it back and press **Redraw from code** to get the same figure again from the same file, or open the file as `microsynteny.html#code=pw1:...`. The code is also stored inside the saved PDF (document properties, Subject) and SVG. Tracks dropped on the page are not part of the code.

## Coordinates

The page shows and takes regions as IGV and samtools do: counted from 1, both ends included. PhyloWeave's tables are 0-based, half-open (BED), so the gene at `1000 1600` in a table is `1,001-1,600` on the page. BED tracks are read as 0-based, half-open and GFF3 tracks as 1-based, inclusive.

## Make or remake the file

```bash
phyloweave view results                         # writes results/microsynteny.html
phyloweave view results -o flc.html --genomes Athaliana,Brapa,Boleracea
```

- Works on any finished run, including runs made before version 1.4.
- `--track GENOME:LABEL=FILE` stores a BED or GFF3 track in the file (repeatable).
- `--genomes A,B,C` keeps only those genomes, for a smaller file.
- `--names names.tsv` changes the display names.

## Size and speed

| Run | Genes | Gene pairs | Build | File | Opens in |
|---|---|---|---|---|---|
| Bundled example (4 genomes) | 996 | 1,365 | under 1 s | 0.2 MB | 0.2 s |
| Maize alone | 37,240 | 8,088 | 2 s | 1.8 MB | 0.3 s |
| 4 Aegilops genomes | 92,482 | 88,185 | 5 s | 4.3 MB | 0.5 s |
| 11 Brassica genomes | 418,258 | 1,559,541 | 30 s | 29 MB | 2 s |

Times are for Chrome on one core. In the Brassica file a 3-Mb view (6,700 genes in 11 rows) and a whole chromosome (32,000 genes) also open in about 2 s.

A dropped GFF3 of 100,000 features (11 MB) is ready in under 1 s, and one of 1 million features (108 MB) in 9 s, using about 1 GB of memory.

**Checked against the tables.** For *FLC* in the Brassica run with every copy open (52 rows), the 1,214 genes and 143 strong ribbons drawn are exactly the genes and gene pairs that the run's tables hold for those regions.

## Limits

- The file opens a finished PhyloWeave run only. It does not read genomes, alignments (BAM) or signal tracks (bedGraph, bigWig).
- Genes are PhyloWeave's protein alignments: coding exons only.
- Rows are regions with at least 4 genes matching the top row. A lone copy elsewhere is counted in the line under the figure but gets no row.
- Zoomed out, single genes cannot be clicked. Zoom in first.
- Tracks beyond about a million features make the page slow. Cut the file to the chromosomes you need.
- The file grows with the number of gene pairs, so with the square of the number of genomes. Use `--genomes` for a subset.
- A browser from mid-2023 or later (Chrome, Edge, Firefox, Safari). The page was tested in Chrome.

How rows and ribbons are chosen: [methods](methods.md#9-microsynteny-viewer-microsyntenyhtml).
