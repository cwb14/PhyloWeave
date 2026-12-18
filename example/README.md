# Example data

About 1 Mb of *Arabidopsis thaliana* chromosome 4 and the syntenic regions of three relatives, cut from public assemblies (coordinates are 1-based, inclusive):

| File | Source | Region |
|---|---|---|
| `genomes/Arabidopsis_thaliana.fa.gz` | TAIR10, GCF_000001735.4 | NC_003075.7:10,000,001-11,000,000 |
| `genomes/Arabidopsis_lyrata.fa.gz` | *A. lyrata* subsp. *petraea*, GCA_058226145.1 | CM177679.1:10,611,133-11,904,234 |
| `genomes/Arabidopsis_halleri.fa.gz` | *A. halleri* subsp. *gemmifera*, GCA_058226135.1 | CM177687.1:4,140,236-5,620,199 |
| `genomes/Arabidopsis_arenosa.fa.gz` | *A. arenosa*, GCA_026151155.1 | CM047423.1:8,614,859-9,684,166 |

`proteins.faa.gz` holds the 257 TAIR10 proteins (one per gene) encoded in the *A. thaliana* region.

```bash
phyloweave -g example/genomes/*.fa.gz -p example/proteins.faa.gz -o example_out --outgroup Arabidopsis_thaliana --identity
```

Expected: about 225 to 235 syntenic gene pairs per genome pair, in one block, median Ks near 0.14 between *A. thaliana* and the others and near 0.07 among the other three, and the tree `(A. thaliana, (A. arenosa, (A. halleri, A. lyrata)))`.

Then open `example_out/microsynteny.html` in a browser and search `AT4G18960` (*AGAMOUS*) to see the gene and its neighbors in all four genomes.
