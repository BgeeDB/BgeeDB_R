# Biodiversity genomics course

Compare the expression of orthologous genes between species, with the bulk RNA-Seq data of Bgee.

| File | Content |
|---|---|
| `functions.R` | Functions that can be used with any species and experiment of Bgee |
| `kaessmann_2019.R` | One-to-one orthologs in embryonic and post-embryonic stages |
| `phylofish.R` | One-to-one orthologs of fishes, and one-to-two orthologs of the spotted gar and the zebrafish |

## Installation

BgeeDB 2.32 or later is needed. Install it from Bioconductor, not from this branch:

```r
install.packages(c("BiocManager", "ggplot2"))
BiocManager::install("BgeeDB")
```

## Run an analysis

The parameters are at the top of each script. Run the script from this folder:

```bash
Rscript kaessmann_2019.R
```

The data, tables and plots are saved in the folder `outputPath`. The expression data are saved in an
RDS file, and are not retrieved again at the next run. **After a change of release, species or
experiments, use a new `outputPath`, or delete the RDS files.**

By default, the latest Bgee release is used, so the results can change after a new release.
Set `bgeeRelease` to always use the same one.

## Use other data

```r
source("functions.R")

# One-to-one orthologs of human, mouse and opossum, and their expression in one experiment
orthologs <- listOrthologs(c(9606, 10090, 13616))
expression <- retrieveOrthologsExpression(orthologs, experimentIds = "GSE30352")

pcaTable <- buildPcaTable(expression)
pca <- runPca(pcaTable)
plotPca(pca, pcaTable, colourBy = "anatEntityName")
```

`experimentIds` can contain several experiments, e.g. one per species. For one-to-many orthologs, use
`listOrthologs()` with a reference species, then `formatOrthologsOneToN()`. To group organs or
developmental stages, use `remapTerms()` as in `kaessmann_2019.R`.
