# PCA of the expression of fish orthologs, from the PhyloFish data:
# one-to-one orthologs of several species, then one-to-two orthologs of the spotted gar and the zebrafish.
# Run this script from its folder. The first run downloads the data.

source("functions.R")

# Parameters --------------------------------------------------------------------------------------

bgeeRelease <- NULL  # e.g. "15.2". NULL: the latest release
outputPath <- "phylofish"

# Experiment of each species
experiments <- c("7918" = "SRP044782", "7955" = "SRP044781", "8090" = "SRP044784", "7936" = "SRP045099",
                 "7994" = "SRP058863", "8049" = "SRP058865")

# Species used to select the one-to-one orthologs, but not in the PCA
speciesNotInPca <- "8010"

# Species compared with the one-to-two orthologs
referenceSpecies <- "7918"
duplicatedSpecies <- "7955"

organs <- c("brain", "testis", "heart", "intestine")

dir.create(outputPath, recursive = TRUE, showWarnings = FALSE)

# Retrieve the expression of the orthologs, then run and plot the PCA on the selected organs
analyseOrthologs <- function(orthologs, speciesIds, name) {
  expression <- readOrCompute(
    file.path(outputPath, paste0("expression_", name, ".Rds")),
    retrieveOrthologsExpression(orthologs, experimentIds = experiments[speciesIds], speciesIds = speciesIds,
                                bgeeRelease = bgeeRelease, downloadPath = outputPath))
  pcaTable <- buildPcaTable(expression)
  pcaTable <- pcaTable[pcaTable$anatEntityName %in% organs, ]
  pca <- runPca(pcaTable)
  for (colourBy in c("speciesId", "anatEntityName")) {
    ggsave(file.path(outputPath, paste0("pca_", name, "_", colourBy, ".png")),
           plotPca(pca, pcaTable, colourBy), width = 7, height = 5)
  }
}

# One-to-one orthologs ----------------------------------------------------------------------------

oneToOne <- listOrthologs(c(names(experiments), speciesNotInPca), bgeeRelease = bgeeRelease,
                          downloadPath = outputPath)
analyseOrthologs(oneToOne, names(experiments), "one_to_one")

# One-to-two orthologs ----------------------------------------------------------------------------

oneToMany <- listOrthologs(duplicatedSpecies, referenceSpecies = referenceSpecies,
                           bgeeRelease = bgeeRelease, downloadPath = outputPath)
oneToTwo <- formatOrthologsOneToN(oneToMany, n = 2, referenceSpecies = referenceSpecies,
                                  geneDuplicatedSpecies = duplicatedSpecies)
analyseOrthologs(oneToTwo, c(referenceSpecies, duplicatedSpecies), "one_to_two")
