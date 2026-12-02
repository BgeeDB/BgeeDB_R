# PCA of the expression of one-to-one orthologs during development, from the Kaessmann 2019 data.
# Run this script from its folder. The first run is long: it downloads 1,890 RNA-Seq libraries.

source("functions.R")

# Parameters --------------------------------------------------------------------------------------

bgeeRelease <- NULL  # e.g. "15.2". NULL: the latest release
outputPath <- "kaessmann_2019"

# Experiment of each species
experiments <- c("9031" = "ERP108704", "9986" = "ERP108867", "10090" = "ERP108893", "10116" = "ERP108920",
                 "9544" = "ERP108988", "9606" = "ERP109002", "13616" = "ERP109071")

# The opossum is used to select the orthologs, but has too many missing values for the PCA
speciesNotInPca <- "13616"

# Developmental stages compared: one PCA per stage
stages <- c("embryo stage" = "UBERON:0000068", "post-embryonic stage" = "UBERON:0000092")

# Precise organs replaced with more general ones
organMapping <- data.frame(
  from = c("UBERON:0000080", "UBERON:0000082", "UBERON:0001890", "UBERON:0002028"),
  id = c("UBERON:0002113", "UBERON:0002113", "UBERON:0000955", "UBERON:0000955"),
  name = c("kidney", "kidney", "brain", "brain"))

colours <- c("black", "grey50", "orange", "forestgreen", "red", "purple", "blue")

# Data --------------------------------------------------------------------------------------------

dir.create(outputPath, recursive = TRUE, showWarnings = FALSE)

orthologs <- listOrthologs(names(experiments), bgeeRelease = bgeeRelease, downloadPath = outputPath)
writeTsv(orthologs, file.path(outputPath, "orthologs.tsv"))

expression <- readOrCompute(
  file.path(outputPath, "expression.Rds"),
  retrieveOrthologsExpression(orthologs, experimentIds = experiments, speciesIds = names(experiments),
                              bgeeRelease = bgeeRelease, downloadPath = outputPath))
stageMapping <- readOrCompute(
  file.path(outputPath, "stage_mapping.Rds"),
  findStageMapping(expression, stages, bgeeRelease = bgeeRelease, downloadPath = outputPath))

expression <- remapTerms(expression, stageMapping, type = "devStage")
expression <- remapTerms(expression, organMapping, type = "anatEntity")

# Table that can be used directly for the PCA
pcaTable <- buildPcaTable(expression[!expression$Species.ID %in% speciesNotInPca, ])
writeTsv(pcaTable, file.path(outputPath, "pca_dataset.tsv"))

# PCA ---------------------------------------------------------------------------------------------

for (stage in names(stages)) {
  stageTable <- pcaTable[pcaTable$devStageName == stage, ]
  pca <- runPca(stageTable)
  for (colourBy in c("speciesId", "anatEntityName")) {
    fileName <- paste0("pca_", gsub("[^A-Za-z]+", "_", stage), "_", colourBy, ".png")
    ggsave(file.path(outputPath, fileName), plotPca(pca, stageTable, colourBy, colours),
           width = 7, height = 5)
  }
}
