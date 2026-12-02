# Compare the expression of orthologous genes between species with Bgee:
# retrieve the orthologs and their RNA-Seq expression, then run a PCA.
# Packages needed: BgeeDB (2.32 or later) and ggplot2. See README.md for an example.

library(BgeeDB)
library(ggplot2)

# Orthologs ---------------------------------------------------------------------------------------

#' Download the orthologs of a Bgee release. Files already downloaded are used again.
#'
#' @param bgeeRelease   Bgee release, e.g. "15.2". NULL: files of the "current" folder of the FTP.
#' @param downloadPath  Folder where the files are saved. Created if needed.
#' @return              The paths of the CSV files, one per pair of species.
downloadOrthologs <- function(bgeeRelease = NULL, downloadPath = getwd()) {
  release <- if (is.null(bgeeRelease)) "current" else paste0("bgee_v", gsub(".", "_", bgeeRelease, fixed = TRUE))
  orthologsPath <- file.path(downloadPath, paste0("orthologs_", release))
  listFiles <- function() {
    list.files(orthologsPath, pattern = "orthologs_.*\\.csv$", full.names = TRUE, recursive = TRUE)
  }

  if (length(listFiles()) == 0) {
    url <- paste0("https://www.bgee.org/ftp/", release, "/homologous_genes/OMA_orthologs.zip")
    archive <- tempfile(fileext = ".zip")
    # The default limit of 60 seconds can be too short for this file
    oldOptions <- options(timeout = max(3600, getOption("timeout")))
    on.exit({
      options(oldOptions)
      unlink(archive)
    })
    utils::download.file(url, destfile = archive, mode = "wb")
    dir.create(orthologsPath, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(archive, exdir = orthologsPath)
    if (length(listFiles()) == 0) {
      stop("No ortholog file found in ", url)
    }
  }
  listFiles()
}

#' List the orthologous genes shared by several species.
#'
#' Without reference species, only the one-to-one orthologs are returned. With a reference species,
#' a gene of this species can have several orthologs in each of the other species, but not the reverse.
#'
#' @param speciesIds        NCBI IDs of the species.
#' @param referenceSpecies  NCBI ID of the reference species, or NULL.
#' @param onlyOneToMany     Keep only the genes of the reference species with several orthologs
#'                          in each of the other species. Needs a reference species.
#' @param files             Ortholog files, one per pair of species. The first two numbers in the name
#'                          of a file are the species IDs, in the order of its first two columns.
#' @inheritParams downloadOrthologs
#' @return                  A data.frame with one column of gene IDs per species. The first column is
#'                          the reference species, if any.
listOrthologs <- function(speciesIds, referenceSpecies = NULL, onlyOneToMany = FALSE,
                          bgeeRelease = NULL, downloadPath = getwd(),
                          files = downloadOrthologs(bgeeRelease, downloadPath)) {
  speciesIds <- setdiff(as.character(speciesIds), as.character(referenceSpecies))
  allSpecies <- c(as.character(referenceSpecies), speciesIds)
  if (length(allSpecies) < 2) {
    stop("At least two species are needed")
  }
  if (length(referenceSpecies) > 1) {
    stop("Only one reference species can be used")
  }
  if (onlyOneToMany && is.null(referenceSpecies)) {
    stop("A reference species is needed to retrieve only the one-to-many orthologs")
  }

  pairs <- lapply(basename(files), function(name) {
    regmatches(name, gregexpr("[0-9]+", name))[[1]][1:2]
  })
  selected <- vapply(pairs, function(pair) {
    all(pair %in% allSpecies) && (is.null(referenceSpecies) || as.character(referenceSpecies) %in% pair)
  }, logical(1))
  files <- files[selected]
  pairs <- pairs[selected]
  missingSpecies <- setdiff(allSpecies, unlist(pairs))
  if (length(missingSpecies) > 0) {
    stop("No ortholog file links these species to the other ones: ", paste(missingSpecies, collapse = ", "))
  }

  orthologs <- NULL
  while (length(files) > 0) {
    # Each pair is merged through the species it shares with the previous pairs
    i <- if (is.null(orthologs)) 1L else {
      which(vapply(pairs, function(pair) any(pair %in% names(orthologs)), logical(1)))[1]
    }
    if (is.na(i)) {
      stop("These species have no orthologs in common with the others: ",
           paste(setdiff(allSpecies, names(orthologs)), collapse = ", "))
    }
    newOrthologs <- readOrthologs(files[i], pairs[[i]], referenceSpecies, onlyOneToMany)
    orthologs <- if (is.null(orthologs)) newOrthologs else {
      merge(orthologs, newOrthologs, by = intersect(names(newOrthologs), names(orthologs)))
    }
    files <- files[-i]
    pairs <- pairs[-i]
  }
  orthologs
}

# Read the orthologs of two species. See listOrthologs() for the genes kept.
readOrthologs <- function(file, species, referenceSpecies = NULL, onlyOneToMany = FALSE) {
  isDuplicated <- function(x) x %in% x[duplicated(x)]

  orthologs <- utils::read.table(file, header = TRUE, sep = ",", quote = "", colClasses = "character")[, 1:2]
  names(orthologs) <- species
  if (is.null(referenceSpecies)) {
    return(orthologs[!isDuplicated(orthologs[[1]]) & !isDuplicated(orthologs[[2]]), ])
  }
  orthologs <- orthologs[, c(as.character(referenceSpecies), setdiff(species, referenceSpecies))]
  orthologs <- orthologs[!isDuplicated(orthologs[[2]]), ]
  if (onlyOneToMany) {
    orthologs <- orthologs[isDuplicated(orthologs[[1]]), ]
  }
  orthologs
}

#' Keep the genes of the reference species with exactly n orthologs in each of the other species.
#'
#' @param orthologs              Result of listOrthologs() with a reference species.
#' @param n                      Number of orthologs.
#' @param referenceSpecies       NCBI ID of the reference species.
#' @param geneDuplicatedSpecies  NCBI IDs of the species with n orthologs.
#' @return                       A data.frame with one row per gene of the reference species, and
#'                               n columns per other species, e.g. "7918", "7955_1", "7955_2".
formatOrthologsOneToN <- function(orthologs, n = 2, referenceSpecies, geneDuplicatedSpecies) {
  reference <- as.character(referenceSpecies)
  referenceGenes <- unique(orthologs[[reference]])
  formatted <- stats::setNames(data.frame(referenceGenes), reference)
  keep <- rep(TRUE, length(referenceGenes))

  for (species in as.character(geneDuplicatedSpecies)) {
    pairs <- unique(orthologs[, c(reference, species)])
    genes <- split(pairs[[species]], factor(pairs[[reference]], levels = referenceGenes))
    keep <- keep & lengths(genes) == n
    for (i in seq_len(n)) {
      formatted[[paste0(species, "_", i)]] <- vapply(genes, function(x) x[i], character(1), USE.NAMES = FALSE)
    }
  }
  formatted <- formatted[keep, , drop = FALSE]
  rownames(formatted) <- NULL
  formatted
}

# Expression --------------------------------------------------------------------------------------

# Create the Bgee object used to retrieve the bulk RNA-Seq data of one species
createBgee <- function(speciesId, bgeeRelease = NULL, downloadPath = getwd()) {
  dir.create(downloadPath, recursive = TRUE, showWarnings = FALSE)
  arguments <- list(species = as.character(speciesId), dataType = "rna_seq", pathToData = downloadPath)
  if (!is.null(bgeeRelease)) {
    arguments$release <- bgeeRelease
  }
  do.call(Bgee$new, arguments)
}

#' Retrieve the bulk RNA-Seq expression of orthologous genes.
#'
#' @param orthologs      Result of listOrthologs() or formatOrthologsOneToN().
#' @param experimentIds  Experiments to use, for all the species. NULL: all the experiments.
#' @param speciesIds     NCBI IDs of the species. NULL: all the species of the orthologs.
#' @param anatEntityIds  Anatomical entities to use, without their substructures. NULL: all of them.
#' @param bgeeRelease    Bgee release, e.g. "15.2". NULL: the latest one.
#' @param downloadPath   Folder where BgeeDB saves its files. Created if needed.
#' @return               The data.frame of getSampleProcessedData(), with the columns Species.ID and
#'                       Gene.Family. Orthologous genes have the same Gene.Family: the position of
#'                       their gene among the different genes of the first column of the orthologs.
retrieveOrthologsExpression <- function(orthologs, experimentIds = NULL, speciesIds = NULL,
                                        anatEntityIds = NULL, bgeeRelease = NULL,
                                        downloadPath = getwd()) {
  columnSpecies <- sub("_[0-9]+$", "", names(orthologs))
  speciesIds <- if (is.null(speciesIds)) unique(columnSpecies) else as.character(speciesIds)
  missingSpecies <- setdiff(speciesIds, columnSpecies)
  if (length(missingSpecies) > 0) {
    stop("Species not found in the orthologs: ", paste(missingSpecies, collapse = ", "))
  }
  families <- match(orthologs[[1]], unique(orthologs[[1]]))

  expression <- lapply(speciesIds, function(speciesId) {
    bgee <- createBgee(speciesId, bgeeRelease, downloadPath)
    samples <- getAnnotation(bgee)$sample.annotation
    if (!is.null(experimentIds)) {
      samples <- samples[samples$Experiment.ID %in% experimentIds, ]
    }
    if (!is.null(anatEntityIds)) {
      samples <- samples[samples$Anatomical.entity.ID %in% anatEntityIds, ]
    }
    if (nrow(samples) == 0) {
      stop("No library found for the species ", speciesId, " with these experiments and anatomical entities")
    }

    speciesExpression <- getSampleProcessedData(bgee, sampleId = unique(samples$Library.ID))
    columns <- which(columnSpecies == speciesId)
    genes <- unlist(orthologs[columns], use.names = FALSE)
    speciesExpression$Species.ID <- as.numeric(speciesId)
    speciesExpression$Gene.Family <- rep(families, length(columns))[match(speciesExpression$Gene.ID, genes)]
    speciesExpression[!is.na(speciesExpression$Gene.Family), ]
  })
  expression <- do.call(rbind, expression)

  # Some names are between quotes
  for (column in intersect(c("Anatomical.entity.name", "Stage.name"), names(expression))) {
    expression[[column]] <- gsub('^"|"$', "", expression[[column]])
  }
  expression
}

#' Find the developmental stages included in more general ones.
#'
#' @param expression  Result of retrieveOrthologsExpression().
#' @param stages      IDs of the general stages, named with their names,
#'                    e.g. c("embryo stage" = "UBERON:0000068").
#' @inheritParams retrieveOrthologsExpression
#' @return            A mapping to use in remapTerms().
findStageMapping <- function(expression, stages, bgeeRelease = NULL, downloadPath = getwd()) {
  mapping <- data.frame(from = character(), id = character(), name = character())
  for (speciesId in unique(expression$Species.ID)) {
    bgee <- createBgee(speciesId, bgeeRelease, downloadPath)
    experimentIds <- unique(expression$Experiment.ID[expression$Species.ID == speciesId])
    for (stageName in names(stages)) {
      stageIds <- tryCatch(
        unique(getSampleProcessedData(bgee, experimentId = experimentIds, stageId = stages[[stageName]],
                                      withDescendantStages = TRUE)$Stage.ID),
        error = function(e) {
          # Not all the species have data for all the stages
          if (!grepl("No data correspond to selected parameters", conditionMessage(e), fixed = TRUE)) {
            stop(e)
          }
          character()
        })
      mapping <- rbind(mapping, data.frame(from = stageIds, id = rep(stages[[stageName]], length(stageIds)),
                                           name = rep(stageName, length(stageIds))))
    }
  }
  unique(mapping)
}

#' Replace precise terms with more general ones, e.g. "forebrain" with "brain".
#'
#' @param expression  Result of retrieveOrthologsExpression().
#' @param mapping     A data.frame with the columns from (ID of the term to replace), and id and
#'                    name (ID and name of the new term). The other terms are not changed.
#' @param type        Terms to replace: "anatEntity" or "devStage".
#' @return            The expression data with the new terms.
remapTerms <- function(expression, mapping, type = c("anatEntity", "devStage")) {
  columns <- switch(match.arg(type),
                    anatEntity = c(id = "Anatomical.entity.ID", name = "Anatomical.entity.name"),
                    devStage = c(id = "Stage.ID", name = "Stage.name"))
  if (anyDuplicated(mapping$from)) {
    stop("Each term can be replaced with only one term")
  }
  rows <- match(expression[[columns[["id"]]]], mapping$from)
  found <- !is.na(rows)
  expression[[columns[["id"]]]][found] <- mapping$id[rows[found]]
  expression[[columns[["name"]]]][found] <- mapping$name[rows[found]]
  expression
}

# PCA ---------------------------------------------------------------------------------------------

#' Create the table used for the PCA, from the TPM values.
#'
#' @param expression    Result of retrieveOrthologsExpression().
#' @param completeOnly  Keep only the gene families with a value in all the rows.
#' @return              A data.frame with one row per library, or several for one-to-many orthologs:
#'                      one per gene copy. The copies of a family are numbered by gene ID, so the
#'                      same number in two families does not mean that the genes are related.
#'                      The columns describe the library, followed by one column per gene family,
#'                      e.g. "family_1".
buildPcaTable <- function(expression, completeOnly = TRUE) {
  if (nrow(expression) == 0) {
    stop("No expression data")
  }
  libraries <- unique(expression$Library.ID)
  families <- sort(unique(expression$Gene.Family))
  firstRows <- match(libraries, expression$Library.ID)

  values <- data.frame(library = match(expression$Library.ID, libraries),
                       family = match(expression$Gene.Family, families),
                       gene = expression$Gene.ID, tpm = expression$TPM)
  values <- values[order(values$library, values$family, values$gene, method = "radix"), ]
  # Number the genes of a same library and family: the rows are sorted, so they follow each other
  n <- nrow(values)
  isFirst <- c(TRUE, values$library[-1] != values$library[-n] | values$family[-1] != values$family[-n])
  values$copy <- seq_len(n) - which(isFirst)[cumsum(isFirst)] + 1L

  # Each row of the table is a library and a copy number
  maxCopy <- max(values$copy)
  rowIds <- (values$library - 1L) * maxCopy + values$copy
  tableRows <- sort(unique(rowIds))
  tpm <- matrix(NA_real_, nrow = length(tableRows), ncol = length(families),
                dimnames = list(NULL, paste0("family_", families)))
  tpm[cbind(match(rowIds, tableRows), values$family)] <- values$tpm
  if (completeOnly) {
    tpm <- tpm[, colSums(is.na(tpm)) == 0, drop = FALSE]
    if (ncol(tpm) == 0) {
      stop("No gene family has a value in all the rows")
    }
  }

  libraryRows <- firstRows[(tableRows - 1L) %/% maxCopy + 1L]
  data.frame(libraryId = expression$Library.ID[libraryRows],
             speciesId = as.character(expression$Species.ID[libraryRows]),
             anatEntityName = expression$Anatomical.entity.name[libraryRows],
             devStageName = expression$Stage.name[libraryRows],
             geneCopy = (tableRows - 1L) %% maxCopy + 1L,
             tpm)
}

#' Run a PCA on the scaled TPM values.
#'
#' @param pcaTable  Result of buildPcaTable(), or some of its rows.
#' @return          The result of prcomp(), with the rows in the same order as in the table.
runPca <- function(pcaTable) {
  values <- as.matrix(pcaTable[startsWith(names(pcaTable), "family_")])
  if (nrow(values) < 2) {
    stop("At least two rows are needed")
  }
  if (anyNA(values)) {
    stop("Some gene families have missing values: use buildPcaTable(completeOnly = TRUE)")
  }
  # A column can be scaled only if its values are not all the same
  isConstant <- apply(values, 2, function(x) min(x) == max(x))
  if (any(isConstant)) {
    message(sum(isConstant), " gene families with a constant value are not used in the PCA")
  }
  if (sum(!isConstant) < 2) {
    stop("At least two gene families with different values are needed")
  }
  stats::prcomp(values[, !isConstant, drop = FALSE], scale. = TRUE)
}

#' Plot the first two components of a PCA.
#'
#' @param pca       Result of runPca().
#' @param pcaTable  Table used in runPca().
#' @param colourBy  Column of the table used for the colours, e.g. "speciesId".
#' @param colours   Colours to use. NULL: default colours of ggplot2.
#' @return          A ggplot object. Use ggsave() to save it.
plotPca <- function(pca, pcaTable, colourBy, colours = NULL) {
  if (!colourBy %in% names(pcaTable)) {
    stop("Column not found in the table: ", colourBy)
  }
  if (nrow(pca$x) != nrow(pcaTable)) {
    stop("The PCA and the table do not have the same number of rows")
  }
  percents <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  coordinates <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], group = as.character(pcaTable[[colourBy]]))
  plot <- ggplot(coordinates, aes(x = PC1, y = PC2, colour = group)) +
    geom_point() +
    labs(x = paste0("PC1 (", percents[1], "%)"), y = paste0("PC2 (", percents[2], "%)"), colour = colourBy)
  if (!is.null(colours)) {
    plot <- plot + scale_colour_manual(values = colours)
  }
  plot
}

# Files -------------------------------------------------------------------------------------------

#' Read a result already saved, or compute it and save it.
#'
#' Delete the file to compute the result again, e.g. after a change of release or of species.
#'
#' @param file    RDS file where the result is saved.
#' @param result  Code computing the result. It is run only if the file does not exist.
#' @return        The result.
readOrCompute <- function(file, result) {
  if (file.exists(file)) {
    message("Reading ", file)
    return(readRDS(file))
  }
  force(result)
  saveRDS(result, file)
  result
}

#' Save a data.frame as a TSV file.
writeTsv <- function(data, file) {
  utils::write.table(data, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}
