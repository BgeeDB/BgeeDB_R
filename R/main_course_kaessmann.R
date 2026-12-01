# ##################################################
# # install and load dependencies
# if (!require("devtools", quietly = TRUE))
#   install.packages("devtools", repos = "http://cran.us.r-project.org")
# if (!require("dplyr", quietly = TRUE))
#   install.packages("dplyr", repos = "http://cran.us.r-project.org")
# if (!require("ggfortify", quietly = TRUE))
#   install.packages("ggfortify", repos = "http://cran.us.r-project.org")
# # install BgeeDB from the development branch of the github repo
# # as Bgee 15.2 data are not yet available on Bioconductor
# # master branch should be used once the new Bioconductor release (3.20) is available
# if (!require("BgeeDB", quietly = TRUE))
#   devtools::install_github(repo = "https://github.com/BgeeDB/BgeeDB_R", ref = "devel")
# 
# library(BgeeDB)
# library(dplyr)
# library(ggfortify)
# 
# # source the file containing functions used to generate the
# # PCA input file
# source("~/Documents/git/BgeeDB_R/R/biodiversityCourseFunctions.R")
# 
# 
# ##############################################
# ## Retrieve one-tot-one orthologs from Bgee ##
# ##############################################
# orthologs_one_to_one <- listOrthologs(mandatorySpecies = c(9031, 9986, 10090, 10116, 9544, 9606, 13616), onlyOneToOne = TRUE)
# # export the ono-to-one orthologs as a tsv file
# write.table(x = orthologs_one_to_one, file = "/workspace/Biodiversity-Bioinformatics/data/orthologs_9031_9544_9606_9986_10090_10116.tsv",
#   quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
# 
# ##########################################################################
# ## load processed expression values from kaessmann 2019 paper from Bgee ##
# ##########################################################################
# # This step download processed expression values from 1890 bulk RNA-Seq
# # libraries. It is long to process
# expression_kaessmann_2019_bgee <- loadExpressionKaessmann2019()
# # Save processed expression for all gene families of selected species
# # in order not to have to redownload all the data
# saveRDS(object = expression_kaessmann_2019_bgee, file = "~/Documents/git/BgeeDB_R/expression_kaessmann_2019_bgee.Rds")
# 
# # Load data from a file if you already donwloaded it
# # To do so comment the 2 lines of code loading data from Bgee and saving it to a file
# # and uncomment the line below
# #expression_kaessmann_2019_bgee <- readRDS(file = "~/Documents/git/BgeeDB_R/expression_kaessmann_2019_bgee.Rds")
# 
# ###############################################
# ## Remap dev. stages and anatomical entities ##
# ###############################################
# # remap dev. stages to embryo and post embry
# kaessmann_remapped <- remapDevStages(expression_kaessmann_2019_bgee)
# # remap anatomical entities from Bgee to higher level terms when too precise
# kaessmann_remapped <- remapAnatEntities(kaessmann_remapped)
# 
# ##########################################################################################
# ## Transform expression data to a format compatible to the input of the prcomp function ##
# ##########################################################################################
# transformed_expression <- transfrom_pca(orthologs_one_to_one, kaessmann_remapped)
# 
# #remove opossum data because they contained a lot of NAs
# expression_dataset <- transformed_expression[transformed_expression$speciesId != 13616,]
# 
# #remove gene family for which some species have NA TPM value
# expression_dataset <- expression_dataset %>% select_if(~ !any(is.na(.)))
# 
# # save data transformed and ready to use as input of PCA in order to allow student to directly
# # import those data
# write.table(x = expression_dataset, file = "~/Documents/git/BgeeDB_R/pca_dataset.tsv", sep = "\t",
#  row.names = FALSE, col.names = TRUE)
# 
# # replace type of speciesId from numeric to character
# expression_dataset$speciesId <- as.character(expression_dataset$speciesId)
# 
# ####################
# # Run PCAs
# # run the pca for post-embryonic stages
# pca_nonemb <- prcomp(expression_dataset[which(expression_dataset$devStageName=="post-embryonic stage"),5:length(expression_dataset)], scale. = TRUE)
# #run the pca for embryonic stages
# pca_emb <- prcomp(expression_dataset[which(expression_dataset$devStageName=="embryo stage"),5:length(expression_dataset)], scale. = TRUE)
# 
# ####################
# # Plot result post-embryonic stages
# # coloring per species
# jpeg(file="/workspace/Biodiversity-Bioinformatics/figures/PCA_post-embryonic_ColoredbySpecies.jpeg")
# a<-autoplot(pca_nonemb, data = expression_dataset[which(expression_dataset$devStageName=="post-embryonic stage"),], colour = 'speciesId')
# a + scale_color_manual(values = c("black","grey50","orange","forestgreen","red","purple")) 
# dev.off()
# 
# # coloring per organ
# jpeg(file="/workspace/Biodiversity-Bioinformatics/figures/PCA_post-embryonic_ColoredbyOrgan.jpeg")
# a<-autoplot(pca_nonemb, data = expression_dataset[which(expression_dataset$devStageName=="post-embryonic stage"),], colour = 'anatEntityName')
# a + scale_color_manual(values = c("black","grey50","orange","forestgreen","red","purple","blue")) 
# dev.off()
# 
# ####################
# # Plot result embryonic stages
# # coloring per species
# jpeg(file="/workspace/Biodiversity-Bioinformatics/figures/PCA_embryonic_ColoredbySpecies.jpeg")
# a<-autoplot(pca_emb, data = expression_dataset[which(expression_dataset$devStageName=="embryo stage"),], colour = 'speciesId')
# a + scale_color_manual(values = c("black","grey50","orange","forestgreen","red","purple")) 
# dev.off()
# 
# # coloring per organ
# jpeg(file="/workspace/Biodiversity-Bioinformatics/figures/PCA_embryonic_ColoredbyOrgan.jpeg")
# a<-autoplot(pca_emb, data = expression_dataset[which(expression_dataset$devStageName=="embryo stage"),], colour = 'anatEntityName')
# a + scale_color_manual(values = c("black","grey50","orange","forestgreen","red","purple","blue")) 
# dev.off()
