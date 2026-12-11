#######
# Short script for MetaAnalysis_protein in comparison BDNF KO / WT 
# in the five tissue.
#         reference datasets: single data table of comparison (LogFC) in the tissues
#         path: "./script/MetaAnalysis_protein_comp2
#         PCA image saved
#         path: "./script/
#######

#dir structure
# Project Name Analysis
#  - data/
#        Differential Protein table for each tissue (.xlsx)
#        Intensity data table for each tissue (.tsv)
#  - scripts/
#        001_proteinMeta-analysis_comp1.R # Meta-analysis in Het / WT 
#        002_proteinMeta-analysis_comp2.R # Meta-analysis in KO / WT 
#        003_correlation-analysis.R       # Tissue-specific correlatio of Het / WT vs KO / WT meta-analysis resutls
#        004_OCR-analysis.R               # PCA and biplot of mithocondrail parameter against genotpe: WT, Het, KO
#        005_gene2protein.R               # Protein name annotation using biomart in different species
#        utils.R                          # Important function for analsyis
# - images/
#         all images  
# - resources/
#         NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_032025_Ensembl113.tsv # gene and protein names 
#######

# Library

set.seed(12356)
library(rstudioapi);library(tidyverse)
current_path = rstudioapi::getActiveDocumentContext()$path 
setwd(dirname(current_path))

source("utils.R")

# let´s set some useful constants 

comparison_group = "Mut / WT"
COMP = "comp2"

# Heart 

heart <- openxlsx::read.xlsx("../data/Heart/240501_A245_Heart_removed_candidates.xlsx")
heart <- annotate_data(heart, comparison_group, tissue_name = "heart", COMP)

# Cerebellum

cerebellum <- openxlsx::read.xlsx("../data/Cerebellum/240501_A245_Cerebellum_removed_candidates.xlsx")
cerebellum <- annotate_data(cerebellum, comparison_group, tissue_name = "cerebellum", COMP)

# Optic Tectum

optect <- openxlsx::read.xlsx("../data/Optic Tectum/240430A245_OpticTectum_removed_candidates.xlsx")
optect <- annotate_data(optect, comparison_group, tissue_name = "opticTectum", COMP)

# Retina
  
retina <- openxlsx::read.xlsx("../data/Retina/240501_A245_Retina_removed_candidates.xlsx")
retina <- annotate_data(retina, comparison_group, tissue_name = "retina", COMP)

# Telencephalon
  
tele <- openxlsx::read.xlsx("../data/Telencephalon/240430_A245_telencephalon_removed_candidates.xlsx")
tele <- annotate_data(tele, comparison_group, tissue_name = "telencephalon", COMP)

# Data loading 

files <- list.files(path = "../data/comp2", # add full directory name
                    full.names = T)

## read data using loop
file_list <- list()
file_names <- c()

for (f in files) {
  dat <- read.table(f)
  file_list[[f]] <- dat
  file_names[f] <- gsub(".*/|\\.txt$", "", f)
 #sub(".*/|\\.txt$", "", f)
  rm(dat)
} # for loop reading file

names(file_list) <- file_names

# Annotation of pmatrix

pval_list <- list()

for(df in 1:length(file_list)){
  dataf <- file_list[[df]]
  my_data <-  as.data.frame(dataf$Pvalue)
  sig <- rownames(dataf)[dataf$Pvalue < 0.05]
  print(paste(file_names[df] , length(sig)))
  rownames(my_data) <- dataf$Group
  colnames(my_data) <- file_names[df]
  pval_list[[df]] <- my_data
  rm(dataf, my_data, sig)
}# for loop annotating pval and gene names

names(pval_list) <- file_names

pmatrix <- Reduce(function(x, y) merge(x, y, by = ".rownames", all = TRUE), 
                  lapply(pval_list, rownames2col))
rownames(pmatrix) <- pmatrix[,1]
pmatrix <- pmatrix[, -c(1)]


# Annotating logFC matrix

fold_list <- list()

for(df in 1:length(file_list)){
  dataf <- file_list[[df]]
  my_data <-  as.data.frame(dataf$AVG.Log2.Ratio)
  rownames(my_data) <- dataf$Group
  colnames(my_data) <-file_names[df]
  fold_list[[df]] <- my_data
  rm(dataf, my_data)
}# for loop annotating rho and gene names

names(fold_list) <- file_names

foldmatrix <- Reduce(function(x, y) merge(x, y, by = ".rownames", all = TRUE), 
                     lapply(fold_list, rownames2col))

rownames(foldmatrix) <- foldmatrix[,1]
foldmatrix <- foldmatrix[, -c(1)]


# Meta-analysis on protein (comparison Mut / WT)

matrix_meta <- FisherMA(pmatrix)
matrix_meta <- subset(matrix_meta, subset = matrix_meta$global.pvalue <0.05, drop = T)

# Heatmap of top 50 regulated protein in the comparison across tissues

statmatrix <- foldmatrix[rownames(foldmatrix) %in% rownames(matrix_meta), ]

topN = 1:50 # or a vector containing protein name of interest

topNpathway <- subset(matrix_meta, subset = matrix_meta$rank %in% topN, drop = T)
topNmatrix <- statmatrix[rownames(statmatrix) %in% rownames(topNpathway), ]

pheatmap::pheatmap(as.matrix(t(topNmatrix)), 
                   labCol = T, 
                   scale = "none",
                   col= colorRampPalette(colors = c("gold", "whitesmoke","midnightblue"), 
                                         space = "Lab")(25),
                   cluster_rows = F,
                   cluster_cols = T
)

# Save data 
write.table(foldmatrix, file = "../data/input_logfcMeta_comp2.txt", sep = "\t", quote = T, row.names = T, col.names = T)
write.table(pmatrix, file = "../data/input_pvalueMeta_comp2.txt", sep = "\t", quote = T, row.names = T, col.names = T)

MetaResults <- list(
  "p.value results (Mut / WT)" = matrix_meta,
  "logFC (Mut / WT)"= statmatrix
)
openxlsx::write.xlsx(MetaResults, file = "../data/ProteinMeta-Analysis_comp2.xlsx", rowNames = T) 


save.image("../data/002_proteinMeta_ws.RData")
