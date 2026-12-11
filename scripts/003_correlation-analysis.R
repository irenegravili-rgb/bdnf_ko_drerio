#######
# Scatterplot of meta anlisys protein intentities in the different groups.
#         reference datasets: ProteinMetaAnalysis results and intensity table
#         path: "./script/
#         scatterplot image saved
#         * path: "./Images/ "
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
########

# Library

set.seed(12356)
library(rstudioapi);library(tidyverse); 
library(VennDiagram); library(paletteer)
current_path = rstudioapi::getActiveDocumentContext()$path 
setwd(dirname(current_path))

source("utils.R")

# Het vs WT
comparison_1 <- openxlsx::read.xlsx("../data/ProteinMeta-Analysis_comp1.xlsx", rowNames = T, sheet =2) 
comp_1 <- rownames(comparison_1)

# Mut vs WT 
comparison_2 <- openxlsx::read.xlsx("../data/ProteinMeta-Analysis_comp2.xlsx", rowNames = T, sheet = 2)
comp_2 <- rownames(comparison_2)
names(comparison_2) <- paste(names(comparison_2), "comp2", sep= "_")

length(intersect(comp_1, comp_2))

# Chart
venn.diagram(
  x = list(comp_1, comp_2),
  category.names = c("Het vs WT" , "Mut vs WT" ),
  filename = '../image/metaAnalysisResults_comp1vscomp2_venn.png',
  output=TRUE,
  
  # Output features
  imagetype="png" ,
  height = 480 , 
  width = 500 , 
  resolution = 300,
  compression = "lzw",
  
  # Circles
  lwd = 2,
  lty = 'blank',
  fill = c("#EA3DF6FF" , "#DD2F24FF"),
  
  # Numbers
  cex = .6,
  fontface = "bold",
  fontfamily = "sans",
  
  # Set names
  cat.cex = 0.6,
  cat.fontface = "bold",
  cat.default.pos = "outer",
  cat.pos = c(-27, 27),
  cat.dist = c(0.055, 0.055),
  cat.fontfamily = "sans"
)

PlotCorrelation(data1 = comparison_1, data2 = comparison_2, 
                path = "../image/",name = "heart",
                x = "heart", y = "heart_comp2",
                x_name = "Het vs WT", y_name = "KO vs WT")

PlotCorrelation(data1 = comparison_1, data2 = comparison_2,
                path = "../image/", name = "cerebellum",
                x = "cerebellum", y = "cerebellum_comp2",
                x_name = "Het vs WT", y_name = "KO vs WT")

PlotCorrelation(data1 = comparison_1, data2 = comparison_2, 
                path = "../image/",name = "optic tectum",
                x = "opticTectum", y = "opticTectum_comp2",
                x_name = "Het vs WT", y_name = "KO vs WT")

PlotCorrelation(data1 = comparison_1, data2 = comparison_2, 
                path = "../image/",name = "telencephalon",
                x = "telencephalon", y = "telencephalon_comp2",
                x_name = "Het vs WT", y_name = "KO vs WT")

PlotCorrelation(data1 = comparison_1, data2 = comparison_2,
                path = "../image/",name = "retina",
                x = "retina", y = "retina_comp2",
                x_name = "Het vs WT", y_name = "KO vs WT")




RunCorrelation(data1 = comparison_1, data2 = comparison_2, 
                x = "heart", y = "heart_comp2")

RunCorrelation(data1 = comparison_1, data2 = comparison_2,
                x = "cerebellum", y = "cerebellum_comp2")

RunCorrelation(data1 = comparison_1, data2 = comparison_2,
                x = "opticTectum", y = "opticTectum_comp2")

RunCorrelation(data1 = comparison_1, data2 = comparison_2, 
                x = "telencephalon", y = "telencephalon_comp2")

RunCorrelation(data1 = comparison_1, data2 = comparison_2,
                x = "retina", y = "retina_comp2")

