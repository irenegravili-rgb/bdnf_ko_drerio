#######
# Data analysis on mithocondiral OCR parameters from seahorse assay  
# on BDNF KO/Het/WT larvae. 
#         reference dataset ocr_data
#         path: "./script/
#         PCA image saved
#         * path: "./image/ "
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

options(stringsAsFactors = FALSE)
library(tidyverse)
library(plotly)
library(factoextra)
library(stringr)
library(rstudioapi)
source("utils.R")
set.seed(125)

# Directory

current_path = rstudioapi::getActiveDocumentContext()$path 
setwd(dirname(current_path))

data <- openxlsx::read.xlsx("../data/data_ocr.xlsx", sheet = 1)
data$sample_name <- paste(data$genotype_short, data$replicate, data$batch, sep ="_")
rownames(data) <- data$sample_name

# Create metadata
meta <- data %>% 
  dplyr::select(c("genotype", "replicate","genotype_short","sample_name","batch"))

# Prepare data for PCA

data_pca <- data%>%
  dplyr::select(-c("genotype", "replicate","genotype_short",
                   "sample_name","batch", "plate_position"))

setdiff(rownames(data_pca), rownames(meta))

# Perform PCA analysis (matrix samples_row x varaibles_col)

PCA_matrix=prcomp(data_pca, scale. = T, center = T)

pca_sc <- fviz_screeplot(PCA_matrix,
                         main = "Scree plot - OCR BDNF (all_batches)")

PCA_matrix.1 <- as.data.frame(PCA_matrix$x)

PCA_matrix.1 <- PCA_matrix.1 %>%
  mutate(Genotype = meta$genotype_short,
         Batch = meta$batch
  )

pca_plot <- ggplot(PCA_matrix.1, aes(x = PC2, y = PC3, shape = Batch, color = Genotype)) +
  geom_point(size = 6.5, color="black") +
  geom_point(size = 5.7)+
  labs(title = "PCA - OCR (all_batches)",
       x = "Principal Component 2",
       y = "Principal Component 3") +
  #scale_color_manual(values =  c( "CTR"= "#EE6100FF", "AN" = "#909"))+
  theme_minimal()+
  xlim(c(-5, 5))+
  ylim(c(-5,5))+
  theme(plot.title = element_text(hjust=0.5))
pca_plot

# Analysis repeated after outlier removal

sum_data <- openxlsx::read.xlsx("../data/data_ocr.xlsx", sheet = 3)
sum_data$sample_name <- paste(sum_data$genotype_short, sum_data$replicate, sum_data$batch, sep ="_")
rownames(sum_data) <- sum_data$sample_name

sum_meta <- meta[meta$sample_name  %in% rownames(sum_data),]

setdiff(rownames(sum_data), sum_meta$sample_name)

# Perform PCA analysis (matrix samples_row x varaibles_col) on sum data

data_pca_sum <- sum_data%>%
  # subset(. , batch == "batch_1")%>%
  dplyr::select(-c("Genotype", "replicate","genotype_short",
                   "sample_name","batch", "plate_position"))

PCA_matrix_2=prcomp(data_pca_sum, scale. = T, center = T)

pca_sc_2 <- fviz_screeplot(PCA_matrix_2,
                         main = "Scree plot - OCR BDNF no outlier")

PCA_matrix.2 <- as.data.frame(PCA_matrix_2$x)

PCA_matrix.2 <- PCA_matrix.2 %>%
  mutate(Genotype = sum_meta$genotype_short,
         Batch = sum_meta$batch
  )

pca_plot2 <- ggplot(PCA_matrix.2, aes(x = PC1, y = PC2,  color = Genotype)) +
  geom_point(size = 6.5, color="black") +
  geom_point(size = 5.7)+
  labs(title = "PCA - OCR no outlier",
       x = "Principal Component 1",
       y = "Principal Component 2") +
  scale_color_manual(values =  c("WT" = "purple", "Het" = "darkgreen", "KO" = "gold"))+
  theme_minimal()+
  # xlim(c(-5, 5))+
  # ylim(c(-5,5))+
  theme(plot.title = element_text(hjust=0.5))
pca_plot2

pca_plot3 <- ggplot(PCA_matrix.2, aes(x = PC2, y = PC3,  color = Genotype)) +
  geom_point(size = 6.5, color="black") +
  geom_point(size = 5.7)+
  labs(title = "PCA - OCR no outlier",
       x = "Principal Component 2",
       y = "Principal Component 3") +
  scale_color_manual(values =  c("WT" = "purple", "Het" = "darkgreen", "KO" = "gold"))+
  theme_minimal()+
  # xlim(c(-5, 5))+
  # ylim(c(-5,5))+
  theme(plot.title = element_text(hjust=0.5))
pca_plot3

# Biplot on the 2 PCAs

PCbiplot_script <- function(pca_matrix, pca_data, metadata, x = "PC1", y = "PC2")
{
  # Extracting principal components and loadings

  loadings <- pca_matrix$rotation

  # Creating the biplot
  plot_obj <- ggplot(pca_data, aes_string(x = x, y = y)) +
    geom_point(size = 6.5, color="black") +
    geom_point(aes( color = Genotype),  size = 5.7) +
    geom_segment(data = as.data.frame(loadings), aes(x = 0, y = 0, xend = PC2*5, yend = PC3*5),
                 arrow = arrow(length = unit(0.1, "cm")), alpha = 0.65, color = "darkcyan") +
    geom_text(data = as.data.frame(loadings), aes(label = rownames(loadings), x = PC2*5 + 0.05, y = PC3*5 + 0.5),
              size = 3.5, vjust = 1, color = "darkcyan",
              position=position_dodge(width = 0.65)) +
    scale_color_manual(values = c("WT" = "purple", "Het" = "darkgreen", "KO" = "gold")) +
    labs(title = "PCA Biplot",
         x = x,
         y = y) +
    theme_minimal() +
    # xlim(c(-5, 5))+
    # ylim(c(-5,5))+
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.25) +
    theme(legend.position = "right")

  return(plot_obj)
}

biplot_2<- PCbiplot_script(PCA_matrix_2, PCA_matrix.2, sum_meta) #please manually change in the function PC1 or PC2 or PC3 in the geom_segment to match x and y arguments
biplot_2
biplot_3<- PCbiplot_script(PCA_matrix_2, PCA_matrix.2, sum_meta, x = "PC2", y = "PC3") #please manually change in the function PC1 or PC2 or PC3 in the geom_segment to match x and y arguments
biplot_3

# Save images
## before outlier removal
ggsave("../image/pca_ocr_all_batches.png", pca_plot, 
       device = "png" , height = 25, width = 35, units = "cm")
ggsave("../image/scrreplot_ocr_all_batches.png", pca_sc, 
       device = "png" , height = 25, width = 35, units = "cm")
## after outlier removal
ggsave("../image/pca_out_ocr_pc1pc2.png", pca_plot2,
       device = "png" , height = 25, width = 35, units = "cm")
ggsave("../image/screeplot_out_ocr.png", pca_sc_2,
       device = "png" , height = 25, width = 35, units = "cm")
ggsave("../image/pca_out_ocr_pc2pc3.png", pca_plot3,
       device = "png" , height = 25, width = 35, units = "cm")
ggsave("../image/biplot_out_pc1pc2.png", biplot_2,
       device = "png" , height = 25, width = 35, units = "cm")
ggsave("../image/biplot_out_pc2pc3.png", biplot_3,
       device = "png" , height = 25, width = 35, units = "cm")

# 3D PCA 
library(plotly)
plot_ly(PCA_matrix.2, x = ~PC1, y=~PC2, z=~PC3, type="scatter3d", mode = "markers",color = ~Genotype,
        colors = c("WT" = "purple", "Het" = "darkgreen", "KO" = "gold"))
