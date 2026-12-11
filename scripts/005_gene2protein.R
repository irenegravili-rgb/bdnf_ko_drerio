#######
# Gene names to protein IDs in different species
#         reference data in /resource
#         path: "./script/
#         New gene2protein table saved
#         * path: "../resurces/ "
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

library(biomaRt); library(tidyverse)

mart_dr <- useMart("ensembl", dataset = "drerio_gene_ensembl") # zebrafish
mart_mm <- useMart("ensembl", dataset = "mmusculus_gene_ensembl") # mouse
mart_hs <- useMart("ensembl", dataset = "hsapiens_gene_ensembl") # human

Uniprot_dr = getBM(
  attributes=c('ensembl_gene_id', 'uniprotsptrembl',  "entrezgene_id", 
               "uniprotswissprot"), 
  mart = mart_dr)

Uniprot_mm = getBM(
  attributes=c('ensembl_gene_id', 'uniprotsptrembl',  "entrezgene_id", 
               "uniprotswissprot"), 
  mart = mart_mm)

Uniprot_hs = getBM(
  attributes=c('ensembl_gene_id', 'uniprotsptrembl',  "entrezgene_id", 
               "uniprotswissprot"), 
  mart = mart_hs)

ann <- read.delim("../resources/NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_032025_Ensembl113.tsv")

#zebra
ann$zebrafish_protein_trembl_id <- Uniprot_dr$uniprotsptrembl[match(ann$zebrafish_ensembl_id, 
                                                                    Uniprot_dr$ensembl_gene_id)]
ann$zebrafish_protein_swissprot_id <- Uniprot_dr$uniprotswissprot[match(ann$zebrafish_ensembl_id, 
                                                                    Uniprot_dr$ensembl_gene_id)]
#mouse
ann$mouse_protein_trembl_id <- Uniprot_mm$uniprotsptrembl[match(ann$mouse_ensembl_id, 
                                                                    Uniprot_mm$ensembl_gene_id)]
ann$mouse_protein_swissprot_id <- Uniprot_mm$uniprotswissprot[match(ann$mouse_ensembl_id, 
                                                                        Uniprot_mm$ensembl_gene_id)]
#human
ann$human_protein_trembl_id <- Uniprot_hs$uniprotsptrembl[match(ann$human_ensembl_id, 
                                                                Uniprot_hs$ensembl_gene_id)]
ann$human_protein_swissprot_id <- Uniprot_hs$uniprotswissprot[match(ann$human_ensembl_id, 
                                                                    Uniprot_hs$ensembl_gene_id)]
ann <- ann %>% mutate(across(everything(), ~ifelse(.=="", NA, as.character(.))))

write.table(ann, "../resources/NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_to_protein_042025_Ensembl113.tsv",row.names=FALSE, sep="\t")
sessionInfo()
