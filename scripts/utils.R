# utils for CompletePreliminaryAnalysis in proteomics data 
# this script N (very useful) functions 

#description
#@parameter X
#@parameter Y
#output
annotate_data <- function(comparison, comparison_group, tissue_name, comp = NULL){
#  `annotate_data()` selects columns by position (2, 4, 6, 9, 10); downstream
#   code needs them to be `Group`, `Pvalue` and `AVG.Log2.Ratio`, so any change in
#   the input table layout will break silently.
  tmp_comp <- subset(comparison, subset = comparison$Comparison..group1.group2. == comparison_group, drop=T )
  
  tmp_comp <- tmp_comp[, c(2, 4, 6, 9, 10)]
  
  write.table(tmp_comp, paste0("../data/", comp, "/" , tissue_name, ".txt"))
  
  return(comparison)
}

#description
#@parameter X
#@parameter Y
#output

rownames2col <- function(inDF, RowName = ".rownames") {
  temp <- data.frame(rownames(inDF), inDF, row.names = NULL)
  names(temp)[1] <- RowName
  temp
}

#description
#@parameter X
#@parameter Y
#output

FisherMA <- function(pmatrix)
{
  pmeta <- c()
  psignificance <- c()
  for (i in rownames(pmatrix)){
    p.vec <- as.numeric(pmatrix[i,])
    pvec <- log(p.vec)
    pmeta.loop <- (-2*sum(pvec))
    pmeta.loop <- p.adjust(pmeta.loop, method = "BH")
    pmeta <- append(pmeta, pmeta.loop,
                    after = length(pmeta))
    psignificance.loop <- 1-pchisq(df=2*ncol(pmatrix), q = pmeta.loop, log.p = F)
    psignificance <- append(psignificance, psignificance.loop,
                            after = length(psignificance))
  }
  
  pmatrix <- as.data.frame(pmatrix)
  
  pmatrix$test.pvalue <- pmeta
  pmatrix$global.pvalue <- psignificance
  pmatrix$rank <- rank(pmatrix$global.pvalue)
  
  return(pmatrix)
}

#description
#@parameter X
#@parameter Y
#output

statmeanAnnotation <- function(file_list, file_names)
{
  getOneList <- file_list[[1]]
  getOneDf <- getOneList[[1]] 
  matrix.stat = matrix(0, nrow=nrow(getOneDf), ncol=length(file_list)*4)
  sortedRowNames <- sort(rownames(getOneDf))
  rownames(matrix.stat) <- sortedRowNames
  new_names <- c()
  n = 1
  
  for(lis in 1:length(file_list)){
    
    a = n
    b = n+3
    df <- file_list[[lis]]
    stat <- as.data.frame(df[["stats"]])
    stat <- stat[sortedRowNames, ]
    new_names <- append(new_names, paste(file_names[lis], names(stat), sep = "_"))
  
    matrix.stat[, a:b] <- as.matrix(stat) 
    
    n = b+1
   
  }#for nested loop
  
  matrix.stat <- as.data.frame(matrix.stat)
  names(matrix.stat) <- new_names
  
  
  return(matrix.stat)
}

#description
#@parameter X
#@parameter Y
#output

pmatrixAnnotation <- function(file_list, file_names)
{
  getOneList <- file_list[[1]]
  getOneDf <- getOneList[[1]] 
  matrix.pval = matrix(0, nrow=nrow(getOneDf), ncol=length(file_list))
  sortedRowNames <- sort(rownames(getOneDf))
  rownames(matrix.pval) <- sortedRowNames
  colnames(matrix.pval) <- file_names
  
  n = 0
  
  for(lis in 1:length(file_list)){
    
    df <- file_list[[lis]]
    x <- as.data.frame(df[["greater"]])
    y <- as.data.frame(df[["less"]])
    merge.xy <- merge(x, y, by="row.names")
    pvalue.inf <- c()
    
    for (i in rownames(merge.xy)) {
      if (is.na(merge.xy[i, "p.val.x"]) == TRUE){
        myp = merge.xy[i, "p.val.y"]
        pvalue.inf <- append(pvalue.inf, myp,
                             after = length(pvalue.inf))
      }
      else if (is.na(merge.xy[i, "p.val.y"]) == TRUE){
        myp = merge.xy[i, "p.val.x"]
        pvalue.inf <- append(pvalue.inf, myp,
                             after = length(pvalue.inf))
      }
      else if (merge.xy[i, "p.val.x"] < merge.xy[i, "p.val.y"]){
        myp = merge.xy[i, "p.val.x"]
        pvalue.inf <- append(pvalue.inf, myp,
                             after = length(pvalue.inf))
      }
      else{
        myp = merge.xy[i, "p.val.y"]
        pvalue.inf <- append(pvalue.inf, myp ,
                             after = length(pvalue.inf))
      } #ifelse loop
      
    }#for nested loop
    
    n = n + 1
    print(c(n, file_names[n]))
    matrix.pval[,n] <- pvalue.inf
    
  } #for loop 
  return(matrix.pval)
}

#description
#@parameter X
#@parameter Y
#output

chooseAnnotation <- function(output, Uniprot)
{
  for (i in 1:nrow(output)){
    if (rownames(output)[i] %in% Uniprot$uniprotsptrembl){
      output$genes[i] <- Uniprot$entrezgene_id[match(rownames(output)[i], Uniprot$uniprotsptrembl)]
      output$ensembl[i] <- Uniprot$ensembl_gene_id[match(rownames(output)[i], Uniprot$uniprotsptrembl)]
    } else if (rownames(output)[i] %in% Uniprot$uniprotswissprot){
      output$genes[i] <- Uniprot$entrezgene_id[match(rownames(output)[i], Uniprot$uniprotswissprot)]
      output$ensembl[i] <- Uniprot$ensembl_gene_id[match(rownames(output)[i], Uniprot$uniprotswissprot)]
    } else{
      output$genes[i] <-NA
    }
  } 
  return(output)
}

PlotCorrelation <- function(data1, data2, path = "",
                            x = "condition1", y = "condition2", name = "",
                            x_name = NULL, y_name = NULL,
                            nrow=1,
                            highlight=NULL,comps=NULL,
                            display_n=FALSE,
                            displ_n_hjust=2,
                            displ_n_vjust=2)
{
  library(rstatix); library(ggpp); library(smplot2)

  #take columns in de
  data1 <- data1 %>% dplyr::select(all_of(x))
  data2 <- data2 %>% dplyr::select(all_of(y))
  
  des <- data1 %>%
    rownames_to_column("rn") %>%
    inner_join(
      data2 %>% rownames_to_column("rn"),
      by = "rn"
    ) %>%
    replace(is.na(.), 0)
  
  width=15
  height=15
  
  
  nameV<-paste0(path,name,'_scatterplot.pdf')
  pdf(nameV, width, height)
  
  #ggplot the shit out of it
  mr_plot <- ggplot(data = des, aes_string(x = x, y = y)) +
    geom_point(size = 4.4,color="black") +
    geom_point(size = 4, alpha = 0.5, color="#006475FF") +
    geom_hline(yintercept = 0, lwd = 0.5, alpha = 0.4, lty = 2) +
    geom_vline(xintercept = 0, lwd = 0.5, alpha = 0.4, lty = 2) +
    
    # Adjust position of the quadrant counts text
    stat_quadrant_counts(size = 6) +
    
    # Adjust position of the correlation stats text
    sm_statCorr(label_x = -4, label_y = 6, text_size = 10, size=1.5, corr_method = "spearman",
                fit.params = list(
                  color = "#F26386FF",
                  linetype = "dashed"
                ), #R2 = TRUE,
                separate_by = "\n") +
    
    theme(
      plot.title = element_text(size = 28),
      axis.title.x = element_text(size = 22),
      axis.title.y = element_text(size = 22),
      axis.text.x = element_text(size = 24),
      axis.text.y = element_text(size = 24)
    ) +
    xlab(paste(x_name, name, sep = "-")) +
    ylab(paste(y_name, name, sep = "-"))+
    xlim(c(-10, 10))+ylim(c(-10,10))
  
  
  print(mr_plot)
  # return(mr_plot)
  dev.off()
}

RunCorrelation <- function(data1, data2, 
                            x = "condition1", y = "condition2")
{
  
  #take columns in de
  data1 <- data1 %>% dplyr::select(all_of(x))
  data2 <- data2 %>% dplyr::select(all_of(y))
  
  des <- data1 %>%
    rownames_to_column("rn") %>%
    inner_join(
      data2 %>% rownames_to_column("rn"),
      by = "rn"
    ) %>%
    replace(is.na(.), 0)
  
  x_var = des[, x]
  y_var = des[, y]
  cor <- cor.test(x_var, y_var, method = "spearman")
  print(cor)
}