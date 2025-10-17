# Install ALL required annotation packages
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "GEOquery", "sva", "limma", "dplyr",
  "hgu133a.db",         # GPL96
  "hgu133plus2.db",     # GPL570
  "illuminaHumanv3.db", # GPL6947
  "hugene10sttranscriptcluster.db" # GPL6244
))

library(GEOquery)
library(sva)
library(dplyr)

# Define datasets
gse_ids <- c("GSE1297", "GSE28146", "GSE29378", "GSE36980")

# Store processed data
gene_expression_list <- list()

for (gse_id in gse_ids) {
  # Download data
  gse <- getGEO(gse_id, GSEMatrix = TRUE)
  
  # Assume we use the first platform in case of multiple platforms
  expr <- exprs(gse[[1]])
  
  # Log-transform if needed (check data distribution)
  if (quantile(expr, 0.9) > 100) expr <- log2(expr + 1)
  
  # Platform-specific probe-to-gene mapping
  platform <- annotation(gse[[1]])
  
  if (platform == "GPL96") {  # hgu133a
    library(hgu133a.db)
    sym <- mapIds(hgu133a.db, keys = rownames(expr), 
                  column = "SYMBOL", keytype = "PROBEID")
  } else if (platform == "GPL570") {  # hgu133plus2
    library(hgu133plus2.db)
    sym <- mapIds(hgu133plus2.db, keys = rownames(expr), 
                  column = "SYMBOL", keytype = "PROBEID")
  } else {
    stop(paste("Unsupported platform:", platform))
  }
  
  # Remove probes without gene symbols
  expr <- expr[!is.na(sym), ]
  sym <- sym[!is.na(sym)]
  
  # Aggregate multiple probes per gene (mean expression)
  expr_gene <- aggregate(expr, by = list(Symbol = sym), FUN = mean)
  rownames(expr_gene) <- expr_gene$Symbol
  expr_gene$Symbol <- NULL
  
  gene_expression_list[[gse_id]] <- expr_gene
}

pdata <- pData(getGEO("GSE28146", GSEMatrix = TRUE))



# Find common genes across all datasets
common_genes <- Reduce(intersect, lapply(gene_expression_list, rownames))

# Subset and merge datasets
merged_data <- lapply(gene_expression_list, function(x) x[common_genes, ]) %>%
  do.call(cbind, .)

# Add batch correction (now that dimensions match)
batch <- rep(names(gene_expression_list), sapply(gene_expression_list, ncol))
corrected_data <- ComBat(dat = as.matrix(merged_data), batch = batch)

# Save output
write.csv(corrected_data, "merged_batch_corrected_data.csv")

