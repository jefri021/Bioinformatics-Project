library(readxl)
library(GEOquery)
library(dplyr)
library(openxlsx)
library(tibble)
library(ggplot2)
library(pheatmap)
library(reshape2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)


BiocManager::install("clusterProfiler")
library(ComplexHeatmap)


# 1. Read patient IDs from Excel
excel_file <- "SM2.xlsx"
patient_ids <- read_excel(excel_file, col_names = TRUE) %>% 
  colnames() %>% 
  grep(pattern = "GSM", value = TRUE)  # Extract GSM IDs

# 2. Define datasets to search
target_datasets <- c("GSE36980", "GSE1297", "GSE28146", "GSE29378")

# 3. Create diagnosis lookup function
get_diagnosis <- function(gsm_id) {
  for (gse_id in target_datasets) {
    if (!exists(gse_id)) {
      cat("here")
      gset <- getGEO(gse_id, GSEMatrix = TRUE)
      assign(gse_id, gset, envir = .GlobalEnv)
    }
    
    for (gset in get(gse_id)) {
      pdata <- pData(gset)
      cat("---------\n")
      print(gse_id)
      print(rownames(pdata))
      print(gsm_id)
      print(gsm_id %in% rownames(pdata))
      if (gsm_id %in% rownames(pdata)) {
        cat("colnames(pdata) =\n")
        print(colnames(pdata))
        diagnosis_col <- grep("title", colnames(pdata), ignore.case = TRUE, value = TRUE)[1]
        print(diagnosis_col)
        if (!is.na(diagnosis_col)) {
          diagnosis <- tolower(pdata[gsm_id, diagnosis_col])
          
          # NC patterns
          if (grepl("control|non-ad", diagnosis)) {
            return("NC")
          }
          # AD patterns
          else {
            return("AD")
          }
        }
      }
      cat("---------\n")
    }
  }
  return(NA)  # Return NA if no diagnosis found
}

# 4. Classify patients
classification <- sapply(patient_ids, function(gsm) {
  result <- tryCatch(get_diagnosis(gsm),
                     error = function(e) cat("hell nah\n"))
  ifelse(is.null(result), NA, result)
})

# 5. Create case/control lists
case_patients <- names(classification)[classification == "AD" & !is.na(classification)]
control_patients <- names(classification)[classification == "NC" & !is.na(classification)]
unclassified <- names(classification)[is.na(classification)]

# 6. Save results
write.xlsx(list(
  AD_patients = data.frame(GSM_ID = case_patients),
  Control_patients = data.frame(GSM_ID = control_patients),
  Unclassified = data.frame(GSM_ID = unclassified)
), "patient_classification.xlsx")

# 7. Print summary
cat("Classification results:\n",
    length(case_patients), "AD patients\n",
    length(control_patients), "Control patients\n",
    length(unclassified), "Unclassified patients\n")


################ Step 2


df <- read_excel("sm2.xlsx", col_names = TRUE) %>%
  column_to_rownames(var = names(.)[1])  # Set first column as row names (genes)

all_patients <- colnames(df)

valid_case <- intersect(case_patients, all_patients)
valid_control <- intersect(control_patients, all_patients)

case_df <- df %>% dplyr::select(all_of(valid_case))
control_df <- df %>% dplyr::select(all_of(valid_control))


expr_data <- cbind(case_df, control_df)
expr_data_log <- log2(expr_data + 1)

# Create a group factor vector indicating which samples are cases and which are controls
group <- factor(c(rep("Case", ncol(case_df)), rep("Control", ncol(control_df))))

# Build the design matrix without an intercept to directly model group differences
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# Fit the linear model to the log-transformed expression data
fit <- lmFit(expr_data_log, design)

# Define the contrast for differential expression (Case vs. Control)
contrast.matrix <- makeContrasts(Diff = Case - Control, levels = design)

# Apply the contrast to the fitted model and use empirical Bayes moderation
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Extract all results from the model fit
results <- topTable(fit2, adjust.method = "fdr", number = Inf)

# Filter for differentially expressed genes (DEGs) using the thresholds:
# Adjusted P-value < 0.05 and |log2 Fold Change| > 0.6
deg <- results[which(results$adj.P.Val < 0.05 & (results$logFC > 0.6 | results$logFC < -0.6)), ]

cat("Number of DEGs:", nrow(deg), "\n")

# ----- Volcano Plot -----
# Add a column to flag significant genes for plotting
results$Significance <- ifelse(results$adj.P.Val < 0.05 & abs(results$logFC) > 0.6,
                               "Significant", "Not Significant")

volcano <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = Significance)) +
  geom_point(alpha = 0.8, size = 1.5) +
  theme_minimal() +
  labs(title = "Volcano Plot",
       x = "Log2 Fold Change",
       y = "-Log10 Adjusted P-value") +
  scale_color_manual(values = c("Not Significant" = "grey", "Significant" = "red"))

print(volcano)

# ----- Heatmap -----
if(nrow(deg) > 0){
  deg_expr <- expr_data_log[rownames(deg), ]
  
  deg_expr_filtered <- deg_expr[apply(deg_expr, 1, function(x) {
    sd_x <- sd(x, na.rm = TRUE)
    !is.na(sd_x) && sd_x != 0
  }), ]
  
  # Scale rows to highlight differences in expression patterns
  pheatmap(deg_expr_filtered,
           scale = "row",
           clustering_method = "complete",  # or your preferred method
           main = "Heatmap of DEGs")
} else {
  cat("No genes met the significance criteria for the heatmap.\n")
}


############# Step 3
# Extract gene symbols from your significant genes data frame
gene_list <- rownames(deg)

# Convert gene symbols to Entrez IDs
gene_df <- bitr(gene_list, 
                fromType = "SYMBOL", 
                toType = "ENTREZID", 
                OrgDb = org.Hs.eg.db)

head(gene_df)

go_enrich <- enrichGO(gene         = gene_df$ENTREZID,
                      OrgDb        = org.Hs.eg.db,
                      ont          = "ALL",
                      pvalueCutoff = 0.05,
                      qvalueCutoff = 0.25,
                      minGSSize    = 5,
                      maxGSSize    = 5000,
                      readable     = TRUE)

write.csv(as.data.frame(go_enrich), "go_enrichment_results.csv", row.names = FALSE)

kegg_enrich <- enrichKEGG(gene         = gene_df$ENTREZID,
                          organism     = "hsa",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.25,
                          minGSSize    = 5,
                          maxGSSize    = 5000)

write.csv(as.data.frame(kegg_enrich), "kegg_enrichment_results.csv", row.names = FALSE)

# Dot plot for GO enrichment
go_dotplot <- dotplot(go_enrich, showCategory = 20) +
  ggtitle("GO Enrichment Analysis")
ggsave("go_enrichment_dotplot.png", plot = go_dotplot)

# Dot plot for KEGG pathway enrichment
kegg_dotplot <- dotplot(kegg_enrich, showCategory = 20) +
  ggtitle("KEGG Pathway Enrichment Analysis")
ggsave("kegg_enrichment_dotplot.png", plot = kegg_dotplot)
print(go_dotplot)
print(kegg_dotplot)
