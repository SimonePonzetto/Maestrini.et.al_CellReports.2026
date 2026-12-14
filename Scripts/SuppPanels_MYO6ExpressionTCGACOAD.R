# ==============================================================================
# SECTION 1: Download TCGA-COAD STAR counts
# ==============================================================================

query <- GDCquery(
  project       = "TCGA-COAD",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query, method = "api", directory = "Datasets/")

se <- GDCprepare(
  query,
  directory     = "Datasets/"
)

seAssay <- assay(se)

# ==============================================================================
# SECTION 2: Upload the PSI for MYO6
# ==============================================================================
myo6_psi_t <- read.delim("Datasets/PSI_download_COAD.txt")
myo6_psi_t <- myo6_psi_t[,13:15]

# ==============================================================================
# SECTION 3: Filter & Keep Single replicates
# ==============================================================================
# Since transcriptome sequencing has more patients than PSI data, and since
# we are not interested in doing whole cohort gene expression comparison, I filter
# and keep just the same patients as for TCGA SpliceSeq data. 
se_anno <- tibble(barcode = colnames(seAssay)) %>%
  mutate(
    PatientID = substr(barcode, 1, 12),
    Sample = case_when(
      substr(barcode, 14, 15) == "01" ~ "Tumor",
      substr(barcode, 14, 15) == "11" ~ "Normal",
      TRUE ~ NA_character_          
    )
  )

wanted <- myo6_psi_t %>%
  select(PatientID, Sample, MYO6_PSI)

stopifnot(!anyDuplicated(wanted[, c("PatientID", "Sample")]))

matched <- wanted %>%
  inner_join(se_anno, by = c("PatientID", "Sample")) %>%
  arrange(PatientID, Sample, barcode) %>%
  distinct(PatientID, Sample, .keep_all = TRUE)

counts_sub <- seAssay[, matched$barcode, drop = FALSE]

counts_tbl <- data.frame(gene_id = rownames(counts_sub),
                         counts_sub,
                         check.names = FALSE)

stopifnot(identical(colnames(counts_sub), matched$barcode))
table(matched$Sample)
anti_join(wanted, se_anno, by = c("PatientID", "Sample"))  

# ==============================================================================
# SECTION 4: DESeq2
# ==============================================================================
rownames(matched) <- matched$barcode

dds <- DESeqDataSetFromMatrix(countData = seAssay, colData = matched, design = ~Sample)
keep <- rowSums(counts(dds) >= 20) >= 10
dds <- dds[keep,]
dds$Condition <- relevel(dds$Sample, ref = "Normal")

##Run DE Analysis---------------------------------------------------------------
set.seed(123)
results <- DESeq(dds, test = "Wald", fitType = "parametric")
resultsNames(results)

res0 <- DESeq2::results(object = results, name = "Sample_Tumor_vs_Normal", pAdjustMethod = "BH")
res_lfcshrk <- lfcShrink(results, coef = "Sample_Tumor_vs_Normal", res = res0, type = "apeglm")
res_lfcshrk <- as.data.frame(res_lfcshrk)
res_lfcshrk$Gene <- rownames(res_lfcshrk)
res_lfcshrk$Rnk <- res_lfcshrk$log2FoldChange * (-log10(res_lfcshrk$padj))
res_lfcshrk$Rnk <- ifelse(is.infinite(res_lfcshrk$Rnk), max(res_lfcshrk[is.finite(res_lfcshrk$Rnk),"Rnk"]), res_lfcshrk$Rnk)

counts <- counts(results, normalized = T)
Final <- cbind(res_lfcshrk, counts)
Final$Gene <- gsub("\\.[0-9]{1,2}", "", Final$Gene)

# ==============================================================================
# SECTION 5: Plotting
# ==============================================================================
## Gene-specific violin
gene <- "ENSG00000196586"
gene_df <- Final[Final$Gene == gene,]
gene_df_longer <- pivot_longer(gene_df, cols = colnames(gene_df)[8:ncol(gene_df)], names_to = "Sample", values_to = "Expression")
gene_df_longer$Group <- matched$Sample
# Minimal publication-ready version

# Load required libraries
library(ggplot2)
library(dplyr)
library(rstatix)
library(ggpubr)

gene_df_longer$Group <- factor(gene_df_longer$Group, levels = c("Normal", "Tumor"))
gene_df_longer <- gene_df_longer[gene_df_longer$Group != "Recurrent Solid Tumor",]
gene_df_longer$Sample <- gsub("-01A", "", gene_df_longer$Sample)

gene_df_longer <- merge(gene_df_longer, cms_subtypes, by.x = "Sample", by.y = "sample", all.x = T)
gene_df_longer$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples <- ifelse(gene_df_longer$Group == "Normal", "Normal",
                                                                                     gene_df_longer$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples)

gene_df_longer$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples <- factor(gene_df_longer$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
                                                                                     levels = c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"))
gene_df_longer <- gene_df_longer[gene_df_longer$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples %in% c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"),]

# Create the plot with statistics
p <- ggplot(gene_df_longer, aes(x = Group, y = Expression, fill = Group)) +
  #geom_violin(alpha = 0.7, color = "black") +
  geom_boxplot(width = 0.1, color = "black", show.legend = F, notch = T, outliers = F) +
  annotate("text", label = paste0("N=", nrow(gene_df_longer[gene_df_longer$Group == "Normal",])), x = 1, y = 0.10) + 
  annotate("text", label = paste0("N=", nrow(gene_df_longer[gene_df_longer$Group == "Tumor",])), x = 2, y = 0.10) + 
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  labs(y = "Expression Levels", x = NULL) +
  guides(fill = guide_legend(title = "Condition")) +
  theme_minimal(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "top", text = element_text(family = "Helvetica")
  )

p_with_details <- p + 
  labs(
    subtitle = paste(
      "Log2FC: ", round(gene_df$log2FoldChange, digits = 2), "\np.Adjusted: ", format(gene_df$padj, digits=3)
    )
  )

print(p_with_details)

ggsave(filename = paste0("AnalysisResults/", gene, "_ViolinPlot.pdf"), plot = p_with_details, device = "pdf", width = 6, height = 6)
