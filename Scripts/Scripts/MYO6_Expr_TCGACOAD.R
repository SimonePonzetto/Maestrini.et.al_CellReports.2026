#Intial Setup

if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
BiocManager::install("TCGAbiolinks")
library(TCGAbiolinks)
library(SummarizedExperiment)
library(ggplot2)
BiocManager::install("DESeq2")
library(DESeq2)

#Function for Identifiying Upregulated and Downregulated genes

get_upregulated <- function(df){
  key <- intersect(rownames(df)[which(df$log2FoldChange>=1)],
                   rownames(df)[which(df$pvalue<=0.05)])
  
  results <- as.data.frame((df)[which(rownames(df) %in% key),])
  return(results)
}
get_downregulated <- function(df){
  key <- intersect(rownames(df)[which(df$log2FoldChange<=-1)],
                   rownames(df)[which(df$pvalue<=0.05)])
  
  results <- as.data.frame((df)[which(rownames(df) %in% key),])
  return(results)
}

#Downloading and Data Wrangling

query <- GDCquery(project = "TCGA-PRAD", 
                  data.category = "Gene expression",
                  data.type = "Gene expression quantification",
                  experimental.strategy = "RNA-Seq",
                  platform = "Illumina HiSeq",
                  file.type = "results",
                  legacy = TRUE)
GDCdownload(query, method = "api", files.per.chunk = 100,
            directory = "/content/Data")
mrna_df <- GDCprepare(query, directory = "/content/Data")

# Remove columns we dont need, keep counts

mrna_meta <- se$sample
mrna_meta <- cbind(mrna_meta, se$definition)
se <- assay(se)
delim_fn = function(x, n, i){
  do.call(c, lapply(x, function(X)
    paste(unlist(strsplit(X, "-"))[(n+1):(i)], collapse = "-")))
}
colnames(se) <- delim_fn(x = colnames(se), n = 0, i = 4)
mrna_meta <- as.data.frame(mrna_meta)
se <- as.data.frame(se)

# Remove metastatic sample

metastatic_key <- mrna_meta[which(mrna_meta[,2] == "Metastatic"),]
mrna_meta <- mrna_meta[!mrna_meta[,2] == metastatic_key[,2],]
se <- se[, -grep(paste0(metastatic_key[,1]), colnames(se))]
mrna_meta[,2] <- as.character(mrna_meta[,2])
mrna_meta[,2] <- gsub("Primary solid Tumor", "Tumor", mrna_meta[,2])
mrna_meta[,2] <- gsub("Solid Tissue Normal", "Normal", mrna_meta[,2])
mrna_meta[,2] <- as.factor(mrna_meta[,2])
levels(mrna_meta[,2])
colnames(mrna_meta) <- c("cases", "Condition")

# DESeq2 Analysis


dds <- DESeqDataSetFromMatrix(countData = se, colData = mrna_meta, design = ~Condition)
keep <- rowSums(counts(dds) >= 20) >= 10
dds <- dds[keep,]
dds$Condition <- relevel(dds$Condition, ref = "Normal")

##Run DE Analysis---------------------------------------------------------------
set.seed(123)
results <- DESeq(dds, test = "Wald", fitType = "parametric")
resultsNames(results)

res0 <- DESeq2::results(object = results, name = "Condition_Tumor_vs_Normal", pAdjustMethod = "BH")
res_lfcshrk <- lfcShrink(results, coef = "Condition_Tumor_vs_Normal", res = res0, type = "apeglm")
res_lfcshrk <- as.data.frame(res_lfcshrk)
res_lfcshrk$Gene <- rownames(res_lfcshrk)
res_lfcshrk$Rnk <- res_lfcshrk$log2FoldChange * (-log10(res_lfcshrk$padj))
res_lfcshrk$Rnk <- ifelse(is.infinite(res_lfcshrk$Rnk), max(res_lfcshrk[is.finite(res_lfcshrk$Rnk),"Rnk"]), res_lfcshrk$Rnk)

counts <- counts(results, normalized = T)
Final <- cbind(res_lfcshrk, counts)
Final$Gene <- gsub("\\.[0-9]{1,2}", "", Final$Gene)

write.csv(Final, file = paste0("results/", Comparison, "_DESeq2_Results.csv"), row.names = F)
writexl::write_xlsx(Final, paste0("results/", Comparison, "_DESeq2_Results.xlsx"))

rnk <- Final[!is.na(Final$Rnk),]
write.table(rnk$Rnk, row.names = rnk$Gene, quote = F, sep = "\t", col.names = F,
            file = paste0("results/", Comparison, "_PreRankedList.rnk"))

##Plotting----------------------------------------------------------------------
plotMA(results)

vsd <- vst(dds, blind = T)

distMtx <- dist(t(assay(vsd)))
mat <- as.matrix(distMtx)
color <- colorRampPalette(brewer.pal(name = "Greys", n = 9))
rownames(mat) <- colnames(mat) <- with(colData(dds),
                                       paste(Sample, sep=" : "))

pdf(paste0("results/", Comparison, "_DistanceMatrix.pdf"), width = 8, height = 6)
heatmap.2(mat, trace="none", margin=c(13, 13),
          col = paletteer_c("ggthemes::Classic Gray", 60),
          main = paste0("Distance Matrix\n[", Comparison, "]"), key = F)
dev.off()

## look at PC variance trough plotPCA top=500 directly
pca <- as.data.frame(plotPCA(vsd, intgroup="Sample", ntop=500, returnData = T))

pc1 <- 98
pc2 <- 1

pdf(paste0("results/", Comparison, "_PCAplot.pdf"), width = 8, height = 6)
ggplot(pca, aes(x = PC1, y = PC2, colour = Condition, label = Sample)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("#0072B2", "#D55E00")) +
  geom_label_repel(colour = "black", force = 2) +
  theme_minimal() +
  labs(title = "PCA", subtitle = paste0(Comparison), colour = "RBM47") +
  xlab(paste0("PC1 (", pc1, "%)")) +
  ylab(paste0("PC2 (", pc2, "%)")) +
  theme(
    axis.title = element_text(size = 10, face = "bold", color = "black"),
    axis.text = element_text(size = 8, color = "black"),
    axis.line = element_line(size = 0.4, color = "black"),
    axis.ticks = element_line(size = 0.4, color = "black"),
    axis.ticks.length = unit(2, "pt"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right",
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(size = 0.4, fill = NA, color = "black"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = unit(c(2, 2, 2, 2), "mm")
  )
dev.off()

volcano <- data.frame(
  Log10PVal = -log10(Final$padj),
  Log2FC = Final$log2FoldChange,
  Gene = Final$Gene,
  rnk = Final$Rnk
)
volcano <- na.omit(volcano)

volcano$Log10PVal <- ifelse(is.infinite(volcano$Log10PVal), max(volcano[is.finite(volcano$Log10PVal), "Log10PVal"]), volcano$Log10PVal)

volcano <- volcano %>%
  mutate(gene_type = case_when(Log2FC >= 1 & Log10PVal >= 1 ~ "up",
                               Log2FC <= -1 & Log10PVal >= 1 ~ "down",
                               TRUE ~ "ns"))  

topGenes <- order(volcano$rnk, decreasing = T)
topGenes <- volcano$Gene[topGenes][c(1:10, (length(topGenes)-9):length(topGenes))] 

topGenesDF <- volcano[volcano$Gene %in% topGenes, ]

pdf(paste0("results/", Comparison, "_VolcanoPlot.pdf"), width = 12, height = 8)
ggplot(volcano, aes(x = Log2FC, y = Log10PVal, colour = gene_type, label = Gene)) +
  geom_point() +
  geom_label_repel(data = topGenesDF, aes(label = Gene), size = 3, colour = "black", seed = 123, max.overlaps = 20) +  
  scale_color_manual(values = c("blue4", "grey", "red3")) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  labs(title = "Volcano Plot", subtitle = paste0(Comparison)) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))
dev.off()

## Save RDS
saveRDS(results, paste0("results/", Comparison, "_ResultsObject.rds"))


## Gene-specific violin
gene <- "ENSG00000196586"
gene_df <- Final[Final$Gene == gene,]
gene_df_longer <- pivot_longer(gene_df, cols = colnames(gene_df)[8:ncol(gene_df)], names_to = "Sample", values_to = "Expression")
gene_df_longer$Group <- mrna_meta$Condition
# Minimal publication-ready version

# Load required libraries
library(ggplot2)
library(dplyr)
library(rstatix)
library(ggpubr)

gene_df_longer$Group <- factor(gene_df_longer$Group, levels = c("Normal", "Tumor", "Recurrent Solid Tumor"))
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
  geom_boxplot(width = 0.1, alpha = 0.8, color = "black", 
               outlier.shape = 21, show.legend = F, notch = T) +
  geom_text(label = "N=41", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=481", aes(x = 2, y = 0.10)) +
  scale_fill_manual(values = c("#0072B2", "#D55E00")) +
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

ggsave(filename = paste0("Output/", gene, "_ViolinPlot.pdf"), plot = p_with_details, device = "pdf", width = 6, height = 6)






# Create the plot with statistics
p <- ggplot(gene_df_longer, aes(x = CMS_final_network_plus_RFclassifier_in_nonconsensus_samples, y = Expression, fill = CMS_final_network_plus_RFclassifier_in_nonconsensus_samples)) +
  #geom_violin(alpha = 0.7, color = "black") +
  geom_boxplot(width = 0.1, alpha = 0.8, color = "black", 
               outlier.shape = 21, show.legend = F, notch = T) +
  geom_text(label = "N=41", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=71", aes(x = 2, y = 0.10)) +
  geom_text(label = "N=145", aes(x = 3, y = 0.10)) +
  geom_text(label = "N=54", aes(x = 4, y = 0.10)) +
  geom_text(label = "N=99", aes(x = 5, y = 0.10)) +
  scale_fill_manual(values = c("darkgreen", "#9ddceb", "#69bed1", "#318ea3", "#114e5c")) +
  labs(y = "Expression Levels", x = NULL) +
  ylim(0, 10000) +
  guides(fill = guide_legend(title = "Condition")) +
  theme_minimal(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "top", text = element_text(family = "Helvetica")
  )


print(p)

##Run pairwise Wilcoxon tests with correction
stat.test <- gene_df_longer %>%
  wilcox_test(Expression ~ CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
              comparisons = list(c("Normal", "CMS1"),
                                 c("Normal", "CMS2"),
                                 c("Normal", "CMS3"),
                                 c("Normal", "CMS4"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
plotViolin <- p + stat_pvalue_manual(stat.test,
                                              label = "p.adj",
                                              y.position = c(8000, 8500, 9000, 9500),
                                              tip.length = 0.02,
                                              size = 8, p.format.style = "scientific")
ggsave(plot = plotViolin, filename = "Output/ViolinPlot_MYO6_CMS.pdf", device = "pdf",
       height = 12, width = 12, units = "in")
