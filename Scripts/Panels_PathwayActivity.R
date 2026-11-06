suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(ggrepel)
  library(TCGAbiolinks); library(survival); library(survminer);
  library(lme4); library(lmerTest); library(glmmTMB); library(rstatix);
  library(ggpubr); library(stringr)
})

outDir <- "BioinformaticAnalysis_Review_Maestrini_etAl/AnalysisResults/"
dir.create(outDir)

################################################################################
###========================= Clinical Data Merge ============================###
################################################################################

## Download TCGA Clinical data
clinical <- GDCquery_clinic(project = "TCGA-COAD",type = "clinical")

## Overall Survival (OS) Analysis data preparation
osCol <- which(colnames(clinical) %in% c("vital_status", "days_to_death",
                                         "days_to_last_follow_up",
                                         "ajcc_pathologic_stage", "submitter_id", 
                                         "ajcc_pathologic_n", "ajcc_pathologic_m"))
clinical <- clinical[,osCol]

## Preparing clinical groups
clinical <- clinical %>%
  mutate(Stage = paste("Stage", str_extract(ajcc_pathologic_stage, "IV|III|II|I")))

################################################################################
###====================== Load TCGA SpliceSeq Data ==========================###
################################################################################

myo6_raw <- read.delim(PSI_PATH)
myo6_raw <- myo6_raw[2, ]   # row 2: cassette exon (SE event)

# Coerce sample columns to numeric (SpliceSeq occasionally exports as character)
myo6_raw <- myo6_raw %>%
  mutate(across(11:ncol(.), ~ suppressWarnings(as.numeric(.))))

# Pivot to long format for filtering and barcode cleaning
psi_long <- pivot_longer(
  myo6_raw,
  cols      = colnames(myo6_raw)[11:ncol(myo6_raw)],
  names_to  = "PatientID",
  values_to = "MYO6_PSI"
) %>%
  filter(!is.na(MYO6_PSI)) %>%   # SpliceSeq uses NA for missing/low-coverage events
  mutate(
    Sample    = ifelse(grepl("Norm", PatientID), "Normal", "Tumor"),
    PatientID = gsub("_", "-", PatientID),
    PatientID = gsub("-Norm", "", PatientID)
  ) %>%
  filter(Sample == "Tumor")       # restrict to tumor samples only

# =============================================================================
# SECTION 1: Download TCGA-COAD STAR counts
# =============================================================================

query <- GDCquery(
  project       = "TCGA-COAD",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type   = "Primary Tumor"   # exclude adjacent normals and metastatic
)

GDCdownload(query, method = "api", directory = "Datasets/")

OUT_DIR <- "Output/RBM47/"
se <- GDCprepare(
  query,
  save          = TRUE,
  save.filename = file.path(OUT_DIR, "COAD_se.rda"),
  directory     = "Datasets/"
)

# =============================================================================
# SECTION 2: Extract expression and apply log2(TPM + 1)
# =============================================================================
# GDCprepare returns a SummarizedExperiment with assays:
#   unstranded        → raw counts (library-size dependent, NOT suitable for ssGSEA)
#   tpm_unstranded    → pre-computed TPM  ← use this
#   fpkm_unstranded   → pre-computed FPKM
#   fpkm_uq_unstranded→ upper-quartile FPKM
#
# TPM is preferred over FPKM for ssGSEA: TPM values within a sample sum to 1e6,
# making cross-sample rank normalization (applied inside ssGSEA2) more stable.
# log2(x+1) compresses the dynamic range and reduces the influence of very
# highly expressed genes on per-sample ranking.

tpm_mat <- assay(se, "tpm_unstrand")   # genes × samples
log2tpm  <- log2(tpm_mat + 1)

cat(sprintf("Expression matrix: %d genes × %d samples\n",
            nrow(log2tpm), ncol(log2tpm)))

# =============================================================================
# SECTION 3: Gene symbol conversion + deduplication
# =============================================================================
# STAR counts use ENSEMBL gene IDs (e.g. ENSG00000000003.15) with version suffix.
# ssGSEA2 and GMT files use HGNC symbols → convert via rowData(se)$gene_name.
# Using the SE's own annotation avoids ENSEMBL version mismatch issues.

row_info <- as.data.frame(rowData(se)) %>%
  dplyr::select(gene_id, gene_name, gene_type)

# Restrict to protein-coding genes: reduces matrix from ~60k to ~19k genes,
# removes lncRNA/pseudogene noise from ssGSEA rank normalization, and speeds
# up GCT writing and ssGSEA2 computation substantially.
protein_coding_ids <- row_info %>%
  filter(gene_type == "protein_coding") %>%
  pull(gene_id)

log2tpm_pc <- log2tpm[rownames(log2tpm) %in% protein_coding_ids, ]

# Build ENSEMBL → symbol mapping table
id_to_symbol <- row_info %>%
  filter(gene_id %in% rownames(log2tpm_pc)) %>%
  dplyr::rename(ensembl_id = gene_id, symbol = gene_name) %>%
  dplyr::select(ensembl_id, symbol)

# Assign gene symbols as rownames
log2tpm_pc <- log2tpm_pc[id_to_symbol$ensembl_id, ]
rownames(log2tpm_pc) <- id_to_symbol$symbol

# Resolve duplicate symbols (multiple ENSEMBL IDs → same HGNC symbol).
# Strategy: keep the row with the highest mean expression across samples,
# as it most likely represents the canonical, actively transcribed locus.
row_means  <- rowMeans(log2tpm_pc)
log2tpm_pc <- log2tpm_pc[order(row_means, decreasing = TRUE), ]
log2tpm_pc <- log2tpm_pc[!duplicated(rownames(log2tpm_pc)), ]

cat(sprintf("After protein-coding filter + deduplication: %d genes\n", nrow(log2tpm_pc)))

## Deduplicate sampels, keeping the best available
sample_meta <- as.data.frame(colData(se)) %>%
  transmute(barcode,
            patient         = substr(barcode, 1, 12),   # == clinic$submitter_id
            shortLetterCode) %>%
  filter(shortLetterCode == "TP")                # tumour only for stage comparisons

dedup <- function(df, lib_size, require_A = FALSE) {
  fields   <- strsplit(df$barcode, "-", fixed = TRUE)
  df$vial  <- vapply(fields, function(x) substr(x[4], nchar(x[4]), nchar(x[4])), character(1))
  df$lib   <- unname(lib_size[df$barcode])
  
  message("Patients without any vial-A sample: ",
          sum(!(df$patient %in% df$patient[df$vial == "A"])),
          if (require_A) " (dropped)" else " (kept with best available vial)")
  if (require_A) df <- df[df$vial == "A", , drop = FALSE]
  
  df <- df[order(df$patient, df$vial, -df$lib, df$barcode), ]
  df[!duplicated(df$patient), , drop = FALSE]
}

sample_meta <- dedup(sample_meta, lib_size = colSums(log2tpm))
stopifnot(!anyDuplicated(sample_meta$patient))

merged <- left_join(sample_meta, clinical, by = c("patient" = "submitter_id")) %>%
  as.data.frame()
rownames(merged) <- merged$barcode

log2tpm_filt <- log2tpm_pc[,colnames(log2tpm_pc) %in% sample_meta$barcode]

model <- progeny::model_human_full
head(model)

model <- model %>%
  dplyr::group_by(pathway) %>%
  dplyr::arrange(desc(p.value)) %>%
  slice_head(.,n=500) %>%
  ungroup()

str(model)

model[1:2] <- sapply(model[1:2], FUN = as.character)

res_decoupleR_mlm <- decoupleR::run_mlm(mat = log2tpm_filt, 
                               network = model, 
                               .source = "pathway", 
                               .target = 'gene', 
                               .mor = "weight", na.rm = T)
res_decoupleR_ulm <- decoupleR::run_ulm(mat = log2tpm_filt, 
                                        network = model, 
                                        .source = "pathway", 
                                        .target = 'gene', 
                                        .mor = "weight", na.rm = T)

res_decoupleR <- decoupleR::decouple(mat = log2tpm_filt, 
                                        network = model, 
                                        .source = "pathway", 
                                        .target = 'gene',
                                     statistics = c("mlm", "fgsea", "ulm"),
                                     args = list(
                                       mlm = list(.mor = "weight"),
                                       ulm = list(.mor = "weight")
                                     ))
res_decoupleR_consensus <- decoupleR::run_consensus(res_decoupleR)

wnt_consensus <- res_decoupleR_consensus[res_decoupleR_consensus$source == "WNT",]


merge <- merge(res_decoupleR_consensus, sample_meta, by.x = "condition", by.y = "barcode")

merge <- merge(merge, psi_long, by.x = "patient", by.y = "PatientID")

wnt <- merge[merge$source == "WNT",]

wnt <- merge(wnt, clinical, by.x = "patient", by.y = "submitter_id")



stat.test <- wnt %>%
  wilcox_test(score ~ Stage,
              comparisons = list(c("Stage I", "Stage II"),
                                 c("Stage I", "Stage III"),
                                 c("Stage I", "Stage IV"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")   

wnt <- wnt[wnt$Stage != "Stage NA",]

BoxPlot <- ggplot(wnt, aes(x = Stage, y = score, fill = Stage)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3, show.legend = F) +
  scale_fill_manual(values = c("grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage I",])), x = 1, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage II",])), x = 2, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage III",])), x = 3, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage IV",])), x = 4, y = -0.8) +
  scale_y_continuous(breaks = seq(-0.9, 0.6, by = 0.2), limits = c(-0.9, 0.9)) +
  xlab(NULL) +
  ylab("Wnt Pathway Activity") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                        label = "p.adj",
                                        y.position = c(0.6, 0.7, 0.8),
                                        tip.length = 0.05,
                                        size = 10, p.format.style = "scientific")

ggsave(plot = BoxPlot, filename = file.path(outDir, "WntPathway_BoxPlot_Stage.pdf"), device = "pdf",
       height = 10, width = 15, units = "in")





q25 <- quantile(wnt$MYO6_PSI, .25)
q50 <- quantile(wnt$MYO6_PSI, .50)
q75 <- quantile(wnt$MYO6_PSI, .75)
wnt$Split <- case_when(wnt$MYO6_PSI < q25 ~ "Iq",
                       wnt$MYO6_PSI >= q25 & wnt$MYO6_PSI < q50 ~ "IIq",
                       wnt$MYO6_PSI >= q50 & wnt$MYO6_PSI < q75 ~ "IIIq",
                       wnt$MYO6_PSI >= q75 ~ "IVq")

stat.test <- wnt %>%
  wilcox_test(score ~ Split,
              comparisons = list(c("Iq", "IIq"),
                                 c("Iq", "IIIq"),
                                 c("Iq", "IVq"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")   

wnt$Split <- factor(wnt$Split, levels = c("Iq", "IIq", "IIIq", "IVq"))

BoxPlot <- ggplot(wnt, aes(x = Split, y = score, fill = Split)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3, show.legend = F) +
  scale_fill_manual(values = c("grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage I",])), x = 1, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage II",])), x = 2, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage III",])), x = 3, y = -0.8) +
  annotate("text", label = paste0("N=", nrow(wnt[wnt$Stage == "Stage IV",])), x = 4, y = -0.8) +
  scale_y_continuous(breaks = seq(-0.9, 0.6, by = 0.2), limits = c(-0.9, 0.9)) +
  xlab(NULL) +
  ylab("Wnt Pathway Activity") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                        label = "p.adj",
                                        y.position = c(0.6, 0.7, 0.8),
                                        tip.length = 0.05,
                                        size = 8, p.format.style = "scientific")

ggsave(plot = BoxPlot, filename = file.path(outDir, "WntPathway_BoxPlot_PsiSplit.pdf"), device = "pdf",
       height = 10, width = 15, units = "in")
