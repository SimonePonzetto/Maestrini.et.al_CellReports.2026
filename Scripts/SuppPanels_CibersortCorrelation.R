suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(stringr)
  library(TCGAbiolinks); library(SummarizedExperiment)
  library(e1071); library(preprocessCore)   ## required internally by CIBERSORT.R
})

outDir  <- "BioinformaticAnalysis_Review_Maestrini_etAl/AnalysisResults"
dataDir <- "BioinformaticAnalysis_Review_Maestrini_etAl/Datasets"
dir.create(outDir, showWarnings = FALSE)

################################################################################
###============================= Data Loading ===============================###
################################################################################

## Import MYO6 TCGA SpliceSeq data
myo6_psi <- read.delim(file.path(dataDir, "PSI_download_COAD.txt"))
myo6_psi <- myo6_psi[2, ]  ## keep just the cassette (SpliceSeq only has aggregated data)
myo6_psi <- myo6_psi %>%
  mutate(across(11:509, ~ suppressWarnings(as.numeric(.))))

## Data formatting
myo6_psi_t <- pivot_longer(
  myo6_psi,
  names_to  = "PatientID",
  values_to = "MYO6_PSI",
  cols      = colnames(myo6_psi)[11:509]
)
rm(myo6_psi)

myo6_psi_t <- myo6_psi_t[!is.na(myo6_psi_t$MYO6_PSI), ]
myo6_psi_t$Sample    <- ifelse(grepl("Norm", myo6_psi_t$PatientID), "Normal", "Tumor")
myo6_psi_t$PatientID <- gsub("_", "-", myo6_psi_t$PatientID)
myo6_psi_t$PatientID <- gsub("-Norm", "", myo6_psi_t$PatientID)

################################################################################
###========================= Clinical Data Merge ============================###
################################################################################

clinical <- GDCquery_clinic(project = "TCGA-COAD", type = "clinical")

clinical <- clinical %>%
  mutate(Stage = str_extract(ajcc_pathologic_stage, "IV|III|II|I"),
         Stage = ifelse(is.na(Stage), NA_character_, paste("Stage", Stage)),
         M = case_when(grepl("M0", ajcc_pathologic_m) ~ "M0",
                       grepl("M1", ajcc_pathologic_m) ~ "M1",
                       TRUE ~ NA_character_),
         N = case_when(grepl("N0", ajcc_pathologic_n) ~ "N0",
                       grepl("N1", ajcc_pathologic_n) ~ "N1",
                       grepl("N2", ajcc_pathologic_n) ~ "N2",
                       TRUE ~ NA_character_)) %>%
  select(submitter_id, Stage, M, N)

## Merge with PSI values; tumors only, since the PSI-immune question is within tumors
patientTable <- merge(myo6_psi_t, clinical, by.x = "PatientID", by.y = "submitter_id")
patientTable_tumOnly <- patientTable[patientTable$Sample == "Tumor", ]

################################################################################
###============================= Tumor Purity ===============================###
################################################################################

purity <- Tumor.purity
purity$pID <- gsub("-01[A,B,C]", "", purity$Sample.ID)
purity <- purity[purity$pID %in% patientTable_tumOnly$PatientID, ]
purity <- purity[!duplicated(purity$pID), ]   ## one purity estimate per patient
purity$CPE <- as.numeric(gsub(",", ".", as.character(purity$CPE)))

################################################################################
###============================= CIBERSORT Input ============================###
################################################################################

## LM22 signature genes (HGNC symbols)
sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
lm22       <- read.delim(sig_matrix, check.names = FALSE)
lm22_genes <- lm22[, 1]

################################################################################
###============================= TCGA COAD Counts ===========================###
################################################################################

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

################################################################################
###================================= Log2TPM ================================###
################################################################################
tpm_mat <- assay(se, "tpm_unstrand")   # genes × samples
log2tpm  <- log2(tpm_mat + 1)

cat(sprintf("Expression matrix: %d genes × %d samples\n",
            nrow(log2tpm), ncol(log2tpm)))

################################################################################
###============================== Deduplication =============================###
################################################################################

row_info <- as.data.frame(rowData(se)) %>%
  dplyr::select(gene_id, gene_name, gene_type)

# Restrict to protein-coding genes: reduces matrix from ~60k to ~19k genes,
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

## Mixture file: first column = gene symbols, header = patient IDs
mixture_file <- file.path(outDir, "CIBERSORT_mixture_COAD_TPM.txt")
write.table(data.frame(GeneSymbol = rownames(log2tpm_filt), log2tpm_filt, check.names = FALSE),
            mixture_file, sep = "\t", quote = FALSE, row.names = FALSE)

################################################################################
###============================= CIBERSORT ==================================###
################################################################################

source(file.path("CIBERSORT.R"))   ## Newman lab script, licensed for academic use

cib_rds <- file.path(outDir, "CIBERSORT_COAD_tumor_LM22.rds")
if (file.exists(cib_rds)) {
  cib_res <- readRDS(cib_rds)
} else {
  set.seed(1234)
  cib_res <- CIBERSORT::cibersort(sig_matrix   = CIBERSORT::LM22,
                       mixture_file = mixture_file,
                       perm = 100, QN = FALSE)
  saveRDS(cib_res, cib_rds)
}

cell_types <- setdiff(colnames(cib_res), c("P-value", "Correlation", "RMSE"))
stopifnot(length(cell_types) == 22)

## Keep samples with a reliable deconvolution (CIBERSORT P < 0.05)
cib_df <- data.frame(PatientID = rownames(cib_res), cib_res, check.names = FALSE)
cib_df <- cib_df[cib_df$`P-value` < 0.05, ]
message("Tumors passing CIBERSORT P < 0.05: ", nrow(cib_df), " of ", nrow(cib_res))

## Lymphoid composite (Myeloid = 1 - Lymphoid in relative mode, so it is not tested separately)
lymphoid_types  <- grep("^B cells|^Plasma|^T cells|^NK cells", cell_types, value = TRUE)
cib_df$Lymphoid <- rowSums(cib_df[, lymphoid_types, drop = FALSE])
features        <- c(cell_types, "Lymphoid")

cib_df$PatientID <- sub("^((?:[^-]+-){2}[^-]+).*", "\\1", cib_df$PatientID)
################################################################################
###============================= Merge Tables ===============================###
################################################################################

corTable <- patientTable_tumOnly %>%
  distinct(PatientID, .keep_all = TRUE) %>%
  inner_join(purity %>% select(PatientID = pID, CPE), by = "PatientID") %>%
  inner_join(cib_df, by = "PatientID") %>%
  drop_na(MYO6_PSI, CPE, Stage)

message("Tumors with PSI, purity, stage and CIBERSORT: ", nrow(corTable))

################################################################################
###========================= PSI-Immune Correlation =========================###
################################################################################

## Residualize PSI and each immune feature on purity (CPE) and stage
psi_resid  <- resid(lm(corTable$MYO6_PSI ~ corTable$CPE + corTable$Stage))
frac_resid <- sapply(features, function(f)
  resid(lm(corTable[[f]] ~ corTable$CPE + corTable$Stage)))

corRes <- lapply(features, function(f) {
  raw <- cor.test(corTable$MYO6_PSI, corTable[[f]], method = "spearman", exact = FALSE)
  par <- cor.test(psi_resid, frac_resid[, f], method = "spearman", exact = FALSE)
  data.frame(Feature     = f,
             rho_raw     = unname(raw$estimate), p_raw     = raw$p.value,
             rho_partial = unname(par$estimate), p_partial = par$p.value)
}) %>%
  bind_rows() %>%
  mutate(FDR_raw     = p.adjust(p_raw, method = "BH"),
         FDR_partial = p.adjust(p_partial, method = "BH")) %>%
  arrange(FDR_partial)

write.csv(corRes, file.path(outDir, "CIBERSORT_MYO6_PSI_correlations_COAD.csv"),
          row.names = FALSE)

################################################################################
###============================= Visualization ==============================###
################################################################################

corRes$Significant <- ifelse(corRes$FDR_partial < 0.05, "FDR < 0.05", "n.s.")

plotBar <- ggplot(corRes, aes(x = reorder(Feature, rho_partial),
                              y = rho_partial, fill = Significant)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("FDR < 0.05" = "firebrick", "n.s." = "grey70")) +
  xlab(NULL) +
  ylab("Partial Spearman rho") +
  theme_minimal(base_size = 24, base_family = "Helvetica")
ggsave(file.path(outDir, "Correlation_PSI_CIBERSORT_bar.pdf"), plotBar,
       height = 8, width = 10, units = "in")

## Residual scatter for the six strongest features
top_feat  <- head(corRes$Feature, 6)
scatterDf <- bind_rows(lapply(top_feat, function(f)
  data.frame(Feature = f, PSI_resid = psi_resid, Frac_resid = frac_resid[, f])))
scatterDf$Feature <- factor(scatterDf$Feature, levels = top_feat)

labelDf <- corRes[corRes$Feature %in% top_feat, c("Feature", "rho_partial", "FDR_partial")]
labelDf$label   <- sprintf("rho = %.2f\nFDR = %.2g", labelDf$rho_partial, labelDf$FDR_partial)
labelDf$Feature <- factor(labelDf$Feature, levels = top_feat)

plotScatter <- ggplot(scatterDf, aes(x = Frac_resid, y = PSI_resid)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_smooth(method = "lm", colour = "firebrick") +
  geom_text(data = labelDf, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.3, size = 4, inherit.aes = FALSE) +
  facet_wrap(~ Feature, scales = "free_x") +
  xlab("Immune fraction (residual)") +
  ylab("MYO6 PSI (residual)") +
  theme_minimal(base_size = 14)
ggsave(file.path(outDir, "Correlation_PSI_CIBERSORT_scatter.pdf"), plotScatter,
       height = 8, width = 12, units = "in")