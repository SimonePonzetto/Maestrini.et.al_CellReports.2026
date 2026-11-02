# =============================================================================
# MYO6 PSI ~ Wnt/β-catenin ssGSEA Score Correlation — TCGA-COAD
# =============================================================================
# Author:  Simone @ IFOM
# Purpose: Test whether MYO6 cassette exon inclusion (PSI) correlates with
#          Wnt/β-catenin transcriptional activity across TCGA-COAD primary
#          tumors, globally and stratified by CMS subtype.
#
# Input:
#   - TCGA-COAD STAR counts (downloaded via TCGAbiolinks)
#   - MYO6 PSI values from TCGA SpliceSeq (PSI_download_COAD.txt)
#   - Hallmark WNT_BETA_CATENIN_SIGNALING gene set (.gmt)
#   - CMS labels from Guinney et al. 2015 (cms_labels_public_all.txt)
#
# Method:
#   ssGSEA2 (Barbie et al. 2009, Nature) for per-sample Wnt activity scoring.
#   Spearman rank correlation (appropriate: PSI is bounded [0,1], ES unbounded).
#   CMS stratification per Guinney et al. 2015 (Nat Med).
#
# Key methodological note:
#   nperm = 0 → ssGSEA2 returns raw Enrichment Scores (ES), not normalized (NES).
#   This is intentional: NES requires a null distribution from permutations,
#   which is unnecessary when the downstream task is Spearman correlation
#   (rank-based, scale-invariant). Report as "ES" not "NES" in methods.
#
# Dependencies:
#   BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment"))
#   BiocManager::install("cmapR")                    # required before ssGSEA2
#   devtools::install_github("nicolerg/ssGSEA2")
#   install.packages(c("tidyverse", "ggpubr", "patchwork"))
# =============================================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(ssGSEA2)
library(tidyverse)
library(ggpubr)
library(patchwork)

# =============================================================================
# PATHS — edit before running
# =============================================================================

PSI_PATH  <- "Datasets/PSI_download_COAD.txt"
GMT_PATH  <- "Datasets/HALLMARK_WNT_BETA_CATENIN_SIGNALING.v2026.1.Hs.gmt"
CMS_PATH  <- "Datasets/cms_labels_public_all.txt"
OUT_DIR   <- "Output/wnt_myo6"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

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

tpm_mat <- assay(se, "tpm_unstranded")   # genes × samples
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

# =============================================================================
# SECTION 4: Barcode harmonization + intersection with PSI samples
# =============================================================================
# TCGA full barcode anatomy:
#   TCGA-AA-3562-01A-11R-A39D-07
#   └project┘└TSS┘└part┘└samp┘└vial┘└portion┘└plate┘└center┘
#
# GDCprepare colnames = full 28-char barcode.
# SpliceSeq sample IDs = patient-level (TCGA-AA-3562), underscores → hyphens.
#
# Harmonization steps:
#   1. substr(1,15) → "TCGA-AA-3562-01"  (patient + sample-type code)
#   2. gsub("-01","") → "TCGA-AA-3562"   (patient ID, matching SpliceSeq format)

expr_barcodes <- colnames(log2tpm_pc)
expr_ids      <- substr(expr_barcodes, 1, 15)
expr_ids      <- gsub("-01", "", expr_ids)

# Guard against duplicate patient IDs from multiple aliquots (rare in TCGA-COAD)
dupl_expr <- duplicated(expr_ids)
if (any(dupl_expr)) {
  cat(sprintf("Removing %d duplicate aliquots (keeping first occurrence)\n", sum(dupl_expr)))
  log2tpm_pc <- log2tpm_pc[, !dupl_expr]
  expr_ids   <- expr_ids[!dupl_expr]
}
colnames(log2tpm_pc) <- expr_ids

# --- Load and format MYO6 PSI from TCGA SpliceSeq ---
# SpliceSeq output: rows = splicing events, cols 1-10 = metadata, cols 11+ = samples.
# Row 2 = cassette exon event (the biologically relevant event for MYO6).
# Sample naming convention: TCGA_AA_3562_Norm / TCGA_AA_3562 (tumor, no suffix).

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

# Pivot back to wide format: 1 row (MYO6 event), samples as columns
psi_wide <- pivot_wider(psi_long, names_from = PatientID, values_from = MYO6_PSI)
# Drop metadata columns (cols 1-13 carry event-level annotation from the long pivot)
psi_wide <- psi_wide[, 14:ncol(psi_wide)]

# --- Intersect samples ---
common_samples <- intersect(colnames(log2tpm_pc), colnames(psi_wide))
cat(sprintf(
  "Samples — expression: %d | PSI: %d | intersection: %d\n",
  ncol(log2tpm_pc), ncol(psi_wide), length(common_samples)
))

if (length(common_samples) < 50)
  stop("Intersection < 50 samples — check barcode format in PSI file.")

# Subset both matrices to the common set, enforcing identical column order
log2tpm_final <- log2tpm_pc[, common_samples]
psi_final     <- psi_wide[, common_samples]

# Extract MYO6 PSI as a named numeric vector
myo6_psi <- as.numeric(psi_final[1, ])
names(myo6_psi) <- common_samples

cat(sprintf("MYO6 PSI — n=%d | mean=%.3f | sd=%.3f | NAs=%d\n",
            length(myo6_psi), mean(myo6_psi, na.rm = TRUE),
            sd(myo6_psi, na.rm = TRUE), sum(is.na(myo6_psi))))

# =============================================================================
# SECTION 5: GMT coverage QC
# =============================================================================
# Before running ssGSEA2, verify that enough WNT gene-set members are present
# in the expression matrix. Low coverage (<70%) invalidates the enrichment score.
# The most common cause is a failed symbol conversion, not genuine gene absence.

parse_gmt <- function(gmt_path) {
  lines <- readLines(gmt_path, warn = FALSE)
  setNames(
    lapply(lines, function(l) {
      parts <- strsplit(l, "\t")[[1]]
      list(name = parts[1], description = parts[2], genes = parts[-(1:2)])
    }),
    sapply(strsplit(lines, "\t"), `[[`, 1)
  )
}

gmt_list     <- parse_gmt(GMT_PATH)
wnt_set_name <- grep("WNT_BETA_CATENIN", names(gmt_list), value = TRUE)

if (length(wnt_set_name) == 0)
  stop("HALLMARK_WNT_BETA_CATENIN_SIGNALING not found in GMT file.")

wnt_genes    <- gmt_list[[wnt_set_name]]$genes
n_wnt        <- length(wnt_genes)
n_present    <- sum(wnt_genes %in% rownames(log2tpm_final))
pct_coverage <- round(100 * n_present / n_wnt, 1)

cat(sprintf("\n--- GMT Coverage QC ---\n"))
cat(sprintf("Gene set : %s\n", wnt_set_name))
cat(sprintf("Set size : %d genes\n", n_wnt))
cat(sprintf("Present  : %d (%.1f%%)\n", n_present, pct_coverage))

if (pct_coverage < 70)
  warning(sprintf("%.1f%% coverage — check symbol conversion before proceeding.", pct_coverage))

missing_genes <- setdiff(wnt_genes, rownames(log2tpm_final))
if (length(missing_genes) > 0)
  cat(sprintf("Missing  : %s\n", paste(missing_genes, collapse = ", ")))

# Fix GMT trailing-newline warning (harmless but noisy): rewrite with proper EOL
writeLines(readLines(GMT_PATH, warn = FALSE), GMT_PATH)

# =============================================================================
# SECTION 6: Write GCT and run ssGSEA2
# =============================================================================
# ssGSEA2 accepts GCT v1.2 format: a plain tab-delimited file with a 3-line
# header. We write it manually to avoid cmapR version compatibility issues.
#
# GCT v1.2 structure:
#   Line 1: #1.2
#   Line 2: <n_genes> \t <n_samples>
#   Line 3: Name \t Description \t <sample_ids...>
#   Lines 4+: <gene_symbol> \t na \t <values...>

write_gct <- function(mat, filepath) {
  con <- file(filepath, open = "w")
  writeLines("#1.2", con)
  writeLines(sprintf("%d\t%d", nrow(mat), ncol(mat)), con)
  writeLines(paste(c("Name", "Description", colnames(mat)), collapse = "\t"), con)
  for (i in seq_len(nrow(mat)))
    writeLines(paste(c(rownames(mat)[i], "na", mat[i, ]), collapse = "\t"), con)
  close(con)
  invisible(filepath)
}

gct_path          <- file.path(OUT_DIR, "COAD_log2tpm.gct")
ssgsea_out_prefix <- file.path(OUT_DIR, "ssGSEA2_COAD")

write_gct(log2tpm_final, gct_path)
cat(sprintf("\nGCT written: %s\n", gct_path))

# ssGSEA2 parameters:
#   sample.norm.type = "rank" : rank-normalizes expression within each sample
#                               before computing the running sum → reproduces
#                               the original Barbie et al. 2009 algorithm.
#   weight = 0.75             : exponent applied to ranked expression values;
#                               0.75 is the Broad/GenePattern default.
#   nperm = 0                 : no permutations → returns raw ES (not NES).
#                               NES is unnecessary for Spearman correlation.
#   min.overlap = 5           : minimum gene-set members found in data to score.

ssgsea_results <- run_ssGSEA2(
  input              = gct_path,
  gene.set.databases = GMT_PATH,
  output.prefix      = ssgsea_out_prefix,
  sample.norm.type   = "rank",
  weight             = 0.75,
  correl.type        = "rank",
  statistic          = "area.under.RES",
  output.score.type  = "NES",   # label only; actual output is ES when nperm=0
  nperm              = 0,
  min.overlap        = 5,
  export.signat.gct  = FALSE,
  par                = FALSE
)

# =============================================================================
# SECTION 7: Parse ssGSEA2 output GCT
# =============================================================================
# When nperm = 0, run_ssGSEA2() returns a raw intermediate list (one element
# per sample containing RES, ES, indicator vectors) rather than a score matrix.
# The processed score matrix is always written to disk as <prefix>-combined.gct.
#
# cmapR::parse_gctx() fails on this file due to a dimnames mismatch between
# row descriptors (gene-level metadata embedded by ssGSEA2) and the 1-row
# gene-set matrix. We parse the GCT manually instead.
#
# GCT v1.3 header:
#   Line 1: #1.3
#   Line 2: <n_rows> \t <n_cols> \t <n_row_desc> \t <n_col_desc>
#   Line 3: id \t <row_desc_colnames...> \t <sample_ids...>
#   Lines 4+: <gene_set_id> \t <row_desc_values...> \t <ES scores...>

parse_gct_manual <- function(filepath) {
  lines   <- readLines(filepath, warn = FALSE)
  dims    <- as.integer(strsplit(trimws(lines[2]), "\t")[[1]])
  n_rows  <- dims[1]   # gene sets (1 here)
  n_cols  <- dims[2]   # samples
  n_rdesc <- dims[3]   # row descriptor columns (gene-level metadata from ssGSEA2)
  n_cdesc <- dims[4]   # column descriptor rows (0 here)
  
  header       <- strsplit(lines[3], "\t")[[1]]
  sample_names <- header[(2 + n_rdesc):length(header)]
  data_start   <- 4 + n_cdesc
  
  score_mat     <- matrix(NA_real_, nrow = n_rows, ncol = n_cols)
  geneset_names <- character(n_rows)
  
  for (i in seq_len(n_rows)) {
    tokens           <- strsplit(lines[data_start + i - 1], "\t")[[1]]
    geneset_names[i] <- tokens[1]
    score_mat[i, ]   <- as.numeric(tokens[(2 + n_rdesc):length(tokens)])
  }
  
  rownames(score_mat) <- geneset_names
  colnames(score_mat) <- sample_names
  score_mat
}

gct_file  <- paste0(ssgsea_out_prefix, "-combined.gct")
score_mat <- parse_gct_manual(gct_file)

cat(sprintf("Score matrix: %d gene set(s) × %d samples\n",
            nrow(score_mat), ncol(score_mat)))
cat(sprintf("ES range: [%.1f, %.1f]\n", min(score_mat), max(score_mat)))

# Extract WNT enrichment score vector (named by sample ID)
wnt_score <- score_mat[wnt_set_name, ]

# Sanity check: WNT ES should be highest in CMS2 (canonical WNT/MYC subtype).
# If CMS1 or CMS4 dominate, verify symbol conversion and GMT content.
cat(sprintf("\nWNT ES summary:\n"))
print(summary(wnt_score))

# =============================================================================
# SECTION 8: Load CMS labels
# =============================================================================
# CMS labels from Guinney et al. 2015 (Nat Med) public classification table.
# Column "CMS_final_network_plus_RFclassifier_in_nonconsensus_samples":
#   CMS1-4  = classified samples
#   NOLBL   = samples that could not be assigned to any CMS
# We treat NOLBL as unclassified and exclude from stratified analysis.

cms_df <- read.delim(CMS_PATH) %>%
  filter(dataset == "tcga") %>%
  mutate(
    CMS = CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
    CMS = ifelse(CMS == "NOLBL" | is.na(CMS), "Unclassified", CMS)
  ) %>%
  dplyr::select(sample, CMS)

# =============================================================================
# SECTION 9: Build correlation data frame
# =============================================================================
# Align all three vectors (PSI, ES, CMS) by sample ID before joining.
# Explicit indexing by name prevents silent misalignment from different orderings.

cor_df <- data.frame(
  sample    = common_samples,
  MYO6_PSI  = myo6_psi[common_samples],      # named vector → safe indexing
  WNT_score = wnt_score[common_samples],      # idem
  stringsAsFactors = FALSE
) %>%
  left_join(cms_df, by = "sample") %>%
  filter(!is.na(MYO6_PSI))   # drop samples with missing/low-coverage PSI

cat(sprintf("\nFinal correlation dataset: %d samples\n", nrow(cor_df)))
cat(sprintf("CMS distribution:\n"))
print(table(cor_df$CMS, useNA = "ifany"))

# =============================================================================
# SECTION 10: Spearman correlation — global
# =============================================================================
# Spearman (rank-based) is appropriate here because:
#   - PSI is bounded [0,1] and not normally distributed
#   - WNT ES is right-skewed and scale-dependent on gene set size
#   - Both are continuous, so Spearman avoids parametric assumptions
# exact = FALSE: required for n > ~50 with ties (uses asymptotic t-approximation)

global_cor <- cor.test(
  cor_df$MYO6_PSI,
  cor_df$WNT_score,
  method = "spearman",
  exact  = FALSE
)

cat(sprintf("\n--- Global Spearman Correlation ---\n"))
cat(sprintf("rho = %.4f | p = %.3e | n = %d\n",
            global_cor$estimate, global_cor$p.value, nrow(cor_df)))

# =============================================================================
# SECTION 11: Spearman correlation — CMS-stratified
# =============================================================================
# Run separately within each CMS subtype to assess whether the PSI~WNT
# association is subtype-specific (central reviewer concern: CMS4 vs CMS2).
# Apply Benjamini-Hochberg FDR correction across the 4 CMS comparisons.

cms_groups <- setdiff(unique(cor_df$CMS), "Unclassified")

cms_cor_results <- map_dfr(cms_groups, function(cms) {
  sub_df <- filter(cor_df, CMS == cms)
  
  if (nrow(sub_df) < 10)
    return(data.frame(CMS = cms, rho = NA, p_value = NA, n = nrow(sub_df)))
  
  ct <- cor.test(sub_df$MYO6_PSI, sub_df$WNT_score,
                 method = "spearman", exact = FALSE)
  data.frame(CMS = cms, rho = round(ct$estimate, 4), p_value = ct$p.value,
             n = nrow(sub_df))
}) %>%
  mutate(
    p_adj  = p.adjust(p_value, method = "BH"),
    signif = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  arrange(CMS)

cat(sprintf("\n--- CMS-stratified Spearman Correlation ---\n"))
print(cms_cor_results)

write_tsv(cms_cor_results, file.path(OUT_DIR, "cms_stratified_correlation.tsv"))
write_tsv(cor_df,          file.path(OUT_DIR, "myo6_wnt_data.tsv"))

# =============================================================================
# SECTION 12: Visualization
# =============================================================================

cms_colors <- c(
  CMS1          = "#E6194B",
  CMS2          = "#3CB44B",
  CMS3          = "#4363D8",
  CMS4          = "#F58231",
  Unclassified  = "grey70"
)

# --- Plot 1: Global scatter (all samples, colored by CMS) ---
p_global <- ggplot(cor_df, aes(x = WNT_score, y = MYO6_PSI, color = CMS)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "black",
              linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = cms_colors, na.value = "grey70") +
  annotate(
    "text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5,
    label = sprintf("ρ = %.3f\np = %.2e\nn = %d",
                    global_cor$estimate, global_cor$p.value, nrow(cor_df)),
    size = 3.5, fontface = "italic"
  ) +
  labs(
    title    = "MYO6 PSI ~ Wnt/β-catenin Activity (TCGA-COAD)",
    subtitle = "Spearman ρ | ssGSEA2 raw ES | Hallmark WNT_BETA_CATENIN_SIGNALING",
    x        = "Wnt/β-catenin ssGSEA2 ES",
    y        = "MYO6 PSI",
    color    = "CMS"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13),
    plot.subtitle   = element_text(size = 10, color = "grey40"),
    legend.position = "right"
  )

# --- Plot 2: WNT ES distribution by CMS subtype ---
# This is the critical sanity check: CMS2 (canonical WNT/MYC) should show
# the highest WNT ES. Unexpected ordering indicates a data quality issue.
p_wnt_dist <- cor_df %>%
  filter(CMS != "Unclassified") %>%
  ggplot(aes(x = CMS, y = WNT_score, fill = CMS)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 0.7) +
  scale_fill_manual(values = cms_colors) +
  stat_compare_means(
    comparisons = list(c("CMS1","CMS2"), c("CMS2","CMS4"), c("CMS1","CMS4")),
    method      = "wilcox.test",
    label       = "p.signif",
    size        = 3
  ) +
  labs(
    title    = "Wnt/β-catenin ES by CMS (sanity check)",
    subtitle = "Expected: CMS2 highest",
    x        = NULL,
    y        = "WNT ssGSEA2 ES"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold"),
    plot.subtitle   = element_text(size = 9, color = "grey40"),
    legend.position = "none"
  )

# --- Plot 3: CMS-stratified scatter with per-subtype correlation annotation ---
# Faceted to directly address reviewer's question about CMS4 vs CMS2 specificity.
# Annotation data is drawn from cms_cor_results to ensure text matches analysis.
p_facet <- cor_df %>%
  filter(CMS != "Unclassified") %>%
  ggplot(aes(x = WNT_score, y = MYO6_PSI, color = CMS)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_smooth(method = "lm", se = TRUE, color = "black",
              linewidth = 0.7, linetype = "dashed") +
  geom_text(
    data = filter(cms_cor_results, !is.na(rho)),
    aes(label = sprintf("ρ = %.2f\n%s", rho, signif)),
    x = Inf, y = Inf, hjust = 1.1, vjust = 1.3,
    inherit.aes = FALSE, size = 3.2, fontface = "italic"
  ) +
  facet_wrap(~CMS, nrow = 2) +
  scale_color_manual(values = cms_colors) +
  labs(
    title = "MYO6 PSI ~ WNT ES by CMS subtype",
    x     = "Wnt/β-catenin ssGSEA2 ES",
    y     = "MYO6 PSI"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold"),
    legend.position  = "none",
    strip.background = element_rect(fill = "grey90"),
    strip.text       = element_text(face = "bold")
  )

# --- Assemble and export ---
final_plot <- (p_global | p_wnt_dist) / p_facet +
  plot_layout(heights = c(1, 1.3)) +
  plot_annotation(
    caption = paste(
      "TCGA-COAD primary tumors | ssGSEA2 (Barbie et al. 2009, Nature)",
      "| CMS labels: Guinney et al. 2015 (Nat Med)"
    ),
    theme = theme(plot.caption = element_text(size = 8, color = "grey50"))
  )

ggsave(file.path(OUT_DIR, "MYO6_WNT_correlation.pdf"),
       final_plot, width = 14, height = 10, dpi = 300)

ggsave(file.path(OUT_DIR, "MYO6_WNT_correlation.png"),
       final_plot, width = 14, height = 10, dpi = 300)

cat(sprintf("\nOutputs written to: %s\n", OUT_DIR))

# =============================================================================
# SESSION INFO — required for reproducibility reporting
# =============================================================================
writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "sessionInfo.txt"))