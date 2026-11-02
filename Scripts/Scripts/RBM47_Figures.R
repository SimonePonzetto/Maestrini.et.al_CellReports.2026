# =============================================================================
# TCGA-COAD: gene expression (VST) by M / N stage -- reproducible script
# =============================================================================
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggsignif)
  library(survival)
  library(survminer)
})

# --- Parameters --------------------------------------------------------------
OUT_DIR  <- "Output/RBM47"
DATA_DIR <- "Datasets/RBM47"
GENE_NAME  <- "RBM47"   # RBM47
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# SECTION 1: STAR counts (download once, then reload from disk)
# =============================================================================
se_file <- file.path(OUT_DIR, "COAD_se.rda")
if (file.exists(se_file)) {
  se <- get(load(se_file))
} else {
  query <- GDCquery(project       = "TCGA-COAD",
                    data.category = "Transcriptome Profiling",
                    data.type     = "Gene Expression Quantification",
                    workflow.type = "STAR - Counts")
  GDCdownload(query, directory = DATA_DIR)
  se <- GDCprepare(query, directory = DATA_DIR, save = TRUE, save.filename = se_file)
}

counts_mat <- assay(se, "unstranded")            # genes x aliquot barcodes
gene_info  <- as.data.frame(rowData(se))         # gene_id, gene_name, ...

sample_meta <- as.data.frame(colData(se)) %>%
  transmute(barcode,
            patient         = substr(barcode, 1, 12),   # == clinic$submitter_id
            shortLetterCode) %>%
  filter(shortLetterCode == "TP")                # tumour only for stage comparisons

# =============================================================================
# SECTION 2: One sample per patient
# =============================================================================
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

sample_meta <- dedup(sample_meta, lib_size = colSums(counts_mat))
stopifnot(!anyDuplicated(sample_meta$patient))

# =============================================================================
# SECTION 3: Clinical data (current GDC release) + merge
# =============================================================================
clinical <- GDCquery_clinic(project = "TCGA-COAD", type = "clinical") %>%
  select(submitter_id, vital_status, days_to_death, days_to_last_follow_up,
         ajcc_pathologic_stage, ajcc_pathologic_m, ajcc_pathologic_n) %>%
  mutate(
    deceased         = vital_status != "Alive",
    overall_survival = ifelse(vital_status == "Alive", days_to_last_follow_up, days_to_death),
    M_stage = case_when(grepl("^M0", ajcc_pathologic_m) ~ "M0",
                        grepl("^M1", ajcc_pathologic_m) ~ "M1",
                        grepl("^MX", ajcc_pathologic_m) ~ "MX",
                        TRUE ~ NA_character_),
    N_stage = case_when(grepl("^N0", ajcc_pathologic_n) ~ "N0",
                        grepl("^N1", ajcc_pathologic_n) ~ "N1",
                        grepl("^N2", ajcc_pathologic_n) ~ "N2",
                        TRUE ~ NA_character_))

if (anyDuplicated(clinical$submitter_id)) {
  warning("Duplicated submitter_id in clinic; keeping first record")
  clinical <- distinct(clinical, submitter_id, .keep_all = TRUE)
}

merged <- left_join(sample_meta, clinical, by = c("patient" = "submitter_id")) %>%
  as.data.frame()
rownames(merged) <- merged$barcode
message("TP samples without clinical match: ", sum(is.na(merged$vital_status)))

# Reproducibility log: GDC data release and tables used
gdc_info <- try(getGDCInfo(), silent = TRUE)
if (!inherits(gdc_info, "try-error")) print(gdc_info)
write.csv(merged, file.path(OUT_DIR, "COAD_TP_dedup_clinical.csv"), row.names = FALSE)

# =============================================================================
# SECTION 4: Single VST on all deduplicated TP samples
# =============================================================================
counts_tp <- counts_mat[, merged$barcode]                      # column order = merged
stopifnot(identical(colnames(counts_tp), merged$barcode))

dds <- DESeqDataSetFromMatrix(countData = counts_tp, colData = merged, design = ~ 1)
vst_mat <- assay(vst(dds, blind = TRUE))

# =============================================================================
# SECTION 5: Extract gene and plot
# =============================================================================
gene_id <- gene_info$gene_id[gene_info$gene_name == GENE_NAME]
gene_id <- intersect(gene_id, rownames(vst_mat))
if (length(gene_id) != 1)
  stop("Expected exactly 1 row for ", GENE_NAME, ", found ", length(gene_id),
       " (not found, filtered out, or ambiguous)")

merged$Expression <- vst_mat[gene_id, merged$barcode]

plot_stage <- function(df, stage_col, levels_keep, fills, comparisons, gene) {
  d <- df[df[[stage_col]] %in% levels_keep, , drop = FALSE]
  d[[stage_col]] <- factor(d[[stage_col]], levels = levels_keep)
  n <- table(d[[stage_col]])
  print(n)
  
  y_rng  <- range(d$Expression)
  y_step <- diff(y_rng) * 0.08
  lab_y  <- y_rng[1] - y_step
  sig_y  <- y_rng[2] + y_step * seq_along(comparisons)
  
  ggplot(d, aes(x = .data[[stage_col]], y = Expression, fill = .data[[stage_col]])) +
    geom_boxplot(outlier.size = 1, show.legend = FALSE, notch = T) + 
    annotate("text", x = seq_along(n), y = lab_y, label = paste0("N: ", n), size = 7) +
    geom_signif(comparisons = comparisons, test = "wilcox.test",
                y_position = sig_y, tip_length = 0.03, textsize = 8) +
    scale_fill_manual(values = fills) +
    xlab(NULL) + ylab(paste0(gene, " expression\n(vst)")) +
    theme_minimal(base_size = 20, base_family = "Helvetica") +
    theme(axis.text.x  = element_text(size = 30),
          axis.title.y = element_text(size = 30),
          axis.text.y  = element_text(size = 20),
          axis.line    = element_line(linewidth = 0.5))
}

plotM <- plot_stage(merged, "M_stage", c("M0", "M1"),
                    fills = c("grey88", "grey55"),
                    comparisons = list(c("M0", "M1")), gene = GENE_NAME)
ggsave(file.path(OUT_DIR, paste0(GENE_NAME, "_StageM_BoxPlot.pdf")),
       plotM, device = "pdf", width = 6, height = 7)

plotN <- plot_stage(merged, "N_stage", c("N0", "N1", "N2"),
                    fills = c("grey88", "grey70", "grey55"),
                    comparisons = list(c("N0", "N1"), c("N0", "N2"), c("N1", "N2")),
                    gene = GENE_NAME)
ggsave(file.path(OUT_DIR, paste0(GENE_NAME, "_StageN_BoxPlot.pdf")),
       plotN, device = "pdf", width = 8, height = 7)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

# =============================================================================
# SECTION 6: Normal vs Tumor paired comparison
# =============================================================================
# 1) One NT and one TP sample per patient (dedup applied separately per tissue),
#    then keep only patients that have both
all_meta <- as.data.frame(colData(se)) %>%
  transmute(barcode,
            patient = substr(barcode, 1, 12),
            shortLetterCode) %>%
  filter(shortLetterCode %in% c("NT", "TP"))

lib <- colSums(counts_mat)
nt  <- dedup(filter(all_meta, shortLetterCode == "NT"), lib_size = lib)
tp  <- dedup(filter(all_meta, shortLetterCode == "TP"), lib_size = lib)

paired_patients <- intersect(nt$patient, tp$patient)
message("Patients with NT only: ", length(setdiff(nt$patient, tp$patient)),
        " | TP only: ", length(setdiff(tp$patient, nt$patient)),
        " | paired: ", length(paired_patients))

paired <- bind_rows(nt, tp) %>%
  filter(patient %in% paired_patients) %>%
  mutate(Tissue = factor(ifelse(shortLetterCode == "NT", "Normal", "Tumor"),
                         levels = c("Normal", "Tumor"))) %>%
  arrange(Tissue, patient) %>%          # same patient order within each tissue
  as.data.frame()
rownames(paired) <- paired$barcode

stopifnot(!anyDuplicated(paired[, c("patient", "Tissue")]),
          identical(paired$patient[paired$Tissue == "Normal"],
                    paired$patient[paired$Tissue == "Tumor"]))

# 2) VST on the paired set (blind = TRUE, for visualization)
counts_pair <- counts_mat[, paired$barcode]
stopifnot(identical(colnames(counts_pair), paired$barcode))

dds_p <- DESeqDataSetFromMatrix(countData = counts_pair, colData = paired, design = ~ 1)
dds_p <- dds_p[rowSums(counts(dds_p) >= 10) >= 10, ]
vst_p <- assay(vst(dds_p, blind = TRUE))

gene_id <- intersect(gene_info$gene_id[gene_info$gene_name == GENE_NAME], rownames(vst_p))
if (length(gene_id) != 1)
  stop("Expected exactly 1 row for ", GENE_NAME, ", found ", length(gene_id))
paired$Expression <- vst_p[gene_id, paired$barcode]

# 3) Paired Wilcoxon signed-rank test
norm_expr  <- paired$Expression[paired$Tissue == "Normal"]
tumor_expr <- paired$Expression[paired$Tissue == "Tumor"]
wt <- wilcox.test(tumor_expr, norm_expr, paired = TRUE, exact = FALSE)
delta <- tumor_expr - norm_expr        # per-patient difference (vst ~ log2 scale)
message(sprintf("n pairs = %d | median Tumor-Normal (vst) = %.2f | %d/%d pairs higher in Tumor | p = %.3g",
                length(delta), median(delta), sum(delta > 0), length(delta), wt$p.value))

# 4) Plot: boxplots + lines connecting each patient's NT and TP sample
y_rng <- range(paired$Expression)
y_pad <- diff(y_rng) * 0.08
p_lab <- if (wt$p.value < 2.2e-16) "p < 2.2e-16" else paste0("p = ", signif(wt$p.value, 3))

plotNT <- ggplot(paired, aes(x = Tissue, y = Expression)) +
  geom_boxplot(aes(fill = Tissue), outlier.shape = NA, width = 0.5, show.legend = FALSE) +
  geom_line(aes(group = patient), colour = "grey40", alpha = 0.35, linewidth = 0.3) +
  geom_point(size = 1, colour = "grey20", alpha = 0.7) +
  annotate("text", x = 1.5, y = y_rng[1] - y_pad,
           label = paste0("N pairs: ", length(delta)), size = 7) +
  geom_signif(comparisons = list(c("Normal", "Tumor")),
              annotations = p_lab, y_position = y_rng[2] + y_pad,
              tip_length = 0.03, textsize = 8) +
  scale_fill_manual(values = c(Normal = "grey88", Tumor = "grey55")) +
  xlab(NULL) + ylab(paste0(GENE_NAME, " expression\n(vst)")) +
  theme_minimal(base_size = 20, base_family = "Helvetica") +
  theme(axis.text.x  = element_text(size = 30),
        axis.title.y = element_text(size = 30),
        axis.text.y  = element_text(size = 20),
        axis.line    = element_line(linewidth = 0.5))

ggsave(file.path(OUT_DIR, paste0(GENE_NAME, "_NormalVsTumor_Paired_BoxPlot.pdf")),
       plotNT, device = "pdf", width = 6, height = 7)
write.csv(paired, file.path(OUT_DIR, "COAD_NT_TP_paired_expression.csv"), row.names = FALSE)






# =============================================================================
# SECTION 7: Survival analysis (median split and quartile split)
# =============================================================================
library(survival)
library(survminer)

SURV_CUTOFF_DAYS <- 1095      # administrative censoring at 3 years; NULL = full follow-up

# 1) Patients eligible for survival: valid OS time and event status
surv_base <- merged %>%
  filter(!is.na(overall_survival), !is.na(deceased), !is.na(Expression))

# 2) Optional administrative censoring. The condition uses the ORIGINAL time:
#    anyone followed beyond the cutoff is censored at the cutoff, dead or alive.
if (!is.null(SURV_CUTOFF_DAYS)) {
  beyond <- surv_base$overall_survival > SURV_CUTOFF_DAYS
  surv_base$deceased[beyond]         <- FALSE
  surv_base$overall_survival[beyond] <- SURV_CUTOFF_DAYS
}

message("Survival cohort: ", nrow(surv_base), " patients, ",
        sum(surv_base$deceased), " events")

# 3) Split + KM + Cox in a single function
run_survival <- function(df, split = c("median", "quartile"), gene, out_dir,
                         cutoff = NULL) {
  split <- match.arg(split)
  expr  <- df$Expression
  
  if (split == "median") {
    df$Group <- ifelse(expr >= median(expr), "High", "Low")
  } else {
    q <- quantile(expr, c(.25, .75))
    df$Group <- ifelse(expr >= q[2], "High", ifelse(expr < q[1], "Low", "Intermediate"))
  }
  df <- df[df$Group %in% c("High", "Low"), ]
  df$Group <- factor(df$Group, levels = c("High", "Low"))      # High = reference
  
  grp <- table(df$Group)
  ev  <- tapply(df$deceased, df$Group, sum)
  message(sprintf("[%s split] High: n=%d (%d events) | Low: n=%d (%d events)",
                  split, grp["High"], ev["High"], grp["Low"], ev["Low"]))
  
  fit     <- survfit(Surv(overall_survival, deceased) ~ Group, data = df)
  lr      <- survdiff(Surv(overall_survival, deceased) ~ Group, data = df)
  lr_p    <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
  cox_fit <- coxph(Surv(overall_survival, deceased) ~ Group, data = df)
  ph_p    <- cox.zph(cox_fit)$table["GLOBAL", "p"]             # proportional hazards check
  
  ci <- exp(confint(cox_fit))                                  # 1 x 2 matrix
  hr_label <- sprintf("HR (Low vs High) = %.2f (95%% CI: %.2f\u2013%.2f)",
                      exp(coef(cox_fit)), ci[1, 1], ci[1, 2])
  message(sprintf("  log-rank p = %.3g | Cox p = %.3g | PH test p = %.3g | %s",
                  lr_p, summary(cox_fit)$coefficients[1, "Pr(>|z|)"], ph_p, hr_label))
  
  p <- ggsurvplot(fit, data = df,
                  risk.table = TRUE, pval = TRUE, conf.int = TRUE,
                  xlab = "Time (days)", ylab = "Overall Survival Probability",
                  legend.title = paste0(gene, " expression"),
                  legend.labs  = c(paste0("High (n=", grp["High"], ")"),
                                   paste0("Low (n=",  grp["Low"],  ")")),
                  palette = c("red3", "blue3"),
                  xlim = if (!is.null(cutoff)) c(0, cutoff) else NULL,
                  break.time.by = if (!is.null(cutoff)) 365 / 2 else NULL)
  p$plot <- p$plot +
    annotate("text", x = Inf, y = Inf, label = hr_label, hjust = 1.05, vjust = 1.5, size = 5)
  
  pdf(file.path(out_dir, paste0(gene, "_OS_", split, "_split.pdf")), width = 10, height = 8)
  print(p)                                                     # explicit print for ggsurvplot objects
  dev.off()
  
  invisible(list(data = df, km = fit, cox = cox_fit, plot = p))
}

surv_median   <- run_survival(surv_base, "median",   GENE_NAME, OUT_DIR, SURV_CUTOFF_DAYS)
surv_quartile <- run_survival(surv_base, "quartile", GENE_NAME, OUT_DIR, SURV_CUTOFF_DAYS)

write.csv(rbind(transform(surv_median$data,   split = "median"),
                transform(surv_quartile$data, split = "quartile")),
          file.path(OUT_DIR, paste0(GENE_NAME, "_survival_groups.csv")), row.names = FALSE)
