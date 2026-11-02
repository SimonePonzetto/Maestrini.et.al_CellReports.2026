suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(ggrepel)
  library(TCGAbiolinks); library(survival); library(survminer);
  library(lme4); library(lmerTest); library(glmmTMB); library(rstatix);
  library(ggpubr); library(stringr); library(forestploter)
})

outDir <- "AnalysisResults"
dir.create(outDir)

################################################################################
###============================= Data Loading ===============================###
################################################################################

## Import MYO6 TCGA SpliceSeq data
myo6_psi <- read.delim("Datasets/PSI_download_COAD.txt")
myo6_psi <- myo6_psi[2,] ## keep just the cassette (SpliceSeq only has aggregated data)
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

myo6_psi_t <- myo6_psi_t[!(is.na(myo6_psi_t$MYO6_PSI)),] ## Discard NA values
myo6_psi_t$Sample <- ifelse(grepl("Norm", myo6_psi_t$PatientID), "Normal", "Tumor")

myo6_psi_t$PatientID <- gsub("_", "-", myo6_psi_t$PatientID)
myo6_psi_t$PatientID <- gsub("-Norm", "", myo6_psi_t$PatientID) ## format before downstream analyses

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

clinical$deceased <- ifelse(clinical$vital_status == 'Alive', F, T)
clinical$overall_survival <- ifelse(clinical$vital_status == 'Alive',
                                    clinical$days_to_last_follow_up,
                                    clinical$days_to_death)

## Optional: OS threshold for 3-years survival
died_after_1095 <- clinical$overall_survival > 1095
clinical$overall_survival <- pmin(clinical$overall_survival, 1095)
clinical$deceased <- ifelse(died_after_1095, FALSE, clinical$deceased)

## Preparing clinical groups
clinical <- clinical %>%
  mutate(Stage = paste("Stage", str_extract(ajcc_pathologic_stage, "IV|III|II|I")))

clinical$ajcc_pathologic_M <- case_when(grepl("M0", clinical$ajcc_pathologic_m) ~ "M0",
                                        grepl("M1", clinical$ajcc_pathologic_m) ~ "M1",
                                        grepl("MX", clinical$ajcc_pathologic_m) ~ "MX",
                                        TRUE ~ NA)
clinical$ajcc_pathologic_N <- case_when(grepl("N0", clinical$ajcc_pathologic_n) ~ "N0",
                                        grepl("N1", clinical$ajcc_pathologic_n) ~ "N1",
                                        grepl("N2", clinical$ajcc_pathologic_n) ~ "N2",
                                        TRUE ~ NA)

## Merge with PSI values
patientTable <- merge(myo6_psi_t, clinical, by.x = "PatientID", by.y = "submitter_id")

## Filter out normal for stage/M/CMS grouping
patientTable_tumOnly <- patientTable[patientTable$Sample != "Normal",]

## Tables preparation
patientTable_Stage <- patientTable_tumOnly[grepl("IV|III|II|I", patientTable_tumOnly$Stage),]
patientTable_M <- patientTable_tumOnly[patientTable_tumOnly$ajcc_pathologic_M %in% c("M0", "M1"),]
patientTable_N <- patientTable_tumOnly[patientTable_tumOnly$ajcc_pathologic_N %in% c("N0", "N1", "N2"),]

## Quartile division
q25 <- quantile(patientTable$MYO6_PSI, .25)
q75 <- quantile(patientTable$MYO6_PSI, .75)

## Tertile division
q33 <- quantile(patientTable$MYO6_PSI, .33)

## Median division
q50 <- quantile(patientTable$MYO6_PSI, .50)

################################################################################
###============================ Quartile Split===============================###
################################################################################

patientTable$Split <- case_when(patientTable$MYO6_PSI < q25 ~ "HighExclusion",
                                patientTable$MYO6_PSI >= q25 & patientTable$MYO6_PSI < q75 ~ "ModerateExclusion",
                                patientTable$MYO6_PSI >= q75 ~ "HighInclusion")

patientTable <- patientTable[!is.na(patientTable$overall_survival),]

## Optional: Filter class
patientTable <- patientTable[patientTable$Split != "ModerateExclusion",]
patientTable$Split <- factor(patientTable$Split, levels = c("HighInclusion", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(overall_survival, deceased) ~ Split, data = patientTable)
fit <- survfit(Surv(overall_survival, deceased) ~ Split, data = patientTable)

ggsurvplot(fit, data = patientTable,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q75", "PSI < q25"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q75", "PSI < q25"),
                       palette = c("red3", "blue3"))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = file.path(outDir, "OSSurvival_QuartileSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

################################################################################
###============================ Tertile Split ===============================###
################################################################################

patientTable$Split <- ifelse(patientTable$MYO6_PSI < q33, "HighExclusion", "Others")

patientTable <- patientTable[!is.na(patientTable$overall_survival),]

## Optional: Filter class
patientTable$Split <- factor(patientTable$Split, levels = c("Others", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(overall_survival, deceased) ~ Split, data = patientTable)
fit <- survfit(Surv(overall_survival, deceased) ~ Split, data = patientTable)

ggsurvplot(fit, data = patientTable,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q33", "PSI < q33"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q33", "PSI < q33"),
                       palette = c("red3", "blue3"),
                       ggtheme = theme_survminer(base_size = 26, font.main = 24,
                                                 font.x = c(20, "plain", "black"),
                                                 font.y = c(20, "plain", "black"),
                                                 font.legend = c(20, "plain", "black"), font.tickslab = c(15, "plain", "black")))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = file.path(outDir, "OSSurvival_TertileSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

################################################################################
###============================= Median Split================================###
################################################################################

patientTable$Split <- ifelse(patientTable$MYO6_PSI < q50, "HighExclusion", "HighInclusion")

patientTable <- patientTable[!is.na(patientTable$overall_survival),]

## Optional: Filter class
patientTable$Split <- factor(patientTable$Split, levels = c("HighInclusion", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(overall_survival, deceased) ~ Split, data = patientTable)
fit <- survfit(Surv(overall_survival, deceased) ~ Split, data = patientTable)

ggsurvplot(fit, data = patientTable,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q50", "PSI < q50"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q50", "PSI < q50"),
                       palette = c("red3", "blue3"))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = file.path(outDir, "OSSurvival_MedianSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

patientTable <- patientTable[patientTable$Sample != "Normal",]
patientTable <- patientTable[patientTable$Stage != "Stage NA",]
cox_fit <- coxph(Surv(overall_survival, deceased) ~ MYO6_PSI + Stage + ajcc_pathologic_M + ajcc_pathologic_N, data = patientTable)

# ── 1. Tidy Cox output ────────────────────────────────────────────────────────
tidy_cox <- tidy(cox_fit, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(
    # Identify root variable (coxph concatenates factor level onto variable name)
    var = case_when(
      startsWith(term, "MYO6_PSI")          ~ "MYO6_PSI",
      startsWith(term, "Stage")             ~ "Stage",
      startsWith(term, "ajcc_pathologic_M") ~ "ajcc_pathologic_M",
      startsWith(term, "ajcc_pathologic_N") ~ "ajcc_pathologic_N"
    ),
    # Strip root variable name to get the factor level suffix
    level = trimws(sub("MYO6_PSI|Stage|ajcc_pathologic_M|ajcc_pathologic_N", "", term)),
    HR_CI = sprintf("%.2f (%.2f\u2013%.2f)", estimate, conf.low, conf.high),
    p_fmt = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
  )

# ── 2. Reference levels (first factor level = baseline in coxph) ──────────────
ref <- list(
  Stage             = levels(as.factor(patientTable$Stage))[1],
  ajcc_pathologic_M = levels(as.factor(patientTable$ajcc_pathologic_M))[1],
  ajcc_pathologic_N = levels(as.factor(patientTable$ajcc_pathologic_N))[1]
)

var_headers <- c(
  MYO6_PSI          = "MYO6 \u03c8 (PSI, continuous)",
  Stage             = "Pathologic Stage",
  ajcc_pathologic_M = "Metastasis Stage (M)",
  ajcc_pathologic_N = "Lymph Node Stage (N)"
)

# ── 3. Build structured display table ────────────────────────────────────────
blank_row <- function(label) {
  data.frame(Variable = label, HR_CI = NA_character_, P = NA_character_,
             est = NA_real_, lower = NA_real_, upper = NA_real_,
             stringsAsFactors = FALSE)
}

rows <- list()

for (v in names(var_headers)) {
  
  # Group header — bold in theme, no geometry drawn (NA est)
  rows[[length(rows) + 1]] <- blank_row(var_headers[v])
  
  # Reference row — only for categorical variables
  if (v %in% names(ref)) {
    rows[[length(rows) + 1]] <- data.frame(
      Variable = paste0("   ", ref[[v]], " (ref)"),
      HR_CI    = "1.00 (reference)", P = "\u2014",
      est = NA_real_, lower = NA_real_, upper = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  
  # Coefficient rows
  d <- filter(tidy_cox, var == v)
  for (i in seq_len(nrow(d))) {
    lbl <- if (v == "MYO6_PSI") "   per unit increase" else paste0("   ", d$level[i])
    rows[[length(rows) + 1]] <- data.frame(
      Variable = lbl,
      HR_CI    = d$HR_CI[i],
      P        = d$p_fmt[i],
      est      = d$estimate[i],
      lower    = d$conf.low[i],
      upper    = d$conf.high[i],
      stringsAsFactors = FALSE
    )
  }
}

fdf <- bind_rows(rows)

# ── 4. Insert blank spacer column — forestploter draws CI here ────────────────
fdf <- fdf %>%
  mutate(ci_space = paste(rep(" ", 22), collapse = "")) %>%
  select(Variable, ci_space, HR_CI, P, est, lower, upper)

# Column names become table headers
names(fdf)[1:4] <- c("Variable", " ", "HR (95% CI)", "P value")

# ── 5. Theme ──────────────────────────────────────────────────────────────────
tm <- forest_theme(
  base_size      = 10,
  ci_pch         = 15,          # filled square for point estimate
  ci_col         = "#1F578B",
  ci_fill        = "#1F578B",
  ci_lty         = 1,
  ci_lwd         = 1.5,
  ci_Theight     = 0.18,        # end-bar height on CI whiskers
  refline_col    = "grey45",
  refline_lty    = "dashed",
  refline_lwd    = 0.9,
  body_bg_col    = c("white", "#F2F6FB"),  # alternating row shading
  body_vgap      = unit(4, "mm"),
  heading_col    = "white",
  heading_bg_col = "#1F578B",
  footnote_col   = "grey40",
  footnote_cex   = 0.8
)

# ── 6. Assemble model-level footnote ─────────────────────────────────────────
s <- summary(cox_fit)
lrt_p <- s$logtest["pvalue"]
lrt_str <- ifelse(lrt_p < 0.001, "< 0.001", sprintf("= %.3f", lrt_p))
fn <- sprintf(
  "\n\n\n\n\nn = %d  \u2502  Events = %d  \u2502  Concordance = %.3f (SE %.3f)  \u2502  LRT p %s",
  cox_fit$n, cox_fit$nevent,
  s$concordance["C"], s$concordance["se(C)"],
  lrt_str
)

# ── 7. Draw ───────────────────────────────────────────────────────────────────
plot_data <- fdf[, c("Variable", " ", "HR (95% CI)", "P value")]

p <- forest(
  data      = plot_data,
  est       = fdf$est,
  lower     = fdf$lower,
  upper     = fdf$upper,
  ci_column = 2,           # draw CI in the blank spacer column
  ref_line  = 1,
  x_trans   = "log",       # log scale — appropriate for HR
  xlim      = c(0.1, 15),
  ticks_at  = c(0.1, 0.5, 1, 2, 5, 10),
  theme     = tm,
  footnote  = fn
)

# Add title above header row
p <- add_text(
  p,
  text = "Multivariable Cox Proportional Hazards — Overall Survival",
  row  = 0, col = 1:4, part = "header",
  gp   = gpar(fontsize = 11, fontface = "bold", col = "#1A1A2E"),
  just = "left",
  padding = unit(2, "mm")
)

ggsave(plot = p, filename = file.path(outDir, "ForestPlot.pdf"), device = "pdf", height = 15, width = 12)

################################################################################
###============================ DFS Clinical ================================###
################################################################################
## Extract Clinical Data
## Disease-free Survival (DFS) Analysis
## Downloading full clinical data for TCGA-COAD---------------------------------
query <- GDCquery(
  project      = "TCGA-COAD",
  data.category = "Clinical",
  data.type     = "Clinical Supplement",
  data.format   = "BCR XML"
)

GDCdownload(query, directory = "Datasets/")

# Getting follow up columns
clinical_full <- GDCprepare_clinic(query, clinical.info = "follow_up", directory = "Datasets/")

clinical_full <- clinical_full %>%
  group_by(bcr_patient_barcode) %>%
  slice_max(days_to_last_followup, n = 1, with_ties = FALSE) %>%
  ungroup()

# Getting new_tumor_event columns
recurrence <- GDCprepare_clinic(query, clinical.info = "new_tumor_event", directory = "Datasets/")
head(recurrence)
colnames(recurrence)

recurrence_clean <- recurrence %>%
  dplyr::filter(!is.na(days_to_new_tumor_event_after_initial_treatment)) %>%
  dplyr::select(bcr_patient_barcode, days_to_new_tumor_event_after_initial_treatment) %>%
  group_by(bcr_patient_barcode) %>%
  dplyr::filter(days_to_new_tumor_event_after_initial_treatment == min(days_to_new_tumor_event_after_initial_treatment)) %>%
  dplyr::filter(!duplicated(bcr_patient_barcode)) %>%
  ungroup()

clinical_dfs <- left_join(clinical_full, recurrence_clean, by = "bcr_patient_barcode")

clinical_dfs <- clinical_dfs %>%
  mutate(
    dfs_event = case_when(
      !is.na(days_to_new_tumor_event_after_initial_treatment) ~ T,
      vital_status == "Dead" ~ T,
      TRUE ~ F
    ),
    dfs_time = case_when(
      !is.na(days_to_new_tumor_event_after_initial_treatment) ~ days_to_new_tumor_event_after_initial_treatment,
      vital_status == "Dead" & !is.na(days_to_death) ~ days_to_death,
      vital_status == "Dead" & is.na(days_to_death) ~ days_to_last_followup, 
      TRUE ~ days_to_last_followup
    )
  )


patientTable_mergedClinical <- merge(patientTable_tumOnly, clinical_dfs,
                                     by.x = "PatientID",
                                     by.y = "bcr_patient_barcode")

## Optional: OS threshold for 3-years survival
tumor_after_1095 <- patientTable_mergedClinical$dfs_time > 1095
patientTable_mergedClinical$dfs_time <- pmin(patientTable_mergedClinical$dfs_time, 1095)
patientTable_mergedClinical$dfs_event <- ifelse(tumor_after_1095, FALSE, patientTable_mergedClinical$dfs_event)

## Quartile division
q25 <- quantile(patientTable_mergedClinical$MYO6_PSI, .25)
q75 <- quantile(patientTable_mergedClinical$MYO6_PSI, .75)

## Tertile division
q33 <- quantile(patientTable_mergedClinical$MYO6_PSI, .33)

## Median division
q50 <- quantile(patientTable_mergedClinical$MYO6_PSI, .50)

################################################################################
###============================ Quartile Split===============================###
################################################################################

patientTable_mergedClinical$Split <- case_when(patientTable_mergedClinical$MYO6_PSI < q25 ~ "HighExclusion",
                                               patientTable_mergedClinical$MYO6_PSI >= q25 & patientTable_mergedClinical$MYO6_PSI < q75 ~ "ModerateExclusion",
                                               patientTable_mergedClinical$MYO6_PSI >= q75 ~ "HighInclusion")

patientTable_mergedClinical <- patientTable_mergedClinical[!is.na(patientTable_mergedClinical$dfs_time),]

## Optional: Filter class
patientTable_mergedClinical <- patientTable_mergedClinical[patientTable_mergedClinical$Split != "ModerateExclusion",]
patientTable_mergedClinical$Split <- factor(patientTable_mergedClinical$Split, levels = c("HighInclusion", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)
fit <- survfit(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)

ggsurvplot(fit, data = patientTable_mergedClinical,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q75", "PSI < q25"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable_mergedClinical)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable_mergedClinical,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q75", "PSI < q25"),
                       palette = c("red3", "blue3"),
                       ggtheme = theme_survminer(base_size = 26, font.main = 24,
                                                 font.x = c(20, "plain", "black"),
                                                 font.y = c(20, "plain", "black"),
                                                 font.legend = c(20, "plain", "black"), font.tickslab = c(15, "plain", "black")))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = file.path(outDir, "DFSSurvival_QuartileSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

################################################################################
###============================ Tertile Split ===============================###
################################################################################

patientTable_mergedClinical$Split <- ifelse(patientTable_mergedClinical$MYO6_PSI < q33, "HighExclusion", "Others")

patientTable_mergedClinical <- patientTable_mergedClinical[!is.na(patientTable_mergedClinical$dfs_time),]

## Optional: Filter class
patientTable_mergedClinical$Split <- factor(patientTable_mergedClinical$Split, levels = c("Others", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)
fit <- survfit(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)

ggsurvplot(fit, data = patientTable_mergedClinical,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q33", "PSI < q33"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable_mergedClinical)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable_mergedClinical,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q33", "PSI < q33"),
                       palette = c("red3", "blue3"),
                       ggtheme = theme_survminer(base_size = 26, font.main = 24,
                                                 font.x = c(20, "plain", "black"),
                                                 font.y = c(20, "plain", "black"),
                                                 font.legend = c(20, "plain", "black"), font.tickslab = c(15, "plain", "black")))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 6)
pdf(file = file.path(outDir, "DFSSurvival_TertileSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

################################################################################
###============================= Median Split================================###
################################################################################

patientTable_mergedClinical$Split <- ifelse(patientTable_mergedClinical$MYO6_PSI < q50, "HighExclusion", "HighInclusion")

patientTable_mergedClinical <- patientTable_mergedClinical[!is.na(patientTable_mergedClinical$dfs_time),]

## Optional: Filter class
patientTable_mergedClinical$Split <- factor(patientTable_mergedClinical$Split, levels = c("HighInclusion", "HighExclusion"))

## Plot survival curve
sfit <- survdiff(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)
fit <- survfit(Surv(dfs_time, dfs_event) ~ Split, data = patientTable_mergedClinical)

ggsurvplot(fit, data = patientTable_mergedClinical,
           risk.table = TRUE,
           pval = TRUE,
           conf.int = TRUE,
           xlab = "Time (days)",
           ylab = "Overall Survival Probability",
           legend.title = "Class",
           legend.labs = c("PSI > q50", "PSI < q50"),
           palette = c("red3", "blue3"))


cox_fit <- coxph(Surv(overall_survival, deceased) ~ Split, data = patientTable_mergedClinical)

hr   <- round(exp(coef(cox_fit)), 2)
lcl  <- round(exp(confint(cox_fit))[1], 2)
ucl  <- round(exp(confint(cox_fit))[2], 2)

hr_label <- paste0("HR = ", hr, " (95% CI: ", lcl, "–", ucl, ")")

plotSurv <- ggsurvplot(fit, data = patientTable_mergedClinical,
                       risk.table = TRUE,
                       pval = TRUE,
                       conf.int = TRUE,
                       xlab = "Time (days)",
                       ylab = "Overall Survival Probability",
                       legend.title = "Class",
                       legend.labs = c("PSI > q50", "PSI < q50"),
                       palette = c("red3", "blue3"),
                       ggtheme = theme_survminer(base_size = 26, font.main = 24,
                                                 font.x = c(20, "plain", "black"),
                                                 font.y = c(20, "plain", "black"),
                                                 font.legend = c(20, "plain", "black"), font.tickslab = c(15, "plain", "black")))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = file.path(outDir, "DFSSurvival_MedianSplit.pdf"), width = 10, height = 8)
plotSurv
dev.off()

patientTable_mergedClinical <- patientTable_mergedClinical[patientTable_mergedClinical$Sample != "Normal",]
patientTable_mergedClinical <- patientTable_mergedClinical[patientTable_mergedClinical$Stage != "Stage NA",]
cox_fit <- coxph(Surv(dfs_time, dfs_event) ~ MYO6_PSI + Stage + ajcc_pathologic_M + ajcc_pathologic_N, data = patientTable_mergedClinical)

# ── 1. Tidy Cox output ────────────────────────────────────────────────────────
tidy_cox <- tidy(cox_fit, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(
    # Identify root variable (coxph concatenates factor level onto variable name)
    var = case_when(
      startsWith(term, "MYO6_PSI")          ~ "MYO6_PSI",
      startsWith(term, "Stage")             ~ "Stage",
      startsWith(term, "ajcc_pathologic_M") ~ "ajcc_pathologic_M",
      startsWith(term, "ajcc_pathologic_N") ~ "ajcc_pathologic_N"
    ),
    # Strip root variable name to get the factor level suffix
    level = trimws(sub("MYO6_PSI|Stage|ajcc_pathologic_M|ajcc_pathologic_N", "", term)),
    HR_CI = sprintf("%.2f (%.2f\u2013%.2f)", estimate, conf.low, conf.high),
    p_fmt = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
  )

# ── 2. Reference levels (first factor level = baseline in coxph) ──────────────
ref <- list(
  Stage             = levels(as.factor(patientTable_mergedClinical$Stage))[1],
  ajcc_pathologic_M = levels(as.factor(patientTable_mergedClinical$ajcc_pathologic_M))[1],
  ajcc_pathologic_N = levels(as.factor(patientTable_mergedClinical$ajcc_pathologic_N))[1]
)

var_headers <- c(
  MYO6_PSI          = "MYO6 \u03c8 (PSI, continuous)",
  Stage             = "Pathologic Stage",
  ajcc_pathologic_M = "Metastasis Stage (M)",
  ajcc_pathologic_N = "Lymph Node Stage (N)"
)

# ── 3. Build structured display table ────────────────────────────────────────
blank_row <- function(label) {
  data.frame(Variable = label, HR_CI = NA_character_, P = NA_character_,
             est = NA_real_, lower = NA_real_, upper = NA_real_,
             stringsAsFactors = FALSE)
}

rows <- list()

for (v in names(var_headers)) {
  
  # Group header — bold in theme, no geometry drawn (NA est)
  rows[[length(rows) + 1]] <- blank_row(var_headers[v])
  
  # Reference row — only for categorical variables
  if (v %in% names(ref)) {
    rows[[length(rows) + 1]] <- data.frame(
      Variable = paste0("   ", ref[[v]], " (ref)"),
      HR_CI    = "1.00 (reference)", P = "\u2014",
      est = NA_real_, lower = NA_real_, upper = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  
  # Coefficient rows
  d <- filter(tidy_cox, var == v)
  for (i in seq_len(nrow(d))) {
    lbl <- if (v == "MYO6_PSI") "   per unit increase" else paste0("   ", d$level[i])
    rows[[length(rows) + 1]] <- data.frame(
      Variable = lbl,
      HR_CI    = d$HR_CI[i],
      P        = d$p_fmt[i],
      est      = d$estimate[i],
      lower    = d$conf.low[i],
      upper    = d$conf.high[i],
      stringsAsFactors = FALSE
    )
  }
}

fdf <- bind_rows(rows)

# ── 4. Insert blank spacer column — forestploter draws CI here ────────────────
fdf <- fdf %>%
  mutate(ci_space = paste(rep(" ", 22), collapse = "")) %>%
  select(Variable, ci_space, HR_CI, P, est, lower, upper)

# Column names become table headers
names(fdf)[1:4] <- c("Variable", " ", "HR (95% CI)", "P value")

# ── 5. Theme ──────────────────────────────────────────────────────────────────
tm <- forest_theme(
  base_size      = 10,
  ci_pch         = 15,          # filled square for point estimate
  ci_col         = "#1F578B",
  ci_fill        = "#1F578B",
  ci_lty         = 1,
  ci_lwd         = 1.5,
  ci_Theight     = 0.18,        # end-bar height on CI whiskers
  refline_col    = "grey45",
  refline_lty    = "dashed",
  refline_lwd    = 0.9,
  body_bg_col    = c("white", "#F2F6FB"),  # alternating row shading
  body_vgap      = unit(4, "mm"),
  heading_col    = "white",
  heading_bg_col = "#1F578B",
  footnote_col   = "grey40",
  footnote_cex   = 0.8
)

# ── 6. Assemble model-level footnote ─────────────────────────────────────────
s <- summary(cox_fit)
lrt_p <- s$logtest["pvalue"]
lrt_str <- ifelse(lrt_p < 0.001, "< 0.001", sprintf("= %.3f", lrt_p))
fn <- sprintf(
  "\n\n\n\n\nn = %d  \u2502  Events = %d  \u2502  Concordance = %.3f (SE %.3f)  \u2502  LRT p %s",
  cox_fit$n, cox_fit$nevent,
  s$concordance["C"], s$concordance["se(C)"],
  lrt_str
)

# ── 7. Draw ───────────────────────────────────────────────────────────────────
plot_data <- fdf[, c("Variable", " ", "HR (95% CI)", "P value")]

p <- forest(
  data      = plot_data,
  est       = fdf$est,
  lower     = fdf$lower,
  upper     = fdf$upper,
  ci_column = 2,           # draw CI in the blank spacer column
  ref_line  = 1,
  x_trans   = "log",       # log scale — appropriate for HR
  xlim      = c(0.1, 15),
  ticks_at  = c(0.1, 0.5, 1, 2, 5, 10),
  theme     = tm,
  footnote  = fn
)

# Add title above header row
p <- add_text(
  p,
  text = "Multivariable Cox Proportional Hazards — Disease-free Survival",
  row  = 0, col = 1:4, part = "header",
  gp   = gpar(fontsize = 11, fontface = "bold", col = "#1A1A2E"),
  just = "left",
  padding = unit(2, "mm")
)

ggsave(plot = p, filename = file.path(outDir, "DFS_ForestPlot.pdf"), device = "pdf", height = 15, width = 12)
