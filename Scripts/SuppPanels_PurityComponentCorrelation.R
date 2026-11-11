suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(ggrepel)
  library(TCGAbiolinks); library(survival); library(survminer);
  library(lme4); library(lmerTest); library(glmmTMB); library(rstatix);
  library(ggpubr); library(stringr)
})

outDir <- "AnalysisResults"
dir.create(outDir)

################################################################################
###============================= Data Loading ===============================###
################################################################################

## Import MYO6 TCGA SpliceSeq data
myo6_psi <- read.delim("BioinformaticAnalysis_Review_Maestrini_etAl/Datasets/PSI_download_COAD.txt")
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

################################################################################
###============================= Tumor Purity ===============================###
################################################################################

purity <- Tumor.purity

pID <- patientTable$PatientID

purity$pID <- gsub("-01[A,B,C]", "", purity$Sample.ID)
purity <- purity[purity$pID %in% pID,]

purity <- purity[purity$CPE != "NaN",]

patientTable_wPurity <- merge(patientTable, purity, by.x = "PatientID", by.y = "pID")

# Columns to convert
num_cols <- c("ESTIMATE", "ABSOLUTE", "LUMP", "IHC", "CPE")

# Convert comma decimal separator to dot, then to numeric
patientTable_wPurity[num_cols] <- lapply(patientTable_wPurity[num_cols], function(x) {
  as.numeric(gsub(",", ".", as.character(x)))
})

# Check the result
str(patientTable_wPurity)

rho <- cor(patientTable_wPurity$CPE, patientTable_wPurity$MYO6_PSI, method = "spearman")

plotPurity <- ggplot(patientTable_wPurity, aes(x = CPE, y = MYO6_PSI)) +
  geom_point(size = 1) +
  geom_smooth(method = "lm") +
  annotate("text", label = paste0("Spearman rho: ", round(rho, digits = 3)), x = 0.5, y = 0.10, size = 10) +
  ylab("PSI") +
  xlab("CPE") +
  theme_minimal(base_size = 20, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.title.x = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))
ggsave(plot = plotPurity, filename = "BioinformaticAnalysis_Review_Maestrini_etAl/AnalysisResults/Correlation_PSIwCPE.pdf", device = "pdf",
       height = 8, width = 12, units = "in")
