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

################################################################################
###============================= CMS BoxPlot ================================###
################################################################################

cms_subtypes <- read.delim("Datasets/cms_labels_public_all.txt")
cms_subtypes <- cms_subtypes[cms_subtypes$dataset == "tcga",]

patientTable_wCMS <- merge(patientTable, cms_subtypes, by.x = "PatientID", by.y = "sample", all.x = T)

patientTable_wCMS$CMS <- ifelse(patientTable_wCMS$Sample == "Normal", "Normal",
                                patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples)

patientTable_wCMS <- patientTable_wCMS[patientTable_wCMS$CMS != "NOLBL",]

patientTable_wCMS$CMS <- factor(patientTable_wCMS$CMS,
                                levels = c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"))

patientTable_wCMS <- patientTable_wCMS[patientTable_wCMS$CMS %in% c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"),]

BoxPlot <- ggplot(patientTable_wCMS, aes(x = CMS, y = MYO6_PSI, fill = CMS)) +
  geom_boxplot(width = 0.4, outlier.shape = NA,
               colour = "black", linewidth = 0.3, notch = T, show.legend = F) +
  scale_fill_manual(values = c("darkgreen", "grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(patientTable_wCMS[patientTable_wCMS$CMS == "Normal",])), x = 1, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_wCMS[patientTable_wCMS$CMS == "CMS1",])), x = 2, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_wCMS[patientTable_wCMS$CMS == "CMS2",])), x = 3, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_wCMS[patientTable_wCMS$CMS == "CMS3",])), x = 4, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_wCMS[patientTable_wCMS$CMS == "CMS4",])), x = 5, y = 0.10) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.4)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_wCMS %>%
  wilcox_test(MYO6_PSI ~ CMS,
              comparisons = list(c("Normal", "CMS1"),
                                 c("Normal", "CMS2"),
                                 c("Normal", "CMS3"),
                                 c("Normal", "CMS4"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                              label = "p.adj",
                                              y.position = c(1.1, 1.2, 1.3, 1.4),
                                              tip.length = 0.05,
                                              size = 10, p.format.style = "scientific")
ggsave(plot = BoxPlot, filename = file.path(outDir, "BoxPlot_CMS.pdf"), device = "pdf",
       height = 12, width = 12, units = "in")

################################################################################
###============================= Stage BoxPlot ==============================###
################################################################################

## Stage-Wise Violin plot
BoxPlot <- ggplot(patientTable_Stage, aes(x = Stage, y = MYO6_PSI, fill = Stage)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3, show.legend = F) +
  scale_fill_manual(values = c("grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(patientTable_Stage[patientTable_Stage$Stage == "Stage I",])), x = 1, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_Stage[patientTable_Stage$Stage == "Stage II",])), x = 2, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_Stage[patientTable_Stage$Stage == "Stage III",])), x = 3, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_Stage[patientTable_Stage$Stage == "Stage IV",])), x = 4, y = 0.10) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.3)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_Stage %>%
  wilcox_test(MYO6_PSI ~ Stage,
              comparisons = list(c("Stage I", "Stage II"),
                                 c("Stage I", "Stage III"),
                                 c("Stage I", "Stage IV"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                              label = "p.adj",   # or "p.adj" for numbers
                                              y.position = c(1.1, 1.2, 1.3),
                                              tip.length = 0.05,
                                              size = 10, p.format.style = "scientific")

ggsave(plot = BoxPlot, filename = file.path(outDir, "BoxPlot_Stage.pdf"), device = "pdf",
       height = 10, width = 15, units = "in")

################################################################################
###=========================== M status BoxPlot =============================###
################################################################################

## Stage-Wise Violin plot
BoxPlot <- ggplot(patientTable_M, aes(x = ajcc_pathologic_M, y = MYO6_PSI, fill = ajcc_pathologic_M)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3, show.legend = F) +
  scale_fill_manual(values = c("grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(patientTable_M[patientTable_M$ajcc_pathologic_M == "M0",])), x = 1, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_M[patientTable_M$ajcc_pathologic_M == "M1",])), x = 2, y = 0.10) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.3)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_M %>%
  wilcox_test(MYO6_PSI ~ ajcc_pathologic_M,
              comparisons = list(c("M0", "M1"))) %>%
                adjust_pvalue(method = "BH") %>%    
                add_significance("p.adj")       

##Add to plot using the adjusted p-values
BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                        label = "p.adj",   # or "p.adj" for numbers
                                        y.position = c(1.1),
                                        tip.length = 0.05,
                                        size = 10, p.format.style = "scientific")

ggsave(plot = BoxPlot, filename = file.path(outDir, "BoxPlot_M.pdf"), device = "pdf",
       height = 10, width = 10, units = "in")

################################################################################
###=========================== N status BoxPlot =============================###
################################################################################

## Stage-Wise Violin plot
BoxPlot <- ggplot(patientTable_N, aes(x = ajcc_pathologic_N, y = MYO6_PSI, fill = ajcc_pathologic_N)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3, show.legend = F) +
  scale_fill_manual(values = c("grey88", "grey66", "grey44", "grey22")) +
  annotate("text", label = paste0("N=", nrow(patientTable_N[patientTable_N$ajcc_pathologic_N == "N0",])), x = 1, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_N[patientTable_N$ajcc_pathologic_N == "N1",])), x = 2, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(patientTable_N[patientTable_N$ajcc_pathologic_N == "N2",])), x = 3, y = 0.10) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.3)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 24, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_N %>%
  wilcox_test(MYO6_PSI ~ ajcc_pathologic_N,
              comparisons = list(c("N0", "N1"),
                                 c("N1", "N2"),
                                 c("N0", "N2"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
BoxPlot <- BoxPlot + stat_pvalue_manual(stat.test,
                                        label = "p.adj",   # or "p.adj" for numbers
                                        y.position = c(1.1, 1.2, 1.3),
                                        tip.length = 0.05,
                                        size = 10, p.format.style = "scientific")

ggsave(plot = BoxPlot, filename = file.path(outDir, "BoxPlot_N.pdf"), device = "pdf",
       height = 10, width = 12, units = "in")
