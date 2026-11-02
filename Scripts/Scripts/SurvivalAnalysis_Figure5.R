suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(ggrepel)
  library(TCGAbiolinks); library(survival); library(survminer);
  library(lme4); library(lmerTest); library(glmmTMB); library(rstatix);
  library(ggpubr)
})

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
###============================= Data Testing ===============================###
################################################################################

## paired t-test
sampleSize <- nrow(myo6_psi_t[myo6_psi_t$Sample == "Normal",])

normal <- myo6_psi_t[myo6_psi_t$Sample == "Normal","MYO6_PSI"]
tumor <- myo6_psi_t[myo6_psi_t$Sample == "Tumor","MYO6_PSI"]

shapiro.test(normal$MYO6_PSI)
sampled <- as.numeric(sample(rownames(tumor), size = sampleSize))
shapiro.test(tumor[sampled,]$MYO6_PSI)

## Normality test failed for both distributions, normality violated
## TBN: mixed situation, some paired and some unpaired samples --> mixed model
m_beta <- glmmTMB(MYO6_PSI ~ Sample + (1 | PatientID),
                  data = myo6_psi_t, family = beta_family())
summary(m_beta) ## PatientID is numerically close to 0
or <- round(exp(-0.7746), digits = 2)
m_beta_pVal <- 2.51e-06

## Move to unpaired Wilcoxon rank test with 500 random sub-sampling of tumor class
pvalue <- data.frame()
set.seed(1234)
for (i in 1:1000){
  idx <- sample(rownames(tumor), size = sampleSize, replace = F)
  tmp <- tumor[idx,]
  
  test <- wilcox.test(tmp$MYO6_PSI, normal$MYO6_PSI)
  pvalue[i,"pVal"] <- test$p.value
}

## Wilcoxon Test pVal Distribution
pvalDist <- ggplot(pvalue, aes(y = pVal, fill = "grey88")) +
  geom_boxplot(outliers = F, show.legend = F) +
  scale_fill_manual(values = "grey88") +
  ylab("p-Value") +
  xlab(NULL) +
  labs(caption = "Mann–Whitney U Test\n1000 random sampling testing") +
  theme_bw(base_size = 25, base_family = "Helvetica") +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank())
ggsave(plot = pvalDist, filename = "Output/pValueDistribution_NormalvsTumor.pdf", device = "pdf")

## Violin plot
plotViolin <- ggplot(myo6_psi_t, aes(x = Sample, y = MYO6_PSI, fill = Sample)) +
  #geom_violin(quantile.linetype = "solid", quantile.linewidth = c(0.3, 2, 0.3), linewidth = 0.5) +
  #geom_jitter(width = 0.1, size = 0.2, alpha = 0.3, show.legend = F) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3) +
  geom_text(label = "N=37", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=423", aes(x = 2, y = 0.10)) +
  #geom_text(label = paste0("Primary effect size\n", "OR=", or, "  pValue=", m_beta_pVal), aes(x = 1.5, y = 1.1), size = 8) +
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.1)) +
  xlab(NULL) +
  ylab("PSI") +
  labs(caption = paste0("Tested for class imbalance\n1000 random sampled Mann-Whitney U test: ", signif(median(pvalue$pVal), 3))) +
  theme_classic(base_size = 20, base_family = "Helvetica") +
  geom_signif(comparisons = list(c("Normal", "Tumor")), annotations = m_beta_pVal,
              family = "Helvetica", y_position = 1.0,
              tip_length = 0.05, textsize = 10, hjust = 0.5) +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        plot.caption = element_text(size = 18),
        axis.line = element_line(linewidth = 0.5))
ggsave(plot = plotViolin, filename = "Output/ViolinPlot_NormalvsTumor.pdf", device = "pdf",
       height = 10, width = 10, units = "in")

################################################################################
###========================= Clinical Data Merge ============================###
################################################################################

## Download TCGA Clinical data
clinical <- GDCquery_clinic(project = "TCGA-COAD",type = "clinical")

## Overall Survival (OS) Analysis data preparation
osCol <- which(colnames(clinical) %in% c("vital_status", "days_to_death",
                                         "days_to_last_follow_up",
                                         "ajcc_pathologic_stage", "submitter_id"))
clinical <- clinical[,osCol]

clinical$deceased <- ifelse(clinical$vital_status == 'Alive', F, T)
clinical$overall_survival <- ifelse(clinical$vital_status == 'Alive',
                                    clinical$days_to_last_follow_up,
                                    clinical$days_to_death)

patientTable <- merge(myo6_psi_t, clinical, by.x = "PatientID", by.y = "submitter_id")

## Filter out normal
patientTable <- patientTable[patientTable$Sample != "Normal",]

## Optional: OS threshold for 3-years survival
died_after_1095 <- patientTable$overall_survival > 1095
patientTable$overall_survival <- pmin(patientTable$overall_survival, 1095)
patientTable$deceased <- ifelse(died_after_1095, FALSE, patientTable$deceased)

patientTable <- patientTable %>%
  mutate(Stage = paste("Stage", str_extract(ajcc_pathologic_stage, "IV|III|II|I")))

################################################################################
###============================ Violin Plot =================================###
################################################################################

## Prepare for stage-wise violin plot
patientTable_violin <- patientTable[!patientTable$Stage == "Stage NA",]
table(patientTable_violin$Stage)

## Stage-Wise Violin plot
plotViolin <- ggplot(patientTable_violin, aes(x = Stage, y = MYO6_PSI, fill = Stage)) +
  #geom_violin(quantile.linetype = "solid", quantile.linewidth = c(0.3, 2, 0.3), linewidth = 0.5) +
  #geom_jitter(width = 0.1, size = 0.2, alpha = 0.3, show.legend = F) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("#d6aaa5", "#b92548", "#890f2b", "#4b0718")) +
  geom_text(label = "N=71", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=161", aes(x = 2, y = 0.10)) +
  geom_text(label = "N=118", aes(x = 3, y = 0.10)) +
  geom_text(label = "N=61", aes(x = 4, y = 0.10)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.3)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 20, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_violin %>%
  wilcox_test(MYO6_PSI ~ Stage,
              comparisons = list(c("Stage I", "Stage II"),
                                 c("Stage I", "Stage III"),
                                 c("Stage I", "Stage IV"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
plotViolin <- plotViolin + stat_pvalue_manual(stat.test,
                     label = "p.adj",   # or "p.adj" for numbers
                     y.position = c(1.1, 1.2, 1.3),
                     tip.length = 0.05,
                     size = 10, p.format.style = "scientific")

ggsave(plot = plotViolin, filename = "Output/ViolinPlot_StageWise.pdf", device = "pdf",
       height = 10, width = 15, units = "in")

################################################################################
###============================ Data OS Curve ===============================###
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

patientTable <- merge(myo6_psi_t, clinical, by.x = "PatientID", by.y = "submitter_id")

## Filter out normal
patientTable <- patientTable[patientTable$Sample != "Normal",]

## Quartile division
q25 <- quantile(patientTable$MYO6_PSI, .25)
q75 <- quantile(patientTable$MYO6_PSI, .75)

## Tertile division
q33 <- quantile(patientTable$MYO6_PSI, .33)

## Median division
q50 <- quantile(patientTable$MYO6_PSI, .50)

## Quartile split
patientTable$Split <- case_when(patientTable$MYO6_PSI < q25 ~ "HighExclusion",
                                 patientTable$MYO6_PSI >= q25 & patientTable$MYO6_PSI < q75 ~ "ModerateExclusion",
                                 patientTable$MYO6_PSI >= q75 ~ "HighInclusion")

## Tertile Split
#patientTable$Split <- ifelse(patientTable$MYO6_PSI < q33, "HighExclusion", "ModerateLowInclusion")

## Median Split
#patientTable$Split <- ifelse(patientTable$MYO6_PSI <= q50, "Skipping-prone", "Inclusion-prone")

## Optional: OS threshold for 3-years survival
died_after_1095 <- patientTable$overall_survival > 1095
patientTable$overall_survival <- pmin(patientTable$overall_survival, 1095)
patientTable$deceased <- ifelse(died_after_1095, FALSE, patientTable$deceased)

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
           legend.labs = c("Low Inclusion", "High Inclusion"),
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
                legend.labs = c("High Inclusion", "High Exclusion"),
                palette = c("blue3", "red3"))

# Add HR annotation to the survival plot
plotSurv$plot <- plotSurv$plot +
  annotate("text", x = Inf, y = Inf, label = hr_label,
           hjust = 1.1, vjust = 1.5, size = 5)
pdf(file = "Output/OS_HighExclusion_vs_HighInclusion_Quartiles.pdf", width = 10, height = 8)
plotSurv
dev.off()

cox_fit <- coxph(Surv(overall_survival, deceased) ~ MYO6_PSI + ajcc_pathologic_M + ajcc_pathologic_N, data = patientTable) # Multivariate regression

################################################################################
###========================= M and N Violin Plot ============================###
################################################################################

## Tables preparation
patientTable$ajcc_pathologic_M <- case_when(grepl("M0", patientTable$ajcc_pathologic_m) ~ "M0",
                                            grepl("M1", patientTable$ajcc_pathologic_m) ~ "M1",
                                            grepl("MX", patientTable$ajcc_pathologic_m) ~ "MX",
                                            TRUE ~ NA)
patientTable$ajcc_pathologic_N <- case_when(grepl("N0", patientTable$ajcc_pathologic_n) ~ "N0",
                                            grepl("N1", patientTable$ajcc_pathologic_n) ~ "N1",
                                            grepl("N2", patientTable$ajcc_pathologic_n) ~ "N2",
                                            TRUE ~ NA)

## table filtering
patientTable_M <- patientTable[patientTable$ajcc_pathologic_M %in% c("M0", "M1"),]
patientTable_N <- patientTable[patientTable$ajcc_pathologic_N %in% c("N0", "N1", "N2"),]

## M0 vs M1 plotting and testing
plotViolin <- ggplot(patientTable_M, aes(x = ajcc_pathologic_M, y = MYO6_PSI, fill = ajcc_pathologic_M)) +
  #geom_violin(quantile.linetype = "solid", quantile.linewidth = c(0.3, 2, 0.3)) +
  #geom_jitter(width = 0.1, size = 0.2, alpha = 0.3, show.legend = F) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("#c2b7ed", "#7e62e3")) +
  geom_text(label = "N=307", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=61", aes(x = 2, y = 0.10)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.25)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 20, base_family = "Helvetica") +
  geom_signif(comparisons = list(c("M0", "M1")),
              family = "Helvetica", y_position = 1.0, test = "wilcox.test",
              tip_length = 0.05, textsize = 10, hjust = 0.5, step_increase = 0.1) +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))
ggsave(plot = plotViolin, filename = "Output/ViolinPlot_M0vsM1.pdf", device = "pdf",
       height = 10, width = 10, units = "in")

## Move to unpaired Wilcoxon rank test with 1000 random sub-sampling of tumor class
m0_table <- patientTable_M[patientTable_M$ajcc_pathologic_M == "M0",] 
m1_table <- patientTable_M[patientTable_M$ajcc_pathologic_M == "M1",] 

sampleSize <- nrow(m1_table)

pvalue <- data.frame()
set.seed(1234)
for (i in 1:1000){
  idx <- sample(rownames(m0_table), size = sampleSize, replace = F)
  tmp <- m0_table[idx,]
  
  test <- wilcox.test(tmp$MYO6_PSI, m1_table$MYO6_PSI)
  pvalue[i,"pVal"] <- test$p.value
}

## Wilcoxon Test pVal Distribution
pvalDist <- ggplot(pvalue, aes(y = pVal, fill = "grey88")) +
  geom_boxplot(outliers = F, show.legend = F) +
  scale_fill_manual(values = "grey88") +
  ylab("p-Value") +
  xlab(NULL) +
  labs(caption = "Mann–Whitney U Test\n1000 random sampling testing") +
  theme_bw(base_size = 25, base_family = "Helvetica") +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank())
ggsave(plot = pvalDist, filename = "Output/pValueDistribution_M0vsM1.pdf", device = "pdf")

## N0, N1, N2 plotting and testing
plotViolin <- ggplot(patientTable_N, aes(x = ajcc_pathologic_N, y = MYO6_PSI, fill = ajcc_pathologic_N)) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("#ebdeb5", "#ebca60", "#a88820")) +
  geom_text(label = "N=247", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=98", aes(x = 2, y = 0.10)) +
  geom_text(label = "N=76", aes(x = 3, y = 0.10)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.25)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 20, base_family = "Helvetica") +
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
                                 c("N0", "N2"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
plotViolin <- plotViolin + stat_pvalue_manual(stat.test,
                                              label = "p.adj",   # or "p.adj" for numbers
                                              y.position = c(1.1, 1.2),
                                              tip.length = 0.05,
                                              size = 10, p.format.style = "scientific")
ggsave(plot = plotViolin, filename = "Output/ViolinPlot_N0vsN1.N2.pdf", device = "pdf",
       height = 10, width = 10, units = "in")

################################################################################
###========================== Paired Comparison =============================###
################################################################################

normalID <- myo6_psi_t[myo6_psi_t$Sample == "Normal", "PatientID"]
pairedTable <- myo6_psi_t %>%
  filter(PatientID %in% normalID$PatientID) %>%
  group_by(PatientID) %>%
  filter(all(c("Normal", "Tumor") %in% Sample)) %>%   # adjust labels to match your data
  distinct(PatientID, Sample, .keep_all = TRUE) %>%
  ungroup()

# Sanity check: every patient should appear exactly twice
table(table(pairedTable$PatientID))   # should show a single count of 2

ggplot(pairedTable, aes(x = Sample, y = MYO6_PSI, colour = Sample)) +
  geom_point()

wide <- pairedTable %>%
  select(PatientID, Sample, MYO6_PSI) %>%
  pivot_wider(names_from = Sample, values_from = MYO6_PSI) %>%
  filter(!is.na(Normal), !is.na(Tumor))

test <- wilcox.test(wide$Tumor, wide$Normal, paired = TRUE)

p_lab <- ifelse(test$p.value < 0.001,
                formatC(test$p.value, format = "e", digits = 2),
                formatC(test$p.value, format = "f", digits = 3))


plot_df <- wide %>%
  pivot_longer(c(Normal, Tumor), names_to = "Sample", values_to = "PSI") %>%
  mutate(Sample = factor(Sample, levels = c("Normal", "Tumor")))


plotPaired <- ggplot(plot_df, aes(x = Sample, y = PSI, fill = Sample)) +
  # paired lines behind everything
  geom_line(aes(group = PatientID),
            colour = "grey4", alpha = 0.5, linewidth = 0.3) +
  # boxplot for distribution
  geom_boxplot(width = 0.4, outlier.shape = NA,
               colour = "black", linewidth = 0.3, notch = T) +
  # individual points
  geom_point(size = 0.8, shape = 21, colour = "black", fill = "black") +
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.25)) +
  xlab(NULL) +
  ylab("PSI") +
  theme_classic(base_size = 20, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))

y_ann <- max(plot_df$PSI, na.rm = TRUE) + 0.05

plotPaired <- plotPaired +
  annotate("segment", x = 1, xend = 2, y = y_ann, yend = y_ann,
           linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_ann + 0.1,
           label = paste0("paired Wilcoxon-test\np = ", p_lab),
           size = 6, family = "Helvetica")
ggsave(plot = plotPaired, filename = "Output/Paired_NormalvsTumor.pdf", device = "pdf",
       height = 10, width = 10, units = "in")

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
  geom_text(label = paste0("Spearman rho: ", round(rho, digits = 3)), aes(x = 0.3, y = 0.10), size = 7) +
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
ggsave(plot = plotPurity, filename = "Output/Correlation_PSIwCPE.pdf", device = "pdf",
       height = 8, width = 12, units = "in")

################################################################################
###============================= CMS BoxPlot ================================###
################################################################################

cms_subtypes <- read.delim("Datasets/cms_labels_public_all.txt")
cms_subtypes <- cms_subtypes[cms_subtypes$dataset == "tcga",]

patientTable_wCMS <- merge(patientTable, cms_subtypes, by.x = "PatientID", by.y = "sample", all.x = T)

patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples <- ifelse(patientTable_wCMS$Sample == "Normal", "Normal",
                                                                                        patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples)

patientTable_wCMS <- patientTable_wCMS[patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples != "NOLBL",]


patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples <- factor(patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
                                                                                        levels = c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"))
patientTable_wCMS <- patientTable_wCMS[patientTable_wCMS$CMS_final_network_plus_RFclassifier_in_nonconsensus_samples %in% c("Normal", "CMS1", "CMS2", "CMS3", "CMS4"),]
plotViolin <- ggplot(patientTable_wCMS, aes(x = CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
                                            y = MYO6_PSI, fill = CMS_final_network_plus_RFclassifier_in_nonconsensus_samples)) +
  geom_boxplot(width = 0.4, outlier.shape = NA,
               colour = "black", linewidth = 0.3, notch = T) +
  scale_fill_manual(values = c("darkgreen", "#9ddceb", "#69bed1", "#318ea3", "#114e5c")) +
  geom_text(label = "N=37", aes(x = 1, y = 0.10)) +
  geom_text(label = "N=66", aes(x = 2, y = 0.10)) +
  geom_text(label = "N=135", aes(x = 3, y = 0.10)) +
  geom_text(label = "N=49", aes(x = 4, y = 0.10)) +
  geom_text(label = "N=95", aes(x = 5, y = 0.10)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.4)) +
  xlab(NULL) +
  ylab("PSI") +
  labs(fill = NULL) +
  theme_classic(base_size = 20, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = 35),
        axis.title.y = element_text(size = 35),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 25),
        legend.title = element_text(size = 30),
        legend.key.size = unit(1.5, "cm"),
        axis.line = element_line(linewidth = 0.5))


##Run pairwise Wilcoxon tests with correction
stat.test <- patientTable_wCMS %>%
  wilcox_test(MYO6_PSI ~ CMS_final_network_plus_RFclassifier_in_nonconsensus_samples,
              comparisons = list(c("Normal", "CMS1"),
                                 c("Normal", "CMS2"),
                                 c("Normal", "CMS3"),
                                 c("Normal", "CMS4"))) %>%
  adjust_pvalue(method = "BH") %>%    
  add_significance("p.adj")       

##Add to plot using the adjusted p-values
plotViolin <- plotViolin + stat_pvalue_manual(stat.test,
                                              label = "p.adj",
                                              y.position = c(1.1, 1.2, 1.3, 1.4),
                                              tip.length = 0.05,
                                              size = 10, p.format.style = "scientific")
ggsave(plot = plotViolin, filename = "Output/ViolinPlot_CMS.pdf", device = "pdf",
       height = 12, width = 12, units = "in")




cox_fit <- coxph(Surv(overall_survival, deceased) ~ MYO6_PSI + Stage + ajcc_pathologic_M + ajcc_pathologic_N, data = patientTable)
ggforest(cox_fit)
