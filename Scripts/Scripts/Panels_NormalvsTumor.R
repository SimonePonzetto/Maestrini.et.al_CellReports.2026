suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr); library(ggrepel)
  library(TCGAbiolinks); library(survival); library(survminer);
  library(lme4); library(lmerTest); library(glmmTMB); library(rstatix);
  library(ggpubr)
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
  theme_bw(base_size = 24, base_family = "Helvetica") +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank())
ggsave(plot = pvalDist, filename = file.path(outDir, "pVal_Randomization_NormalvsTumor.pdf"), device = "pdf")

## Violin plot
plotBox <- ggplot(myo6_psi_t, aes(x = Sample, y = MYO6_PSI, fill = Sample)) +
  #geom_violin(quantile.linetype = "solid", quantile.linewidth = c(0.3, 2, 0.3), linewidth = 0.5) +
  #geom_jitter(width = 0.1, size = 0.2, alpha = 0.3, show.legend = F) +
  geom_boxplot(notch = T, outlier.size = 0.5, linewidth = 0.3) +
  annotate("text", label = paste0("N=", nrow(normal)), x = 1, y = 0.10) +
  annotate("text", label = paste0("N=", nrow(tumor)), x = 2, y = 0.10) +
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.25)) +
  xlab(NULL) +
  ylab("PSI") +
  labs(caption = paste0("Tested for class imbalance\n1000 random sampled Mann-Whitney U test: ", signif(median(pvalue$pVal), 3))) +
  theme_classic(base_size = 24, base_family = "Helvetica") +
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
ggsave(plot = plotBox, filename = file.path(outDir, "BoxPlot_NormalvsTumor.pdf"), device = "pdf",
       height = 10, width = 10, units = "in")

################################################################################
###========================== Paired Comparison =============================###
################################################################################

normalID <- myo6_psi_t[myo6_psi_t$Sample == "Normal", "PatientID"]
pairedTable <- myo6_psi_t %>%
  filter(PatientID %in% normalID$PatientID) %>%
  group_by(PatientID) %>%
  filter(all(c("Normal", "Tumor") %in% Sample)) %>%  
  distinct(PatientID, Sample, .keep_all = TRUE) %>%
  ungroup()

# Sanity check: every patient should appear exactly twice
table(table(pairedTable$PatientID)) 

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
            colour = "grey4", alpha = 0.5, linewidth = 0.1) +
  # boxplot for distribution
  geom_boxplot(width = 0.4, outlier.shape = NA,
               colour = "black", linewidth = 0.3, notch = T) +
  # individual points
  geom_point(size = 0.8, shape = 21, colour = "black", fill = "black") +
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.20), limits = c(0, 1.25)) +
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

y_ann <- max(plot_df$PSI, na.rm = TRUE) + 0.05

plotPaired <- plotPaired +
  annotate("segment", x = 1, xend = 2, y = y_ann, yend = y_ann,
           linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_ann + 0.1,
           label = paste0("paired Wilcoxon-test\np = ", p_lab),
           size = 6, family = "Helvetica")
ggsave(plot = plotPaired, filename = file.path(outDir, "PlotPaired_NormalvsTumor.pdf"), device = "pdf",
       height = 10, width = 10, units = "in")
