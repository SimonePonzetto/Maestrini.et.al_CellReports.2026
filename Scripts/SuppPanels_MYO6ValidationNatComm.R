## Load Libraries
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(ggsignif); library(svglite)
})

## Load file: Suppl. Data 4 from: https://doi.org/10.1038/s41467-022-30489-z
apc <- readxl::read_xlsx("BioinformaticAnalysis_Review_Maestrini_etAl/Datasets/41467_2022_30489_MOESM7_ESM.xlsx", sheet = 5)
apc_myo <- apc[apc$geneSymbol == "Myo6",] ## Filter gene of interest

apc_myo$Exon <- c("Ex31", "Ex29", "Ex30", "Ex30") ## Identification of the exon using mm10 ref.

apc_myo <- apc_myo[c(1,2,4),] ## Keeping just the Ex30 quantification with stable flanking exons

## Expand rMATS PSI columns
counts <- names(apc_myo[(grep("Level[0-9]{1}", colnames(apc_myo)))])
for (col in counts){
  df <- as.data.frame(do.call(rbind, lapply(strsplit(apc_myo[[col]], split = ","), as.numeric)))
  
  len <- length(df)
  
  for (l in 1:len){
    colnames(df)[l] <- paste0(col, "_Rep", l)
  }
  
  apc_myo <- cbind(apc_myo, df)
}

## Prepare for plotting (pivot longer)
apc_myo_long <- pivot_longer(apc_myo, cols = colnames(apc_myo)[26:31], names_to = "Replicate", values_to = "PSI")
apc_myo_long$Group <- ifelse(grepl("Level1", apc_myo_long$Replicate), "WT", "APC fl/fl")

apc_myo_long$Group <- factor(apc_myo_long$Group, levels = c("WT", "APC fl/fl"))

delta_df <- apc_myo %>%
  distinct(Exon, IncLevelDifference, .keep_all = T) %>%
  mutate(label = paste0("\u0394PSI: ", round(IncLevelDifference, 2)),
         pAdj = paste0("FDR: ", format(FDR, digits = 2)))

## Facter ggplot2 boxplot
plot <- ggplot(apc_myo_long, aes(x = Group, y = PSI, fill = Group)) +
  geom_boxplot(notch = TRUE, show.legend = FALSE) +
  geom_text(
    data = delta_df,
    aes(x = 1.5, y = 0.95, label = label),
    inherit.aes = FALSE,
    size = 10
  ) +
  geom_text(
    data = delta_df,
    aes(x = 1.5, y = 0.9, label = pAdj),
    inherit.aes = FALSE,
    size = 10
  ) +
  scale_fill_manual(values = c("darkgreen", "firebrick")) +
  geom_signif(comparisons = list(c("WT", "APC fl/fl")), tip_length = 0.05, y_position = 0.8, annotations = "") +
  facet_wrap(~Exon) +
  ylim(0, 1) +
  xlab(NULL) +
  theme_minimal(base_size = 24, base_family = "Helvetica") +
  theme(strip.text = element_text(size = 30, face = "bold"),
        axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title.y = element_text(size = 30))

ggsave(filename = "BioinformaticAnalysis_Review_Maestrini_etAl/AnalysisResults/MYO6_rMATS.PSI_PohletAl.svg", plot = plot, device = svglite, width = 12, height = 10)
## svglite to preserve ggplot labelling when importing to Illustrator