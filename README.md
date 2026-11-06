# Bioinformatic Analysis — Maestrini et al. (Review)

Supplementary bioinformatic analyses supporting the revision of **Maestrini et al.**,
focused on the **RBM47–MYO6 splicing axis** in colorectal cancer (CRC).

All analyses use public TCGA-COAD data retrieved via TCGAbiolinks and TCGA SpliceSeq.

---

## Analyses

### 1. MYO6 & RBM47 Expression in TCGA-COAD
**Scripts:** `MYO6_Expr_TCGACOAD.R` · `RBM47_Figures.R`

Differential expression of MYO6 and RBM47 from TCGA-COAD STAR counts (DESeq2 / VST normalization),
stratified by tissue type (Normal vs. Tumor), AJCC M stage, and AJCC N stage.

**Goal:** Establish whether MYO6 and RBM47 transcript levels are significantly altered in CRC
and whether expression associates with disease progression markers.

**Results:** Boxplots for Normal vs. Tumor contrast and M/N stage stratification
(`BoxPlot_NormalvsTumor.pdf`, `BoxPlot_M.pdf`, `BoxPlot_N.pdf`).

---

### 2. MYO6 Cassette Exon Inclusion (PSI) — Normal vs. Tumor
**Script:** `Panels_NormalvsTumor.R`

Percent Spliced-In (PSI) of the MYO6 cassette exon extracted from TCGA SpliceSeq
(`PSI_download_COAD.txt`). Statistical testing via beta-regression mixed model (glmmTMB)
accounting for paired patient structure, and Wilcoxon rank test with 1 000× random
sub-sampling of the tumor class to handle class imbalance.

**Goal:** Determine whether MYO6 exon inclusion is systematically altered between normal
colonic mucosa and primary tumor tissue.

**Results:** Paired strip plot and randomization p-value distribution
(`PlotPaired_NormalvsTumor.pdf`, `pVal_Randomization_NormalvsTumor.pdf`).

---

### 3. MYO6 PSI Across Clinical Subgroups
**Script:** `Panels_ClinicalGroups.R`

MYO6 PSI compared across AJCC pathologic stage (I–IV), M stage (M0/M1), N stage (N0–N2),
and CMS subtypes (CMS1–4; Guinney et al. 2015).

**Goal:** Assess whether MYO6 splicing patterns associate with clinical staging or
molecular CRC subtypes.

**Results:** `BoxPlot_Stage.pdf`, `BoxPlot_M.pdf`, `BoxPlot_N.pdf`, `BoxPlot_CMS.pdf`.

---

### 4. Survival Analysis — MYO6 PSI as Prognostic Variable
**Scripts:** `Panels_SurvivalCurves.R` · `SurvivalAnalysis_Figure5.R`

Kaplan-Meier curves and Cox proportional hazards forest plots for Overall Survival (OS)
and Disease-Free Survival (DFS), with patients stratified by MYO6 PSI using median,
tertile, and quartile thresholds.

**Goal:** Test whether high vs. low MYO6 exon inclusion is an independent prognostic
indicator in TCGA-COAD.

**Results:** KM curves (`OSSurvival_*.pdf`, `DFSSurvival_*.pdf`) and forest plots
(`OS_ForestPlot.pdf`, `DFS_ForestPlot.pdf`).

---

### 5. MYO6 PSI × Wnt/β-catenin Pathway Activity Correlation
**Script:** `Wnt_BetaCat_PSI_Correlation.R`

Per-sample Wnt/β-catenin transcriptional activity scored with ssGSEA2 (Barbie et al. 2009)
using the MSigDB Hallmark gene set (`HALLMARK_WNT_BETA_CATENIN_SIGNALING`).
Spearman correlation between enrichment scores and MYO6 PSI, computed globally and
stratified by CMS subtype.

**Goal:** Test whether MYO6 alternative splicing co-varies with Wnt/β-catenin activity,
consistent with an RBM47-dependent splicing regulatory mechanism downstream of β-catenin.

**Results:** `WntPathway_BoxPlot_PsiSplit.pdf`, `WntPathway_BoxPlot_Stage.pdf`.

---

## Repository Structure

```
.
├── Datasets/
│   ├── PSI_download_COAD.txt                          # MYO6 PSI — TCGA SpliceSeq
│   ├── cms_labels_public_all.txt                      # CMS labels (Guinney et al. 2015)
│   └── HALLMARK_WNT_BETA_CATENIN_SIGNALING.v2026.1.Hs.gmt
├── Scripts/
│   ├── MYO6_Expr_TCGACOAD.R
│   ├── RBM47_Figures.R
│   ├── Panels_NormalvsTumor.R
│   ├── Panels_ClinicalGroups.R
│   ├── Panels_PathwayActivity.R
│   ├── Panels_SurvivalCurves.R
│   ├── SurvivalAnalysis_Figure5.R
│   └── Wnt_BetaCat_PSI_Correlation.R
├── AnalysisResults/                                   # PDF figures (output)
├── renv.lock                                          # Reproducible R environment
└── README.md
```

## Reproducibility

The R environment is managed with **renv**. To restore it:

```r
install.packages("renv")
renv::restore()
```

TCGA data are downloaded programmatically via `TCGAbiolinks::GDCdownload()` and are
not committed to this repository. Run each script top-to-bottom after `renv::restore()`.

---

## Authors

Simone Ponzetti — IFOM, Milan