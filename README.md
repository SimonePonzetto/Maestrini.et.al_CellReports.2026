# Bioinformatic Analysis — Maestrini et al. (Review)

Supplementary bioinformatic analyses supporting the revision of **Maestrini et al.**, focused on the
**RBM47–MYO6 splicing axis** in colorectal cancer (CRC). The analyses ask one question from several angles:

> Is inclusion of the MYO6 cassette exon (measured as PSI, *Percent Spliced-In*) altered in CRC, does it track
> disease progression and molecular subtype, does it carry prognostic information, and is it confounded by
> tumour purity, immune infiltration or Wnt/β-catenin pathway activity?

All human analyses use public **TCGA-COAD** data (TCGA SpliceSeq PSI + GDC clinical/expression data retrieved
with TCGAbiolinks). One script re-plots published mouse rMATS results as orthogonal evidence.

---

## Contents

1. [Analysis overview](#1-analysis-overview)
2. [Input data](#2-input-data)
3. [Shared preprocessing](#3-shared-preprocessing)
4. [Script reference](#4-script-reference)
5. [Output → script map](#5-output--script-map)
6. [Repository structure](#6-repository-structure)
7. [Reproducibility and run notes](#7-reproducibility-and-run-notes)
8. [References and authors](#8-references-and-authors)

---

## 1. Analysis overview

| # | Script | Question | Cohort |
|---|--------|----------|--------|
| 1 | `Panels_NormalvsTumor.R` | Is MYO6 PSI different in tumour vs. normal mucosa? | TCGA-COAD, 37 normal / 423 tumour |
| 2 | `Panels_ClinicalGroups.R` | Does PSI vary with stage, M, N status or CMS subtype? | TCGA-COAD tumours (+ normal reference for CMS) |
| 3 | `Panels_SurvivalCurves.R` | Is PSI prognostic for OS and DFS? | TCGA-COAD, 3-year horizon |
| 4 | `Panels_PathwayActivity.R` | Does Wnt pathway activity vary with stage or PSI? | TCGA-COAD primary tumours |
| 5 | `SuppPanels_PurityComponentCorrelation.R` | Is PSI confounded by tumour purity? | TCGA-COAD |
| 6 | `SuppPanels_CibersortCorrelation.R` | Does PSI associate with immune composition after adjusting for purity and stage? | TCGA-COAD primary tumours |
| 7 | `SuppPanels_MYO6ValidationNatComm.R` | Is Myo6 exon usage changed on Wnt activation in mouse intestine? | Published rMATS data (WT vs *Apc* fl/fl) |
| 8 | `SuppPanels_MYO6ExpressionTCGACOAD.R` | Are MYO6 expression levels changing in TCGA-COAD as splicing does? | TCGA-COAD adjacent normal and primary tumor |

```
Datasets/PSI_download_COAD.txt ─┬─► [1] Normal vs Tumor
                                ├─► [2] Clinical groups / CMS ◄── cms_labels_public_all.txt
 GDC clinical (TCGAbiolinks) ───┼─► [3] Survival (OS, DFS)
                                └─► [4] Wnt activity  ◄── GDC STAR counts + PROGENy
   
 Tumor.purity (TCGAbiolinks) ───┼─► [5] Purity correlation
                                └─► [6] CIBERSORT correlation ◄── GDC STAR counts + LM22
 Published rMATS (Suppl. Data) ───► [7] Mouse validation
 GDC STAR Counts ───► [8] MYO6 gene expression levels 
```                          
---

## 2. Input data

| File | Source | Content |
|------|--------|---------|
| `Datasets/PSI_download_COAD.txt` | TCGA SpliceSeq | 2 MYO6 splicing events × 499 samples (10 annotation columns, then samples, then `avg_exp_pct`). Missing values are coded `null`. |
| `Datasets/cms_labels_public_all.txt` | Guinney et al. 2015 (CRCSC) | CMS labels for 14 public cohorts; only `dataset == "tcga"` is used (573 samples: CMS1 = 76, CMS2 = 220, CMS3 = 72, CMS4 = 144, no label = 61). |
| `Datasets/41467_2022_30489_MOESM7_ESM.xlsx` | Supplementary Data 4 of doi:10.1038/s41467-022-30489-z | rMATS results, WT vs *Apc* fl/fl; sheet 5 (`rMATS_WT_APC_SE`) is used. |
| GDC clinical, STAR counts, BCR XML | TCGAbiolinks (`GDCquery*`) | Downloaded at run time, not stored in the repo. |
| `Tumor.purity` | TCGAbiolinks built-in dataset | Consensus purity estimates (ESTIMATE, ABSOLUTE, LUMP, IHC, CPE). |

**The MYO6 event analysed.** The PSI file holds two events: `as_id 76802` (exon 34) and `as_id 76806`
(exons 29:30:31; flanking 28.1 → 32; flagged as novel splice). **All scripts use row 2 (`as_id 76806`)**, the
cassette event (`myo6_psi[2, ]`). The 499 sample columns comprise 41 normal and 458 tumour samples; after
dropping `NA` values, 460 samples carry a PSI value (37 normal, 423 tumour), and 34 patients have both a matched
normal and tumour value.

---

## 3. Shared preprocessing

The same block opens every TCGA script, so it is described once.

1. **Select the event.** Keep row 2 of the SpliceSeq table; coerce columns 11:509 to numeric (`null` → `NA`).
2. **Reshape.** `pivot_longer` to one row per sample; drop `NA` PSI values.
3. **Label tissue.** Samples with `Norm` in their ID → `Normal`, otherwise `Tumor`.
4. **Harmonise IDs.** `_` → `-` and strip the `-Norm` suffix so `PatientID` matches the GDC `submitter_id`
   (e.g. `TCGA_A6_2671_Norm` → `TCGA-A6-2671`). Paired normal/tumour samples therefore share a `PatientID`.
5. **Clinical merge** (`GDCquery_clinic("TCGA-COAD")`):
   - `Stage` = first match of `IV|III|II|I` in `ajcc_pathologic_stage` (collapses A/B/C sub-stages).
   - `M` (M0/M1/MX) and `N` (N0/N1/N2) are extracted from `ajcc_pathologic_m/n` with `grepl`.
   - Overall survival: event = `vital_status != "Alive"`; time = `days_to_death` (dead) or `days_to_last_follow_up` (alive).
     Follow-up is **censored administratively at 1095 days (3 years)**.
6. **Tumour-only table** (`patientTable_tumOnly`) is used wherever stage, M, N or CMS are compared.

**Expression preprocessing (scripts 4 and 6).** GDC *STAR – Counts*, primary tumour only → `tpm_unstrand` assay →
`log2(TPM + 1)` → protein-coding genes only → Ensembl IDs converted to HGNC symbols via the object's own
`rowData` → duplicated symbols resolved by keeping the row with the highest mean expression → one sample per
patient (preferring vial "A", then the largest library size).

---

## 4. Script reference

### 4.1 `Panels_NormalvsTumor.R` — MYO6 PSI, Normal vs. Tumor

**Goal.** Establish whether MYO6 exon inclusion differs systematically between normal colonic mucosa and primary tumour.

**Approach.**
- *Distribution check:* Shapiro–Wilk on normal and on a random tumour subsample; normality rejected in both, so
  parametric tests are avoided.
- *Primary test:* beta-regression mixed model, `glmmTMB(MYO6_PSI ~ Sample + (1 | PatientID), family = beta_family())`.
  PSI is a proportion in (0, 1), and the cohort mixes paired and unpaired samples, hence a random intercept for patient
  rather than a paired t-test. The odds ratio (Tumor vs Normal) = exp(−0.7746) ≈ **0.46** and the Wald p-value
  (**2.51 × 10⁻⁶**) are transcribed from `summary(m_beta)` into the script.
- *Class imbalance control:* the tumour class is randomly sub-sampled **1000 times** to the size of the normal class (n = 37)
  (`set.seed(1234)`); each draw is compared with normals by Mann–Whitney U. The median p-value summarises the result and
  the full distribution is plotted.
- *Paired confirmation:* paired Wilcoxon signed-rank test restricted to patients with both a normal and a tumour value.

**Outputs** (`AnalysisResults/`).

| File | Content | Result as shipped |
|------|---------|-------------------|
| `BoxPlot_NormalvsTumor.pdf` | Notched boxplots, N shown | N = 37 vs 423; beta-model p = 2.51e-06; median randomised Mann–Whitney p = 2.46e-07. Median PSI 0.95 (normal) vs 0.83 (tumour), i.e. lower inclusion in tumour. |
| `pVal_Randomization_NormalvsTumor.pdf` | Distribution of the 1000 sub-sampled p-values | All p-values in the 10⁻⁶ range or below (axis max 6e-06). |
| `PlotPaired_NormalvsTumor.pdf` | Patient-matched lines + boxplots | Paired Wilcoxon p = 2.37e-07. |

---

### 4.2 `Panels_ClinicalGroups.R` — PSI across clinical and molecular subgroups

**Goal.** Test whether MYO6 splicing associates with stage, metastasis (M), nodal status (N) or CMS subtype.

**Approach.**
- Tumour samples only for stage / M / N (M restricted to M0 vs M1; N to N0–N2; MX and missing excluded).
- **CMS:** TCGA labels from `cms_labels_public_all.txt` (final label = network + random-forest classifier in non-consensus
  samples); unlabelled (`NOLBL`) tumours dropped; normal samples added as a reference class.
- Unpaired Wilcoxon tests (`rstatix::wilcox_test`) on pre-specified comparisons, **Benjamini–Hochberg** adjusted:
  Normal vs each CMS; Stage I vs II/III/IV; N0–N1, N1–N2, N0–N2; M0 vs M1.
- Notched boxplots with per-group N.

**Outputs.**

| File | Groups (N) | BH-adjusted p |
|------|-----------|----------------|
| `BoxPlot_CMS.pdf` | Normal 37, CMS1 66, CMS2 135, CMS3 49, CMS4 95 | Normal vs CMS1 1.38e-05; CMS2 1.71e-11; CMS3 3.72e-03; CMS4 1.10e-13 |
| `BoxPlot_Stage.pdf` | I 71, II 161, III 118, IV 61 | I vs II 0.417; I vs III 3.70e-03; I vs IV 8.11e-04 |
| `BoxPlot_M.pdf` | M0 307, M1 61 | 1.46e-03 |
| `BoxPlot_N.pdf` | N0 247, N1 98, N2 76 | N0 vs N1 0.0190; N1 vs N2 0.0253; N0 vs N2 2.82e-05 |

Median PSI is lower in every tumour CMS class than in normal tissue (CMS3 closest to normal) and decreases with
Stage I → IV, N0 → N2 and M0 → M1.

---

### 4.3 `Panels_SurvivalCurves.R` — MYO6 PSI as a prognostic variable (OS and DFS)

**Goal.** Test whether low vs. high MYO6 exon inclusion is associated with survival, alone and adjusted for stage.

**Approach.**
- **Endpoints.** *OS* as in §3. *DFS* from BCR-XML `follow_up` and `new_tumor_event` tables: event = new tumour event or
  death; time = earliest new-tumour-event time, else time to death, else last follow-up. Both endpoints are capped at **3 years**.
- **Three dichotomisations of PSI**, each reported as Kaplan–Meier curves with log-rank p, 95% CI bands, risk table, and a
  Cox hazard ratio (reference = more inclusion):
  - *Quartile:* PSI < q25 (“HighExclusion”) vs ≥ q75 (“HighInclusion”); the middle 50% is excluded.
  - *Tertile:* PSI < q33 vs all others.
  - *Median:* PSI < q50 vs ≥ q50.
- **Multivariable Cox model:** `Surv ~ MYO6_PSI (continuous) + Stage + M + N`, drawn as a forest plot (`forestploter`,
  log axis) with n, events, concordance and likelihood-ratio p in the footnote. The PSI hazard ratio is *per unit* (0 → 1).

**Outputs and results.** HR > 1 means worse outcome with low inclusion.

| File | N (groups) | HR (95% CI) | Log-rank p |
|------|-----------|-------------|------------|
| `OSSurvival_QuartileSplit.pdf` | 115 vs 114 | 1.63 (0.87–3.06) | 0.12 |
| `OSSurvival_TertileSplit.pdf` | 307 vs 150 | 1.34 (0.86–2.09) | 0.19 |
| `OSSurvival_MedianSplit.pdf` | 229 vs 228 | 1.28 (0.83–1.99) | 0.26 |
| `DFSSurvival_QuartileSplit.pdf` | 95 vs 96 | 1.47 (0.88–2.47) | 0.14 |
| `DFSSurvival_TertileSplit.pdf` | 256 vs 127 | 1.54 (1.05–2.25) | 0.025 |
| `DFSSurvival_MedianSplit.pdf` | 191 vs 192 | 1.44 (0.99–2.11) | 0.056 |
| `OS_ForestPlot.pdf` | n = 407, 71 events, C = 0.722 | PSI 1.39 (0.43–4.51), p = 0.58; Stage IV 27.9 (5.4–145), p < 0.001 | LRT p < 0.001 |
| `DFS_ForestPlot.pdf` | n = 370, 104 events, C = 0.707 | PSI 0.88 (0.33–2.32), p = 0.79; Stage IV 12.4 (3.3–46.9), p < 0.001 | LRT p < 0.001 |

Only the DFS tertile split reaches nominal significance; in the multivariable models PSI is not an independent predictor
and stage dominates. In both models the M1 coefficient is not estimable (shown as NA), consistent with M1 being nested
within Stage IV.

---

### 4.4 `Panels_PathwayActivity.R` — Wnt/β-catenin activity vs. stage and PSI

**Goal.** Assess whether per-tumour Wnt pathway activity co-varies with disease stage and with MYO6 PSI, as expected if
exon usage is downstream of β-catenin signalling.

**Approach.**
1. Download TCGA-COAD primary-tumour STAR counts and apply the expression preprocessing in §3.
2. Pathway activity with **PROGENy** (`progeny::model_human_full`, up to 500 target genes per pathway) scored with
   **decoupleR** using three methods — multivariate linear model (`mlm`), univariate linear model (`ulm`) and `fgsea` —
   combined into a **consensus score** (`run_consensus`). The `WNT` pathway score is extracted per tumour.
3. Merge with MYO6 PSI (tumours) and clinical data.
4. Compare Wnt activity (a) across stages (Stage I vs II/III/IV) and (b) across **PSI quartiles** (Iq–IVq; Iq vs IIq/IIIq/IVq),
   using Wilcoxon tests with BH correction.

**Outputs.**

| File | Content | Result as shipped |
|------|---------|-------------------|
| `WntPathway_BoxPlot_Stage.pdf` | Wnt activity by stage (N = 71/161/118/61) | Stage I vs IV adj. p = 0.0204; I vs II 0.802; I vs III 0.367. Median activity is lower in Stage IV. |
| `WntPathway_BoxPlot_PsiSplit.pdf` | Wnt activity by PSI quartile | No significant difference (adj. p between 0.238 and 0.998). |

Intermediate object: `Output/RBM47/COAD_se.rda` (SummarizedExperiment cache, not shipped).

---

### 4.5 `SuppPanels_PurityComponentCorrelation.R` — Tumour purity as a confounder

**Goal.** Check that PSI differences are not simply a reflection of the fraction of tumour cells in the sample.

**Approach.** Merge PSI + clinical data with the consensus purity estimate (**CPE**) from `Tumor.purity` (sample IDs
trimmed to patient level, `NaN` purity removed, decimal commas converted to dots). Spearman correlation between CPE and
PSI, shown with a linear fit.

**Output.** `Correlation_PSIwCPE.pdf` — Spearman ρ = **0.172** (weak positive correlation).

---

### 4.6 `SuppPanels_CibersortCorrelation.R` — Immune composition vs. PSI

**Goal.** Determine whether PSI reflects the immune microenvironment, after removing the effects of purity and stage.

**Approach.**
1. Build one-sample-per-patient primary-tumour log2(TPM + 1) matrix (§3) and write it as a CIBERSORT mixture file.
2. Run **CIBERSORT** with the **LM22** signature (22 immune cell types), `perm = 100`, `QN = FALSE`, `set.seed(1234)`;
   results are cached as an `.rds`. Keep tumours with CIBERSORT **P < 0.05**.
3. Add a **Lymphoid** composite (B + plasma + T + NK fractions); the myeloid fraction is its complement in relative mode, so
   it is not tested separately.
4. Merge PSI, CPE purity and stage (complete cases only).
5. **Adjusted correlation:** PSI and each immune feature (22 cell types + Lymphoid = 23) are regressed on CPE + Stage; the
   Spearman correlation of the residuals (“partial Spearman ρ”) is computed, alongside the raw correlation. P-values are
   BH-adjusted across the 23 features.

**Outputs.**

| File | Content | Shipped? |
|------|---------|----------|
| `Correlation_PSI_CIBERSORT_bar.pdf` | Partial ρ per feature, coloured by FDR < 0.05 | Yes. No feature reaches FDR < 0.05; |ρ| ≤ ~0.1 (largest positive: monocytes, resting CD4 memory T cells, Lymphoid; largest negative: resting mast cells, eosinophils, neutrophils). |
| `Correlation_PSI_CIBERSORT_scatter.pdf` | Residual scatter for the 6 strongest features | Generated, not shipped |
| `CIBERSORT_MYO6_PSI_correlations_COAD.csv` | Raw and partial ρ, p, FDR per feature | Generated, not shipped |
| `CIBERSORT_mixture_COAD_TPM.txt`, `CIBERSORT_COAD_tumor_LM22.rds` | Mixture input and cached CIBERSORT output | Generated, not shipped |

---

### 4.7 `SuppPanels_MYO6ValidationNatComm.R` — Orthogonal evidence in mouse intestine

**Goal.** Provide independent, non-TCGA evidence that Myo6 cassette-exon usage responds to Wnt pathway activation, using
published rMATS results from the study at doi:10.1038/s41467-022-30489-z (WT vs. *Apc* fl/fl intestinal epithelium, 3 replicates per group).

**Approach.** Read sheet 5 (`rMATS_WT_APC_SE`), filter `geneSymbol == "Myo6"` (4 skipped-exon events), label exons
(Ex29/Ex30/Ex31) by their mm10 coordinates, and keep one event per exon (three events). The comma-separated per-replicate
`IncLevel1/2` strings are expanded into replicate columns, reshaped to long format and plotted as facetted notched boxplots
annotated with the rMATS ΔPSI (`IncLevelDifference` = WT − *Apc* fl/fl) and FDR. The SVG is written with `svglite` so text stays
editable in Illustrator.

**Output.** `MYO6_rMATS.PSI_PohletAl.svg`

| Exon | ΔPSI (WT − *Apc* fl/fl) | FDR |
|------|-------------------------|-----|
| Ex29 | 0.46 | ~0 (reported as 0) |
| Ex30 | 0.10 | 3.7e-11 |
| Ex31 | 0.46 | ~0 (reported as 0) |

PSI is lower in *Apc* fl/fl than WT for all three events.

---

### 4.8 `SuppPanels_MYO6ExpressionTCGACOAD.R` - Checking MYO6 expression in TCGA-COAD

**Goal.** Check within the same TCGA-COAD patients samples whether MYO6 expression levels are actually changing between conditions or splicing decision appears to be uncoupled from expression modulation. To keep consistency within the manuscript narration, TCGA-COAD RNA-Seq samples will be filtered to keep just patients matching with PSI table.

**Approach.** Retrieve TCGA-COAD raw STAR counts, filter samples to keep the same analyzed for splicing and then perform DGE to compare MYO6 levels between adjacent normal (NT) and primary tumor (TP).

**Output.** `ENSG00000196586_ViolinPlot.pdf`

---

## 5. Output → script map

| `AnalysisResults/` file | Script |
|-------------------------|--------|
| `BoxPlot_NormalvsTumor`, `pVal_Randomization_NormalvsTumor`, `PlotPaired_NormalvsTumor` | `Panels_NormalvsTumor.R` |
| `BoxPlot_CMS`, `BoxPlot_Stage`, `BoxPlot_M`, `BoxPlot_N` | `Panels_ClinicalGroups.R` |
| `OSSurvival_*`, `DFSSurvival_*`, `OS_ForestPlot`, `DFS_ForestPlot` | `Panels_SurvivalCurves.R` |
| `WntPathway_BoxPlot_Stage`, `WntPathway_BoxPlot_PsiSplit` | `Panels_PathwayActivity.R` |
| `Correlation_PSIwCPE` | `SuppPanels_PurityComponentCorrelation.R` |
| `Correlation_PSI_CIBERSORT_bar` (+ scatter, CSV) | `SuppPanels_CibersortCorrelation.R` |
| `MYO6_rMATS.PSI_PohletAl.svg` | `SuppPanels_MYO6ValidationNatComm.R` |
| `ENSG00000196586_ViolinPlot` | `SuppPanels_MYO6ExpressionTCGACOAD.R` |

---

## 6. Repository structure

```
.
├── AnalysisResults/        # figures (PDF/SVG) produced by the scripts
├── Datasets/
│   ├── 41467_2022_30489_MOESM7_ESM.xlsx
│   ├── PSI_download_COAD.txt
│   └── cms_labels_public_all.txt
├── Scripts/
│   ├── Panels_NormalvsTumor.R
│   ├── Panels_ClinicalGroups.R
│   ├── Panels_SurvivalCurves.R
│   ├── Panels_PathwayActivity.R
│   ├── SuppPanels_PurityComponentCorrelation.R
│   ├── SuppPanels_CibersortCorrelation.R
│   ├── SuppPanels_MYO6ValidationNatComm.R
|   └── SuppPanels_MYO6ExpressionTCGACOAD.R
├── renv.lock
└── README.md
```

---

## 7. Reproducibility and run notes

**Environment.** R 4.6.1, Bioconductor 3.23, managed with `renv`:

```r
install.packages("renv")
renv::restore()
```

Key locked versions: TCGAbiolinks 2.40.0, glmmTMB 1.1.15.2, survival 3.8-12, survminer 0.5.2, forestploter 1.2.0,
rstatix 1.1.0, decoupleR 2.17.0, progeny 1.34.0, svglite 2.2.2, readxl 1.6.0.

**Not in `renv.lock`; install separately for script 6:** the `CIBERSORT` package (LM22 signature), `e1071`,
`preprocessCore`, and the Newman-lab `CIBERSORT.R` script (academic licence; it is `source()`d from the working directory and not shipped).

**Working directory.** Scripts do not share one convention:
- `Panels_NormalvsTumor.R`, `Panels_ClinicalGroups.R`, `Panels_SurvivalCurves.R` use paths relative to the **repository root** (`Datasets/…`, `AnalysisResults/`).
- `Panels_PathwayActivity.R` and the three `SuppPanels_*` scripts use paths prefixed with `BioinformaticAnalysis_Review_Maestrini_etAl/`, i.e. they expect to run from the **parent** directory of the repository folder.
- `Panels_PathwayActivity.R` reads `PSI_PATH`, which must be defined beforehand (`"Datasets/PSI_download_COAD.txt"` with the appropriate prefix).
- Scripts 4 and 6 save to `Output/RBM47/`; create this folder first.

**Network and size.** TCGA data are downloaded through `GDCdownload()` into `Datasets/` and are not committed.
The first run of scripts 4 and 6 downloads the full TCGA-COAD STAR-count set.

**Run `Panels_SurvivalCurves.R` section by section.** The quartile block overwrites `patientTable` with the
extreme-quartile subset. The shipped figures show the blocks were run independently (OS quartile N = 229, OS tertile/median N = 457), so to reproduce them
re-run the data-preparation block (“Clinical Data Merge” → “Tables preparation”) before each split. The same applies to the DFS blocks.

**Output name.** The OS forest plot is written as `ForestPlot.pdf` by the script and appears as `OS_ForestPlot.pdf` in `AnalysisResults/`.

**Statistics conventions.** Multiple comparisons: Benjamini–Hochberg. Seeds: `set.seed(1234)` for sub-sampling and CIBERSORT permutations.
Notched boxplots are used throughout; N per group is printed on each panel.

---

## 8. References and authors

- Guinney J. et al. The consensus molecular subtypes of colorectal cancer. *Nat Med* 2015 (CMS labels).
- Schubert M. et al. Perturbation-response genes reveal signaling footprints in cancer gene expression (PROGENy). *Nat Commun* 2018.
- Badia-i-Mompel P. et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform Adv* 2022.
- Newman A.M. et al. Robust enumeration of cell subsets from tissue expression profiles (CIBERSORT). *Nat Methods* 2015.
- Ryan M.C. et al. TCGASpliceSeq a compendium of alternative mRNA splicing in cancer. *Nucleic Acids Res* 2016.
- Aran D. et al. Systematic pan-cancer analysis of tumour purity. *Nat Commun* 2015 (CPE).
- Mouse rMATS data: Supplementary Data 4, doi:10.1038/s41467-022-30489-z.

Simone Ponzetto — IFOM, Milan
istitutional: simone.ponzetto@ifom.eu
private: simo.ponzetto@gmail.com
