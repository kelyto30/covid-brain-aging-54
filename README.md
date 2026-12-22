# covid-brain-aging-thesis

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Data: GSE188847](https://img.shields.io/badge/Data-GSE188847-informational.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188847)
[![R: ≥4.3](https://img.shields.io/badge/R-%E2%89%A54.3-blue.svg)](https://cran.r-project.org/)

Analytical pipeline for the manuscript:

> **Cellular composition dominates the COVID-19 frontal cortex
> transcriptome, while NF-κB, STAT1 and NR2F1 regulatory activity
> persists after composition correction.**
> Elechi KW, de Erausquin G. *Manuscript in preparation*, 2026.

This repository contains the complete R pipeline that reproduces the figures
and headline statistics reported in the manuscript. The analysis re-examines
the public GSE188847 frontal cortex bulk RNA-seq cohort (Mavrikaki et al.,
*Nature Aging* 2022) using master regulator inference (VIPER + DoRothEA),
cell-type deconvolution (BRETIGEA), and composition-corrected differential
expression.

---

## What's in this repo

```
covid-brain-aging-thesis/
├── README.md                       (this file)
├── LICENSE                         (MIT)
├── CITATION.cff                    (GitHub "Cite this repo" metadata)
├── config.R                        (path configuration; edit before running)
├── scripts/                        (the 11 analysis scripts)
│   ├── step1_import_qc_pca_n54_v2.R
│   ├── step2_deseq2_n45.R
│   ├── step3_gsea_n45.R
│   ├── step4_viper_n45.R
│   ├── step5_bretigea_composition_n45.R
│   ├── step6_heatmap_regulons.R
│   ├── step7_clean_figures.R
│   ├── step7b_regulons_and_composition.R
│   ├── step7d_volcano_labels_v2.R
│   ├── step9_corrected_viper_and_composition_audit.R
│   ├── step9b_figures_after_correction.R
│   └── phase0_baseline/            (baseline audit, metadata v2, mapping check)
├── data/
│   ├── README.md                   (data acquisition instructions)
│   ├── THIRD_PARTY_NOTICES.md
│   ├── GSE188847_metadata_clean.csv
│   ├── GSE188847_metadata_v2.csv   (adds batch, postmortem interval, duplicates)
│   ├── GSE188847_metadata_v2_dictionary.csv
│   ├── tx2gene_v5.csv.gz           (mapping used for manuscript v5; the default)
│   ├── tx2gene_v104.csv.gz         (complete Ensembl v104 mapping, for later phases)
│   └── tx2gene.csv                 (older file; does not reproduce v5)
└── docs/
    ├── analysis_log.md             (dated record of checks and decisions)
    └── pipeline_overview.md        (one-page walkthrough of each script)
```

---

## Quick-start reproduction

### 1. Clone the repository

```bash
git clone https://github.com/kelyto30/covid-brain-aging-thesis.git
cd covid-brain-aging-thesis
```

### 2. Download GSE188847 quants

The 54 Salmon `.gz` quantification files are too large to commit to Git
and must be downloaded separately. See [`data/README.md`](data/README.md)
for instructions. Approximately 1–2 GB of disk space required.

### 3. Edit `config.R`

Open `config.R` at the repo root and set two paths:

```r
PROJECT_ROOT <- "/path/to/your/clone/of/covid-brain-aging-thesis"
QUANTS_DIR   <- "/path/to/folder/containing/GSE188847/.gz/files"
```

The other paths (metadata CSV, tx2gene CSV) are derived from `PROJECT_ROOT`
and require no editing.

### 4. Install R dependencies

The pipeline requires R ≥ 4.3 and a number of CRAN and Bioconductor
packages. From an R session, run:

```r
# CRAN
install.packages(c("ggplot2", "ggrepel", "dplyr", "tidyr",
                   "pheatmap", "tibble"))

# Bioconductor
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("tximport", "DESeq2", "apeglm",
                       "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi",
                       "viper", "dorothea", "BRETIGEA"))
```

### 5. Run the pipeline

From the repo root, run scripts in order:

```bash
Rscript scripts/step1_import_qc_pca_n54_v2.R
Rscript scripts/step2_deseq2_n45.R
Rscript scripts/step3_gsea_n45.R
Rscript scripts/step4_viper_n45.R
Rscript scripts/step5_bretigea_composition_n45.R
Rscript scripts/step6_heatmap_regulons.R
Rscript scripts/step7_clean_figures.R
Rscript scripts/step7b_regulons_and_composition.R
Rscript scripts/step7d_volcano_labels_v2.R
Rscript scripts/step9_corrected_viper_and_composition_audit.R
Rscript scripts/step9b_figures_after_correction.R
```

Or interactively from an R session, set the working directory to the repo
root and `source()` each script.

All outputs are written to `outliers_included/{figures,tables,rdata}/`
inside `PROJECT_ROOT`. End-to-end run time is approximately 30–45 minutes
on a modern laptop. The slowest steps are GSEA (~5 min) and VIPER (~3 min);
everything else is seconds to a minute or two.

---

## Headline statistics this pipeline reproduces

These values need the mapping file `data/tx2gene_v5.csv.gz`, which
`config.R` now uses. Before 22 December 2026 the repository used
`data/tx2gene.csv` by mistake, which gives 6,993 DEGs instead of 7,079.
With the correct file, steps 1, 2, 4, 5 and 9 were rerun from the raw GEO
files and matched manuscript v5. Step 3 (GO enrichment) and the figure
steps have not been rerun yet. See
[`docs/analysis_log.md`](docs/analysis_log.md).

| Quantity | Value |
|---|---|
| Donors analyzed | 54 (22 COVID-19, 23 Control, 9 ICU/VENT) |
| Age range | 23 – 85 years |
| DEGs (COVID-19 vs Control, padj < 0.05) | **7,079** (4,086 up / 2,993 down) |
| Significantly enriched GO:BP terms | **1,708** (1,169 up / 539 down) |
| Significant TFs (VIPER, padj < 0.05) | **31** (25 activated, 6 suppressed) |
| Top activated TFs | RELA (+6.91), NFKB1 (+6.83), IRF2 (+5.45), STAT3 (+5.29), STAT2 (+5.17), STAT1 (+4.94) |
| Top suppressed TFs | HMBOX1 (-3.89), NR2F1 (-2.93) |
| Cell types altered (BRETIGEA, padj < 0.05) | 5 of 6 (neurons ↓; astrocytes, microglia, OPCs, endothelial ↑) |
| DEGs testable after composition correction | 6,282 (797 removed by independent filtering) |
| DEGs cell-intrinsic (significant in both models, same direction) | **92 (1.5% of testable)** |
| DEGs composition-driven | **6,190 (98.5% of testable)** |
| TFs significant after composition correction | 38 (8 retained, 23 lost, 30 emerged) |
| TFs retained after correction | RELA, NFKB1, IRF2, STAT3, STAT1 (+4.94 → +4.90), ZNF263, MAZ, NR2F1 (−2.93 → −6.44) |
| REST | +3.29 (padj 0.016) before correction, +0.15 (padj 0.96) after; not retained |

---

## Pipeline structure at a glance

```
                ┌──────────┐
                │  Step 1  │  Salmon import + QC + PCA (n=54)
                └────┬─────┘
                     │ dds_n54_all_groups.rds, vsd_n54.rds
                     ▼
                ┌──────────┐
                │  Step 2  │  DESeq2 differential expression (n=45)
                └────┬─────┘
                     │ res_apeglm_n45.rds, res_raw_df_n45.rds
                     ▼
       ┌─────────────┼─────────────┬──────────────┐
       ▼             ▼             ▼              ▼
   ┌───────┐    ┌────────┐    ┌────────┐     ┌────────┐
   │Step 3 │    │ Step 4 │    │ Step 5 │     │ Step 6 │
   │ GSEA  │    │ VIPER  │    │BRETIGEA│     │Heatmap │
   └───┬───┘    └───┬────┘    └────┬───┘     │+regulon│
       │            │              │         └────┬───┘
       └────────────┴──────┬───────┴──────────────┘
                           ▼
                   ┌────────────────┐
                   │  Step 7 / 7b / 7d │  Final clean figure pass
                   └────────────────┘
```

Steps 9 and 9b run last. Step 9 reruns VIPER on the composition-corrected
model from step 5 and audits the composition partition; step 9b draws
the final composition and before/after VIPER figures from its tables.

See [`docs/pipeline_overview.md`](docs/pipeline_overview.md) for a
script-by-script walkthrough including inputs, outputs, and
reported statistics.

---

## Methodological notes

### Outlier handling

The primary analysis uses all 45 COVID-19 and Control samples. An earlier
version of the analysis (n = 42) removed three COVID-19 samples (COVID11,
COVID14, COVID15) that separate from the rest of the cohort on PC1 and form
their own branch in the sample correlation heatmap. Scripts still print the
n = 42 numbers for comparison (e.g. `step2` shows 5,637 DEGs at n = 42 vs
7,079 at n = 45). The composition-driven fraction depends on these three
samples: 86.7% at n = 42 vs 98.4% at n = 45 when cell-intrinsic is defined
as significant in both models.

### Composition correction

The composition-corrected model uses BRETIGEA neuronal and astrocyte
scores as continuous covariates added to the DESeq2 design:

```
~ age + sex + neu_score + ast_score + group
```

Including additional cell-type covariates (microglia, OPC, endothelial,
oligodendrocyte) produced model singularity at the n=45 sample size.
Neurons and astrocytes were chosen because they showed the most
significant differences in the unadjusted Wilcoxon comparison.

Step 9 classifies an uncorrected DEG as cell-intrinsic only when it is
significant in the corrected model with the same direction of change.
DEGs whose corrected padj is NA because of independent filtering are
reported separately as not testable. Effect-size attenuation is measured
on unshrunken log fold changes, because apeglm fits its prior separately
for each model. Step 9 also reruns msVIPER on the corrected Wald
statistics with identical regulons and settings; it first reruns the
uncorrected analysis and checks that the original NES values are
reproduced exactly.

### Data citation

This work re-analyzes data originally generated by:

> Mavrikaki M, Lee JD, Solomon IH, Slack FJ. **Severe COVID-19 is
> associated with molecular signatures of aging in the human brain.**
> *Nature Aging* 2:1130–1137 (2022).
> doi: [10.1038/s43587-022-00321-w](https://doi.org/10.1038/s43587-022-00321-w)

The original investigators retain all rights to the underlying tissue
collection and raw data. Original IRB approval was obtained at Beth
Israel Deaconess Medical Center.

### Reproducibility caveats

- Results are deterministic up to floating-point precision when the
  random seed is preserved (`set.seed(42)` is set in the GSEA, VIPER,
  and BRETIGEA steps).
- Package version differences may produce small numerical shifts. This
  pipeline was developed with the package versions listed in the
  `sessionInfo()` block at the bottom of this README.
- DEG counts differ from the Mavrikaki et al. report (7,079 here vs
  6,993 originally). The original analysis compared 22 cases with 22
  matched controls using the matching group as a covariate (DESeq2
  1.30); this pipeline uses all 23 controls with age and sex as
  covariates (DESeq2 1.42). Apeglm shrinkage does not change p-values
  or the DEG set.

---

## License

This code is released under the [MIT License](LICENSE).

You are free to use, modify, and redistribute this code with attribution.
The underlying transcriptomic data is governed by the original
investigators' deposition terms at GEO accession GSE188847.

---

## Citation

If you use this code in your own work, please cite both the manuscript
and this repository. See [`CITATION.cff`](CITATION.cff) for the GitHub-
formatted citation, or use:

```
Elechi KW, de Erausquin G. Cellular composition dominates the COVID-19
frontal cortex transcriptome, while NF-κB, STAT1 and NR2F1 regulatory
activity persists after composition correction. Manuscript in
preparation, 2026.

Code repository: https://github.com/kelyto30/covid-brain-aging-thesis
```

---

## Contact

**Kelechi Wisdom Elechi**
PhD Candidate, Integrated Biomedical Sciences
Sam and Ann Barshop Institute for Longevity and Aging Studies
University of Texas Health Science Center at San Antonio

Email: kelechiwisdom20@gmail.com
GitHub: [@kelyto30](https://github.com/kelyto30)

---

## sessionInfo placeholder

Run `sessionInfo()` after sourcing all scripts to capture exact package
versions for reproducibility. Save the output as `sessionInfo.txt` and
commit alongside the code if reproducing in a new environment.

```r
# Example
cat(capture.output(sessionInfo()), file = "sessionInfo.txt", sep = "\n")
```
