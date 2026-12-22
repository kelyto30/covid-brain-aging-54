# Data

This folder contains the metadata and mapping files used by the analysis
pipeline, plus instructions for obtaining the raw transcriptomic data which is
too large to commit to the repository.

## Files included

### `GSE188847_metadata_clean.csv`
Cleaned and harmonized sample metadata for all 54 frontal cortex donors
in the Mavrikaki et al. cohort (GEO accession GSE188847). Columns:

- `geo_accession`: GSM identifier matching the .gz filename prefix
- `age`: donor age in years at death
- `group`: one of `COVID-19`, `Control`, `ICU/VENT`
- `sex`: `M` or `F`
- `source`: tissue source (Frontal cortex of brain)
- `sex_male`: indicator (1 = male, 0 = female)
- `age_group_60`: indicator (`<60` or `>=60`)
- `diagnosis`: collapsed diagnostic label

### `GSE188847_metadata_v2.csv` and its dictionary
Corrected metadata for 73 brain samples from 71 donors: the 54 above plus
10 Young and 9 Old donors from the same GEO series. It adds library batch,
matching group, postmortem interval and illness course, and flags two Old
samples that come from the same people as two controls (O4 = CONTROL9,
O9 = CONTROL12). Built by `scripts/phase0_baseline/01_build_metadata_v2.R`.
Column meanings are in `GSE188847_metadata_v2_dictionary.csv`.

The `diagnosis` column in the older `GSE188847_metadata_clean.csv` labels
the nine ICU/VENT donors as COVID-19. Use `group` instead.

### Transcript-to-gene mapping files
`tximport` uses one of these to add transcript reads up to genes. The
Salmon files contain 187,432 transcripts.

| File | Rows | Transcripts not mapped | Use |
|---|---|---|---|
| `tx2gene_v5.csv.gz` | 274,578 | 5,616 | Reproduces manuscript v5. Default in `config.R` |
| `tx2gene_v104.csv.gz` | 187,432 | 0 | Main analysis from Phase 1 onward |
| `tx2gene.csv` | 533,740 | 9,079 | Kept for the record. Does not reproduce v5 |

- **`tx2gene_v5.csv.gz`** is the original file behind v5 (created February
  2026), converted from RDS with its contents unchanged. Its Ensembl release
  was not recorded.
- **`tx2gene_v104.csv.gz`** takes its gene assignments from the Ensembl v104
  table published by the original authors. Transcript version numbers come
  from the Salmon files, and only quantified transcripts are included. See
  `THIRD_PARTY_NOTICES.md`.
- **`tx2gene.csv`** was described here as Ensembl v104 until 22 December
  2026. That was wrong: it holds 533,740 transcripts, against 258,710 in v104.
  It keeps its biomaRt column names, which `read_tx2gene()` renames.

Transcripts must match including their version number, for example
`ENST00000387314.1`.

---

## Salmon quantifications (NOT included)

The 54 Salmon-quantified `.gz` files (one per donor) are too large to
commit to a Git repository. Total size after download is
approximately 1–2 GB.

### Option A: Download from GEO
1. Visit the GEO accession page:
   <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188847>
2. In the **Supplementary file** section, download
   `GSE188847_RAW.tar` (contains all 54 sample files).
3. Extract the tar archive into a folder of your choice, for example
   `~/GSE188847_quants/`.
4. Edit `config.R` at the repo root and set `QUANTS_DIR` to the
   absolute path of that folder.

### Option B: Download via GEOquery in R
```r
# Requires: BiocManager::install("GEOquery")
library(GEOquery)
getGEOSuppFiles("GSE188847", baseDir = "~/")
# Then untar GSE188847_RAW.tar in ~/GSE188847/ and point QUANTS_DIR there.
```

### Verification

After download, the folder should contain 54 files matching the
pattern `GSM569XXXX_*.salmon.sf.gz`. The first script (`step1_…R`)
will fail with an informative error if any expected sample file is
missing.

---

## Original data citation

Mavrikaki M, Lee JD, Solomon IH, Slack FJ.
**Severe COVID-19 is associated with molecular signatures of aging
in the human brain.** *Nature Aging* 2:1130–1137 (2022).
<https://doi.org/10.1038/s43587-022-00321-w>

Original investigators retain all rights to the underlying data.
This repository contains analytical code only; raw transcriptomic
data must be obtained from GEO under the original investigators'
deposition terms.
