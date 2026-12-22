# Analysis log

Dated record of checks and decisions. Newest entry first.

## 22 December 2026: Phase 0, baseline check

### Question
Does the public repository reproduce manuscript v5?

### Finding
Not as published. `data/tx2gene.csv` was not the mapping file used for v5.
The original file was found on the author's computer and is now
`data/tx2gene_v5.csv.gz`. With it, steps 1, 2, 4, 5 and 9 give all 15 v5
counts checked and all 72 values in v5 Table 4.

| Measure | Manuscript v5 | `tx2gene_v5` | `tx2gene.csv` |
|---|---|---|---|
| Genes after filtering | 19,973 | 19,973 | 19,806 |
| DEGs, padj < 0.05 | 7,079 | 7,079 | 6,993 |
| DEGs testable after adjustment | 6,282 | 6,282 | 6,116 |
| Robust to composition adjustment | 92 | 92 | 94 |
| Transcription factors retained | 8 | 8 | 7 |

### Decision
From Phase 1 onward the main analysis uses `tx2gene_v104.csv.gz`, because it
maps every quantified transcript. Manuscript v5 and its mapping stay as the
documented baseline and will be reported as a sensitivity analysis.

This was decided **after** comparing results from the different mappings.
The reason is completeness of the mapping, not which results reach
significance. The full comparison will be reported with the main analysis.

### Not checked
- Steps 3, 6, 7, 7b, 7d and 9b were not rerun.
- None of the transcription factor p-values uses a sample-permutation null.

### Software
| Package | Author's computer | Rerun |
|---|---|---|
| R | 4.3.2 | 4.3.3 |
| tximport | 1.30.0 | 1.30.0 |
| DESeq2 | 1.42.1 | 1.42.0 |
| apeglm | 1.24.0 | 1.24.0 |
| viper | 1.36.0 | 1.36.0 |
| BRETIGEA | 1.0.3 | 1.0.4 |
| dorothea | 1.14.1 | 1.7.4 |

Author's versions are those installed on 22 December 2026.
