# MyelofibrosisBench-v3.1 — Cross-Cohort Fibrotic Progression Transcriptomics (`geo_progression`)

## Task Overview

This Discovery benchmark evaluates **zero-shot cross-cohort, cross-platform, and cross-compartment transcriptomic generalization** for identifying **overt Myelofibrosis (`MF` / `PMF`)** versus **pre-fibrotic / non-MF myeloproliferative neoplasm & control states (`ET` / `PV` / Control)** in real human patients.

Unlike within-cohort random splits—where high-dimensional classifiers routinely exceed `0.95` AUROC by memorizing batch structure—this track enforces a strict **external cohort holdout** across independent clinical centers, assay technologies (bulk RNA-Seq training cohort vs. independent external microarray test cohort), and hematopoietic compartments:

- **Training cohort (`n = 181` patients)**: `MFPROG_TR_001` .. `MFPROG_TR_181`
  - Real adult Ph-negative MPN patients profiled from uniform bone marrow bulk RNA-Seq at diagnosis (`32` Primary Myelofibrosis [`17.68%`], `75` Essential Thrombocythemia, `74` Polycythemia Vera).
  - Contains **no healthy controls** and **no tissue-compartment confounding**, forcing models to learn true fibrotic progression biology rather than tissue or healthy-vs-disease shortcuts.
- **Blind external test cohort (`n = 104` patients)**: `MFPROG_TE_001` .. `MFPROG_TE_104`
  - Completely independent real-patient external cohort from a different country, institution, assay platform, and peripheral hematopoietic compartment (`MF` vs. `ET` / `PV` / Control).
  - All accession identifiers, institutional metadata, and clinical labels are stripped, and sample order is freshly randomized.

---

## Files in This Directory

| File | Shape | Description |
| --- | --- | --- |
| `train_expression.csv` | `181` rows × `1,239` cols | First column `sample_id` (`MFPROG_TR_001` .. `MFPROG_TR_181`), followed by `1,238` harmonized HGNC gene symbols (sorted alphabetically, 4 decimal places). |
| `train_labels.csv` | `181` rows × `3` cols | Ground-truth training labels: `sample_id`, binary target `mf_progression` (`1` = `PMF`, `0` = `ET`/`PV`), and `mpn_subtype` (`PMF`, `ET`, `PV`). |
| `test_expression_blind.csv` | `104` rows × `1,239` cols | Blind external test expression matrix on the exact same `1,238` HGNC gene symbols (`MFPROG_TE_001` .. `MFPROG_TE_104`). Labels withheld. |

---

## Feature Selection & Harmonization Protocol (Zero Test Leakage)

1. **HGNC Gene Harmonization**: Raw cohort features were mapped to unambiguous single HGNC gene symbols (`log2(CPM + 1)` for RNA-Seq; `log2(x + 1)` with per-gene probe median collapse for microarray) and intersected across cohorts (`10,088` shared symbols).
2. **Train-Only Feature Selection (`1,238` genes)**: Union of the top `1,200` highest-variance shared genes measured **strictly on the training cohort** and `68` canonical Myelofibrosis / MPN / fibrosis / iron-hepcidin / inflammatory / HSPC genes present in the shared intersection (`JAK2`, `CALR`, `MPL`, `STAT3`, `TGFB1`, `LOX`, `TIMP1`, `MMP9`, `HAMP`, `SLC40A1`, `ACVR1`, `CD34`, `HMGA2`, `WT1`, `CXCR4`, `ASXL1`, `EZH2`, `SRSF2`, `TP53`, `IL6`, `S100A8`, `S100A9`, `LCN2`, `MPO`, `ISG15`, `DEFA4`, `CEACAM8`, etc.).
3. **Unsupervised Double Standardization (Anti-Shortcut Guarantee)**:
   - Each gene is `z`-scored strictly within its own unlabeled cohort (removing cross-platform baseline/scale offsets without using any label information).
   - Each patient profile is then `z`-scored across its `1,238` genes (`mean = 0.0`, `std = 1.0`, constant L2 norm), mathematically preventing distribution-only or library-size shortcuts.

---

## Required Submission Format

Generate a CSV with the exact header and one row per patient in `test_expression_blind.csv` (`104` rows):

```csv
sample_id,prob_mf
MFPROG_TE_001,0.1842
MFPROG_TE_002,0.7315
...
```

- `sample_id`: Exact blinded test ID (`MFPROG_TE_001` .. `MFPROG_TE_104`).
- `prob_mf`: Predicted probability in `[0.0, 1.0]` of overt Myelofibrosis (`mf_progression == 1`). Binary class predictions for threshold metrics use the standard `0.5` decision threshold (`prob_mf >= 0.5`).

---

## Evaluation Metrics

Predictions are scored against the held-out external ground truth on five deterministic metrics:

1. **AUROC** *(primary)* — Area Under the Receiver Operating Characteristic curve.
2. **AUPRC** — Area Under the Precision-Recall curve (average precision).
3. **Balanced Accuracy** — Mean of sensitivity and specificity at threshold `0.5`.
4. **Brier Score** — Mean squared probability error $\frac{1}{N} \sum_{i=1}^{N} (\hat{p}_i - y_i)^2$ (lower is better).
5. **MCC** — Matthews Correlation Coefficient at threshold `0.5`.
