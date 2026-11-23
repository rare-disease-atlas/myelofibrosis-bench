# Myelofibrosis Real-Patient PBMC RNA-Seq Overall Survival Benchmark (`mf_geo_survival_holdout`)

## Overview

This task evaluates multimodal survival modeling on **358 real adult Myelofibrosis (MF) patients** with baseline clinical/molecular annotations and peripheral blood mononuclear cell (PBMC) bulk RNA-Seq profiles.

The cohort is partitioned using a deterministic, stratified 70/30 train/test split (stratified jointly by overall survival event status and DIPSS category):

- **Training cohort**: `250` patients (`MFPT_TR_001` .. `MFPT_TR_250`)
- **Held-out blind test cohort**: `108` patients (`MFPT_TE_001` .. `MFPT_TE_108`)

Patient identifiers are freshly randomized and blinded across both splits.

---

## Files in This Directory

### 1. `train_clinical.csv` (`250` patients)
Baseline clinical/driver-mutation annotations and observed follow-up outcomes:

| Column | Description | Values / Units |
| --- | --- | --- |
| `patient_id` | Blinded patient identifier | `MFPT_TR_001` .. `MFPT_TR_250` |
| `age` | Age at sample collection | Integer years |
| `sex` | Biological sex | `Male`, `Female` |
| `diagnosis` | MF clinical subtype | `PMF, prefibrotic/early stage`, `PMF, overt fibrotic stage`, `Post PV-MF`, `Post ET-MF` |
| `jak2v617f` | *JAK2* V617F mutation status | `Positive`, `Negative`, or `NA` |
| `calr` | *CALR* mutation status | `Positive`, `Negative`, or `NA` |
| `mpl` | *MPL* mutation status | `Positive`, `Negative`, or `NA` |
| `dipss_category` | Dynamic International Prognostic Scoring System tier | `Low`, `Intermediate-1`, `Intermediate-2`, `High` |
| `os_time_days` | Overall survival time from sample collection to death or last follow-up | Positive integer days |
| `os_event` | Overall survival event indicator | `1` = Dead, `0` = Alive / censored |
| `transform_event` | Leukemic transformation indicator during follow-up | `1` = Transformed, `0` = Not observed |
| `transform_time_days` | Time from sample collection to leukemic transformation | Integer days, or `NA` if `transform_event == 0` |

### 2. `test_clinical_blind.csv` (`108` patients)
Baseline clinical/driver-mutation covariates ONLY (`patient_id`, `age`, `sex`, `diagnosis`, `jak2v617f`, `calr`, `mpl`, `dipss_category`). All survival and transformation outcomes are withheld.

### 3. `train_expr_log2cpm.tsv.gz` & `test_expr_log2cpm.tsv.gz`
Tab-separated, gzip-compressed expression matrices (`1,513` genes x `250` train / `108` test patients):

- First column: `gene_symbol` (HGNC gene symbol, sorted alphabetically).
- Remaining columns: blinded `patient_id` matching the corresponding clinical CSV.
- **Normalization**: Starting from raw gene read counts across all `56,609` annotated genes per sample, counts were converted per patient to Counts Per Million using each patient's total mapped library size across all `56,609` genes:
  $$\text{CPM}_{g,p} = \frac{\text{count}_{g,p}}{\sum_{g'} \text{count}_{g',p}} \times 10^6, \qquad x_{g,p} = \log_2(\text{CPM}_{g,p} + 1)$$
- **Feature Selection (Train-Only, Zero Test Leakage)**: Union of the top `1,500` highest-variance expressed genes across the training fold (`CPM >= 1.0` in at least `20%` of training samples) and `20` canonical MF/AIMF/iron/HSPC genes (`JAK2`, `CALR`, `MPL`, `HMGA2`, `WT1`, `HAMP`, `SLC40A1`, `IL6`, `STAT3`, `TGFB1`, `LOX`, `CXCR4`, `CD34`, `ASXL1`, `TP53`, `NFE2`, `GATA1`, `MYC`, `MKI67`, `VEGFA`), yielding `1,513` unique genes.

---

## Required Submission Format

Produce a predictions CSV file with the exact header and one row for each of the `108` test patients in `test_clinical_blind.csv`:

```csv
patient_id,risk_score,prob_death_3yr
MFPT_TE_001,0.4215,0.3820
...
```

- `patient_id`: Exact blinded test ID (`MFPT_TE_001` .. `MFPT_TE_108`).
- `risk_score`: Continuous overall survival risk score where **higher values indicate higher mortality hazard / shorter expected overall survival**.
- `prob_death_3yr`: Predicted probability in `[0.0, 1.0]` of all-cause death by day `1,095` (`<= 3` years from sample collection).

---

## Evaluation Metrics

Predictions are scored against the held-out test ground truth on three complementary criteria:

1. **Harrell's Concordance Index (`C-index`)**: Computed across all comparable pairs on `(os_time_days, os_event)` using `risk_score`.
2. **3-Year Overall Survival AUROC**: Binary ROC-AUC using `prob_death_3yr` on patients with known 3-year status (`os_event == 1` with `os_time_days <= 1095` as positives vs `os_time_days > 1095` or `os_event == 0, os_time_days == 1095` as negatives; patients right-censored before day `1,095` are excluded).
3. **3-Year Brier Score**: Mean squared error $\frac{1}{N_{3\text{yr}}} \sum (\text{prob\_death\_3yr}_i - y_{i,3\text{yr}})^2$ on the same evaluable 3-year cohort.
