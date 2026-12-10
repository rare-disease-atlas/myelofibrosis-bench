# MyelofibrosisBench v3.1 — Real-Experimental EBI ChEMBL Out-of-Series SAR Discovery Tracks (`chembl_sar`)

## Overview

`MyelofibrosisBench v3.1` expands the real-experimental medicinal chemistry Discovery suite from **3 to 5 blind out-of-series biochemical `IC50` benchmarks**, curated directly from the live **EBI ChEMBL REST API** (`standard_type = "IC50"`, `standard_relation = "="`, `standard_units = "nM"`, `assay_type = "B"`, exact `pchembl_value`, replicate median per canonical SMILES, desalting & organic small-molecule QC).

Every track enforces:
1. **Strict Temporal Split (`<=2021` train → `>=2022` blind test):** Training labels are aggregated strictly from `<=2021` assay records. Blind test molecules have **zero** pre-2022 publications (checked across stereoisomer-flattened 2D molecular graphs).
2. **Strict Out-of-Series Novelty (`max Tanimoto <= 0.80`):** Every v3.1 blind test compound is filtered to `max Tanimoto <= 0.80` (both Morgan radius-2 2048-bit ECFP4 and SMILES 4-mer fingerprints) against the full pre-2022 ChEMBL training pool and all existing training sets.
3. **Zero Cross-Track Leakage:** All 5 blind test sets are mutually disjoint (after stereoisomer flattening), and zero test molecules from any track appear in any track's training set.
4. **Blinded Public Test Schema:** Every `*_test_blind.csv` contains **only** `compound_id,canonical_smiles` — no ChEMBL IDs, no publication years, no document IDs, and no labels. All held-out test labels are strictly withheld.

---

## Five Real-Experimental Discovery Tracks (`v3.0` + `v3.1`)

| # | Challenge (`--challenge`) | Version | Human Target(s) (`ChEMBL` / `UniProt`) | Endpoint & Clinically Decisive Hit Threshold | Train (`<=2021`) | Blind Test (`>=2022`, Docs) | Myelofibrosis Clinical Rationale |
| :---: | :--- | :---: | :--- | :--- | :---: | :---: | :--- |
| 1 | **`jak2_potency`** | `v3.0` | `JAK2` (`CHEMBL2971` / `O60674`) | $p\text{IC}_{50}(\text{JAK2})$; potent hit $\ge 8.0$ ($\le 10\text{ nM}$) | `1,000` | `100` (`56` papers) | Primary clonal driver kinase (`JAK2 V617F`) in MF/MPN |
| 2 | **`jak2_vs_jak1_selectivity`** | `v3.0` | `JAK2` (`CHEMBL2971` / `O60674`) vs `JAK1` (`CHEMBL2835` / `P23458`) | $\Delta p\text{IC}_{50} = p\text{IC}_{50}(\text{JAK2}) - p\text{IC}_{50}(\text{JAK1})$; selective hit $\ge 1.0$ ($\ge 10\times$) | `741` | `100` (`39` papers) | Balancing spleen/symptom control vs JAK1-mediated immunosuppression and viral reactivation |
| 3 | **`acvr1_hepcidin_potency`** | `v3.0` | `ACVR1/ALK2` (`CHEMBL5903` / `Q04771`) | $p\text{IC}_{50}(\text{ACVR1})$; active hit $\ge 7.0$ ($\le 100\text{ nM}$) | `400` | `80` (`15` papers) | Suppressing BMP6–SMAD–hepcidin axis to reverse MF anemia (momelotinib / pacritinib mechanism) |
| 4 | **`jak2_vs_jak3_selectivity`** | **`v3.1` (NEW)** | `JAK2` (`CHEMBL2971` / `O60674`) vs `JAK3` (`CHEMBL2148` / `P52333`) | $\Delta p\text{IC}_{50} = p\text{IC}_{50}(\text{JAK2}) - p\text{IC}_{50}(\text{JAK3})$; selective hit $\ge 1.0$ ($\ge 10\times$) | `1,000` (`181` papers) | `100` (`24` papers) | Off-target `JAK3` inhibition blocks $\gamma_c$ cytokine (`IL-2/4/7/9/15/21`) signaling, driving T/NK-cell lymphopenia and opportunistic infections in MF patients |
| 5 | **`brd4_mf_fibrosis_potency`** | **`v3.1` (NEW)** | `BRD4` (`CHEMBL1163125` / `O60885`) | $p\text{IC}_{50}(\text{BRD4})$; active hit $\ge 7.0$ ($\le 100\text{ nM}$) | `1,000` (`242` papers) | `100` (`85` papers) | `MANIFEST-2` (pelabresib) BET bromodomain target mediating NF-$\kappa$B/TGF-$\beta$ suppression and bone marrow fibrosis regression in MF |

---

## Files in This Directory

### Existing `v3.0` Files
- `jak2_train.csv` / `jak2_test_blind.csv` (`JAK2_TRAIN_0001..1000`, `JAK2_TEST_001..100`)
- `jak2_jak1_train.csv` / `jak2_jak1_test_blind.csv` (`SEL_TRAIN_0001..0741`, `SEL_TEST_001..100`)
- `acvr1_train.csv` / `acvr1_test_blind.csv` (`ACVR1_TRAIN_0001..0400`, `ACVR1_TEST_001..080`)

### New `v3.1` Files

#### 1. `jak2_jak3_train.csv` (`1,000` rows, `2002–2021`) & `jak2_jak3_test_blind.csv` (`100` rows, `2022–2025`)
- **Train columns**: `compound_id,canonical_smiles,pchembl_jak2,pchembl_jak3,delta_pic50_jak2_minus_jak3,doc_year`
- **Blind test columns**: `compound_id,canonical_smiles` (`J2J3_TEST_001` .. `J2J3_TEST_100`)
- **Out-of-series verification**: `max_tanimoto_ecfp4 = 0.7671` (median `0.4632`), `max_tanimoto_kmer4 = 0.7869` (strictly `<= 0.80` against all pre-2022 paired JAK2/JAK3 compounds and all v3.0 training sets).

#### 2. `brd4_train.csv` (`1,000` rows, `2010–2021`) & `brd4_test_blind.csv` (`100` rows, `2022–2025`)
- **Train columns**: `compound_id,canonical_smiles,pchembl_brd4,doc_year`
- **Blind test columns**: `compound_id,canonical_smiles` (`BRD4_TEST_001` .. `BRD4_TEST_100`)
- **Out-of-series verification**: `max_tanimoto_ecfp4 = 0.7957` (median `0.5000`), `max_tanimoto_kmer4 = 0.7879` (strictly `<= 0.80` against all pre-2022 BRD4 compounds and all v3.0 training sets).

---

## Required Submission Formats (`v3.1` Tracks)

Produce a predictions CSV containing every `compound_id` from the corresponding `*_test_blind.csv`:

### `jak2_vs_jak3_selectivity` (`100` rows)
```csv
compound_id,pred_delta_pic50_jak2_jak3
J2J3_TEST_001,0.4125
...
```

### `brd4_mf_fibrosis_potency` (`100` rows)
```csv
compound_id,pred_pchembl_brd4
BRD4_TEST_001,6.8450
...
```

---

## Evaluation Metrics

Predictions are scored deterministically against the withheld ground truth on six complementary out-of-series metrics:
1. **Spearman rank correlation ($\rho$)** *(primary ranking metric)*
2. **Pearson linear correlation ($r$)**
3. **AUROC** at the clinically decisive hit threshold (`delta_pic50_jak2_minus_jak3 >= 1.0` for `jak2_vs_jak3_selectivity`; `pchembl_brd4 >= 7.0` for `brd4_mf_fibrosis_potency`)
4. **RMSE** ($p\text{IC}_{50}$ or $\Delta p\text{IC}_{50}$ units)
5. **MAE** ($p\text{IC}_{50}$ or $\Delta p\text{IC}_{50}$ units)
6. **Top-10 Hit Precision (`Precision@10`)**
