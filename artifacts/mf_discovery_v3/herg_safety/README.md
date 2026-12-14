# Discovery Track #11: `herg_cardiotox_liability` (`MyelofibrosisBench-v3.2 / Discovery-12`)

A real-experimental, strictly temporal, out-of-series hidden-key preclinical safety benchmark extending **`MyelofibrosisBench`** and **`Discovery-12`** with the #1 small-molecule cardiotoxicity clinical kill-switch: human **`hERG` (`KCNH2` / `Kv11.1`)** potassium channel blockade.

> **Blinding Notice:** Ground-truth test labels are held strictly offline outside this repository. `herg_test_blind.csv` contains zero external database identifiers (no ChEMBL molecule/assay/document IDs or DOIs), zero publication dates, and zero target labels.

---

## Scientific & Clinical Rationale

**Target:** Human **Voltage-gated inwardly rectifying potassium channel `KCNH2` (`hERG` / `Kv11.1`)** — ChEMBL `CHEMBL240`, UniProt `Q12809`.

**Preclinical / IND Cardiotoxicity Kill-Switch Axis:**
- **QT Prolongation & Fatal Torsades de Pointes (ICH S7B):** Pharmacological inhibition of the cardiac `I_Kr` delayed rectifier potassium current (`hERG`, clinical alert threshold **`IC50 <= 10 µM`**, `pchembl_herg >= 5.0`) delays ventricular repolarization and triggers life-threatening Torsades de Pointes arrhythmias.
- **Myelofibrosis & Orphan Kinase Translational Relevance:** Kinase inhibitors (e.g., `JAK2`, `ACVR1`, `BRD4`, `BTK`) frequently carry basic amine / lipophilic aromatic hinge-binding motifs that also engage the `hERG` central cavity (`Tyr652` / `Phe656` π-stacking and cation–π interactions). Cardiac and hemorrhagic safety liabilities led to a multi-year FDA full clinical hold on **pacritinib** in myelofibrosis before eventual dose-restricted accelerated approval. Any AI drug-discovery agent optimizing potency against `JAK2`, `ACVR1`, `BRD4`, or `BTK` without accurately flagging out-of-series `hERG` liability risks proposing unapprovable clinical candidates.

**Why `>=2022` `hERG` Liability Prediction is a Rigorous Generalization Challenge:**
Unlike single-target kinase potency series, `hERG` is a promiscuous off-target channel profiled across chemically unrelated medicinal chemistry programs. Generalizing from `<=2021` `hERG` SAR to `100` completely independent `>=2022` papers with **`94%` novel Bemis-Murcko scaffolds** and median ECFP4 Tanimoto **`0.3670`** requires modeling true 3D/physicochemical channel-blocking pharmacophores (basicity/pKa, lipophilicity, polar surface area, aromatic ring topology) rather than nearest-neighbor series memorization.

---

## Dataset Construction & Split Protocol

- **Live Data Source:** EBI ChEMBL REST API (`target_chembl_id=CHEMBL240`, human `KCNH2 / hERG` UniProt `Q12809`; biochemical/toxicity patch-clamp & binding `assay_type in [B, T]`, `standard_type=IC50`, `standard_relation="="`, `standard_units="nM"`, non-null `pchembl_value`, `data_validity_comment=null`, `potential_duplicate=0`; `11,709` exact `IC50` live records: `10,138` in `<=2021`, `1,535` in `>=2022`, `36` undated).
- **Standardization & Quality Control:** RDKit largest organic fragment salt-stripping, canonical isomeric SMILES, organic drug-like atom filter (`H, B, C, N, O, F, P, S, Cl, Br, I`), MW `150–900 Da`, `>=10` heavy atoms, replicate median aggregation with strict replicate spread filter (`range <= 1.5` log units), deduplicated across exact, regex stereoisomer-flattened, and RDKit non-isomeric canonical SMILES.
- **Train Set (`herg_train.csv`):**
  - **`n = 2,000`** deduplicated compounds (`doc_year <= 2021`, spanning `2001–2021` across **`1,236` distinct primary papers**).
  - Columns: `compound_id` (`HERG_TRAIN_0001`..`HERG_TRAIN_2000`), `canonical_smiles`, `pchembl_herg`, `doc_year`.
- **Blind Test Set (`herg_test_blind.csv`):**
  - **`n = 100`** deduplicated compounds (`doc_year >= 2022`, spanning `2022–2025` across **`100` distinct primary papers**).
  - **Strict Zero-Appearance Temporal Audit:** Verified `0` exact SMILES, `0` stereoisomer-flattened SMILES, `0` RDKit non-isomeric SMILES, and `0` `molecule_chembl_id` overlap against **all `30,972` pre-2022 `CHEMBL240` records** (spanning `19,872` unique molecules across all measurement types and relations, including censored `>`/`<` `IC50`, `Ki`, and `% inhibition`).
  - **Out-of-Series Chemical Novelty:** Max RDKit Morgan ECFP4 (`radius=2, 2048-bit`) Tanimoto similarity against **all `19,872` pre-2022 ChEMBL `hERG` compounds** is strictly **`<= 0.7397`** (cap `0.75`, median **`0.3670`**; vs `2,000`-compound train set: max **`0.6552`**, median **`0.3111`**), with **`94.0%` novel Bemis-Murcko scaffolds** and intra-test pairwise Tanimoto **`<= 0.6429`**.
  - **Zero Cross-Benchmark Overlap:** Verified `0` exact, `0` stereoisomer-flattened, and `0` RDKit non-isomeric SMILES overlap against all 7 existing ChEMBL blind test sets (`jak2`, `jak2_jak1`, `acvr1`, `jak2_jak3`, `brd4`, `rare_orphan_sar`, `btk_orphan_heme`).
  - Columns (`2` zero-leakage columns): `compound_id` (`HERG_TEST_001`..`HERG_TEST_100`), `canonical_smiles`.

---

## Evaluation Metrics & Submission Format

- **Target:** Continuous `hERG` blockade potency `pchembl_herg` (`-log10(IC50 M)`).
- **Binary Cardiotoxicity Alert (`is_herg_blocker`):** `pchembl_herg >= 5.0` (`IC50 <= 10 µM`, ICH S7B clinical alert threshold; natural test prevalence `58.0%`).
- **Primary Metric:** **Spearman `ρ`**
- **Secondary Metrics:** **Pearson `r`**, **AUROC** (`is_herg_blocker`: `pchembl_herg >= 5.0`), **RMSE**, **MAE**, **Precision@10**.
- **Prediction File Format (CSV):**
  ```csv
  compound_id,pchembl_herg
  HERG_TEST_001,5.4200
  ...
  HERG_TEST_100,4.6800
  ```

---

## Deterministic Reference Baselines (`n = 100`)

| Baseline | Spearman `ρ` | Pearson `r` | AUROC (`>=5.0`) | RMSE | MAE | Precision@10 |
|---|---:|---:|---:|---:|---:|---:|
| `dummy_mean` | +0.0000 | +0.0000 | 0.5000 | 0.7556 | 0.5104 | 0.50 |
| `linear_ridge_mw_atom` | +0.1751 | +0.0638 | 0.5858 | 0.7869 | 0.5320 | 0.50 |
