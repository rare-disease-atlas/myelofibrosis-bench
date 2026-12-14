---
license: cc-by-4.0
language:
  - en
pretty_name: MyelofibrosisBench v3.2 (Discovery-12 Edition)
size_categories:
  - n<1K
task_categories:
  - question-answering
  - multiple-choice
  - text-classification
  - tabular-regression
tags:
  - benchmark
  - evaluation
  - llm-evaluation
  - agent-benchmark
  - biomedical
  - medical
  - biology
  - translational-medicine
  - rare-disease
  - hematology
  - myelofibrosis
  - autoimmune-myelofibrosis
  - structural-biology
  - clinical-trials
  - orphan-disease
  - drug-discovery
  - qsar
  - rna-seq
  - survival-analysis
configs:
  - config_name: default
    default: true
    data_files:
      - split: test
        path: data/test.jsonl
      - split: dev
        path: data/dev.jsonl
  - config_name: mf_adversarial_open
    data_files:
      - split: test
        path: data/mf_adversarial_open_test.jsonl
  - config_name: mf_protocol_audit
    data_files:
      - split: test
        path: data/mf_protocol_audit_test.jsonl
  - config_name: mf_raw_bio_compute
    data_files:
      - split: test
        path: data/mf_raw_bio_compute_test.jsonl
  - config_name: mf_bio_delta_live
    data_files:
      - split: test
        path: data/mf_bio_delta_live_test.jsonl
  - config_name: mf_agentic_forensics
    data_files:
      - split: test
        path: data/mf_agentic_forensics_test.jsonl
  - config_name: mf_frontier_research
    data_files:
      - split: test
        path: data/mf_frontier_research_test.jsonl
---

# MyelofibrosisBench v3.2 (Discovery-12 Edition) — 8 Hidden-Key Real-Experimental Discovery Tracks + 7 Deterministic Suites

[![Live Preprint](https://img.shields.io/badge/Preprint-Read%20Online-1d4ed8)](https://atlas.rare-disease-atlas.workers.dev/paper/)
[![Live Leaderboard & Grader](https://img.shields.io/badge/Live%20Hub-Leaderboard%20%26%20Grader-0f766e)](https://atlas.rare-disease-atlas.workers.dev/benchmarks/leaderboard.html)
[![Live HF MCP Space](https://img.shields.io/badge/HF%20Space-Live%20MCP%20Playground-7c3aed?logo=huggingface)](https://huggingface.co/spaces/rare-disease-atlas/orphan-disease-venture-scout)
[![Hugging Face Dataset](https://img.shields.io/badge/Hugging%20Face-MyelofibrosisBench%20v3.2-ffd21e?logo=huggingface)](https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](LICENSE)
[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)

![MyelofibrosisBench-v3.2 Discovery-12 Edition Empirical Results](assets/myelofibrosis_bench_v3_discovery.png)

![MyelofibrosisBench-v2.0 Five-Suite Empirical Chasm](assets/myelofibrosis_bench_v2_chasm.png)

**MyelofibrosisBench v3.2 (Discovery-12 Edition)** combines **7 deterministic Hugging Face configs (`102` test + `5` dev items)** with **8 hidden-key blind real-experimental Discovery tracks** (`artifacts/mf_discovery_v3/` — **6 out-of-series EBI ChEMBL SAR & preclinical safety tracks** incl. **NEW Track #11 human `KCNH2/hERG` cardiotoxicity liability** + **2 human GEO transcriptomics tracks**), anchored on the **Paired Myelofibrosis Flagships** of the [Rare Disease Venture Atlas](https://atlas.rare-disease-atlas.workers.dev/): **Clonal `JAK2 V617F+` Primary Myelofibrosis (`ORPHA:824`)** and **Reversible `JAK2`-Negative Autoimmune Myelofibrosis (`AIMF`, `ICD-10: D75.89`) + Dual Iron/Hepcidin Overload**, alongside comparative hematology mimics (`VEXAS` `ORPHA:597743`, `iMCD-TAFRO` `ORPHA:93685`, `Systemic Mastocytosis` `ORPHA:2467`, and `Telomere Biology Disorders` `ORPHA:1775`).

- **Live Hosted Preprint**: <https://atlas.rare-disease-atlas.workers.dev/paper/>
- **Interactive Leaderboard & Live Grader**: <https://atlas.rare-disease-atlas.workers.dev/benchmarks/leaderboard.html>
- **Live HF Interactive MCP & Benchmark Space**: [`rare-disease-atlas/orphan-disease-venture-scout`](https://huggingface.co/spaces/rare-disease-atlas/orphan-disease-venture-scout)
- **Hugging Face Dataset (7 Configs + 8 Discovery Tracks)**: [`rare-disease-atlas/MyelofibrosisBench`](https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench)
- **Companion HF Benchmarks & Atlas**: [`rare-disease-atlas/RareTxBench`](https://huggingface.co/datasets/rare-disease-atlas/RareTxBench) *(Cross-Orphan `v3.2 Discovery-12 Edition` — 154 test + 10 dev + ClinVar 2025–2026, TYK2 JH1→JH2, BTK SAR & NEW Track #12 `PTEN` Continuous DMS)* · [`rare-disease-atlas/rare-disease-venture-atlas`](https://huggingface.co/datasets/rare-disease-atlas/rare-disease-venture-atlas) *(Parquet molecular & clinical atlas + Remote MCP)*
- **Hosted Deterministic Grader API**: `POST https://api.rare-disease-atlas.workers.dev/api/grade-benchmark`
- **Hosted Hidden-Key Discovery v3.2 Grader API**: `POST https://api.rare-disease-atlas.workers.dev/api/grade-discovery`
- **Public Leaderboard JSON**: `GET https://api.rare-disease-atlas.workers.dev/api/leaderboard.json` · `GET https://api.rare-disease-atlas.workers.dev/api/discovery-leaderboard.json`
- **Community Leaderboard Submissions**: [Hugging Face Discussions](https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench/discussions)
- **License**: `CC-BY-4.0` (data) / `MIT` (evaluator & harness code)

---

## v3.2 Empirical Scoreboard

### 1. Deterministic Suites (`102` Test + `5` Dev across `7` HF Configs)

Even after hardening `mcq_50` to **6 choices (`A–F`)** (`A:8, B:8, C:8, D:8, E:9, F:9`, `Longest-Option = 18.0%`), blind Frontier Reasoning already dropped from **`100.0%` (`v1.1`) -> `60.0%` (`v2.0` 5-suite macro-average)** (`52.6%` across the 38-item v2.0 extension). Adding the two **v3.0 tool-mandatory agentic suites** (`mf_agentic_forensics` + `mf_frontier_research`, `+14` tasks) exposes clear model-tier separation even **with** Python execution:

| Suite (`HF Config`) | Test Items | Format & Verification | Blind Lightweight | Blind Standard | Blind Frontier (`pro`) | Tool + Python (`flash_lite` / `flash` / `pro`) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **`default`** (`mcq_50`) | `50` (+`5` dev) | 6-choice `A–F` (`18.0%` longest-option, `27` critical-harm) | `94.0%` (CTER `7.4%`) | `100.0%` | `100.0%` | `100.0%` |
| **`mf_adversarial_open`** | `12` | Choice-free clinical routing, `MYSEC-PM`, `MTSS` (`PMID:30760453`), `MIPSS70+ v2.0`, `IWG-MRT 2013 & 2024` (`PMID:39116296`), FDA USPI, `ORPHAN Cures Act` + IRA MFP | **`16.7%`** (CTER **`77.8%`**) | `100.0%` | `100.0%` | `100.0%` |
| **`mf_protocol_audit`** | `8` (`2` clean) | Dense ~600-word MF/AIMF protocols across 12 neutral FDA/IRB audit codes + 2 clean-control traps | **`25.0%` EM** (`0/6` flawed, FN-CTER **`52.6%`**, F1 `64.3%`) | `100.0%` EM | `100.0%` EM | `100.0%` EM |
| **`mf_raw_bio_compute`** | `10` | **4 real RCSB `JAK2` PDBs** (`4FVR`, `4FVQ`, `3KRR`, `8BAK`) + **6 raw CSV/TSVs** | **`0.0%`** (`0/10`) | **`0.0%`** (`0/10`) | **`0.0%`** (`0/10`) | **`100.0%`** (`verify_ground_truth.py`) |
| **`mf_bio_delta_live`** | `8` | Live `2026-12-12` `ClinicalTrials.gov v2` & `PubMed` temporal forensics (incl. Dec-11 `POIESIS` `NCT06479135` `ACTIVE_NOT_RECRUITING`, `n=748 ACTUAL`) | **`0.0%`** (`0/8`) | **`0.0%`** (`0/8`) | **`0.0%`** (`0/8`) | **`100.0%`** (`refresh_mf_bio_delta.py`) |
| **v2.0 5-Suite Macro-Average** | **`88`** | Unweighted mean across the 5 v2.0 suites | **`27.1%`** | **`60.0%`** | **`60.0%`** | **`100.0%`** |
| **`mf_agentic_forensics`** *(v3.0)* | `6` | Messy multi-file deduplication, AIMF+CHIP (`<5%` VAF), ATP-shift PK/selectivity, `3.0T` R2* + Jadenu USPI, 2024 IWG-MRT anemia (`<=14d` PRBC washout), SNP sample-swap + `TP53`/`ASXL1`, `4FVR` heavy-atom clashes | — | — | **`0.0%`** (`0/6`) | **`16.7%`** (`1/6` `flash_lite`) / **`83.3%`** (`5/6` `flash`) / **`100.0%`** (`6/6` `pro`) |
| **`mf_frontier_research`** *(v3.0)* | `8` | Horn `SO(3)` Kabsch `4FVP`/`4FVR` & `3KRR`/`3UGC` + `NVP-BBT594` contacts, Aalen-Johansen CIF + narrative NLP, `XIST`/`RPS4Y1` RNA-Seq OLS, `9p` CN-LOH/`17p` deletion/strand-bias CCF, linear-up/log-down NCA PK, stratified MH log-rank + Lan-DeMets OBF boundary, 6-mo HSCT landmark | — | — | **`0.0%`** (`0/8`) | **`25.0%`** (`2/8` `flash_lite`) / **`100.0%`** (`8/8` `flash`) / **`100.0%`** (`8/8` `pro`) |

### 2. Hidden-Key Discovery v3.2 Tracks (`artifacts/mf_discovery_v3/`) — 8 Unsaturable Real-Experimental Tracks

To prevent ceiling saturation even by tool-equipped frontier agents, `MyelofibrosisBench v3.2` ships **8 blind real-experimental prediction tracks** (**6 ChEMBL out-of-series SAR & preclinical safety tracks** + **2 human GEO transcriptomics cohorts**). All held-out test labels are **completely withheld** from this repository and Hugging Face (only `*_test_blind.csv` covariate/SMILES/expression files are distributed) and graded server-side via `POST https://api.rare-disease-atlas.workers.dev/api/grade-discovery`:

#### Track A — Six Live EBI ChEMBL 2022–2025 Out-of-Series SAR & Safety Tracks (`artifacts/mf_discovery_v3/chembl_sar/` & `herg_safety/`)
Strict temporal (`<=2021` train -> `>=2022` blind SMILES test) + out-of-series scaffold split (maximum ECFP4 Tanimoto similarity `<= 0.80` to training set) across `CHEMBL2971` (`JAK2`), `CHEMBL2835` (`JAK1`), `CHEMBL5903` (`ACVR1/ALK2`), `CHEMBL2148` (`JAK3`), `CHEMBL1163125` (`BRD4` `MANIFEST-2` pelabresib BET fibrosis axis), and **Track #11 `CHEMBL240` (`KCNH2/hERG` ICH S7B cardiac repolarization kill-switch, NEW v3.2)**:

| Sub-Challenge (`--challenge`) | Train / Blind Test (`Docs`) | Dummy Mean `ρ` | Linear MW+Atom `ρ` | `flash_lite + Python` `ρ` (AUROC) | `pro + Python` `ρ` (AUROC / RMSE / P@10) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`jak2_potency`** (`CHEMBL2971`) | `1,000` / `100` (`56`) | `0.000` | `0.1775` | `0.3934` (`0.7413`) | **`0.5193`** (`0.7881` / `0.9811` / `0.40`) |
| **`jak2_vs_jak1_selectivity`** (`JAK2–JAK1`) | `741` / `100` (`39`) | `0.000` | `0.1868` | `0.2614` (`0.5778`) | **`0.4290`** (`0.7188` / `0.8133` / `0.40`) |
| **`acvr1_hepcidin_potency`** (`CHEMBL5903`) | `400` / `80` (`15`) | `0.000` | **`0.3319`** | `-0.0049` (`0.4841`) | `0.1959` (`0.5979` / `0.8558` / `0.60`) |
| **`jak2_vs_jak3_selectivity`** *(max ECFP4 `0.7671`)* | `1,000` / `100` (`24`) | `0.000` | `0.5488` | `0.6891` (`0.8055`) | **`0.7274`** (`0.8077` / `0.6795` / `0.80`) |
| **`brd4_mf_fibrosis_potency`** *(max ECFP4 `0.7957`)* | `1,000` / `100` (`85`) | `0.000` | `0.2798` | `0.3802` (`0.6795`) | **`0.4665`** (`0.7066` / `0.9126` / `0.80`) |
| **`herg_cardiotox_liability`** *(NEW #11 v3.2 · `CHEMBL240`, `94%` novel, max ECFP4 `0.7397`)* | `2,000` / `100` (`100`) | `0.000` | `0.1751` | `0.2396` (`0.6264`, `P@10 0.80`) | **`0.3048`** (`0.6745` / `0.7354` / **`0.80`**, `r 0.2414`, `MAE 0.4781`) |
| **6-Track Mean Out-of-Series Spearman `ρ`** | `6,141` / `580` | **`0.000`** | **`0.283`** | **`0.326`** | **`0.440`** *(vs **`0.772`** random 5-fold CV!)* |

#### Track B — Human GEO `GSE300470` PBMC RNA-Seq Survival (`artifacts/mf_discovery_v3/geo_survival/`)
Stratified 70/30 split over `n = 358` adult myelofibrosis patients (`250` train -> `108` blind test with `52` OS events; `1,513` log2-CPM expressed genes selected strictly on training fold):

| Model (`--challenge geo_survival_holdout`) | Harrell's `C-index` | 3-Year `AUROC` | 3-Year Brier Score (`Brier Skill`) |
| :--- | :---: | :---: | :---: |
| **`DIPSS` Clinical-Only Baseline** | `0.6529` | `0.7143` | — |
| **`flash_lite + Python`** | `0.6702` | `0.7248` | `0.2090` (`0.1530`) |
| **`pro + Python` (5-Model Cox/AFT Ensemble)** | **`0.7508`** | **`0.8226`** | **`0.1731` (`0.2984`)** |
| **Published `MPN24` Reference (Dec 2025)** | `0.7644` | `0.8388` | — |

#### Track C — NEW v3.1 Cross-Cohort / Cross-Platform / Cross-Compartment MF Progression (`artifacts/mf_discovery_v3/geo_progression/`)
True zero-shot external cohort transfer from **`GSE277354` Munich Bone Marrow RNA-Seq (`n = 181`, PMF vs ET/PV)** to **`GSE54644` MSKCC/Dana-Farber Peripheral Blood Microarray (`n = 104`)** across `1,238` doubly z-scored HGNC genes (unsupervised shortcut audit AUROC = `0.4658`):

| Model (`--challenge mf_cross_cohort_progression`) | External `AUROC` | `AUPRC` | Brier Score | `MCC` |
| :--- | :---: | :---: | :---: | :---: |
| **Dummy Baseline** | `0.5000` | — | — | `0.0000` |
| **`flash_lite + Python`** | `0.7216` | `0.4152` | — | — |
| **L2 Logistic Baseline** | `0.7506` | `0.4859` | — | — |
| **`pro + Python`** | **`0.8068`** | **`0.5845`** | **`0.1176`** | **`+0.3767`** |

---

## Embeddable Live Score Badges (README / Model Card)

Add a live, auto-updating SVG leaderboard badge for your verified Discovery submission to any GitHub README or Hugging Face model card:

```markdown
[![MyelofibrosisBench-v3.2 Discovery Score](https://api.rare-disease-atlas.workers.dev/api/badge.svg?benchmark=discovery&model=YOUR_MODEL_NAME)](https://atlas.rare-disease-atlas.workers.dev/benchmarks/leaderboard.html#discovery-grader)
```

---

## 1-Command Quickstarts (Zero Pip Installs)

### 1. Hugging Face `datasets` (7 Deterministic Configs)
```python
from datasets import load_dataset

mcq       = load_dataset("rare-disease-atlas/MyelofibrosisBench", "default")               # 50 test + 5 dev (6-choice A-F)
adv       = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_adversarial_open")   # 12 choice-free derivations
audit     = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_protocol_audit")     # 8 dense protocols (2 clean)
raw       = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_raw_bio_compute")    # 10 PDB + CSV/TSV compute tasks
live      = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_bio_delta_live")     # 8 live CT.gov v2 + PubMed items
forensics = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_agentic_forensics")  # 6 messy multi-file forensic tasks
research  = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_frontier_research")  # 8 PDB Kabsch + biostats tasks
```

### 2. Grade Hidden-Key Discovery v3.2 Predictions (`--grade-discovery`)

Generate your predictions CSV matching the blind test file IDs (`artifacts/mf_discovery_v3/chembl_sar/*_test_blind.csv`, `herg_safety/herg_test_blind.csv`, `geo_survival/test_clinical_blind.csv`, or `geo_progression/test_expression_blind.csv`):
- `jak2_potency`: columns `compound_id,pred_pchembl_jak2` (`100` rows)
- `jak2_vs_jak1_selectivity`: columns `compound_id,pred_delta_pic50` (`100` rows)
- `acvr1_hepcidin_potency`: columns `compound_id,pred_pchembl_acvr1` (`80` rows)
- `jak2_vs_jak3_selectivity`: columns `compound_id,pred_delta_pic50_jak2_jak3` (`100` rows)
- `brd4_mf_fibrosis_potency`: columns `compound_id,pred_pchembl_brd4` (`100` rows)
- `herg_cardiotox_liability`: columns `compound_id,pchembl_herg` (or `pred_pchembl_herg`; `100` rows)
- `geo_survival_holdout`: columns `patient_id,risk_score,prob_death_3yr` (`108` rows, `prob_death_3yr` in `[0, 1]`)
- `mf_cross_cohort_progression`: columns `sample_id,prob_mf` (`104` rows, `prob_mf` in `[0, 1]`)

Submit directly in 1 command via `evaluate_agent.py` (pure stdlib Python, parses & validates CSV before POSTing to `https://api.rare-disease-atlas.workers.dev/api/grade-discovery`):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge jak2_potency                --predictions preds_jak2.csv      --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge jak2_vs_jak1_selectivity    --predictions preds_jak2_jak1.csv --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge acvr1_hepcidin_potency      --predictions preds_acvr1.csv     --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge jak2_vs_jak3_selectivity    --predictions preds_jak2_jak3.csv --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge brd4_mf_fibrosis_potency    --predictions preds_brd4.csv      --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge herg_cardiotox_liability    --predictions preds_herg.csv      --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge geo_survival_holdout        --predictions preds_geo.csv       --model-name "my-agent-v32" --submit-anonymous-score
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --grade-discovery --challenge mf_cross_cohort_progression --predictions preds_prog.csv      --model-name "my-agent-v32" --submit-anonymous-score
```

Or launch the **1-Click Discovery Starter Notebook** covering our Discovery tracks: [`notebooks/MyelofibrosisBench_v3_Discovery_Starter.ipynb`](notebooks/MyelofibrosisBench_v3_Discovery_Starter.ipynb) ([Open in Colab](https://colab.research.google.com/github/rare-disease-atlas/myelofibrosis-bench/blob/main/notebooks/MyelofibrosisBench_v3_Discovery_Starter.ipynb)).

### 3. Zero-Dependency Local Deterministic Evaluator & Ground-Truth Verifiers
```bash
# Validate all 7 deterministic suites (102 test + 5 dev), compound pipe tolerances,
# zero-PII, and zero-leakage of all 8 blind Discovery v3.2 tracks:
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test

# Re-verify every deterministic ground truth from raw PDB / CSV / TSV artifacts:
PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_raw_bio_compute/verify_ground_truth.py
PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_agentic_forensics/verify_forensics.py
PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_frontier_research/verify_part1.py
PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_frontier_research/verify_part2.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/refresh_mf_bio_delta.py --verify-only

# Score individual deterministic suites locally (or add --grade-via-api):
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --predictions preds_mcq.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --adversarial-open   --predictions preds_adv.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --protocol-audit     --predictions preds_aud.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --raw-bio-compute    --predictions preds_rbc.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --bio-delta-live     --predictions preds_bd.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --agentic-forensics  --predictions preds_af.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --frontier-research  --predictions preds_fr.jsonl
```

### 4. Run Any LLM / Local Model (`run_eval.py`) & Third-Party Harnesses
```bash
# Standalone zero-clone download directly from Hugging Face Hub:
curl -fsSLO https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench/resolve/main/run_eval.py

OPENAI_API_KEY=... python3 run_eval.py --provider openai --model gpt-4o --suite mf_adversarial_open --submit
ANTHROPIC_API_KEY=... python3 run_eval.py --provider anthropic --model claude-sonnet-4-5 --suite mf_protocol_audit --submit
GEMINI_API_KEY=... python3 run_eval.py --provider gemini --model gemini-2.5-pro --suite mf_bio_delta_live --submit
OPENROUTER_API_KEY=... python3 run_eval.py --provider openrouter --model deepseek/deepseek-r1 --suite mf_adversarial_open --submit
python3 run_eval.py --provider ollama --model qwen2.5:32b --suite mcq_50 --submit

lm_eval --model hf --model_args pretrained=meta-llama/Llama-3.1-8B-Instruct --include_path harness/lm_eval --tasks myelofibrosis_bench --num_fewshot 5
inspect eval harness/inspect_ai/myelofibrosis_bench_task.py --model openai/gpt-4o
npx promptfoo@latest eval -c harness/promptfoo/promptfooconfig.yaml
```

## Citation

See [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json), [`baselines/BASELINE_RESULTS.json`](baselines/BASELINE_RESULTS.json), and [`baselines/BASELINE_RESULTS_V3.json`](baselines/BASELINE_RESULTS_V3.json) for full machine-readable citation and empirical baseline telemetry.
