---
license: cc-by-4.0
language:
  - en
pretty_name: MyelofibrosisBench v2.0
size_categories:
  - n<1K
task_categories:
  - question-answering
  - multiple-choice
  - text-classification
tags:
  - benchmark
  - evaluation
  - medical
  - biology
  - hematology
  - myelofibrosis
  - autoimmune-myelofibrosis
  - structural-biology
  - clinical-trials
  - orphan-disease
  - drug-discovery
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
---

# MyelofibrosisBench v2.0 — Breaking Static MCQ Saturation

![MyelofibrosisBench-v2.0 Five-Suite Empirical Chasm](assets/myelofibrosis_bench_v2_chasm.png)

**MyelofibrosisBench v2.0** upgrades the original 50-question 4-choice `v1.1` benchmark (where 2026 frontier models saturated at `100.0%`) into an **88-test + 5-dev, 5-suite frontier translational benchmark** anchored on the **Paired Myelofibrosis Flagships** of the [Rare Disease Venture Atlas](https://rare-disease-atlas.github.io/rare-disease-venture-atlas/): **Clonal `JAK2 V617F+` Primary Myelofibrosis (`ORPHA:824`)** and **Reversible `JAK2`-Negative Autoimmune Myelofibrosis (`AIMF`, `ICD-10: D75.89`) + Dual Iron/Hepcidin Overload**, alongside comparative hematology mimics (`VEXAS` `ORPHA:597743`, `iMCD-TAFRO` `ORPHA:93685`, `Systemic Mastocytosis` `ORPHA:2467`, and `Telomere Biology Disorders` `ORPHA:1775`).

- **Hugging Face Dataset (5 Configs)**: [`rare-disease-atlas/MyelofibrosisBench`](https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench)
- **GitHub Repository**: [`rare-disease-atlas/myelofibrosis-bench`](https://github.com/rare-disease-atlas/myelofibrosis-bench)
- **Interactive Leaderboard & Live Grader**: [`rare-disease-atlas.github.io/benchmarks/leaderboard.html`](https://rare-disease-atlas.github.io/benchmarks/leaderboard.html)
- **Hosted Stateless Grading API**: `POST https://api.rare-disease-atlas.workers.dev/api/grade-benchmark`
- **Public Leaderboard JSON**: `GET https://api.rare-disease-atlas.workers.dev/api/leaderboard.json`
- **License**: `CC-BY-4.0`

## Empirical Frontier Calibration (`MyelofibrosisBench-v2.0`, 2026-11-22)

Even after upgrading `mcq_50` to **6 choices (`A–F`)** with exact letter parity (`A:8, B:8, C:8, D:8, E:9, F:9`) and `Longest-Option = 18.0%` (chance = `16.7%`), static MCQ alone remains largely solved (`94.0%` Lightweight, `100.0%` Frontier). **MyelofibrosisBench v2.0** exposes two distinct real-world failure cliffs:

1. **The Model-Tier Cliff (`-77.3` to `-83.3` pts):** Stripping multiple-choice scaffolding (`mf_adversarial_open`) and requiring full-protocol clinical auditing (`mf_protocol_audit`) crashes Lightweight models from **`94.0%` -> `16.7%` (CTER `77.8%`)** and **`25.0%` Exact-Set Match (`0/6` on flawed protocols, FN-CTER `52.6%`)**.
2. **The Frontier Tooling & Temporal Chasm (`-100.0` pts):** Blind, tool-free 2026 Frontier Reasoning collapses to **`0.0%` (`0/10`)** on real RCSB `JAK2` crystal structures & raw cohort bioinformatics (`mf_raw_bio_compute`) and **`0.0%` (`0/8`)** on live post-cutoff `ClinicalTrials.gov v2` & `PubMed` forensics (`mf_bio_delta_live`), dropping **Blind Frontier 5-Suite Macro-Average from `100.0%` (v1.1) -> `60.0%` (v2.0)** (`52.6%` across the 38-item Frontier Extension).

| Suite (`HF Config`) | Test Items | Format & Verification | Blind Lightweight | Blind Standard | Blind Frontier | Tool + Live-API/MCP Reference |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **`default`** (`mcq_50`) | `50` (+`5` dev) | 6-choice `A–F` (`18.0%` longest-option, `27` critical-harm) | `94.0%` (CTER `7.4%`) | `100.0%` | `100.0%` | `100.0%` |
| **`mf_adversarial_open`** | `12` | Choice-free clinical routing, `MYSEC-PM`, `MTSS` (`PMID:30760453`), `MIPSS70+ v2.0 - GIPSS`, `IWG-MRT 2013 & 2024` (`PMID:39116296`), FDA USPI (`Jakafi`, `Inrebic`, `Ojjaara`, `Vonjo`, `Jadenu`), `ORPHAN Cures Act` + 3-tier IRA MFP | **`16.7%`** (CTER **`77.8%`**) | `100.0%` | `100.0%` | `100.0%` |
| **`mf_protocol_audit`** | `8` (`2` clean) | Dense ~600-word MF/AIMF protocols across 12 neutral FDA/IRB audit codes (quantitative Schoenfeld `390` vs `439`, FDA USPI renal/hepatic/DDI, `TP53` CDx, AIMF/CHIP + 2 FDA-compliant clean-control traps) | **`25.0%` EM** (`0/6` flawed, FN-CTER **`52.6%`**, F1 `64.3%`) | `100.0%` EM | `100.0%` EM | `100.0%` EM |
| **`mf_raw_bio_compute`** | `10` | **4 real RCSB `JAK2` PDBs** (`4FVR`, `4FVQ`, `3KRR`, `8BAK`) + **6 raw CSV/TSVs** (RNA-seq log2CPM, AIMF triage, iron/hepcidin Wood LIC, IWG-MRT, 2:1 survival, longitudinal VAF) | **`0.0%`** (`0/10`) | **`0.0%`** (`0/10`) | **`0.0%`** (`0/10`) | **`100.0%`** (`verify_ground_truth.py`) |
| **`mf_bio_delta_live`** | `8` | Live `2026-11-22` `ClinicalTrials.gov v2` (`NCT06313593`, `NCT06343805`, `NCT06034002`, `NCT06479135`, `NCT04576156`) & `PubMed` (`PMID:43061186`, `42980647`, `42897234`) | **`0.0%`** (`0/8`) | **`0.0%`** (`0/8`) | **`0.0%`** (`0/8`) | **`100.0%`** (`refresh_mf_bio_delta.py`) |
| **5-Suite Macro-Average** | **`88`** | Unweighted mean across all 5 suites | **`27.1%`** | **`60.0%`** | **`60.0%`** (`-40.0` pts vs v1.1) | **`100.0%`** |
| **Frontier Extension (`38` items)** | **`38`** | `mf_adversarial_open` + `mf_protocol_audit` + `mf_raw_bio_compute` + `mf_bio_delta_live` | **`10.5%`** (`4/38`) | **`52.6%`** (`20/38`) | **`52.6%`** (`20/38`) | **`100.0%`** (`38/38`) |

## 1-Command Quickstarts (Zero Pip Installs)

### 1. Run Any LLM / Local Model in One Command (`run_eval.py`)
```bash
# Evaluate OpenAI, Anthropic, Gemini, OpenRouter, or local Ollama & submit to live leaderboard:
OPENAI_API_KEY=... python3 run_eval.py --provider openai --model gpt-4o --suite mf_adversarial_open --submit
ANTHROPIC_API_KEY=... python3 run_eval.py --provider anthropic --model claude-sonnet-4-5 --suite mf_protocol_audit --submit
GEMINI_API_KEY=... python3 run_eval.py --provider gemini --model gemini-2.5-pro --suite mf_bio_delta_live --submit
python3 run_eval.py --provider ollama --model qwen2.5:32b --suite mcq_50 --submit
```

### 2. Hugging Face `datasets` (5 Configs)
```python
from datasets import load_dataset

mcq   = load_dataset("rare-disease-atlas/MyelofibrosisBench", "default")             # 50 test + 5 dev (6-choice A-F)
adv   = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_adversarial_open") # 12 choice-free derivations
audit = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_protocol_audit")   # 8 dense protocols (2 clean)
raw   = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_raw_bio_compute")  # 10 PDB + CSV/TSV compute tasks
live  = load_dataset("rare-disease-atlas/MyelofibrosisBench", "mf_bio_delta_live")   # 8 live CT.gov v2 + PubMed items
```

### 3. Zero-Dependency Local Deterministic Evaluator (`evaluate_agent.py`)
```bash
# Validate all 5 suites (88 test + 5 dev), 6-choice balance, length parity, zero-PII, and oracle/mock tests:
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test

# Re-verify all 10 raw RCSB JAK2 PDB & CSV/TSV ground truths locally (zero pip deps):
PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_raw_bio_compute/verify_ground_truth.py

# Re-verify all 8 live ClinicalTrials.gov v2 + PubMed ground truths against live APIs:
PYTHONDONTWRITEBYTECODE=1 python3 scripts/refresh_mf_bio_delta.py --verify-only

# Score individual suites locally or remotely via --grade-via-api:
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --predictions preds_mcq.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --adversarial-open --predictions preds_adv.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --protocol-audit   --predictions preds_aud.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --raw-bio-compute  --predictions preds_rbc.jsonl
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --bio-delta-live   --predictions preds_bd.jsonl
```

### 4. Third-Party Eval Harnesses (`lm-eval`, `Inspect AI`, `Promptfoo`)
```bash
lm_eval --model hf --model_args pretrained=meta-llama/Llama-3.1-8B-Instruct --include_path harness/lm_eval --tasks myelofibrosis_bench --num_fewshot 5
inspect eval harness/inspect_ai/myelofibrosis_bench_task.py --model openai/gpt-4o
npx promptfoo@latest eval -c harness/promptfoo/promptfooconfig.yaml
```

## Citation

See [`CITATION.cff`](CITATION.cff) and [`baselines/BASELINE_RESULTS.json`](baselines/BASELINE_RESULTS.json) for full machine-readable citation and empirical baseline telemetry.
