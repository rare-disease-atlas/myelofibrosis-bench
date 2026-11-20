---
license: cc-by-4.0
language:
  - en
pretty_name: MyelofibrosisBench v1.1
size_categories:
  - n<1K
task_categories:
  - question-answering
  - multiple-choice
tags:
  - benchmark
  - evaluation
  - medical
  - biology
  - hematology
  - myelofibrosis
  - orphan-disease
  - drug-discovery
configs:
  - config_name: default
    data_files:
      - split: test
        path: data/test.jsonl
      - split: dev
        path: data/dev.jsonl
---

# MyelofibrosisBench v1.1

**MyelofibrosisBench v1.1** is a **50-question `test` + 5-question few-shot `dev`**, primary-literature-grounded, 100% deterministically gradable benchmark evaluating biomedical, structural-pharmacology, clinical-trial, and orphan-venture AI agents across the **Paired Myelofibrosis Flagships** of the [Rare Disease Venture Atlas](https://rare-disease-atlas.github.io/rare-disease-venture-atlas/) (`jak2-myelofibrosis` `ORPHA:824` and reversible `autoimmune-myelofibrosis` `ICD-10: D75.89`) alongside comparative myeloid/immunology mimics (`VEXAS` `ORPHA:597743`, `iMCD-TAFRO` `ORPHA:93685`, `Systemic Mastocytosis` `ORPHA:2467`, and `Telomere Biology Disorders` `ORPHA:1775`).

- **Hugging Face Dataset**: [`rare-disease-atlas/MyelofibrosisBench`](https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench)
- **GitHub Repository**: [`rare-disease-atlas/myelofibrosis-bench`](https://github.com/rare-disease-atlas/myelofibrosis-bench)
- **Hosted Grading API**: `POST https://api.rare-disease-atlas.workers.dev/api/grade-benchmark`
- **License**: `CC-BY-4.0`

## Benchmark Architecture (`5` Categories × `10` Test Items = `50` Test + `5` Few-Shot Dev)

Balanced answer-key distribution across the 50 `test` items (`A: 13`, `B: 12`, `C: 12`, `D: 13`; `37` hard + `13` medium), with `5` stratified `dev` exemplars (`mf-bench-dev-001`..`005`, 1 per category). Every item is anchored to verified primary accessions (`NCT`, `PMID`, `GEO`, `PDB`, `ORPHA`).

| Category | Test IDs (`N=50`) | Dev ID (`N=5`) | Core Translational & Venture Competencies Tested |
| :--- | :--- | :--- | :--- |
| **`aimf_differential_triage`** | `mf-bench-001`..`006`, `031`..`034` | `mf-bench-dev-001` | Separating reversible `JAK2/CALR/MPL`-negative Autoimmune Myelofibrosis (`AIMF` in `SLE` mimicking `iMCD-TAFRO` [`PMID:43061186`], Sjögren's, Evans syndrome, IgG4-RD, PBC — non-clustered normolobated megakaryocytes, polyclonal `CD8+/CD4+` lymphoid aggregates, extended myeloid NGS negative predictive value vs incidental low-VAF `DNMT3A` CHIP, **74–80% human marrow reticulin resolution** on steroids/rituximab/MMF) from clonal `TN-PMF`, `UBA1` `VEXAS` (`NCT05027945`), and true `iMCD-TAFRO` (`NCT03933904`). |
| **`iron_hepcidin_axis`** | `mf-bench-007`..`012`, `035`..`038` | `mf-bench-dev-002` | Dissecting dual iron overload in `AIMF` & `PMF`: inflammatory `IL-6 -> JAK/STAT3` + `BMP6/ACVR1 -> HAMP (hepcidin) -> SLC40A1 (ferroportin)` macrophage iron sequestration (`momelotinib` anemia & safety evaluation [`PMID:42980647`, `NCT04173494`], `pacritinib` `NCT02055781`) vs transfusional parenchymal hemosiderosis (`NTBI`/`LPI`, marrow stromal `GPX4` ferroptosis, `deferasirox` hematologic response) vs `PV` erythrocytosis (`rusfertide` `NCT05210790` strict contraindication in anemic MF). |
| **`jak2_jh2_structural_selectivity`** | `mf-bench-013`..`018`, `039`..`042` | `mf-bench-dev-003` | Structural & clinical pharmacology of `JAK2 V617F` (`F617`–`F595`–`F537` aromatic triad in `PDB:4FVQ`/`4FVR` vs WT `PDB:4FVP`), pan-`JH1` `EPO`/`TPO` cytopenias (`PDB:3KRR`), Type I `Y1007/Y1008` heterodimer persistence vs Type II `DFG-out` breakers (`PDB:5UT1`, `AJ1-11095` `NCT06343805`), selective `JH2` inhibitors (`INCB160058` `NCT06313593`) & solvent-channel `PROTAC` degraders (`PDB:8BAK`/`6VNE`/`8EX2`), `CALR` Type-1 (52-bp del) vs Type-2 (5-bp ins) cell-surface `MPL` targeting (`INCA033989` `NCT06034002`), and BBB-excluded `KIT D816V` (`PDB:4U0I`). |
| **`clinical_trial_forensics`** | `mf-bench-019`..`024`, `043`..`046` | `mf-bench-dev-004` | Phase 2/3 endpoint forensics: quantitative `MRD` / mutant `VAF` monitoring (`PMID:42938929`), long-term `PMF` survival modeling (`MIPSS70+ v2.0` / `GIPSS`, `PMID:42897234`), `IMpactMF` (`imetelstat` `NCT04576156`) OS primary endpoint tradeoffs vs `SVR35`, `MANIFEST-2` (`NCT04603495`) spleen-vs-symptom ceiling discordance vs `POIESIS` (`NCT06479135`) zero-washout suboptimal-responder add-on design, non-myelosuppressive `PIM1` (`nuvisertib` `NCT04181788`) & `XPO1` (`selinexor` `NCT04562389`), and continuous WSI reticulin morphometry. |
| **`orphan_venture_economics`** | `mf-bench-025`..`030`, `047`..`050` | `mf-bench-dev-005` | FY2026 FDA Orphan Drug Designation unit economics (`$4,682,003` PDUFA fee waiver, `25%` QCTE tax credit, `7-yr` US exclusivity vs Rare Pediatric PRV boundaries), non-dilutive stacking (`MPNRF`, `NIH/NCI SBIR`, `LLS TAP`, `ARPA-H`), digital pathology AI `RUO` -> `RDEA`/`DDT` -> `SaMD` surrogate commercialization, 21st Century Cures CDS & `505(b)(2)` repurposing, comparative `VEXAS` (`NCT05027945`) / `iMCD` (`CDCN`) cross-indication expansion, and ethical registry governance (`NCT07362225`). |

## 5 Hardest Failure-Mode Traps Tested in v1.1

General-purpose LLMs routinely fail on five recurring translational traps embedded across `MyelofibrosisBench v1.1`:

1. **The `SLE-AIMF` vs `iMCD-TAFRO` vs `TN-PMF` ICU Trap (`mf-bench-006`, `031`, `034`)**: Assuming WHO Grade MF-2/3 reticulin fibrosis + anasarca/thrombocytopenia automatically implies clonal `TN-PMF` or `iMCD-TAFRO` (`PMID:43061186`)—or misinterpreting an incidental 2.8% `DNMT3A` CHIP variant in an older adult as clonal PMF—routing a steroid/rituximab-curable patient toward toxic `allo-HSCT` or cytopenic `JAKi`.
2. **The Inverted Hepcidin Axis Trap (`mf-bench-009`, `035`, `038`)**: Conflating `JAK2 V617F+` Polycythemia Vera (suppressed hepcidin -> requires hepcidin mimetic `rusfertide`, `NCT05210790`) with anemic Myelofibrosis (pathologically elevated hepcidin -> requires `ACVR1/ALK2` hepcidin *suppression* via `momelotinib`, `PMID:42980647`, `NCT04173494`), or treating macrophage iron trapping (`TSAT <20%`) identically to `LPI`/`GPX4`-ferroptotic transfusional hemosiderosis (`TSAT >75%`).
3. **The Type I vs Type II `JAK2` Persistence & `JH2` Structural Trap (`mf-bench-015`, `039`, `040`, `042`)**: Assuming post-ruxolitinib resistance requires secondary `JH1` gatekeeper mutations rather than Type I `DFG-in` `Y1007/Y1008` hyperphosphorylation + `JAK1`/`TYK2` heterodimer persistence reversed by Type II `DFG-out` binders (`PDB:5UT1`, `AJ1-11095` `NCT06343805`), or failing to distinguish `JH2` `F617`–`F595`–`F537` allosteric selectivity (`PDB:4FVQ`) and solvent-channel `PROTAC` exit vectors (`PDB:8BAK`/`6VNE`).
4. **The `SVR35` / `TSS50` Ceiling & `VAF`/`MRD` Subclone Trap (`mf-bench-019`, `043`, `045`, `046`)**: Misreading `MANIFEST-2` (`NCT04603495`) as a biologic failure rather than ruxolitinib's acute symptom ceiling, overlooking how `POIESIS` (`NCT06479135`) eliminates washout rebound and ceiling dilution via suboptimal-responder add-on randomization, or tracking driver `VAF` (`PMID:42938929`) without co-monitoring emerging `ASXL1`/`TP53` subclones.
5. **The Orphan Drug Act Statutory & PRV Valuation Trap (`mf-bench-025`, `047`, `050`)**: Modeling pre-TCJA `50%` tax credits instead of `25%` QCTE, omitting the FY2026 `$4,682,003` PDUFA waiver, or erroneously assigning a `$100M+` Rare Pediatric Disease PRV to adult-onset Primary Myelofibrosis (`ORPHA:824`) instead of pediatric Telomere Biology Disorders (`ORPHA:1775`).

## 1-Command Quickstarts

### 1. Hugging Face `datasets`
```python
from datasets import load_dataset

ds = load_dataset("rare-disease-atlas/MyelofibrosisBench")
print(len(ds["test"]), len(ds["dev"]))  # 50, 5
```

### 2. Zero-Dependency Local Evaluator (`evaluate_agent.py`)
```bash
# Validate all 50 test + 5 dev items, citation accessions, balance, and zero-PII rules
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test

# Score your agent's predictions JSONL ({id, choice, reasoning}) locally
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py \
  --predictions my_predictions.jsonl \
  --output-json score_report.json
```

### 3. Hosted Deterministic Grading API (`POST /api/grade-benchmark`)
```bash
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py \
  --predictions my_predictions.jsonl \
  --grade-via-api \
  --model-name "my-biomed-agent-v1"
```

### 4. EleutherAI `lm-evaluation-harness`
```bash
lm_eval --model hf \
  --model_args pretrained=meta-llama/Llama-3.1-8B-Instruct \
  --include_path harness/lm_eval \
  --tasks myelofibrosis_bench \
  --num_fewshot 5
```

### 5. UK AISI `Inspect AI`
```bash
inspect eval harness/inspect_ai/myelofibrosis_bench_task.py \
  --model openai/gpt-4o
```

### 6. `Promptfoo`
```bash
npx promptfoo@latest eval -c harness/promptfoo/promptfooconfig.yaml
```

## Record Schema (`data/test.jsonl` & `data/dev.jsonl`)

Every row is uniform JSONL compatible with Hugging Face Parquet auto-conversion and DuckDB:
- `id`: `"mf-bench-001"` .. `"mf-bench-050"` (or `"mf-bench-dev-001"` .. `"mf-bench-dev-005"`)
- `category`: one of the 5 canonical categories above
- `difficulty`: `"medium"` or `"hard"`
- `question`: scenario-grounded clinical, structural, trial-design, or venture question
- `choices`: `{"A": "...", "B": "...", "C": "...", "D": "..."}`
- `correct_choice`: `"A"`, `"B"`, `"C"`, or `"D"`
- `required_reasoning_keywords`: 3–5 mechanistic/accession terms scored in free-text rationale rubrics
- `rationale`: detailed primary-literature explanation
- `primary_citations`: verified `NCT`, `PMID`, `GEO`, `PDB`, and `ORPHA` identifiers

## Citation

See [`CITATION.cff`](CITATION.cff) for machine-readable BibTeX/CFF metadata.
