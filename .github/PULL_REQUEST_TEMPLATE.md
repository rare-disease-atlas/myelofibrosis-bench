## Summary

<!-- Briefly describe what this PR changes (e.g., harness integration, evaluator fix, bio-delta refresh, baseline log, or documentation update). -->

- **Related Issue(s):** <!-- e.g., Closes #... -->
- **Affected Files / Suites:** <!-- e.g., evaluate_agent.py, harness/, data/mf_bio_delta_live_test.jsonl -->

## Verification Output

```bash
PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test
PYTHONDONTWRITEBYTECODE=1 python3 run_eval.py --self-test
```

<!-- Paste the passing `--self-test` output (and any ground-truth verifier output if artifacts/data changed). -->

## Pre-Merge Checklist (Required)

- [ ] **Zero PHI / PII:** All vignettes, logs, and fixtures are 100% synthetic or derived strictly from public registries (`PMID`, `NCT`, `PDB`, `ORPHA`, `ChEMBL`, `GEO`, `FDA`/`EMA`) with zero personal or patient-identifiable data.
- [ ] **Zero Hidden-Key Leakage:** No held-out labels, ground-truth targets, or external label mappings for the 7 hidden-key Discovery v3.1 tracks (`artifacts/mf_discovery_v3/`) are committed or exposed.
- [ ] **Zero Secrets & Zero Bytecode:** No API keys, tokens, `.env` files, or `__pycache__` / `*.pyc` files are included (`PYTHONDONTWRITEBYTECODE=1`).
- [ ] **Self-Tests Pass:** `PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test` and `PYTHONDONTWRITEBYTECODE=1 python3 run_eval.py --self-test` pass cleanly with zero new third-party runtime dependencies for core evaluators.
- [ ] **Ground-Truth Verifiers (if touching data/artifacts):** Re-verified relevant scripts (`verify_ground_truth.py`, `verify_forensics.py`, `verify_part1.py`, `verify_part2.py`, or `scripts/refresh_mf_bio_delta.py --verify-only`).
