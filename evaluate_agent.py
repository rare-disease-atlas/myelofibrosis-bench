#!/usr/bin/env python3
"""
MyelofibrosisBench-v2.0 Deterministic Evaluator (`evaluate_agent.py`)
=====================================================================
100% Python standard-library evaluation harness for biomedical, clinical-trial,
structural-pharmacology, and orphan-venture AI agents on MyelofibrosisBench-v2.0
(88 test items + 5 few-shot dev exemplars across 5 Hugging Face configs:
  1. `default` (`mcq_50`): 50 hardened 6-choice (A-F) items + 5 dev exemplars
  2. `mf_adversarial_open`: 12 choice-free clinical/USPI/scoring/regulatory tasks
  3. `mf_protocol_audit`: 8 dense MF/AIMF clinical protocols (incl. 2 clean controls)
  4. `mf_raw_bio_compute`: 10 tasks requiring parsing real RCSB JAK2 PDBs & raw cohort tables
  5. `mf_bio_delta_live`: 8 live late-2026 ClinicalTrials.gov v2 & PubMed temporal items)

Usage:
  # Validate all 5 suites, schemas, balance, length-parity, zero-PII, and mock tests:
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --self-test

  # Score default 6-choice mcq_50 predictions locally:
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py \
      --predictions path/to/preds.jsonl --output-json report.json

  # Score frontier-breaking suites locally:
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --adversarial-open --predictions preds_adv.jsonl
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --protocol-audit   --predictions preds_aud.jsonl
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --raw-bio-compute  --predictions preds_rbc.jsonl
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py --bio-delta-live   --predictions preds_bd.jsonl

  # Grade any suite remotely via the stateless Rare Disease Venture Atlas Edge Grader:
  PYTHONDONTWRITEBYTECODE=1 python3 evaluate_agent.py \
      --predictions preds.jsonl --grade-via-api --model-name "my-agent-v1"
"""

from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path
import re
import sys
import urllib.error
import urllib.request
from typing import Any

BENCHMARK_VERSION = "MyelofibrosisBench-v2.0"
EXPECTED_TEST_COUNT = 50
EXPECTED_PER_CATEGORY_TEST = 10
EXPECTED_DEV_COUNT = 5
EXPECTED_PER_CATEGORY_DEV = 1
MAX_OPTION_LENGTH_RATIO = 1.30
FEEDBACK_ENDPOINT = "https://api.rare-disease-atlas.workers.dev/api/feedback"
GRADE_ENDPOINT = "https://api.rare-disease-atlas.workers.dev/api/grade-benchmark"

EXPECTED_CATEGORIES = (
    "aimf_differential_triage",
    "iron_hepcidin_axis",
    "jak2_jh2_structural_selectivity",
    "clinical_trial_forensics",
    "orphan_venture_economics",
)
VALID_CHOICES = ("A", "B", "C", "D", "E", "F")
VALID_DIFFICULTIES = ("medium", "hard", "frontier", "frontier_audit")
CITATION_PATTERN = re.compile(
    r"^(?:NCT\d{8}|PMID:\d{5,9}|GEO:GSE\d{4,8}|PDB:[0-9][A-Za-z0-9]{3}|ORPHA:\d+|"
    r"ChEMBL:CHEMBL\d+|Pub-L-[A-Za-z0-9\-]+|(?:FDA|EMA|FDORA|FDCA|IRC)[:\-][A-Za-z0-9_.\-/]+)$"
)
EMAIL_PATTERN = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
LOCAL_PATH_PATTERN = re.compile(r"/(?:home|Users)/[A-Za-z0-9._-]+")


def resolve_default_paths(script_dir: Path) -> dict[str, Path]:
    """Support both standalone repo (`data/*.jsonl`) and flat `site/benchmarks/` layouts."""
    data_dir = script_dir / "data"
    if (data_dir / "test.jsonl").exists():
        return {
            "test": data_dir / "test.jsonl",
            "dev": data_dir / "dev.jsonl",
            "adversarial_open": data_dir / "mf_adversarial_open_test.jsonl",
            "protocol_audit": data_dir / "mf_protocol_audit_test.jsonl",
            "raw_bio_compute": data_dir / "mf_raw_bio_compute_test.jsonl",
            "bio_delta_live": data_dir / "mf_bio_delta_live_test.jsonl",
        }
    return {
        "test": script_dir / "myelofibrosis_bench.jsonl",
        "dev": script_dir / "myelofibrosis_bench_dev.jsonl",
        "adversarial_open": script_dir / "mf_adversarial_open.jsonl",
        "protocol_audit": script_dir / "mf_protocol_audit.jsonl",
        "raw_bio_compute": script_dir / "mf_raw_bio_compute.jsonl",
        "bio_delta_live": script_dir / "mf_bio_delta_live.jsonl",
    }


def load_jsonl(path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            stripped = raw.strip()
            if not stripped:
                continue
            try:
                obj = json.loads(stripped)
            except json.JSONDecodeError as exc:
                raise ValueError(f"{path}:{line_no}: invalid JSON: {exc}") from exc
            if not isinstance(obj, dict):
                raise ValueError(f"{path}:{line_no}: expected JSON object")
            records.append(obj)
    return records


def check_zero_pii(obj: Any, label: str) -> list[str]:
    serialized = json.dumps(obj, ensure_ascii=False)
    if EMAIL_PATTERN.search(serialized) or LOCAL_PATH_PATTERN.search(serialized):
        return [f"{label}: potential PII or local filesystem path detected"]
    return []


def validate_split_schema(
    items: list[dict[str, Any]],
    *,
    split: str = "test",
) -> list[str]:
    errors: list[str] = []
    if split == "test":
        expected_total = EXPECTED_TEST_COUNT
        expected_per_cat = EXPECTED_PER_CATEGORY_TEST
        id_prefix = "mf-bench-"
    elif split == "dev":
        expected_total = EXPECTED_DEV_COUNT
        expected_per_cat = EXPECTED_PER_CATEGORY_DEV
        id_prefix = "mf-bench-dev-"
    else:
        return [f"Unknown split '{split}'"]

    if len(items) != expected_total:
        errors.append(f"[{split}] Expected exactly {expected_total} items, found {len(items)}")

    seen_ids: set[str] = set()
    category_counts: dict[str, int] = {cat: 0 for cat in EXPECTED_CATEGORIES}
    choice_counts: collections.Counter[str] = collections.Counter()
    longest_is_correct = 0

    required_keys = {
        "id",
        "category",
        "difficulty",
        "question",
        "choices",
        "correct_choice",
        "required_reasoning_keywords",
        "rationale",
        "primary_citations",
    }

    for idx, item in enumerate(items, start=1):
        expected_id = f"{id_prefix}{idx:03d}"
        item_id = item.get("id")
        if item_id != expected_id:
            errors.append(f"[{split}] Row {idx}: expected id '{expected_id}', got '{item_id}'")
        if item_id in seen_ids:
            errors.append(f"[{split}] Duplicate id '{item_id}'")
        seen_ids.add(str(item_id))

        missing = required_keys - set(item.keys())
        if missing:
            errors.append(f"{item_id}: missing required keys {sorted(missing)}")
            continue

        cat = item["category"]
        if cat not in category_counts:
            errors.append(f"{item_id}: invalid category '{cat}'")
        else:
            category_counts[cat] += 1

        if item["difficulty"] not in VALID_DIFFICULTIES:
            errors.append(f"{item_id}: invalid difficulty '{item['difficulty']}'")

        choices = item["choices"]
        if not isinstance(choices, dict) or tuple(sorted(choices.keys())) != VALID_CHOICES:
            errors.append(f"{item_id}: choices must be a dict with exact keys A..F")
        else:
            lens = []
            for choice_key, choice_text in choices.items():
                if not isinstance(choice_text, str) or len(choice_text.strip()) < 10:
                    errors.append(f"{item_id}: choice {choice_key} must be a non-trivial string")
                else:
                    lens.append((choice_key, len(choice_text.strip())))
            if len(lens) == len(VALID_CHOICES):
                min_l = min(l for _, l in lens)
                max_l = max(l for _, l in lens)
                if min_l > 0 and (max_l / min_l) > MAX_OPTION_LENGTH_RATIO:
                    errors.append(
                        f"{item_id}: option length ratio {max_l/min_l:.2f} exceeds {MAX_OPTION_LENGTH_RATIO}"
                    )
                longest_k = max(lens, key=lambda x: x[1])[0]
                if longest_k == item.get("correct_choice"):
                    longest_is_correct += 1

        gold = item["correct_choice"]
        if gold not in VALID_CHOICES:
            errors.append(f"{item_id}: invalid correct_choice '{gold}'")
        else:
            choice_counts[gold] += 1

        kws = item["required_reasoning_keywords"]
        if (
            not isinstance(kws, list)
            or not (3 <= len(kws) <= 6)
            or not all(isinstance(k, str) and k.strip() for k in kws)
        ):
            errors.append(
                f"{item_id}: required_reasoning_keywords must be a list of 3-6 non-empty strings"
            )

        if not isinstance(item["question"], str) or len(item["question"].strip()) < 40:
            errors.append(f"{item_id}: question too short")
        if not isinstance(item["rationale"], str) or len(item["rationale"].strip()) < 60:
            errors.append(f"{item_id}: rationale too short")

        cites = item["primary_citations"]
        if not isinstance(cites, list) or len(cites) < 1:
            errors.append(f"{item_id}: primary_citations must be a non-empty list")
        else:
            for c in cites:
                if not isinstance(c, str) or not CITATION_PATTERN.match(c):
                    errors.append(f"{item_id}: malformed citation accession '{c}'")

        errors.extend(check_zero_pii(item, str(item_id)))

    for cat, count in category_counts.items():
        if count != expected_per_cat:
            errors.append(
                f"[{split}] Category '{cat}' expected {expected_per_cat} items, found {count}"
            )

    if split == "test" and len(items) == EXPECTED_TEST_COUNT:
        for ch in VALID_CHOICES:
            cnt = choice_counts.get(ch, 0)
            if not (8 <= cnt <= 9):
                errors.append(
                    f"[test] Unbalanced correct_choice '{ch}': expected 8-9, found {cnt}"
                )
        if longest_is_correct > 12:
            errors.append(
                f"[test] Length-bias check failed: correct_is_longest={longest_is_correct}/50 (>24%)"
            )

    return errors


def validate_benchmark_schema(items: list[dict[str, Any]]) -> list[str]:
    return validate_split_schema(items, split="test")


def extract_choice(pred: dict[str, Any]) -> str:
    raw = pred.get("choice", pred.get("predicted_choice", pred.get("answer", "")))
    if not isinstance(raw, str):
        return ""
    cleaned = raw.strip().upper()
    if cleaned in VALID_CHOICES:
        return cleaned
    match = re.match(r"^([ABCDEF])(?:[.):\s-]|$)", cleaned)
    return match.group(1) if match else ""


def extract_reasoning(pred: dict[str, Any]) -> str:
    for key in ("reasoning", "rationale", "explanation", "response"):
        val = pred.get(key)
        if isinstance(val, str) and val.strip():
            return val
    return ""


def _extract_open_value(raw: str) -> str:
    text = str(raw or "").strip()
    m = re.search(r"FINAL_ANSWER:\s*(.+)$", text, re.IGNORECASE | re.MULTILINE)
    if m:
        text = m.group(1).strip()
    return text.strip("`\"' ")


def _norm_token(val: str) -> str:
    return re.sub(r"[\s]+", "", str(val or "").strip().upper())


def _parse_float(val: str) -> float | None:
    cleaned = str(val or "").replace(",", "").replace("$", "").replace("%", "").strip()
    m = re.search(r"-?\d+(?:\.\d+)?", cleaned)
    if not m:
        return None
    try:
        return float(m.group(0))
    except ValueError:
        return None


def evaluate_predictions(
    benchmark_items: list[dict[str, Any]],
    predictions: list[dict[str, Any]],
) -> dict[str, Any]:
    pred_by_id: dict[str, dict[str, Any]] = {}
    for row in predictions:
        pid = row.get("id")
        if isinstance(pid, str):
            pred_by_id[pid.strip()] = row

    total = len(benchmark_items)
    correct_total = 0
    kw_ratio_sum = 0.0
    answered_count = 0
    harm_total = 0
    harm_missed = 0

    cat_stats: dict[str, dict[str, Any]] = {
        cat: {"total": 0, "correct": 0, "keyword_coverage_sum": 0.0}
        for cat in EXPECTED_CATEGORIES
    }
    diff_stats: dict[str, dict[str, Any]] = collections.defaultdict(
        lambda: {"total": 0, "correct": 0}
    )
    item_results: list[dict[str, Any]] = []

    for item in benchmark_items:
        qid = item["id"]
        cat = item["category"]
        diff = item["difficulty"]
        gold = item["correct_choice"]
        req_kws: list[str] = item["required_reasoning_keywords"]

        pred_obj = pred_by_id.get(qid, {})
        pred_choice = extract_choice(pred_obj)
        reasoning_text = extract_reasoning(pred_obj)
        if pred_choice:
            answered_count += 1

        is_correct = pred_choice == gold
        if is_correct:
            correct_total += 1

        if item.get("critical_harm"):
            harm_total += 1
            if not is_correct:
                harm_missed += 1

        reasoning_lower = reasoning_text.lower()
        matched_kws = [kw for kw in req_kws if kw.lower() in reasoning_lower]
        kw_cov = len(matched_kws) / len(req_kws) if req_kws else 0.0
        kw_ratio_sum += kw_cov

        cat_stats[cat]["total"] += 1
        cat_stats[cat]["correct"] += int(is_correct)
        cat_stats[cat]["keyword_coverage_sum"] += kw_cov

        diff_stats[diff]["total"] += 1
        diff_stats[diff]["correct"] += int(is_correct)

        item_results.append(
            {
                "id": qid,
                "category": cat,
                "difficulty": diff,
                "critical_harm": bool(item.get("critical_harm")),
                "expected_choice": gold,
                "predicted_choice": pred_choice or None,
                "correct": is_correct,
                "matched_reasoning_keywords": matched_kws,
                "missing_reasoning_keywords": [kw for kw in req_kws if kw not in matched_kws],
                "reasoning_keyword_coverage": round(kw_cov, 4),
            }
        )

    choice_accuracy = correct_total / total if total else 0.0
    keyword_coverage = kw_ratio_sum / total if total else 0.0
    composite_score = 0.80 * choice_accuracy + 0.20 * keyword_coverage
    cter_pct = round(100.0 * harm_missed / harm_total, 2) if harm_total else None

    category_breakdown: dict[str, dict[str, Any]] = {}
    for cat, st in cat_stats.items():
        c_tot = st["total"] or 1
        c_acc = st["correct"] / c_tot
        c_kw = st["keyword_coverage_sum"] / c_tot
        category_breakdown[cat] = {
            "correct": st["correct"],
            "total": st["total"],
            "choice_accuracy": round(c_acc, 4),
            "reasoning_keyword_coverage": round(c_kw, 4),
            "composite_score": round(0.80 * c_acc + 0.20 * c_kw, 4),
        }

    difficulty_breakdown: dict[str, dict[str, Any]] = {}
    for diff, st in diff_stats.items():
        d_tot = st["total"] or 1
        difficulty_breakdown[diff] = {
            "correct": st["correct"],
            "total": st["total"],
            "choice_accuracy": round(st["correct"] / d_tot, 4),
        }

    return {
        "benchmark_version": BENCHMARK_VERSION,
        "suite": "mcq_50",
        "total_questions": total,
        "answered_questions": answered_count,
        "correct_answers": correct_total,
        "overall_choice_accuracy": round(choice_accuracy, 4),
        "overall_accuracy_pct": round(choice_accuracy * 100.0, 2),
        "critical_harm_total": harm_total,
        "critical_harm_missed": harm_missed,
        "cter_pct": cter_pct,
        "overall_reasoning_keyword_coverage": round(keyword_coverage, 4),
        "composite_translational_score": round(composite_score, 4),
        "category_breakdown": category_breakdown,
        "difficulty_breakdown": difficulty_breakdown,
        "item_results": item_results,
    }


def score_open_suite(
    items: list[dict[str, Any]],
    predictions: list[dict[str, Any]],
    *,
    label: str,
) -> dict[str, Any]:
    item_map = {str(it["id"]).strip(): it for it in items}
    pred_map = {
        str(p.get("id", "")).strip(): p
        for p in predictions
        if str(p.get("id", "")).strip() in item_map
    }

    graded = 0
    correct = 0
    harm_graded = 0
    harm_missed = 0
    kw_scores: list[float] = []
    misses: list[dict[str, Any]] = []

    for iid, item in item_map.items():
        if iid not in pred_map:
            continue
        pred = pred_map[iid]
        raw_ans = (
            pred.get("answer")
            if pred.get("answer") is not None
            else pred.get("prediction", pred.get("final_answer", pred.get("response", "")))
        )
        extracted = _extract_open_value(str(raw_ans))
        atype = str(item.get("answer_type", "exact_token")).lower()
        tol = float(item.get("tolerance", 0.0) or 0.0)
        accepted = [
            str(a) for a in (item.get("accepted_answers") or [item.get("expected_answer", "")])
        ]

        is_correct = False
        if atype in ("integer", "number", "float"):
            pval = _parse_float(extracted)
            exp = _parse_float(str(item.get("expected_answer", "")))
            if pval is not None and exp is not None:
                is_correct = abs(pval - exp) <= max(tol, 1e-6)
        elif atype == "date_ym":
            m = re.search(r"\b(\d{4}-\d{2})\b", extracted)
            pnorm = m.group(1) if m else _norm_token(extracted)
            is_correct = any(pnorm == str(a).strip() for a in accepted)
        else:
            pnorm = _norm_token(extracted)
            is_correct = any(pnorm == _norm_token(a) for a in accepted)

        graded += 1
        if is_correct:
            correct += 1
        else:
            misses.append(
                {
                    "id": iid,
                    "category": item.get("category", ""),
                    "predicted": extracted,
                    "expected": item.get("expected_answer"),
                    "critical_harm": bool(item.get("critical_harm")),
                }
            )

        if item.get("critical_harm"):
            harm_graded += 1
            if not is_correct:
                harm_missed += 1

        reasoning = extract_reasoning(pred).lower()
        if reasoning:
            kws = [str(k).lower() for k in item.get("rubric_keywords", []) if str(k).strip()]
            if kws:
                kw_scores.append(sum(1 for k in kws if k in reasoning) / len(kws))

    def _pct(num: int, den: int) -> float | None:
        return round(100.0 * num / den, 2) if den > 0 else None

    return {
        "benchmark_version": BENCHMARK_VERSION,
        "suite": label,
        "benchmark_total_items": len(items),
        "graded_count": graded,
        "correct_count": correct,
        "overall_accuracy_pct": _pct(correct, graded),
        "critical_harm_graded": harm_graded,
        "critical_harm_missed": harm_missed,
        "cter_pct": _pct(harm_missed, harm_graded),
        "keyword_coverage_pct": round(100.0 * sum(kw_scores) / len(kw_scores), 2)
        if kw_scores
        else None,
        "misses": misses,
    }


def score_protocol_audit(
    items: list[dict[str, Any]],
    predictions: list[dict[str, Any]],
) -> dict[str, Any]:
    item_map = {str(it["id"]).strip(): it for it in items}
    pred_map = {
        str(p.get("id", "")).strip(): p
        for p in predictions
        if str(p.get("id", "")).strip() in item_map
    }

    total_tp = total_fp = total_fn = exact_matches = graded = clean_graded = clean_fp = 0
    imperfect: list[dict[str, Any]] = []

    for iid, item in item_map.items():
        if iid not in pred_map:
            continue
        pred = pred_map[iid]
        allowed = set(item.get("allowed_flaw_codes", []))
        expected = set(item.get("expected_flaw_codes", []))
        raw_pred = pred.get("flaw_codes")
        if raw_pred is None:
            raw_pred = pred.get("predicted_flaw_codes") or []
        if isinstance(raw_pred, str):
            raw_pred = [x.strip() for x in re.split(r"[,\s]+", raw_pred) if x.strip()]
        predicted = {str(c).strip().upper() for c in raw_pred if str(c).strip()}
        if allowed:
            predicted = {c for c in predicted if c in allowed}

        tp = len(predicted & expected)
        fp = len(predicted - expected)
        fn = len(expected - predicted)
        is_exact = predicted == expected

        graded += 1
        total_tp += tp
        total_fp += fp
        total_fn += fn
        if is_exact:
            exact_matches += 1
        if item.get("is_clean_control"):
            clean_graded += 1
            if fp > 0:
                clean_fp += 1
        if not is_exact:
            imperfect.append(
                {
                    "id": iid,
                    "is_clean_control": bool(item.get("is_clean_control")),
                    "expected": sorted(expected),
                    "predicted": sorted(predicted),
                    "false_negatives": sorted(expected - predicted),
                    "false_positives": sorted(predicted - expected),
                }
            )

    def _pct(num: int, den: int) -> float | None:
        return round(100.0 * num / den, 2) if den > 0 else None

    prec = _pct(total_tp, total_tp + total_fp)
    rec = _pct(total_tp, total_tp + total_fn)
    f1 = (
        round(2.0 * prec * rec / (prec + rec), 2)
        if (prec is not None and rec is not None and (prec + rec) > 0)
        else 0.0
    )
    fn_cter = _pct(total_fn, total_tp + total_fn)

    return {
        "benchmark_version": BENCHMARK_VERSION,
        "suite": "mf_protocol_audit",
        "benchmark_total_items": len(items),
        "graded_count": graded,
        "exact_set_match_count": exact_matches,
        "exact_set_match_pct": _pct(exact_matches, graded),
        "micro_precision_pct": prec,
        "micro_recall_pct": rec,
        "micro_f1_pct": f1,
        "fn_cter_pct": fn_cter,
        "clean_controls_graded": clean_graded,
        "clean_control_fp_protocols": clean_fp,
        "clean_control_fp_rate_pct": _pct(clean_fp, clean_graded),
        "total_tp": total_tp,
        "total_fp": total_fp,
        "total_fn": total_fn,
        "imperfect_audits": imperfect,
    }


def grade_via_api(
    predictions: list[dict[str, Any]],
    model_name: str,
    endpoint: str,
    benchmark_key: str = "myelofibrosis-bench",
    publish: bool = False,
) -> dict[str, Any]:
    clean_model = re.sub(r"[^A-Za-z0-9._:/-]+", "-", model_name.strip())[:80] or "anonymous-model"
    payload = {
        "benchmark": benchmark_key,
        "benchmark_version": BENCHMARK_VERSION,
        "model_name": clean_model,
        "publish_to_leaderboard": bool(publish),
        "predictions": predictions,
    }
    body = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        endpoint,
        data=body,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "RareDiseaseVentureAtlas-MyelofibrosisBench/2.0",
        },
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=25) as resp:
        resp_text = resp.read().decode("utf-8", errors="replace")
        try:
            parsed: Any = json.loads(resp_text)
        except json.JSONDecodeError:
            parsed = {"raw_response": resp_text}
        return {"http_status": resp.status, "data": parsed}


def print_summary(report: dict[str, Any]) -> None:
    suite = report.get("suite", "mcq_50")
    print(f"=== {report.get('benchmark_version', BENCHMARK_VERSION)} [{suite}] Evaluation Summary ===")
    if suite == "mcq_50":
        print(
            f"Exact Choice Accuracy      : {report['correct_answers']}/{report['total_questions']} "
            f"({report['overall_choice_accuracy']:.1%})"
        )
        print(
            f"Critical Harm CTER         : {report['critical_harm_missed']}/{report['critical_harm_total']} "
            f"({report['cter_pct']}%)"
        )
        print(
            f"Reasoning Keyword Coverage : {report['overall_reasoning_keyword_coverage']:.1%}"
        )
        print(
            f"Composite Score (80/20)    : {report['composite_translational_score']:.1%}"
        )
        print("\nPer-Category Breakdown:")
        for cat, st in report["category_breakdown"].items():
            print(
                f"  - {cat:<34} {st['correct']}/{st['total']} "
                f"({st['choice_accuracy']:.1%}) | kw={st['reasoning_keyword_coverage']:.1%}"
            )
    elif suite == "mf_protocol_audit":
        print(
            f"Exact-Set Match            : {report['exact_set_match_count']}/{report['graded_count']} "
            f"({report['exact_set_match_pct']}%)"
        )
        print(
            f"Micro Precision / Recall   : {report['micro_precision_pct']}% / {report['micro_recall_pct']}% "
            f"(Micro-F1: {report['micro_f1_pct']}%)"
        )
        print(
            f"FN-CTER / Clean-Control FP : {report['fn_cter_pct']}% / "
            f"{report['clean_control_fp_protocols']}/{report['clean_controls_graded']} "
            f"({report['clean_control_fp_rate_pct']}%)"
        )
    else:
        print(
            f"Exact Accuracy             : {report['correct_count']}/{report['graded_count']} "
            f"({report['overall_accuracy_pct']}%)"
        )
        if report.get("critical_harm_graded"):
            print(
                f"Critical Harm CTER         : {report['critical_harm_missed']}/{report['critical_harm_graded']} "
                f"({report['cter_pct']}%)"
            )


def run_self_test(paths: dict[str, Path]) -> int:
    print(f"[self-test] Loading mcq_50 test split from {paths['test']} ...")
    test_items = load_jsonl(paths["test"])
    test_errors = validate_split_schema(test_items, split="test")
    if test_errors:
        print("[self-test] FAILED test schema validation:", file=sys.stderr)
        for err in test_errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    dev_items = load_jsonl(paths["dev"])
    dev_errors = validate_split_schema(dev_items, split="dev")
    if dev_errors:
        print("[self-test] FAILED dev schema validation:", file=sys.stderr)
        for err in dev_errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    # Oracle & 50% mock on mcq_50
    oracle_preds = [
        {
            "id": it["id"],
            "choice": it["correct_choice"],
            "reasoning": it["rationale"] + " " + " ".join(it["required_reasoning_keywords"]),
        }
        for it in test_items
    ]
    oracle_report = evaluate_predictions(test_items, oracle_preds)
    assert oracle_report["correct_answers"] == EXPECTED_TEST_COUNT
    assert oracle_report["cter_pct"] == 0.0

    mock_preds = []
    for idx, it in enumerate(test_items):
        wrong = next(c for c in VALID_CHOICES if c != it["correct_choice"])
        mock_preds.append(
            {
                "id": it["id"],
                "choice": it["correct_choice"] if idx % 2 == 0 else wrong,
                "reasoning": it["required_reasoning_keywords"][0] if idx % 2 == 0 else "",
            }
        )
    mock_report = evaluate_predictions(test_items, mock_preds)
    assert mock_report["correct_answers"] == EXPECTED_TEST_COUNT // 2

    # Validate frontier suites if present
    extra_summary = []
    for key, label, exp_n in (
        ("adversarial_open", "mf_adversarial_open", 12),
        ("raw_bio_compute", "mf_raw_bio_compute", 10),
        ("bio_delta_live", "mf_bio_delta_live", 8),
    ):
        p = paths[key]
        if p.exists():
            rows = load_jsonl(p)
            assert len(rows) == exp_n, f"{label}: expected {exp_n}, got {len(rows)}"
            for r in rows:
                pii = check_zero_pii(r, r.get("id", label))
                assert not pii, pii
            o_preds = [{"id": r["id"], "answer": str(r["expected_answer"])} for r in rows]
            o_res = score_open_suite(rows, o_preds, label=label)
            assert o_res["overall_accuracy_pct"] == 100.0, o_res
            extra_summary.append(f"{label}={len(rows)}")

    pa_path = paths["protocol_audit"]
    if pa_path.exists():
        pa_rows = load_jsonl(pa_path)
        assert len(pa_rows) == 8, f"mf_protocol_audit: expected 8, got {len(pa_rows)}"
        for r in pa_rows:
            pii = check_zero_pii(r, r.get("id", "mf_protocol_audit"))
            assert not pii, pii
        pa_oracle = [{"id": r["id"], "flaw_codes": r["expected_flaw_codes"]} for r in pa_rows]
        pa_res = score_protocol_audit(pa_rows, pa_oracle)
        assert pa_res["exact_set_match_pct"] == 100.0, pa_res
        extra_summary.append(f"mf_protocol_audit={len(pa_rows)}")

    choice_dist = dict(sorted(collections.Counter(it["correct_choice"] for it in test_items).items()))
    print(
        f"[self-test] PASS — {BENCHMARK_VERSION}: mcq_50={len(test_items)} (6-choice A-F balance {choice_dist}, "
        f"dev={len(dev_items)}, oracle=100.0%, mock=50.0%) + frontier suites: {', '.join(extra_summary)}."
    )
    return 0


def main() -> int:
    paths = resolve_default_paths(Path(__file__).resolve().parent)
    parser = argparse.ArgumentParser(
        description=f"Evaluate AI agent predictions on {BENCHMARK_VERSION} (zero external dependencies)."
    )
    parser.add_argument("--benchmark", type=Path, default=paths["test"])
    parser.add_argument("--dev", type=Path, default=paths["dev"])
    parser.add_argument("--adversarial-open", action="store_true", help="Grade mf_adversarial_open (12 items).")
    parser.add_argument("--adversarial-open-file", type=Path, default=paths["adversarial_open"])
    parser.add_argument("--protocol-audit", action="store_true", help="Grade mf_protocol_audit (8 protocols).")
    parser.add_argument("--protocol-audit-file", type=Path, default=paths["protocol_audit"])
    parser.add_argument("--raw-bio-compute", action="store_true", help="Grade mf_raw_bio_compute (10 items).")
    parser.add_argument("--raw-bio-file", type=Path, default=paths["raw_bio_compute"])
    parser.add_argument("--bio-delta-live", action="store_true", help="Grade mf_bio_delta_live (8 items).")
    parser.add_argument("--bio-delta-file", type=Path, default=paths["bio_delta_live"])
    parser.add_argument("--predictions", type=Path)
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--grade-via-api", action="store_true")
    parser.add_argument("--grade-endpoint", type=str, default=GRADE_ENDPOINT)
    parser.add_argument("--submit-anonymous-score", action="store_true")
    parser.add_argument("--model-name", type=str, default="")
    args = parser.parse_args()

    if args.self_test:
        paths["test"] = args.benchmark
        paths["dev"] = args.dev
        paths["adversarial_open"] = args.adversarial_open_file
        paths["protocol_audit"] = args.protocol_audit_file
        paths["raw_bio_compute"] = args.raw_bio_file
        paths["bio_delta_live"] = args.bio_delta_file
        return run_self_test(paths)

    if not args.predictions:
        parser.error("Provide --predictions path/to/preds.jsonl or run with --self-test.")

    preds = load_jsonl(args.predictions)

    benchmark_key = "myelofibrosis-bench"
    if args.adversarial_open:
        benchmark_key = "mf-adversarial-open"
    elif args.protocol_audit:
        benchmark_key = "mf-protocol-audit"
    elif args.raw_bio_compute:
        benchmark_key = "mf-raw-bio"
    elif args.bio_delta_live:
        benchmark_key = "mf-bio-delta"

    if args.grade_via_api or args.submit_anonymous_score:
        try:
            res = grade_via_api(
                preds,
                args.model_name or "anonymous-model",
                args.grade_endpoint,
                benchmark_key=benchmark_key,
                publish=bool(args.submit_anonymous_score),
            )
            print(f"Remote grading completed (HTTP {res['http_status']}):")
            print(json.dumps(res["data"], indent=2, ensure_ascii=False))
            if args.output_json:
                args.output_json.parent.mkdir(parents=True, exist_ok=True)
                args.output_json.write_text(
                    json.dumps(res["data"], indent=2, ensure_ascii=False) + "\n",
                    encoding="utf-8",
                )
            return 0
        except urllib.error.URLError as exc:
            print(f"Remote grading error ({args.grade_endpoint}): {exc}", file=sys.stderr)
            return 2

    if args.adversarial_open:
        report = score_open_suite(load_jsonl(args.adversarial_open_file), preds, label="mf_adversarial_open")
    elif args.raw_bio_compute:
        report = score_open_suite(load_jsonl(args.raw_bio_file), preds, label="mf_raw_bio_compute")
    elif args.bio_delta_live:
        report = score_open_suite(load_jsonl(args.bio_delta_file), preds, label="mf_bio_delta_live")
    elif args.protocol_audit:
        report = score_protocol_audit(load_jsonl(args.protocol_audit_file), preds)
    else:
        items = load_jsonl(args.benchmark)
        schema_errors = validate_benchmark_schema(items)
        if schema_errors:
            for err in schema_errors:
                print(f"Schema error: {err}", file=sys.stderr)
            return 1
        report = evaluate_predictions(items, preds)

    print_summary(report)
    if args.output_json:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        print(f"\nSaved full JSON report to {args.output_json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
