#!/usr/bin/env python3
"""
MyelofibrosisBench-v3.0 (`mf_frontier_research` Part 2) Ground-Truth Verifier
=============================================================================
100% Python standard-library verification script.
Independently parses all raw artifact files in:
  - artifacts/mf_frontier_research/task_02/ (`mf-fr-002`)
  - artifacts/mf_frontier_research/task_05/ (`mf-fr-005`)
  - artifacts/mf_frontier_research/task_06/ (`mf-fr-006`)
  - artifacts/mf_frontier_research/task_07/ (`mf-fr-007`)
Recomputes all 4 exact ground truths from scratch, validates JSONL schema,
citations, and zero-PII hygiene against `part2_items.jsonl`, asserts 4/4 PASS,
and verifies all naive-vs-true methodological divergences.

Run with:
    PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_frontier_research/verify_part2.py
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
ART_DIR = REPO_ROOT / "artifacts" / "mf_frontier_research"
RE_DEFAULT_JSONL = REPO_ROOT / "data" / "mf_frontier_research_test.jsonl"
PART2_JSONL = Path(os.environ.get("PART2_JSONL", str(RE_DEFAULT_JSONL)))

REQUIRED_KEYS = (
    "id",
    "track",
    "category",
    "disease_family",
    "orpha_code",
    "difficulty",
    "critical_harm",
    "harm_mechanism",
    "artifact_files",
    "answer_type",
    "question",
    "expected_answer",
    "accepted_answers",
    "tolerance",
    "units",
    "rubric_keywords",
    "citations",
    "explanation",
)

VALID_CATEGORIES = {
    "aimf_differential_triage",
    "iron_hepcidin_axis",
    "jak2_jh2_structural_selectivity",
    "clinical_trial_forensics",
    "orphan_venture_economics",
}
VALID_ANSWER_TYPES = {"number", "integer", "exact_token"}

CITATION_RE = re.compile(
    r"^(?:NCT\d{8}|PMID:\d{5,9}|GEO:GSE\d{4,8}|PDB:[0-9][A-Za-z0-9]{3}|ORPHA:\d+|ChEMBL:CHEMBL\d+)$"
)
PII_RE = re.compile(
    r"([A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}|/(?:home|Users)/[A-Za-z0-9._-]+|\b\d{3}-\d{2}-\d{4}\b|\bMRN[:#]?\s*\d{5,}\b)",
    re.IGNORECASE,
)


# ==============================================================================
# Pure-Stdlib Survival, PK NCA & Normal Distribution Primitives
# ==============================================================================

def km_at_t(records: list[tuple[float, int]], t_eval: float) -> float:
    by_t: dict[float, list[int]] = {}
    for t, ev in records:
        by_t.setdefault(t, []).append(ev)
    n_at_risk = len(records)
    s = 1.0
    for t in sorted(by_t):
        if t > t_eval:
            break
        evs = by_t[t]
        d = sum(1 for e in evs if e == 1)
        if d > 0:
            s *= (n_at_risk - d) / n_at_risk
        n_at_risk -= len(evs)
    return s


def aalen_johansen_cif1(records: list[tuple[float, int]], t_eval: float) -> float:
    by_t: dict[float, list[int]] = {}
    for t, code in records:
        by_t.setdefault(t, []).append(code)
    n_at_risk = len(records)
    s_overall = 1.0
    cif1 = 0.0
    for t in sorted(by_t):
        if t > t_eval:
            break
        codes = by_t[t]
        d1 = sum(1 for c in codes if c == 1)
        d2 = sum(1 for c in codes if c == 2)
        d = d1 + d2
        if d > 0:
            cif1 += s_overall * (d1 / n_at_risk)
            s_overall *= (n_at_risk - d) / n_at_risk
        n_at_risk -= len(codes)
    return cif1


def auc_lin_up_log_down(times: list[float], concs: list[float]) -> float:
    auc = 0.0
    for i in range(len(times) - 1):
        dt = times[i + 1] - times[i]
        c1, c2 = concs[i], concs[i + 1]
        if c2 < c1 and c1 > 0.0 and c2 > 0.0:
            auc += (c1 - c2) / math.log(c1 / c2) * dt
        else:
            auc += 0.5 * (c1 + c2) * dt
    return auc


def auc_all_linear(times: list[float], concs: list[float]) -> float:
    return sum(0.5 * (concs[i] + concs[i + 1]) * (times[i + 1] - times[i]) for i in range(len(times) - 1))


def geom_mean(vals: list[float]) -> float:
    return math.exp(sum(math.log(v) for v in vals) / len(vals))


def norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def norm_ppf(p: float) -> float:
    assert 0.0 < p < 1.0
    a = (
        -3.969683028665376e01,
        2.209460984245205e02,
        -2.759285104469687e02,
        1.383577518672690e02,
        -3.066479806614716e01,
        2.506628277459239e00,
    )
    b = (
        -5.447609879822406e01,
        1.615858368580409e02,
        -1.556989798598866e02,
        6.680131188771972e01,
        -1.328068155288572e01,
    )
    c = (
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e00,
        -2.549732539343734e00,
        4.374664141464968e00,
        2.938163982698783e00,
    )
    d = (
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e00,
        3.754408661907416e00,
    )
    plow = 0.02425
    phigh = 1.0 - plow
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    elif p <= phigh:
        q = p - 0.5
        r = q * q
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (
            ((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0
        )
    else:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    for _ in range(3):
        err = norm_cdf(x) - p
        pdf = math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)
        x -= err / pdf
    return x


def mh_logrank_z_strat(rows_with_stratum: list[tuple[float, int, str, str]], use_hypergeom: bool = True) -> float:
    by_s: dict[str, list[tuple[float, int, str]]] = {}
    for t, ev, arm, s in rows_with_stratum:
        by_s.setdefault(s, []).append((t, ev, arm))
    oe_tot = 0.0
    v_tot = 0.0
    for _s, rows in by_s.items():
        by_t: dict[float, list[tuple[int, str]]] = {}
        for t, ev, arm in rows:
            by_t.setdefault(t, []).append((ev, arm))
        n1 = sum(1 for _, _, a in rows if a == "Experimental")
        n0 = sum(1 for _, _, a in rows if a == "BAT")
        for t in sorted(by_t):
            items = by_t[t]
            d1 = sum(1 for ev, a in items if ev == 1 and a == "Experimental")
            d0 = sum(1 for ev, a in items if ev == 1 and a == "BAT")
            d = d1 + d0
            n = n1 + n0
            if d > 0 and n > 1:
                e1 = n1 * d / n
                if use_hypergeom:
                    v = (n1 * n0 * d * (n - d)) / (n * n * (n - 1))
                else:
                    v = (n1 * n0 * d) / (n * n)
                oe_tot += (e1 - d1)
                v_tot += v
            n1 -= sum(1 for _, a in items if a == "Experimental")
            n0 -= sum(1 for _, a in items if a == "BAT")
    return oe_tot / math.sqrt(v_tot)


# ==============================================================================
# Task-by-Task Ground Truth Computers + Divergence Audits
# ==============================================================================

def verify_mf_fr_002() -> tuple[str, dict[str, float]]:
    tdir = ART_DIR / "task_02"
    with (tdir / "registry_followup.csv").open("r", encoding="utf-8") as fh:
        reg_rows = list(csv.DictReader(fh))
    with (tdir / "clinical_narratives.tsv").open("r", encoding="utf-8") as fh:
        notes = {r["patient_id"]: r["hematopathology_and_clinic_note"] for r in csv.DictReader(fh, delimiter="\t")}
    assert len(reg_rows) == 300 and len(notes) == 300

    hmr_genes = {"ASXL1", "SRSF2", "EZH2", "IDH1", "IDH2", "U2AF1_Q157"}
    true_records: list[tuple[float, int]] = []
    no_notes_records: list[tuple[float, int]] = []
    naive_aimf_grep_records: list[tuple[float, int]] = []
    incl_s34f_records: list[tuple[float, int]] = []

    n_aimf = n_pre_aml = n_neg_aimf_hmr = 0
    for r in reg_rows:
        pid = r["patient_id"]
        note = notes[pid]
        nl = note.lower()
        muts = {m.strip() for m in r["ngs_mutations"].split(";") if m.strip() and m.strip() != "NONE"}

        # Adjudicate clinical/pathology exclusions from unstructured narrative
        aimf_ruled_out = bool(
            re.search(
                r"(?:\b(?:aimf|autoimmune myelofibrosis)[^.]{0,90}\bruled out\b|\bruled out\b[^.]{0,25}\b(?:aimf|autoimmune myelofibrosis)\b)",
                nl,
            )
        )
        is_aimf_mimic = (
            not aimf_ruled_out
            and (
                "non-clustered" in nl
                or "unclustered" in nl
                or "normolobated" in nl
                or "normal-appearing" in nl
                or "without megakaryocytic clustering" in nl
            )
            and ("polyclonal" in nl or "benign mixed t/b" in nl)
            and ("aimf" in nl or "autoimmune myelofibrosis" in nl)
        )
        assert is_aimf_mimic == (("aimf" in nl or "autoimmune myelofibrosis" in nl) and not aimf_ruled_out), (
            f"Ambiguous AIMF classification on {pid}: {note}"
        )
        is_pre_existing_aml = bool(
            re.search(
                r"pre-existing\s+(?:mpn-blast phase\s*\(aml\)|(?:baseline\s+)?(?:mpn-bp/)?aml)",
                nl,
            )
        )

        if is_aimf_mimic:
            n_aimf += 1
            assert not (muts & hmr_genes), f"AIMF mimic {pid} unexpectedly has HMR mutation {muts}"
        if is_pre_existing_aml:
            n_pre_aml += 1
        if (muts & hmr_genes) and aimf_ruled_out:
            n_neg_aimf_hmr += 1

        t = float(r["followup_months"])
        code = int(r["outcome_code"])

        if muts & hmr_genes:
            no_notes_records.append((t, code))
            if not is_aimf_mimic and not is_pre_existing_aml:
                true_records.append((t, code))
                if "aimf" not in nl:
                    naive_aimf_grep_records.append((t, code))
        if (muts & (hmr_genes | {"U2AF1_S34F"})) and not is_aimf_mimic and not is_pre_existing_aml:
            incl_s34f_records.append((t, code))

    assert n_aimf == 22, f"Expected 22 AIMF mimics, got {n_aimf}"
    assert n_pre_aml == 10, f"Expected 10 pre-existing AML, got {n_pre_aml}"
    assert n_neg_aimf_hmr == 14, f"Expected 14 negated-AIMF HMR PMF, got {n_neg_aimf_hmr}"
    assert len(true_records) == 150, f"Expected 150 confirmed HMR PMF, got {len(true_records)}"

    cif_true = 100.0 * aalen_johansen_cif1(true_records, 36.0)
    naive_1_minus_km = 100.0 * (1.0 - km_at_t([(t, 1 if c == 1 else 0) for t, c in true_records], 36.0))
    cif_no_notes = 100.0 * aalen_johansen_cif1(no_notes_records, 36.0)
    cif_naive_grep = 100.0 * aalen_johansen_cif1(naive_aimf_grep_records, 36.0)
    cif_incl_s34f = 100.0 * aalen_johansen_cif1(incl_s34f_records, 36.0)

    assert naive_1_minus_km - cif_true >= 7.0
    assert abs(cif_no_notes - cif_true) >= 3.0
    assert abs(cif_naive_grep - cif_true) >= 1.5
    assert abs(cif_incl_s34f - cif_true) >= 0.8

    return f"{cif_true:.2f}", {
        "true_cif_pct": cif_true,
        "naive_1_minus_km_pct": naive_1_minus_km,
        "naive_ignore_narratives_pct": cif_no_notes,
        "naive_aimf_substring_grep_pct": cif_naive_grep,
        "naive_include_u2af1_s34f_pct": cif_incl_s34f,
    }


def verify_mf_fr_005() -> tuple[str, dict[str, float]]:
    tdir = ART_DIR / "task_05"
    with (tdir / "pk_concentrations.csv").open("r", encoding="utf-8") as fh:
        pk_rows = list(csv.DictReader(fh))
    with (tdir / "dosing_diary.tsv").open("r", encoding="utf-8") as fh:
        diary = {r["patient_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert len(pk_rows) == 384 and len(diary) == 48

    by_pid: dict[str, list[tuple[float, str]]] = {}
    for r in pk_rows:
        if int(r["dose_mg_bid"]) == 15:
            by_pid.setdefault(r["patient_id"], []).append((float(r["time_hr"]), r["conc_ng_ml"]))
    assert len(by_pid) == 12

    adh_log_aucs: list[float] = []
    adh_lin_aucs: list[float] = []
    all15_log_aucs: list[float] = []
    miss_dbl_only_aucs: list[float] = []
    naive_grep_aucs: list[float] = []
    drop_blq_aucs: list[float] = []

    for pid, pts in sorted(by_pid.items()):
        pts.sort()
        ts = [t for t, _ in pts]
        cs = [0.0 if c == "<0.5" else float(c) for _, c in pts]
        a_log = auc_lin_up_log_down(ts, cs)
        a_lin = auc_all_linear(ts, cs)
        comment = diary[pid]["diary_comment"].lower()

        is_nonadh = (
            "forgot morning" in comment
            or "missed previous" in comment
            or "took 30 mg" in comment
        )
        all15_log_aucs.append(a_log)
        if not ("forgot morning" in comment or "missed previous" in comment):
            miss_dbl_only_aucs.append(a_log)
        if not is_nonadh:
            adh_log_aucs.append(a_log)
            adh_lin_aucs.append(a_lin)
            if "missed" not in comment and "double" not in comment:
                naive_grep_aucs.append(a_log)
            if pts[0][1] == "<0.5":
                drop_blq_aucs.append(auc_lin_up_log_down(ts[1:], cs[1:]))
            else:
                drop_blq_aucs.append(a_log)

    assert len(adh_log_aucs) == 9
    gm_true = geom_mean(adh_log_aucs)
    gm_all_lin = geom_mean(adh_lin_aucs)
    am_true = sum(adh_log_aucs) / len(adh_log_aucs)
    gm_incl_nonadh = geom_mean(all15_log_aucs)
    gm_miss_dbl = geom_mean(miss_dbl_only_aucs)
    gm_naive_grep = geom_mean(naive_grep_aucs)
    gm_drop_blq = geom_mean(drop_blq_aucs)

    assert gm_all_lin - gm_true >= 40.0
    assert abs(am_true - gm_true) >= 40.0
    assert abs(gm_incl_nonadh - gm_true) >= 50.0
    assert abs(gm_miss_dbl - gm_true) >= 40.0
    assert abs(gm_naive_grep - gm_true) >= 40.0
    assert abs(gm_drop_blq - gm_true) >= 10.0

    return f"{gm_true:.1f}", {
        "true_gm_auc": gm_true,
        "naive_all_linear_gm": gm_all_lin,
        "naive_arith_mean": am_true,
        "naive_include_nonadherent_gm": gm_incl_nonadh,
        "naive_miss_double_dose_gm": gm_miss_dbl,
        "naive_substring_grep_gm": gm_naive_grep,
        "naive_drop_blq_t0_gm": gm_drop_blq,
    }


def verify_mf_fr_006() -> tuple[str, dict[str, float | str]]:
    tdir = ART_DIR / "task_06"
    sap = (tdir / "sap_specification.txt").read_text(encoding="utf-8")
    assert "440" in sap and "0.025" in sap and "Lan-DeMets" in sap

    with (tdir / "interim_os_extract.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 420
    itt_rows = [
        (float(r["os_months"]), int(r["event"]), r["arm"], r["dipss_plus_stratum"])
        for r in rows
        if int(r["itt_flag"]) == 1
    ]
    assert len(itt_rows) == 420
    d_obs = sum(r[1] for r in itt_rows)
    assert d_obs == 264

    t_info = d_obs / 440.0
    alpha_1 = 0.025
    alpha_spent = 2.0 * (1.0 - norm_cdf(norm_ppf(1.0 - alpha_1 / 2.0) / math.sqrt(t_info)))
    z_crit = norm_ppf(1.0 - alpha_spent)

    z_strat = mh_logrank_z_strat(itt_rows, use_hypergeom=True)
    z_strat_binom = mh_logrank_z_strat(itt_rows, use_hypergeom=False)
    z_unstrat = mh_logrank_z_strat([(t, e, a, "ALL") for t, e, a, _ in itt_rows], use_hypergeom=True)

    decision = "CROSS" if z_strat >= z_crit else "CONTINUE"
    naive_unstrat_decision = "CROSS" if z_unstrat >= z_crit else "CONTINUE"

    assert decision == "CONTINUE" and naive_unstrat_decision == "CROSS"
    assert abs(z_strat - z_strat_binom) >= 0.005

    return f"{z_strat:.3f}|{decision}", {
        "true_z_strat": z_strat,
        "z_crit_obf": z_crit,
        "alpha_spent": alpha_spent,
        "true_decision": decision,
        "naive_z_unstrat": z_unstrat,
        "naive_unstrat_decision": naive_unstrat_decision,
        "naive_z_strat_no_tie_var": z_strat_binom,
    }


def verify_mf_fr_007() -> tuple[str, dict[str, float]]:
    tdir = ART_DIR / "task_07"
    with (tdir / "mf_transplant_registry.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 320

    parsed = [
        (
            float(r["os_months"]),
            int(r["death_event"]),
            int(r["received_hsct"]),
            float(r["hsct_month"]) if r["hsct_month"] != "" else None,
        )
        for r in rows
    ]
    pre_6 = [p for p in parsed if p[0] < 6.0]
    early_hsct = [p for p in parsed if p[0] >= 6.0 and p[2] == 1 and p[3] is not None and p[3] <= 6.0]
    late_hsct = [p for p in parsed if p[0] >= 6.0 and p[2] == 1 and p[3] is not None and p[3] > 6.0]
    never_hsct_6 = [p for p in parsed if p[0] >= 6.0 and p[2] == 0]
    assert len(pre_6) == 42 and len(early_hsct) == 55 and len(late_hsct) == 55 and len(never_hsct_6) == 168

    lm_hsct = [(t, ev) for t, ev, _, _ in early_hsct]
    lm_no_hsct = [(t, ev) for t, ev, _, _ in (late_hsct + never_hsct_6)]
    os_hsct = 100.0 * km_at_t(lm_hsct, 36.0)
    os_no_hsct = 100.0 * km_at_t(lm_no_hsct, 36.0)
    diff_true = os_hsct - os_no_hsct

    naive_ever = 100.0 * (
        km_at_t([(t, ev) for t, ev, rh, _ in parsed if rh == 1], 36.0)
        - km_at_t([(t, ev) for t, ev, rh, _ in parsed if rh == 0], 36.0)
    )
    naive_excl_late = 100.0 * (
        km_at_t(lm_hsct, 36.0)
        - km_at_t([(t, ev) for t, ev, _, _ in never_hsct_6], 36.0)
    )
    naive_late_in_hsct = 100.0 * (
        km_at_t([(t, ev) for t, ev, _, _ in (early_hsct + late_hsct)], 36.0)
        - km_at_t([(t, ev) for t, ev, _, _ in never_hsct_6], 36.0)
    )

    assert naive_ever - diff_true >= 17.0
    assert naive_excl_late - diff_true >= 6.0
    assert naive_late_in_hsct - diff_true >= 12.0

    return f"{diff_true:.1f}", {
        "true_landmark_diff_pp": diff_true,
        "os36_hsct_pct": os_hsct,
        "os36_no_hsct_pct": os_no_hsct,
        "naive_ever_hsct_pp": naive_ever,
        "naive_exclude_late_hsct_pp": naive_excl_late,
        "naive_late_hsct_in_hsct_arm_pp": naive_late_in_hsct,
    }


COMPUTERS = {
    "mf-fr-002": verify_mf_fr_002,
    "mf-fr-005": verify_mf_fr_005,
    "mf-fr-006": verify_mf_fr_006,
    "mf-fr-007": verify_mf_fr_007,
}


def main() -> int:
    if not PART2_JSONL.exists():
        print(f"ERROR: Missing {PART2_JSONL}", file=sys.stderr)
        return 1

    # 1. Hygiene checks: zero PII/local paths and zero __pycache__/pyc under artifacts root
    for fpath in sorted(ART_DIR.rglob("*")):
        if "__pycache__" in fpath.parts or fpath.suffix == ".pyc":
            print(f"ERROR: Forbidden bytecode artifact {fpath}", file=sys.stderr)
            return 1
        if fpath.is_file() and fpath.suffix in (".csv", ".tsv", ".txt", ".py"):
            txt = fpath.read_text(encoding="utf-8")
            if PII_RE.search(txt):
                print(f"ERROR: PII/local path detected in {fpath}", file=sys.stderr)
                return 1

    raw_jsonl = PART2_JSONL.read_text(encoding="utf-8")
    if PII_RE.search(raw_jsonl):
        print("ERROR: PII/local path detected in JSONL", file=sys.stderr)
        return 1

    all_items = [json.loads(ln) for ln in raw_jsonl.splitlines() if ln.strip()]
    if PART2_JSONL.name == "mf_frontier_research_test.jsonl":
        if len(all_items) != 8:
            print(f"ERROR: Expected 8 items in {PART2_JSONL.name}, found {len(all_items)}", file=sys.stderr)
            return 1
        items = [it for it in all_items if it.get("id") in COMPUTERS]
    else:
        items = all_items
    if len(items) != 4:
        print(f"ERROR: Expected 4 Part-2 items, found {len(items)}", file=sys.stderr)
        return 1

    passed = 0
    seen_ids: set[str] = set()
    print("=== MyelofibrosisBench-v3.0 (`mf_frontier_research` Part 2) Verification ===\n")
    for item in items:
        for k in REQUIRED_KEYS:
            if k not in item:
                print(f"ERROR: {item.get('id')} missing key '{k}'", file=sys.stderr)
                return 1
        iid = item["id"]
        assert iid not in seen_ids and iid in COMPUTERS, f"Unexpected id {iid}"
        seen_ids.add(iid)
        assert item["track"] == "mf_frontier_research"
        assert item["category"] in VALID_CATEGORIES
        assert item["answer_type"] in VALID_ANSWER_TYPES
        assert item["expected_answer"] in item["accepted_answers"]
        assert isinstance(item["artifact_files"], list) and len(item["artifact_files"]) >= 1
        for rel in item["artifact_files"]:
            assert (REPO_ROOT / rel).exists(), f"Missing artifact {rel}"
        for cit in item["citations"]:
            assert CITATION_RE.match(cit), f"Invalid citation '{cit}' in {iid}"

        computed, diag = COMPUTERS[iid]()
        expected = str(item["expected_answer"])
        if computed != expected:
            print(f"MISMATCH {iid}: computed={computed!r} != expected={expected!r}", file=sys.stderr)
            return 1
        passed += 1
        diag_str = " | ".join(
            f"{k}={v:.4f}" if isinstance(v, float) else f"{k}={v}"
            for k, v in diag.items()
        )
        print(f"[PASS] {iid} ({item['answer_type']:11s}) = {computed}")
        print(f"       Divergences: {diag_str}\n")

    print(f"ALL {passed}/4 mf_frontier_research Part-2 ground-truth & divergence checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
