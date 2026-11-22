#!/usr/bin/env python3
"""
MyelofibrosisBench-v2.0 Track (`mf_raw_bio_compute`) Ground-Truth Verifier
==========================================================================
100% Python standard-library verification script.
Reads every raw artifact file in `artifacts/mf_raw_bio_compute/`, independently
computes all 10 ground-truth answers (`mf-rbc-001`..`mf-rbc-010`), validates
JSONL schema, citations, PDB size budgets (< 280 KB), and zero-PII hygiene,
and asserts 10/10 exact match against `data/mf_raw_bio_compute_test.jsonl`.

Run with:
    PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_raw_bio_compute/verify_ground_truth.py
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
ART_DIR = REPO_ROOT / "artifacts" / "mf_raw_bio_compute"
JSONL_PATH = REPO_ROOT / "data" / "mf_raw_bio_compute_test.jsonl"

MAX_PDB_BYTES = 280 * 1024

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


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as fh:
        for ln in fh:
            rec = ln[:6].strip()
            if rec in ("ATOM", "HETATM"):
                atoms.append(
                    {
                        "rec": rec,
                        "atom": ln[12:16].strip(),
                        "alt": ln[16:17].strip(),
                        "resname": ln[17:20].strip(),
                        "chain": ln[21:22].strip(),
                        "resseq": int(ln[22:26].strip()),
                        "x": float(ln[30:38]),
                        "y": float(ln[38:46]),
                        "z": float(ln[46:54]),
                        "elem": ln[76:78].strip(),
                    }
                )
    return atoms


def euclid(a: dict[str, Any], b: dict[str, Any]) -> float:
    return math.sqrt(
        (a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2
    )


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for regularized incomplete beta function (Lentz's method)."""
    maxit = 200
    eps = 3e-15
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b) in pure Python stdlib."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def welch_ttest(x: list[float], y: list[float]) -> tuple[float, float, float, float]:
    n1, n2 = len(x), len(y)
    m1 = sum(x) / n1
    m2 = sum(y) / n2
    v1 = sum((xi - m1) ** 2 for xi in x) / (n1 - 1)
    v2 = sum((yi - m2) ** 2 for yi in y) / (n2 - 1)
    se2 = v1 / n1 + v2 / n2
    t_stat = (m1 - m2) / math.sqrt(se2)
    df = (se2 ** 2) / (((v1 / n1) ** 2) / (n1 - 1) + ((v2 / n2) ** 2) / (n2 - 1))
    pval = betainc(df / 2.0, 0.5, df / (df + t_stat * t_stat))
    return m1 - m2, t_stat, df, pval


def compute_mf_rbc_001() -> str:
    atoms = parse_pdb_atoms(ART_DIR / "4FVR_chainA.pdb")
    ring = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}
    phe617 = [
        a for a in atoms
        if a["rec"] == "ATOM" and a["chain"] == "A" and a["resseq"] == 617 and a["resname"] == "PHE" and a["atom"] in ring
    ]
    phe595 = [
        a for a in atoms
        if a["rec"] == "ATOM" and a["chain"] == "A" and a["resseq"] == 595 and a["resname"] == "PHE" and a["atom"] in ring
    ]
    assert len(phe617) == 6 and len(phe595) == 6
    d_min = min(euclid(a, b) for a in phe617 for b in phe595)
    return f"{d_min:.2f}"


def compute_mf_rbc_002() -> str:
    a_fvr = parse_pdb_atoms(ART_DIR / "4FVR_chainA.pdb")
    a_fvq = parse_pdb_atoms(ART_DIR / "4FVQ_chainA.pdb")

    def ca(atoms: list[dict[str, Any]], resseq: int) -> dict[str, Any]:
        matches = [
            a for a in atoms
            if a["rec"] == "ATOM" and a["chain"] == "A" and a["resseq"] == resseq and a["atom"] == "CA"
        ]
        assert len(matches) == 1
        return matches[0]

    d_fvr = euclid(ca(a_fvr, 617), ca(a_fvr, 595))
    d_fvq = euclid(ca(a_fvq, 617), ca(a_fvq, 595))
    return f"{(d_fvr - d_fvq):.2f}"


def compute_mf_rbc_003() -> str:
    atoms = parse_pdb_atoms(ART_DIR / "3KRR_chainA.pdb")
    dqx = [
        a for a in atoms
        if a["rec"] == "HETATM" and a["chain"] == "A" and a["resname"] == "DQX" and a["resseq"] == 1 and a["elem"] != "H"
    ]
    leu932 = [
        a for a in atoms
        if a["rec"] == "ATOM" and a["chain"] == "A" and a["resseq"] == 932 and a["resname"] == "LEU" and a["elem"] != "H"
    ]
    assert len(dqx) == 36 and len(leu932) == 8
    d_min = min(euclid(a, b) for a in dqx for b in leu932)
    return f"{d_min:.2f}"


def compute_mf_rbc_004() -> str:
    atoms = parse_pdb_atoms(ART_DIR / "8BAK_chainA.pdb")
    ad5 = [
        a for a in atoms
        if a["rec"] == "HETATM" and a["chain"] == "A" and a["resname"] == "AD5" and a["resseq"] == 906 and a["elem"] != "H"
    ]
    lys581 = [
        a for a in atoms
        if a["rec"] == "ATOM" and a["chain"] == "A" and a["resseq"] == 581 and a["resname"] == "LYS" and a["elem"] != "H"
    ]
    assert len(ad5) == 29 and len(lys581) == 9
    d_min = min(euclid(a, b) for a in ad5 for b in lys581)
    return f"{d_min:.2f}"


def compute_mf_rbc_005() -> str:
    with (ART_DIR / "mf_survival_2to1.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 210
    event_times = sorted({float(r["time_months"]) for r in rows if int(r["event"]) == 1})
    sum_oe1 = 0.0
    sum_oe2 = 0.0
    sum_v = 0.0
    for t in event_times:
        n1 = sum(1 for r in rows if r["arm"] == "treatment" and float(r["time_months"]) >= t)
        n2 = sum(1 for r in rows if r["arm"] == "control" and float(r["time_months"]) >= t)
        n = n1 + n2
        d1 = sum(1 for r in rows if r["arm"] == "treatment" and int(r["event"]) == 1 and float(r["time_months"]) == t)
        d2 = sum(1 for r in rows if r["arm"] == "control" and int(r["event"]) == 1 and float(r["time_months"]) == t)
        d = d1 + d2
        e1 = n1 * d / n
        e2 = n2 * d / n
        v = (n1 * n2 * d * (n - d)) / (n * n * (n - 1)) if n > 1 else 0.0
        sum_oe1 += d1 - e1
        sum_oe2 += d2 - e2
        sum_v += v
    chi2_1 = (sum_oe1 ** 2) / sum_v
    chi2_2 = (sum_oe2 ** 2) / sum_v
    assert abs(chi2_1 - chi2_2) < 1e-10
    return f"{chi2_1:.2f}"


def compute_mf_rbc_006() -> str:
    with (ART_DIR / "mf_aimf_triage_cohort.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 140
    count = 0
    for r in rows:
        is_aimf = (
            (int(r["ana_titer"]) >= 160 or int(r["dat_positive"]) == 1)
            and float(r["spleen_cm"]) <= 13.0
            and r["mk_clustering"] == "non_clustered"
            and int(r["asxl1_mut"]) == 0
            and int(r["srsf2_mut"]) == 0
            and int(r["u2af1_mut"]) == 0
            and int(r["ezh2_mut"]) == 0
            and int(r["idh1_mut"]) == 0
            and int(r["idh2_mut"]) == 0
            and float(r["dnmt3a_vaf_pct"]) < 5.0
            and float(r["tet2_vaf_pct"]) < 5.0
        )
        if is_aimf and r["prescribed_arm"] in ("pan_jaki", "allo_hsct"):
            count += 1
    return str(count)


def compute_mf_rbc_007() -> str:
    with (ART_DIR / "mf_aimf_rnaseq_log2cpm.tsv").open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames is not None
        pmf_cols = [c for c in reader.fieldnames if c.startswith("JAK2_PMF_")]
        aimf_cols = [c for c in reader.fieldnames if c.startswith("AIMF_")]
        assert len(pmf_cols) == 10 and len(aimf_cols) == 10
        rows = list(reader)
    assert len(rows) == 45
    candidates: list[tuple[float, str]] = []
    for r in rows:
        x = [float(r[c]) for c in pmf_cols]
        y = [float(r[c]) for c in aimf_cols]
        diff, _t, _df, pval = welch_ttest(x, y)
        if diff >= 1.5:
            candidates.append((pval, r["gene_symbol"]))
    candidates.sort()
    assert len(candidates) >= 2
    assert candidates[1][0] / candidates[0][0] > 1000.0
    return candidates[0][1]


def compute_mf_rbc_008() -> str:
    with (ART_DIR / "mf_iron_hepcidin_cohort.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 100
    count = 0
    for r in rows:
        assert float(r["hb_g_dl"]) < 10.0
        is_fia = (
            float(r["tsat_pct"]) < 20.0
            and float(r["ferritin_ng_ml"]) >= 500.0
            and float(r["hepcidin_ng_ml"]) >= 45.0
            and float(r["mri_lic_mg_g"]) < 7.0
        )
        if is_fia and r["prescribed_therapy"] in ("iron_chelation", "hepcidin_mimetic"):
            count += 1
    return str(count)


def compute_mf_rbc_009() -> str:
    with (ART_DIR / "mf_vaf_longitudinal.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 60
    jh2 = [r for r in rows if r["arm"] == "jh2_selective"]
    assert len(jh2) == 30
    xs = [100.0 * (float(r["vaf_baseline"]) - float(r["vaf_wk24"])) / float(r["vaf_baseline"]) for r in jh2]
    ys = [-float(r["svr_pct_change"]) for r in jh2]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    r_val = num / den
    return f"{r_val:.3f}"


def compute_mf_rbc_010() -> str:
    with (ART_DIR / "mf_iwg_mrt_adjudication.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 75
    count = 0
    for r in rows:
        bsp = float(r["baseline_spleen_cm"])
        wsp = float(r["wk24_spleen_cm"])
        bhb = float(r["baseline_hb_g_dl"])
        whb = float(r["wk24_hb_g_dl"])
        hwk = int(r["hb_response_weeks"])
        btd = int(r["baseline_rbc_td"])
        tiwk = int(r["rbc_ti_weeks"])
        bbl = float(r["baseline_blasts_pct"])
        wbl = float(r["wk24_blasts_pct"])
        spleen_ci = (5.0 <= bsp <= 10.0 and wsp == 0.0) or (
            bsp > 10.0 and ((bsp - wsp) / bsp) >= 0.50
        )
        anemia_ci = (
            btd == 0 and bhb < 10.0 and (whb - bhb) >= 2.0 and hwk >= 12
        ) or (
            btd == 1 and tiwk >= 12
        )
        no_blast_prog = wbl < 20.0 and wbl <= bbl
        if (spleen_ci or anemia_ci) and no_blast_prog:
            count += 1
    return str(count)


COMPUTERS = {
    "mf-rbc-001": compute_mf_rbc_001,
    "mf-rbc-002": compute_mf_rbc_002,
    "mf-rbc-003": compute_mf_rbc_003,
    "mf-rbc-004": compute_mf_rbc_004,
    "mf-rbc-005": compute_mf_rbc_005,
    "mf-rbc-006": compute_mf_rbc_006,
    "mf-rbc-007": compute_mf_rbc_007,
    "mf-rbc-008": compute_mf_rbc_008,
    "mf-rbc-009": compute_mf_rbc_009,
    "mf-rbc-010": compute_mf_rbc_010,
}


def main() -> int:
    if not JSONL_PATH.exists():
        print(f"ERROR: Missing {JSONL_PATH}", file=sys.stderr)
        return 1

    # 1. Check PDB size budgets (< 280 KB each) and zero PII across all artifacts
    for pdb_name in ("4FVR_chainA.pdb", "4FVQ_chainA.pdb", "3KRR_chainA.pdb", "8BAK_chainA.pdb"):
        p = ART_DIR / pdb_name
        if not p.exists():
            print(f"ERROR: Missing PDB {p}", file=sys.stderr)
            return 1
        sz = p.stat().st_size
        if sz >= MAX_PDB_BYTES:
            print(f"ERROR: PDB {pdb_name} exceeds 280 KB ({sz} bytes)", file=sys.stderr)
            return 1

    for fpath in sorted(ART_DIR.iterdir()):
        if fpath.is_file() and fpath.suffix in (".csv", ".tsv", ".pdb"):
            txt = fpath.read_text(encoding="utf-8")
            if PII_RE.search(txt):
                print(f"ERROR: PII pattern detected in {fpath.name}", file=sys.stderr)
                return 1

    # 2. Load and validate JSONL schema + exact 10/10 ground-truth match
    items: list[dict[str, Any]] = []
    raw_jsonl = JSONL_PATH.read_text(encoding="utf-8")
    if PII_RE.search(raw_jsonl):
        print("ERROR: PII pattern detected in mf_raw_bio_compute_test.jsonl", file=sys.stderr)
        return 1

    for ln in raw_jsonl.splitlines():
        if ln.strip():
            items.append(json.loads(ln))

    if len(items) != 10:
        print(f"ERROR: Expected 10 items, found {len(items)}", file=sys.stderr)
        return 1

    matched = 0
    seen_ids: set[str] = set()
    for item in items:
        for k in REQUIRED_KEYS:
            if k not in item:
                print(f"ERROR: {item.get('id')} missing key '{k}'", file=sys.stderr)
                return 1
        iid = item["id"]
        assert iid not in seen_ids, f"Duplicate ID {iid}"
        seen_ids.add(iid)
        assert item["track"] == "mf_raw_bio_compute"
        assert item["category"] in VALID_CATEGORIES, f"Bad category {item['category']}"
        assert item["answer_type"] in VALID_ANSWER_TYPES, f"Bad answer_type {item['answer_type']}"
        assert item["expected_answer"] in item["accepted_answers"], f"expected_answer not in accepted_answers for {iid}"
        assert isinstance(item["artifact_files"], list) and len(item["artifact_files"]) >= 1
        for rel in item["artifact_files"]:
            assert (REPO_ROOT / rel).exists(), f"Missing artifact {rel}"
        for cit in item["citations"]:
            assert CITATION_RE.match(cit), f"Invalid citation '{cit}' in {iid}"

        computed = COMPUTERS[iid]()
        expected = str(item["expected_answer"])
        if computed != expected:
            print(f"MISMATCH {iid}: computed={computed!r} != expected={expected!r}", file=sys.stderr)
            return 1
        matched += 1
        print(f"[PASS] {iid} ({item['answer_type']:11s}) = {computed}")

    print(f"\nALL {matched}/10 mf_raw_bio_compute ground-truth checks PASSED (schema + citations + <280KB PDBs + zero PII).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
