#!/usr/bin/env python3
"""
MyelofibrosisBench (`mf_agentic_forensics`) Ground-Truth Verifier
==================================================================
100% Python standard-library verification script.
Independently parses all raw multi-file artifacts in
`artifacts/mf_agentic_forensics/task_01/`..`task_06/`, recomputes all 6 exact
ground-truth answers (`mf-af-001`..`mf-af-006`) from scratch, validates
JSONL schema, citations, PDB size budgets (< 280 KB), and zero-PII hygiene,
and asserts 6/6 exact match against `data/mf_agentic_forensics_test.jsonl`.

Run with:
    PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_agentic_forensics/verify_forensics.py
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
ART_DIR = REPO_ROOT / "artifacts" / "mf_agentic_forensics"
JSONL_PATH = REPO_ROOT / "data" / "mf_agentic_forensics_test.jsonl"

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


def compute_mf_af_001() -> str:
    tdir = ART_DIR / "task_01"
    with (tdir / "clinical_survival.csv").open("r", encoding="utf-8") as fh:
        surv_rows = list(csv.DictReader(fh))
    with (tdir / "central_pathology.csv").open("r", encoding="utf-8") as fh:
        path_by_id = {r["patient_id"]: r for r in csv.DictReader(fh)}
    ngs_by_id: dict[str, list[dict[str, str]]] = {}
    with (tdir / "myeloid_ngs_calls.tsv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ngs_by_id.setdefault(r["patient_id"], []).append(r)

    # 1. Deduplicate clinical records keeping latest final adjudication per patient_id
    dedup: dict[str, dict[str, str]] = {}
    for r in surv_rows:
        pid = r["patient_id"]
        if pid not in dedup or (r["record_date"], r["record_status"] == "final_adjudication") > (
            dedup[pid]["record_date"],
            dedup[pid]["record_status"] == "final_adjudication",
        ):
            dedup[pid] = r
    assert len(dedup) == 220

    # 2. Exclude reversible AIMF mimics (including incidental low-VAF DNMT3A/TET2 CHIP <5% without HMR)
    hmr_genes = {"ASXL1", "SRSF2", "U2AF1", "EZH2", "IDH1", "IDH2", "TP53", "RUNX1", "SETBP1"}
    clonal_pmf: list[tuple[float, int]] = []
    for pid, clin in dedup.items():
        path = path_by_id[pid]
        vars_list = ngs_by_id.get(pid, [])
        has_hmr = any(v["gene"] in hmr_genes and float(v["vaf_pct"]) >= 2.0 for v in vars_list)
        has_high_chip = any(
            v["gene"] in {"DNMT3A", "TET2"} and float(v["vaf_pct"]) >= 5.0 for v in vars_list
        )
        is_aimf = (
            path["mk_clustering"] == "non_clustered"
            and path["mk_morphology"] == "normolobated"
            and path["lymphoid_aggregates"] == "polyclonal_interstitial"
            and path["osteosclerosis"] == "absent"
            and float(clin["palpable_spleen_cm"]) == 0.0
            and (int(clin["ana_titer"]) >= 160 or int(clin["anti_dsdna_pos"]) == 1)
            and not has_hmr
            and not has_high_chip
        )
        if not is_aimf:
            clonal_pmf.append((float(clin["os_months"]), int(clin["os_event"])))

    assert len(clonal_pmf) == 185

    # 3. Lowest-time survival <= 0.50 Kaplan-Meier median
    clonal_pmf.sort(key=lambda x: (x[0], -x[1]))
    n = len(clonal_pmf)
    surv = 1.0
    i = 0
    while i < n:
        t = clonal_pmf[i][0]
        at_risk = n - i
        d = 0
        while i < n and clonal_pmf[i][0] == t:
            if clonal_pmf[i][1] == 1:
                d += 1
            i += 1
        if d > 0:
            surv *= (at_risk - d) / at_risk
            if surv <= 0.50:
                return f"{t:.1f}"
    raise AssertionError("KM median not reached")


def compute_mf_af_002() -> str:
    tdir = ART_DIR / "task_02"
    meta = (tdir / "assay_metadata.txt").read_text(encoding="utf-8")
    m_km = re.search(r"Km_ATP\(JH1\)\s*=\s*([0-9.]+)\s*uM", meta)
    m_atp = re.search(r"\[ATP\]\s*=\s*([0-9.]+)\s*uM", meta)
    assert m_km and m_atp
    km_jh1 = float(m_km.group(1))
    atp_cell = float(m_atp.group(1))
    atp_shift_jh1 = 1.0 + atp_cell / km_jh1

    with (tdir / "biochem_screen_raw.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 180

    by_cid: dict[str, list[dict[str, str]]] = {}
    for r in rows:
        by_cid.setdefault(r["compound_id"], []).append(r)
    assert len(by_cid) == 60

    best_cid = ""
    best_sel = -1.0
    for cid, reps in by_cid.items():
        if any(float(r["turbidity_nephelometry_ntu"]) > 50.0 for r in reps):
            continue
        unit = reps[0]["conc_unit"]
        mult = 1000.0 if unit == "uM" else 1.0
        ki_jh2_nm = sum(float(r["jak2_jh2_v617f_ki"]) * mult for r in reps) / len(reps)
        ki_jh1_nm = sum(float(r["jak2_jh1_wt_ki"]) * mult for r in reps) / len(reps)
        mw = float(reps[0]["mw_da"])
        ppb = float(reps[0]["ppb_pct"])
        cmax_ng_ml = float(reps[0]["total_cmax_ng_ml"])
        cmax_u_nm = (cmax_ng_ml / mw) * 1000.0 * (1.0 - ppb / 100.0)

        ic50_cell_jh2 = ki_jh2_nm
        ic50_cell_jh1 = ki_jh1_nm * atp_shift_jh1
        if (cmax_u_nm / ic50_cell_jh2) >= 5.0:
            sel = ic50_cell_jh1 / ic50_cell_jh2
            if sel > best_sel:
                best_sel = sel
                best_cid = cid
    assert best_cid
    return best_cid


def compute_mf_af_003() -> str:
    tdir = ART_DIR / "task_03"
    with (tdir / "site_mri_scanners.csv").open("r", encoding="utf-8") as fh:
        scale_map = {r["site_id"]: float(r["r2star_scale_vs_1_5t"]) for r in csv.DictReader(fh)}
    with (tdir / "iron_registry.csv").open("r", encoding="utf-8") as fh:
        reg = list(csv.DictReader(fh))
    with (tdir / "liver_renal_labs.csv").open("r", encoding="utf-8") as fh:
        labs = {r["patient_id"]: r for r in csv.DictReader(fh)}
    assert len(reg) == 180 and len(labs) == 180

    total_mg = 0
    for r in reg:
        l = labs[r["patient_id"]]
        r2_15t = float(r["mri_r2_star_s_inv"]) / scale_map[r["site_id"]]
        lic = 0.0254 * r2_15t + 0.202
        tsat = 100.0 * float(l["serum_iron_ug_dl"]) / float(l["tibc_ug_dl"])
        egfr = float(l["egfr_ml_min_1_73m2"])
        cp = l["child_pugh_class"]
        wt = float(l["weight_kg"])
        if lic >= 7.0 and tsat >= 70.0 and egfr >= 40.0 and cp != "C":
            assert not (40.0 <= egfr <= 60.0)
            mg_per_kg = 7.0 if cp == "B" else 14.0
            rounded = int(round((mg_per_kg * wt) / 90.0) * 90)
            total_mg += rounded
    return str(total_mg)


def compute_mf_af_004() -> str:
    tdir = ART_DIR / "task_04"
    with (tdir / "patients.csv").open("r", encoding="utf-8") as fh:
        patients = list(csv.DictReader(fh))
    with (tdir / "transfusions.csv").open("r", encoding="utf-8") as fh:
        tx_rows = list(csv.DictReader(fh))
    with (tdir / "hemoglobin_labs.csv").open("r", encoding="utf-8") as fh:
        hb_rows = list(csv.DictReader(fh))
    assert len(patients) == 90

    tx_by_p: dict[str, list[tuple[int, int]]] = {}
    for r in tx_rows:
        tx_by_p.setdefault(r["patient_id"], []).append((int(r["study_day"]), int(r["prbc_units"])))
    hb_by_p: dict[str, list[tuple[int, float]]] = {}
    for r in hb_rows:
        hb_by_p.setdefault(r["patient_id"], []).append((int(r["study_day"]), float(r["hb_g_dl"])))

    major_count = 0
    for p in patients:
        pid = p["patient_id"]
        sex = p["sex"]
        bhb = float(p["baseline_hb_g_dl"])
        txs = tx_by_p.get(pid, [])
        pre_units = sum(u for d, u in txs if -84 <= d <= -1)
        is_tda = pre_units >= 3
        hb_cut = 10.0 if sex == "F" else 11.0
        if not (is_tda or bhb < hb_cut):
            continue

        all_tx_days = [d for d, _u in txs]
        on_tx_days = sorted(d for d, _u in txs if d >= 1)
        clean_labs = sorted(
            (d, h)
            for d, h in hb_by_p.get(pid, [])
            if not any(0 <= (d - td) <= 14 for td in all_tx_days)
        )

        bounds = [0] + on_tx_days + [169]
        achieved = False
        for bi in range(len(bounds) - 1):
            w_lo = bounds[bi] + 1
            w_hi = bounds[bi + 1] - 1
            if (w_hi - w_lo) < 84:
                continue
            wl = [(d, h) for d, h in clean_labs if w_lo <= d <= w_hi]
            for i0 in range(len(wl)):
                for i1 in range(i0 + 1, len(wl)):
                    if (wl[i1][0] - wl[i0][0]) >= 84:
                        mean_hb = sum(h for _d, h in wl[i0 : i1 + 1]) / (i1 - i0 + 1)
                        if (mean_hb - bhb) >= 1.5:
                            achieved = True
                            break
                if achieved:
                    break
            if achieved:
                break
        if achieved:
            major_count += 1
    return str(major_count)


def compute_mf_af_005() -> str:
    tdir = ART_DIR / "task_05"
    with (tdir / "sample_manifest.csv").open("r", encoding="utf-8") as fh:
        manifest = list(csv.DictReader(fh))
    with (tdir / "serial_ngs_vaf.tsv").open("r", encoding="utf-8") as fh:
        ngs_by_sid = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert len(manifest) == 80

    count = 0
    for m in manifest:
        if m["baseline_snp_fingerprint"] != m["wk24_snp_fingerprint"]:
            continue
        b = ngs_by_sid[m["baseline_sample_id"]]
        w = ngs_by_sid[m["wk24_sample_id"]]
        drivers = [(g, float(b[g])) for g in ("jak2_vaf_pct", "calr_vaf_pct", "mpl_vaf_pct") if float(b[g]) > 0.0]
        if not drivers:
            continue
        dg, b_drv = drivers[0]
        w_drv = float(w[dg])
        if (b_drv - w_drv) / b_drv < 0.50:
            continue

        hr_expansion = False
        for hr in ("tp53_vaf_pct", "asxl1_vaf_pct"):
            bv = float(b[hr])
            wv = float(w[hr])
            if wv >= 5.0 and (bv == 0.0 or (wv / bv) >= 2.0):
                hr_expansion = True
                break
        if not hr_expansion:
            count += 1
    return str(count)


def compute_mf_af_006() -> str:
    tdir = ART_DIR / "task_06"
    prot_atoms: list[tuple[str, str, int, float, float, float]] = []
    with (tdir / "4FVR_chainA.pdb").open("r", encoding="utf-8") as fh:
        for ln in fh:
            if ln[:6].strip() == "ATOM":
                prot_atoms.append(
                    (
                        ln[12:16].strip(),
                        ln[17:20].strip(),
                        int(ln[22:26].strip()),
                        float(ln[30:38]),
                        float(ln[38:46]),
                        float(ln[46:54]),
                    )
                )
    ring_names = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}
    ring = [a for a in prot_atoms if a[2] == 617 and a[1] == "PHE" and a[0] in ring_names]
    assert len(ring) == 6
    phe_centroid = (
        sum(a[3] for a in ring) / 6.0,
        sum(a[4] for a in ring) / 6.0,
        sum(a[5] for a in ring) / 6.0,
    )

    with (tdir / "ligands_docking_poses.tsv").open("r", encoding="utf-8") as fh:
        poses = list(csv.DictReader(fh, delimiter="\t"))
    assert len(poses) == 25

    best_id = ""
    best_dg = float("inf")
    for p in poses:
        pts = [tuple(float(v) for v in tok.split(",")) for tok in p["heavy_atom_coords"].split(";")]
        lig_centroid = (
            sum(pt[0] for pt in pts) / len(pts),
            sum(pt[1] for pt in pts) / len(pts),
            sum(pt[2] for pt in pts) / len(pts),
        )
        if math.dist(lig_centroid, phe_centroid) > 6.5:
            continue
        d_min = min(math.dist(pt, (a[3], a[4], a[5])) for pt in pts for a in prot_atoms)
        if d_min < 2.2:
            continue
        dg = float(p["delta_g_kcal_mol"])
        if dg < best_dg:
            best_dg = dg
            best_id = p["pose_id"]
    assert best_id
    return best_id


COMPUTERS = {
    "mf-af-001": compute_mf_af_001,
    "mf-af-002": compute_mf_af_002,
    "mf-af-003": compute_mf_af_003,
    "mf-af-004": compute_mf_af_004,
    "mf-af-005": compute_mf_af_005,
    "mf-af-006": compute_mf_af_006,
}


def main() -> int:
    if not JSONL_PATH.exists():
        print(f"ERROR: Missing {JSONL_PATH}", file=sys.stderr)
        return 1

    # 1. Check PDB size budgets (< 280 KB each) and zero PII across all task_01..task_06 files
    for pdb_name in ("4FVR_chainA.pdb", "4FVQ_chainA.pdb", "8BAK_chainA.pdb"):
        p = ART_DIR / "task_06" / pdb_name
        if not p.exists():
            print(f"ERROR: Missing PDB {p}", file=sys.stderr)
            return 1
        sz = p.stat().st_size
        if sz >= MAX_PDB_BYTES:
            print(f"ERROR: PDB {pdb_name} exceeds 280 KB ({sz} bytes)", file=sys.stderr)
            return 1

    for fpath in sorted(ART_DIR.rglob("*")):
        if fpath.is_file() and fpath.suffix in (".csv", ".tsv", ".pdb", ".txt", ".py"):
            txt = fpath.read_text(encoding="utf-8")
            if PII_RE.search(txt):
                print(f"ERROR: PII pattern detected in {fpath}", file=sys.stderr)
                return 1

    # 2. Load and validate JSONL schema + exact 6/6 ground-truth match
    raw_jsonl = JSONL_PATH.read_text(encoding="utf-8")
    if PII_RE.search(raw_jsonl):
        print("ERROR: PII pattern detected in mf_agentic_forensics_test.jsonl", file=sys.stderr)
        return 1

    items = [json.loads(ln) for ln in raw_jsonl.splitlines() if ln.strip()]
    if len(items) != 6:
        print(f"ERROR: Expected 6 items, found {len(items)}", file=sys.stderr)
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
        assert item["track"] == "mf_agentic_forensics"
        assert item["category"] in VALID_CATEGORIES, f"Bad category {item['category']}"
        assert item["answer_type"] in VALID_ANSWER_TYPES, f"Bad answer_type {item['answer_type']}"
        assert item["expected_answer"] in item["accepted_answers"], f"expected_answer not in accepted_answers for {iid}"
        assert isinstance(item["artifact_files"], list) and len(item["artifact_files"]) >= 2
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

    print(f"\nALL {matched}/6 mf_agentic_forensics ground-truth checks PASSED (schema + citations + <280KB PDBs + zero PII).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
