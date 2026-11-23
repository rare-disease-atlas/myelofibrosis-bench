#!/usr/bin/env python3
"""
MyelofibrosisBench-v3.0 (`mf_frontier_research`) Part-1 Ground-Truth Verifier
=============================================================================
100% Python standard-library verification script for:
  - `mf-fr-001` (`task_01/`): Real RCSB `4FVP` WT vs `4FVR` V617F JH2 Kabsch C-lobe (680-800) alignment
  - `mf-fr-003` (`task_03/`): Multi-center batch-confounded PMF vs AIMF transcriptomics + XIST/RPS4Y1 QC
  - `mf-fr-004` (`task_04/`): 9p CN-LOH + 17p LOH + purity + strand-bias deconvolution to exact CCF
  - `mf-fr-008` (`task_08/`): Real RCSB `3KRR` DFG-in vs `3UGC` DFG-out JH1 Kabsch + NVP-BBT594 contacts

Asserts 4/4 exact match against `part1_items.jsonl` (schema, citations, <280 KB PDBs, zero PII)
and prints naive-vs-true divergences for every task.

Run with:
    PYTHONDONTWRITEBYTECODE=1 python3 artifacts/mf_frontier_research/verify_part1.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

ART_DIR = Path(__file__).resolve().parent
REPO_ROOT = ART_DIR.parents[1]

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


def resolve_default_jsonl() -> Path:
    """Locate data/mf_frontier_research_test.jsonl without hardcoded local paths."""
    merged = REPO_ROOT / "data" / "mf_frontier_research_test.jsonl"
    if merged.exists():
        return merged
    raise FileNotFoundError(f"Could not locate {merged}; pass --jsonl explicitly.")


# ---------------------------------------------------------------------------
# Pure-Stdlib Linear Algebra & Structural Biology (Horn SO(3) Kabsch)
# ---------------------------------------------------------------------------

def parse_pdb_chain_a(path: Path, *, alt_mode: str = "primary") -> list[dict[str, Any]]:
    """Parse ATOM/HETATM records from Chain A.

    When alt_mode == 'primary', resolves alternate locations (altLoc != '') by
    retaining highest occupancy and tie-breaking toward blank or 'A' conformer.
    """
    raw: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as fh:
        for ln in fh:
            rec = ln[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            if ln[21:22] != "A":
                continue
            alt = ln[16:17]
            occ = float(ln[54:60]) if ln[54:60].strip() else 1.0
            elem = ln[76:78].strip() if len(ln) >= 78 else ""
            raw.append(
                {
                    "rec": rec,
                    "atom": ln[12:16].strip(),
                    "alt": alt,
                    "resname": ln[17:20].strip(),
                    "resi": int(ln[22:26].strip()),
                    "icode": ln[26:27].strip(),
                    "occ": occ,
                    "x": float(ln[30:38]),
                    "y": float(ln[38:46]),
                    "z": float(ln[46:54]),
                    "elem": elem,
                }
            )
    if alt_mode == "all":
        return raw

    best: dict[tuple[str, str, int, str, str], dict[str, Any]] = {}
    order: list[tuple[str, str, int, str, str]] = []
    for a in raw:
        key = (a["rec"], a["resname"], a["resi"], a["icode"], a["atom"])
        if key not in best:
            best[key] = a
            order.append(key)
        else:
            cur = best[key]
            if alt_mode == "primary":
                if (a["occ"], -ord(a["alt"])) > (cur["occ"], -ord(cur["alt"])):
                    best[key] = a
            elif alt_mode == "last":
                best[key] = a
    return [best[k] for k in order]


def kabsch_horn_proper(
    P: list[tuple[float, float, float]],
    Q: list[tuple[float, float, float]],
) -> tuple[list[list[float]], tuple[float, float, float], tuple[float, float, float], float, float]:
    """Exact optimal proper rotation R in SO(3) (det(R) = +1) mapping P -> Q.

    Uses Horn's (1987) unit-quaternion 4x4 symmetric eigensystem K solved by
    Jacobi diagonalization to machine precision (<1e-14). Because unit
    quaternions parameterize SO(3) directly, det(R) = +1 is guaranteed by
    construction without improper reflection artifacts.
    """
    n = len(P)
    assert n == len(Q) and n >= 3
    cP = (sum(p[0] for p in P) / n, sum(p[1] for p in P) / n, sum(p[2] for p in P) / n)
    cQ = (sum(q[0] for q in Q) / n, sum(q[1] for q in Q) / n, sum(q[2] for q in Q) / n)

    S = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(P, Q):
        px, py, pz = p[0] - cP[0], p[1] - cP[1], p[2] - cP[2]
        qx, qy, qz = q[0] - cQ[0], q[1] - cQ[1], q[2] - cQ[2]
        S[0][0] += px * qx
        S[0][1] += px * qy
        S[0][2] += px * qz
        S[1][0] += py * qx
        S[1][1] += py * qy
        S[1][2] += py * qz
        S[2][0] += pz * qx
        S[2][1] += pz * qy
        S[2][2] += pz * qz

    Sxx, Sxy, Sxz = S[0]
    Syx, Syy, Syz = S[1]
    Szx, Szy, Szz = S[2]
    K = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(60):
        p_idx, q_idx, max_val = 0, 1, 0.0
        for i in range(4):
            for j in range(i + 1, 4):
                if abs(K[i][j]) > max_val:
                    max_val = abs(K[i][j])
                    p_idx, q_idx = i, j
        if max_val < 1e-15:
            break
        tau = (K[q_idx][q_idx] - K[p_idx][p_idx]) / (2.0 * K[p_idx][q_idx])
        t = (1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau))) * (1.0 if tau >= 0.0 else -1.0)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = K[p_idx][p_idx], K[q_idx][q_idx], K[p_idx][q_idx]
        K[p_idx][p_idx] = app - t * apq
        K[q_idx][q_idx] = aqq + t * apq
        K[p_idx][q_idx] = K[q_idx][p_idx] = 0.0
        for r in range(4):
            if r != p_idx and r != q_idx:
                arp, arq = K[r][p_idx], K[r][q_idx]
                K[r][p_idx] = K[p_idx][r] = c * arp - s * arq
                K[r][q_idx] = K[q_idx][r] = s * arp + c * arq
        for r in range(4):
            vrp, vrq = V[r][p_idx], V[r][q_idx]
            V[r][p_idx] = c * vrp - s * vrq
            V[r][q_idx] = s * vrp + c * vrq

    best_col = max(range(4), key=lambda idx: K[idx][idx])
    qw, qx, qy, qz = (V[r][best_col] for r in range(4))
    R = [
        [qw * qw + qx * qx - qy * qy - qz * qz, 2.0 * (qx * qy - qw * qz), 2.0 * (qx * qz + qw * qy)],
        [2.0 * (qx * qy + qw * qz), qw * qw - qx * qx + qy * qy - qz * qz, 2.0 * (qy * qz - qw * qx)],
        [2.0 * (qx * qz - qw * qy), 2.0 * (qy * qz + qw * qx), qw * qw - qx * qx - qy * qy + qz * qz],
    ]
    det_r = (
        R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1])
        - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
        + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0])
    )
    assert abs(det_r - 1.0) < 1e-10, f"Proper rotation violated: det(R)={det_r}"
    sq_err = 0.0
    for p, q in zip(P, Q):
        pa = apply_kabsch(p, R, cP, cQ)
        sq_err += (pa[0] - q[0]) ** 2 + (pa[1] - q[1]) ** 2 + (pa[2] - q[2]) ** 2
    rmsd = math.sqrt(sq_err / n)
    return R, cP, cQ, rmsd, det_r


def apply_kabsch(
    pt: tuple[float, float, float],
    R: list[list[float]],
    cP: tuple[float, float, float],
    cQ: tuple[float, float, float],
) -> tuple[float, float, float]:
    dx, dy, dz = pt[0] - cP[0], pt[1] - cP[1], pt[2] - cP[2]
    return (
        R[0][0] * dx + R[0][1] * dy + R[0][2] * dz + cQ[0],
        R[1][0] * dx + R[1][1] * dy + R[1][2] * dz + cQ[1],
        R[2][0] * dx + R[2][1] * dy + R[2][2] * dz + cQ[2],
    )


def phe_ring_centroid(atoms: list[dict[str, Any]], resi: int) -> tuple[float, float, float]:
    ring = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}
    pts = [
        (a["x"], a["y"], a["z"])
        for a in atoms
        if a["rec"] == "ATOM" and a["resi"] == resi and a["resname"] == "PHE" and a["atom"] in ring
    ]
    assert len(pts) == 6, f"Expected 6 PHE ring atoms for res {resi}, got {len(pts)}"
    return (sum(p[0] for p in pts) / 6.0, sum(p[1] for p in pts) / 6.0, sum(p[2] for p in pts) / 6.0)


# ---------------------------------------------------------------------------
# Pure-Stdlib Statistics (Incomplete Beta, Welch t, 3-var OLS, Fisher exact)
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    eps, fpmin = 3e-15, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    d = 1.0 / (fpmin if abs(d) < fpmin else d)
    h = d
    for m in range(1, 201):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 / (fpmin if abs(1.0 + aa * d) < fpmin else (1.0 + aa * d))
        c = fpmin if abs(1.0 + aa / c) < fpmin else (1.0 + aa / c)
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 / (fpmin if abs(1.0 + aa * d) < fpmin else (1.0 + aa * d))
        c = fpmin if abs(1.0 + aa / c) < fpmin else (1.0 + aa / c)
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def two_sided_t_pvalue(t_stat: float, df: float) -> float:
    x = df / (df + t_stat * t_stat)
    a, b = df / 2.0, 0.5
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def ols_3col(X: list[tuple[float, float, float]], y: list[float]) -> tuple[float, float, float]:
    """Fit y ~ 1 + x1 + x2; return (beta_1, t_1, two_sided_p_1)."""
    n = len(y)
    XtX = [[0.0] * 3 for _ in range(3)]
    Xty = [0.0] * 3
    for row, yi in zip(X, y):
        for i in range(3):
            Xty[i] += row[i] * yi
            for j in range(3):
                XtX[i][j] += row[i] * row[j]
    aug = [XtX[i][:] + [1.0 if i == j else 0.0 for j in range(3)] + [Xty[i]] for i in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(aug[r][col]))
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for k in range(7):
            aug[col][k] /= div
        for r in range(3):
            if r != col:
                f = aug[r][col]
                for k in range(7):
                    aug[r][k] -= f * aug[col][k]
    beta = [aug[i][6] for i in range(3)]
    rss = sum((yi - (r[0] * beta[0] + r[1] * beta[1] + r[2] * beta[2])) ** 2 for r, yi in zip(X, y))
    se1 = math.sqrt((rss / (n - 3)) * aug[1][4])
    t1 = beta[1] / se1
    p1 = two_sided_t_pvalue(t1, float(n - 3))
    return beta[1], t1, p1


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    den = math.comb(n, c1)
    p_obs = math.comb(r1, a) * math.comb(r2, c) / den
    total = 0.0
    for x in range(max(0, c1 - r2), min(r1, c1) + 1):
        px = math.comb(r1, x) * math.comb(r2, c1 - x) / den
        if px <= p_obs + 1e-12:
            total += px
    return min(1.0, total)


# ---------------------------------------------------------------------------
# Task Ground-Truth Computers + Naive Divergence Audits
# ---------------------------------------------------------------------------

def compute_mf_fr_001() -> tuple[str, dict[str, Any]]:
    tdir = ART_DIR / "task_01"
    a_4fvp = parse_pdb_chain_a(tdir / "4FVP_chainA.pdb", alt_mode="primary")
    a_4fvr = parse_pdb_chain_a(tdir / "4FVR_chainA.pdb", alt_mode="primary")
    ca_p = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_4fvp if a["rec"] == "ATOM" and a["atom"] == "CA"}
    ca_r = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_4fvr if a["rec"] == "ATOM" and a["atom"] == "CA"}

    shared_clobe = sorted(r for r in (set(ca_p) & set(ca_r)) if 680 <= r <= 800)
    assert len(shared_clobe) == 121
    R, cP, cQ, rmsd, det_r = kabsch_horn_proper([ca_r[r] for r in shared_clobe], [ca_p[r] for r in shared_clobe])
    phe_p = phe_ring_centroid(a_4fvp, 595)
    phe_r = phe_ring_centroid(a_4fvr, 595)
    d_exact = math.dist(apply_kabsch(phe_r, R, cP, cQ), phe_p)

    # Naive checks
    d_unaligned = math.dist(phe_r, phe_p)
    shared_all = sorted(set(ca_p) & set(ca_r))
    R_all, cP_all, cQ_all, _, _ = kabsch_horn_proper([ca_r[r] for r in shared_all], [ca_p[r] for r in shared_all])
    d_all_ca = math.dist(apply_kabsch(phe_r, R_all, cP_all, cQ_all), phe_p)
    d_ca595 = math.dist(apply_kabsch(ca_r[595], R, cP, cQ), ca_p[595])
    assert abs(d_all_ca - d_exact) > 0.03, "All-res CA must fall outside 0.03 A tolerance"
    assert abs(d_unaligned - d_exact) > 0.30

    divs = {
        "exact_clobe_680_800": f"{d_exact:.4f} A (rmsd={rmsd:.4f}, det={det_r:+.6f})",
        "naive_unaligned": f"{d_unaligned:.4f} A (diff={d_unaligned - d_exact:+.4f})",
        "naive_all_res_CA": f"{d_all_ca:.4f} A (diff={d_all_ca - d_exact:+.4f}, >0.03 tol)",
        "naive_PHE595_CA_only": f"{d_ca595:.4f} A (diff={d_ca595 - d_exact:+.4f})",
    }
    return f"{d_exact:.2f}", divs


def compute_mf_fr_003() -> tuple[str, dict[str, Any]]:
    tdir = ART_DIR / "task_03"
    with (tdir / "sample_clinical.csv").open("r", encoding="utf-8") as fh:
        clin = list(csv.DictReader(fh))
    with (tdir / "probe_annotation.tsv").open("r", encoding="utf-8") as fh:
        ann = {r["probe_id"]: r["gene_symbol"] for r in csv.DictReader(fh, delimiter="\t")}
    with (tdir / "probe_expression.tsv").open("r", encoding="utf-8") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        sids = next(rdr)[1:]
        expr = {row[0]: [float(v) for v in row[1:]] for row in rdr}

    assert len(clin) == 96 and len(sids) == 96 and len(ann) == 180
    clin_by_id = {r["sample_id"]: r for r in clin}
    xist_pid = next(p for p, g in ann.items() if g == "XIST")
    rps_pid = next(p for p, g in ann.items() if g == "RPS4Y1")

    valid_idxs: list[int] = []
    swapped: list[str] = []
    for i, sid in enumerate(sids):
        sex = clin_by_id[sid]["recorded_sex"]
        xv, rv = expr[xist_pid][i], expr[rps_pid][i]
        if (sex == "F" and xv > 5.0 and rv < 3.0) or (sex == "M" and xv < 3.0 and rv > 5.0):
            valid_idxs.append(i)
        else:
            swapped.append(sid)
    assert len(swapped) == 4 and len(valid_idxs) == 92

    by_gene: dict[str, list[str]] = {}
    for pid, g in ann.items():
        by_gene.setdefault(g, []).append(pid)
    assert len(by_gene) == 120

    collapsed = {
        g: max(pids, key=lambda p: sum(expr[p][i] for i in valid_idxs) / len(valid_idxs))
        for g, pids in by_gene.items()
    }
    X = [
        (
            1.0,
            1.0 if clin_by_id[sids[i]]["diagnosis"] == "PMF" else 0.0,
            1.0 if clin_by_id[sids[i]]["center"] == "Center_A" else 0.0,
        )
        for i in valid_idxs
    ]
    results = []
    for g, pid in collapsed.items():
        fc, t1, p1 = ols_3col(X, [expr[pid][i] for i in valid_idxs])
        results.append((p1, g, fc, t1))
    results.sort(key=lambda x: x[0])

    m = len(results)
    fdrs = [0.0] * m
    prev = 1.0
    for rk in range(m - 1, -1, -1):
        prev = min(prev, results[rk][0] * m / (rk + 1))
        fdrs[rk] = prev

    pos_hits = [(r[0], q, r[1], r[2], r[3]) for r, q in zip(results, fdrs) if r[2] > 0.0 and q < 0.05]
    top_p, top_q, top_g, top_fc, top_t = pos_hits[0]
    sec_p, _, sec_g, sec_fc, _ = pos_hits[1]
    assert top_p < sec_p * 1e-10

    # Naive 1: Unadjusted Welch t-test (ignoring center & sex swaps)
    naive_welch = []
    for g, pids in by_gene.items():
        best_p = max(pids, key=lambda p: sum(expr[p]) / len(sids))
        pmf = [expr[best_p][i] for i in range(len(sids)) if clin_by_id[sids[i]]["diagnosis"] == "PMF"]
        aimf = [expr[best_p][i] for i in range(len(sids)) if clin_by_id[sids[i]]["diagnosis"] == "AIMF"]
        m1, m2 = sum(pmf) / len(pmf), sum(aimf) / len(aimf)
        if m1 <= m2:
            continue
        v1 = sum((x - m1) ** 2 for x in pmf) / (len(pmf) - 1)
        v2 = sum((x - m2) ** 2 for x in aimf) / (len(aimf) - 1)
        t = (m1 - m2) / math.sqrt(v1 / len(pmf) + v2 / len(aimf))
        df = (v1 / len(pmf) + v2 / len(aimf)) ** 2 / (
            (v1 / len(pmf)) ** 2 / (len(pmf) - 1) + (v2 / len(aimf)) ** 2 / (len(aimf) - 1)
        )
        naive_welch.append((two_sided_t_pvalue(t, df), g, m1 - m2))
    naive_welch.sort()
    assert naive_welch[0][1] != top_g

    # Naive 2: Center-adjusted OLS WITHOUT sex-swap QC
    X_all = [
        (
            1.0,
            1.0 if clin_by_id[sids[i]]["diagnosis"] == "PMF" else 0.0,
            1.0 if clin_by_id[sids[i]]["center"] == "Center_A" else 0.0,
        )
        for i in range(len(sids))
    ]
    fc_noswap, _, _ = ols_3col(X_all, expr[collapsed[top_g]])
    assert abs(top_fc - fc_noswap) >= 0.25

    # Naive 3: Mean-probe collapse instead of highest-mean probe
    wt1_mean_y = [sum(expr[p][i] for p in by_gene[top_g]) / len(by_gene[top_g]) for i in valid_idxs]
    fc_meanprobe, _, _ = ols_3col(X, wt1_mean_y)

    divs = {
        "exact_QC_OLS": f"{top_g}|{top_fc:.4f} (t={top_t:.2f}, p={top_p:.2e}, FDR={top_q:.2e}; #2={sec_g} p={sec_p:.2e})",
        "naive_unadjusted_welch": f"{naive_welch[0][1]}|{naive_welch[0][2]:.2f} (p={naive_welch[0][0]:.2e}, batch artifact!)",
        "naive_no_sex_QC": f"{top_g}|{fc_noswap:.4f} (diff={fc_noswap - top_fc:+.4f})",
        "naive_mean_probe_collapse": f"{top_g}|{fc_meanprobe:.4f} (diff={fc_meanprobe - top_fc:+.4f})",
    }
    return f"{top_g}|{top_fc:.2f}", divs


def compute_mf_fr_004() -> tuple[str, dict[str, Any]]:
    tdir = ART_DIR / "task_04"
    with (tdir / "variant_pileups.tsv").open("r", encoding="utf-8") as fh:
        pups = list(csv.DictReader(fh, delimiter="\t"))
    with (tdir / "allele_cnv_segments.tsv").open("r", encoding="utf-8") as fh:
        cnvs = {(r["patient_id"], r["chrom_arm"]): r for r in csv.DictReader(fh, delimiter="\t")}

    by_pat: dict[str, dict[str, dict[str, str]]] = {}
    for r in pups:
        by_pat.setdefault(r["patient_id"], {})[r["gene"]] = r
    assert len(by_pat) == 75

    def _run_mode(mode: str) -> int:
        hits = 0
        for pid, gm in by_pat.items():
            jr, tr = gm["JAK2"], gm["TP53"]
            c9, c17 = cnvs[(pid, "9p")], cnvs[(pid, "17p")]
            pur = float(c9["purity"])
            assert abs(pur - float(c17["purity"])) < 1e-6
            j_rf, j_rr, j_af, j_ar = int(jr["ref_fwd"]), int(jr["ref_rev"]), int(jr["alt_fwd"]), int(jr["alt_rev"])
            t_rf, t_rr, t_af, t_ar = int(tr["ref_fwd"]), int(tr["ref_rev"]), int(tr["alt_fwd"]), int(tr["alt_rev"])
            j_vaf = (j_af + j_ar) / (j_rf + j_rr + j_af + j_ar)
            t_vaf = (t_af + t_ar) / (t_rf + t_rr + t_af + t_ar)
            j_ct, j_cm = int(c9["cn_total"]), int(c9["cn_minor"])
            t_ct, t_cm = int(c17["cn_total"]), int(c17["cn_minor"])
            j_m = 2 if (j_ct == 2 and j_cm == 0) else 1
            t_m = 1

            if (t_af + t_ar) == 0:
                continue
            if mode != "ignore_strand_bias" and fisher_two_sided(t_rf, t_rr, t_af, t_ar) < 0.001:
                continue

            if mode in ("exact", "ignore_strand_bias"):
                j_ccf = j_vaf * (pur * j_ct + (1.0 - pur) * 2.0) / (pur * j_m)
                t_ccf = t_vaf * (pur * t_ct + (1.0 - pur) * 2.0) / (pur * t_m)
            elif mode == "raw_vaf":
                j_ccf, t_ccf = j_vaf, t_vaf
            elif mode == "naive_2vaf":
                j_ccf, t_ccf = 2.0 * j_vaf, 2.0 * t_vaf
            elif mode == "ignore_cnloh_m1":
                j_ccf = j_vaf * (pur * j_ct + (1.0 - pur) * 2.0) / (pur * 1.0)
                t_ccf = t_vaf * (pur * t_ct + (1.0 - pur) * 2.0) / (pur * t_m)
            elif mode == "ignore_17p_del":
                j_ccf = j_vaf * (pur * j_ct + (1.0 - pur) * 2.0) / (pur * j_m)
                t_ccf = t_vaf * (pur * 2.0 + (1.0 - pur) * 2.0) / (pur * t_m)
            elif mode == "ignore_purity":
                j_ccf = j_vaf * j_ct / j_m
                t_ccf = t_vaf * t_ct / t_m
            else:
                raise ValueError(mode)

            if mode == "exact":
                assert abs(j_ccf - 0.80) >= 0.05
                assert abs(t_ccf - 0.10) >= 0.05 and abs(t_ccf - 0.45) >= 0.05
            if j_ccf >= 0.80 and 0.10 <= t_ccf <= 0.45:
                hits += 1
        return hits

    exact = _run_mode("exact")
    modes = ("raw_vaf", "naive_2vaf", "ignore_cnloh_m1", "ignore_17p_del", "ignore_strand_bias", "ignore_purity")
    divs = {"exact": exact}
    for m in modes:
        val = _run_mode(m)
        assert val != exact, f"Naive mode {m} collided with exact={exact}"
        divs[m] = val
    return str(exact), divs


def compute_mf_fr_008() -> tuple[str, dict[str, Any]]:
    tdir = ART_DIR / "task_08"
    a_k = parse_pdb_chain_a(tdir / "3KRR_chainA.pdb", alt_mode="primary")
    a_u = parse_pdb_chain_a(tdir / "3UGC_chainA.pdb", alt_mode="primary")

    ca_k = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_k if a["rec"] == "ATOM" and a["atom"] == "CA"}
    ca_u = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_u if a["rec"] == "ATOM" and a["atom"] == "CA"}
    shared_cl = sorted(r for r in (set(ca_k) & set(ca_u)) if 1015 <= r <= 1125)
    assert len(shared_cl) == 111

    R, cP, cQ, rmsd, det_r = kabsch_horn_proper([ca_u[r] for r in shared_cl], [ca_k[r] for r in shared_cl])
    phe995_k = phe_ring_centroid(a_k, 995)
    phe995_u = phe_ring_centroid(a_u, 995)
    shift = math.dist(apply_kabsch(phe995_u, R, cP, cQ), phe995_k)

    # Ligand 046 (NVP-BBT594) heavy-atom protein contacts <= 3.80 A
    lig_046 = [
        (a["x"], a["y"], a["z"])
        for a in a_u
        if a["rec"] == "HETATM" and a["resname"] == "046" and a["elem"] != "H"
    ]
    assert len(lig_046) == 41
    prot_u = [
        (a["resi"], a["resname"], (a["x"], a["y"], a["z"]))
        for a in a_u
        if a["rec"] == "ATOM" and a["elem"] != "H"
    ]
    res_min: dict[int, float] = {}
    for resi, _rn, pt in prot_u:
        d = min(math.dist(pt, lp) for lp in lig_046)
        if resi not in res_min or d < res_min[resi]:
            res_min[resi] = d

    contacts = sum(1 for d in res_min.values() if d <= 3.80)
    max_in = max(d for d in res_min.values() if d <= 3.80)
    min_out = min(d for d in res_min.values() if d > 3.80)
    assert (min_out - max_in) >= 0.10, f"Boundary gap too narrow: {max_in:.4f} vs {min_out:.4f}"

    # Naive checks
    d_unaligned = math.dist(phe995_u, phe995_k)
    shared_all = sorted(set(ca_k) & set(ca_u))
    R_all, cP_all, cQ_all, _, _ = kabsch_horn_proper([ca_u[r] for r in shared_all], [ca_k[r] for r in shared_all])
    d_all_ca = math.dist(apply_kabsch(phe995_u, R_all, cP_all, cQ_all), phe995_k)

    a_k_last = parse_pdb_chain_a(tdir / "3KRR_chainA.pdb", alt_mode="last")
    a_u_last = parse_pdb_chain_a(tdir / "3UGC_chainA.pdb", alt_mode="last")
    ca_kl = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_k_last if a["rec"] == "ATOM" and a["atom"] == "CA"}
    ca_ul = {a["resi"]: (a["x"], a["y"], a["z"]) for a in a_u_last if a["rec"] == "ATOM" and a["atom"] == "CA"}
    R_l, cP_l, cQ_l, _, _ = kabsch_horn_proper([ca_ul[r] for r in shared_cl], [ca_kl[r] for r in shared_cl])
    d_last_alt = math.dist(apply_kabsch(phe_ring_centroid(a_u_last, 995), R_l, cP_l, cQ_l), phe_ring_centroid(a_k_last, 995))

    lig_all_het = [(a["x"], a["y"], a["z"]) for a in a_u if a["rec"] == "HETATM" and a["elem"] != "H"]
    contacts_with_mli = len({resi for resi, _rn, pt in prot_u if min(math.dist(pt, lp) for lp in lig_all_het) <= 3.80})

    divs = {
        "exact": f"{shift:.4f} A ({contacts} contacts; gap [{max_in:.3f}, {min_out:.3f}] A; det={det_r:+.6f})",
        "naive_unaligned": f"{d_unaligned:.4f} A",
        "naive_all_res_CA": f"{d_all_ca:.4f} A (diff={d_all_ca - shift:+.4f}, >0.05 tol)",
        "naive_altLoc_B_last": f"{d_last_alt:.4f} A (diff={d_last_alt - shift:+.4f}, >0.05 tol)",
        "naive_include_MLI_ion": f"{contacts_with_mli} contacts (diff={contacts_with_mli - contacts:+d})",
    }
    return f"{shift:.2f}|{contacts}", divs


COMPUTERS = {
    "mf-fr-001": compute_mf_fr_001,
    "mf-fr-003": compute_mf_fr_003,
    "mf-fr-004": compute_mf_fr_004,
    "mf-fr-008": compute_mf_fr_008,
}


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify MyelofibrosisBench-v3.0 Part 1 tasks.")
    parser.add_argument("--jsonl", type=Path, default=None, help="Path to part1_items.jsonl")
    args = parser.parse_args()
    jsonl_path = args.jsonl if args.jsonl is not None else resolve_default_jsonl()

    # 1. PDB size budgets (< 280 KB) and zero-PII scan across artifacts and verifier
    for rel_pdb in (
        "task_01/4FVP_chainA.pdb",
        "task_01/4FVR_chainA.pdb",
        "task_08/3KRR_chainA.pdb",
        "task_08/3UGC_chainA.pdb",
    ):
        p = ART_DIR / rel_pdb
        assert p.exists(), f"Missing PDB: {p}"
        sz = p.stat().st_size
        assert sz < MAX_PDB_BYTES, f"{rel_pdb} exceeds 280 KB: {sz}"

    for fpath in sorted(ART_DIR.rglob("*")):
        if fpath.is_file() and fpath.suffix in (".csv", ".tsv", ".pdb", ".txt", ".py"):
            txt = fpath.read_text(encoding="utf-8")
            assert not PII_RE.search(txt), f"PII or local path detected in {fpath}"

    raw_jsonl = jsonl_path.read_text(encoding="utf-8")
    assert not PII_RE.search(raw_jsonl), "PII or local path detected in JSONL"
    all_items = [json.loads(ln) for ln in raw_jsonl.splitlines() if ln.strip()]
    if jsonl_path.name == "mf_frontier_research_test.jsonl":
        assert len(all_items) == 8, f"Expected 8 items in {jsonl_path.name}, got {len(all_items)}"
        items = [it for it in all_items if it.get("id") in COMPUTERS]
    else:
        items = all_items
    assert len(items) == 4, f"Expected 4 Part-1 items, got {len(items)}"

    passed = 0
    seen_ids: set[str] = set()
    for item in items:
        for k in REQUIRED_KEYS:
            assert k in item, f"{item.get('id')} missing key {k}"
        iid = item["id"]
        assert iid not in seen_ids, f"Duplicate ID {iid}"
        seen_ids.add(iid)
        assert item["track"] == "mf_frontier_research"
        assert item["category"] in VALID_CATEGORIES
        assert item["answer_type"] in VALID_ANSWER_TYPES
        assert item["expected_answer"] in item["accepted_answers"]
        for rel in item["artifact_files"]:
            assert (REPO_ROOT / rel).exists(), f"Missing artifact {rel}"
        for cit in item["citations"]:
            assert CITATION_RE.match(cit), f"Malformed citation {cit}"

        computed, divs = COMPUTERS[iid]()
        expected = str(item["expected_answer"])
        if computed != expected:
            print(f"[FAIL] {iid}: computed={computed!r} != expected={expected!r}", file=sys.stderr)
            return 1
        passed += 1
        print(f"[PASS] {iid} ({item['answer_type']:11s}) = {computed}")
        for label, val in divs.items():
            print(f"       {label:28s}: {val}")

    print(f"\nALL {passed}/4 mf_frontier_research Part-1 ground-truth checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
