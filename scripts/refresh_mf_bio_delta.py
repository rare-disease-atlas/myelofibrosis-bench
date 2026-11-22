#!/usr/bin/env python3
"""
MyelofibrosisBench-v2.0 Track (`mf_bio_delta_live`) Live Verifier & Refresh Utility
===================================================================================
100% Python standard-library tool that queries LIVE authoritative biomedical
APIs — ClinicalTrials.gov API v2 and NCBI PubMed E-utilities (`efetch.fcgi`) —
to verify or refresh all 8 temporal forensics items in
`data/mf_bio_delta_live_test.jsonl`.

Usage:
  # Verify live answers without modifying the JSONL (exits 0 iff all 8 items match):
  PYTHONDONTWRITEBYTECODE=1 python3 scripts/refresh_mf_bio_delta.py --verify-only

  # Refresh shifted live trial values in-place to today's UTC date:
  PYTHONDONTWRITEBYTECODE=1 python3 scripts/refresh_mf_bio_delta.py --refresh

  # Optionally emit a machine-readable JSON verification report:
  PYTHONDONTWRITEBYTECODE=1 python3 scripts/refresh_mf_bio_delta.py \
      --verify-only --json-report /tmp/mf_bio_delta_verify.json
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

USER_AGENT = "MyelofibrosisBench-BioDelta/2.0"
HTTP_TIMEOUT_S = 20
NCBI_DELAY_S = 0.35

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_JSONL = REPO_ROOT / "data" / "mf_bio_delta_live_test.jsonl"

REQUIRED_FIELDS = (
    "id",
    "track",
    "category",
    "disease_family",
    "orpha_code",
    "difficulty",
    "as_of_utc",
    "source_api",
    "answer_type",
    "question",
    "expected_answer",
    "accepted_answers",
    "tolerance",
    "units",
    "citations",
    "explanation",
)

VALID_CATEGORIES = ("live_trial_forensics", "live_literature_forensics")
VALID_ANSWER_TYPES = ("integer", "number", "date_ym", "exact_token")

CITATION_RE = re.compile(
    r"^(?:NCT\d{8}|PMID:\d{5,9}|GEO:GSE\d{4,8}|PDB:[0-9][A-Za-z0-9]{3}|ORPHA:\d+|ChEMBL:CHEMBL\d+)$"
)
PII_RE = re.compile(
    r"([A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}|/(?:home|Users)/[A-Za-z0-9._-]+|\b\d{3}-\d{2}-\d{4}\b|\bMRN[:#]?\s*\d{5,}\b)",
    re.IGNORECASE,
)

EXTRACTION_SPECS: dict[str, dict[str, Any]] = {
    "mf-bd-001": {"source": "ctgov", "nct": "NCT06313593", "field": "enrollment_count"},
    "mf-bd-002": {"source": "ctgov", "nct": "NCT06343805", "field": "enrollment_count"},
    "mf-bd-003": {"source": "ctgov", "nct": "NCT06034002", "field": "primary_completion_ym"},
    "mf-bd-004": {"source": "ctgov", "nct": "NCT06479135", "field": "enrollment_count"},
    "mf-bd-005": {"source": "ctgov", "nct": "NCT04576156", "field": "overall_status"},
    "mf-bd-006": {
        "source": "pubmed",
        "pmid": "43061186",
        "mode": "title_regex",
        "pattern": r"Mimicking\s+([A-Z]{5})\s+Syndrome",
    },
    "mf-bd-007": {
        "source": "pubmed",
        "pmid": "42980647",
        "mode": "first_author_lastname",
    },
    "mf-bd-008": {
        "source": "pubmed",
        "pmid": "42897234",
        "mode": "abstract_regex",
        "pattern": r"data from\s+(\d+)\s+subjects",
    },
}

STATUS_HUMAN_ALIAS = {
    "RECRUITING": "Recruiting",
    "ACTIVE_NOT_RECRUITING": "Active, not recruiting",
    "COMPLETED": "Completed",
    "NOT_YET_RECRUITING": "Not yet recruiting",
    "TERMINATED": "Terminated",
    "SUSPENDED": "Suspended",
    "WITHDRAWN": "Withdrawn",
    "ENROLLING_BY_INVITATION": "Enrolling by invitation",
}


def http_get_text(url: str, accept: str = "*/*") -> str:
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": USER_AGENT,
            "Accept": accept,
        },
    )
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT_S) as resp:
                return resp.read().decode("utf-8")
        except (urllib.error.URLError, TimeoutError) as exc:
            last_err = exc
            if attempt < 2:
                time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"HTTP GET failed for {url}: {last_err}")


def fetch_ctgov_study(nct: str) -> dict[str, Any]:
    url = f"https://clinicaltrials.gov/api/v2/studies/{nct}"
    raw = http_get_text(url, accept="application/json")
    return json.loads(raw)


def fetch_pubmed_article(pmid: str) -> ET.Element:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode({"db": "pubmed", "id": pmid, "retmode": "xml"})
    )
    raw = http_get_text(url, accept="application/xml")
    root = ET.fromstring(raw)
    art = root.find(".//PubmedArticle")
    if art is None:
        raise RuntimeError(f"PubMed efetch returned no PubmedArticle for PMID:{pmid}")
    return art


def extract_live_ctgov(
    data: dict[str, Any], field: str
) -> tuple[str, list[str], dict[str, Any]]:
    ps = data["protocolSection"]
    stm = ps.get("statusModule", {})
    dsm = ps.get("designModule", {})
    enr = dsm.get("enrollmentInfo", {})
    pcd = stm.get("primaryCompletionDateStruct", {})
    meta = {
        "overallStatus": stm.get("overallStatus"),
        "lastUpdatePostDate": stm.get("lastUpdatePostDateStruct", {}).get("date"),
        "statusVerifiedDate": stm.get("statusVerifiedDate"),
        "primaryCompletionDate": pcd.get("date"),
        "enrollmentCount": enr.get("count"),
        "enrollmentType": enr.get("type"),
        "hasResults": data.get("hasResults"),
    }
    if field == "enrollment_count":
        val = str(int(enr["count"]))
        aliases = [val]
        if int(val) >= 1000:
            aliases.append(f"{int(val):,}")
        return val, aliases, meta
    if field == "primary_completion_ym":
        full_date = str(pcd["date"])
        ym = full_date[:7]
        aliases = [ym] if full_date == ym else [ym, full_date]
        return ym, aliases, meta
    if field == "overall_status":
        status = str(stm["overallStatus"])
        aliases = [status]
        if status in STATUS_HUMAN_ALIAS:
            aliases.append(STATUS_HUMAN_ALIAS[status])
        return status, aliases, meta
    raise ValueError(f"Unsupported ClinicalTrials.gov field: {field}")


def extract_live_pubmed(
    art: ET.Element, spec: dict[str, Any]
) -> tuple[str, list[str], dict[str, Any]]:
    title_el = art.find(".//ArticleTitle")
    title = "".join(title_el.itertext()).strip() if title_el is not None else ""
    abs_txt = " ".join(
        "".join(el.itertext()).strip() for el in art.findall(".//Abstract/AbstractText")
    )
    au = art.find(".//AuthorList/Author[1]")
    au_last = au.findtext("LastName", "").strip() if au is not None else ""
    au_init = au.findtext("Initials", "").strip() if au is not None else ""
    au_fore = au.findtext("ForeName", "").strip() if au is not None else ""
    meta = {
        "title": title,
        "journal": art.findtext(".//Journal/Title", "").strip(),
        "first_author": f"{au_last} {au_init}".strip(),
    }
    mode = spec["mode"]
    if mode == "first_author_lastname":
        aliases = [au_last]
        if au_init:
            aliases.append(f"{au_last} {au_init}")
        if au_fore:
            aliases.append(f"{au_fore} {au_last}")
        return au_last, aliases, meta
    if mode == "title_regex":
        m = re.search(spec["pattern"], title)
        if not m:
            raise RuntimeError(f"Regex {spec['pattern']!r} not found in title: {title!r}")
        val = m.group(1)
        aliases = [val]
        if val == "TAFRO":
            aliases.append("TAFRO syndrome")
        return val, aliases, meta
    if mode == "abstract_regex":
        m = re.search(spec["pattern"], abs_txt)
        if not m:
            raise RuntimeError(f"Regex {spec['pattern']!r} not found in abstract")
        val = m.group(1)
        return val, [val], meta
    raise ValueError(f"Unsupported PubMed extraction mode: {mode}")


def validate_item_schema(item: dict[str, Any]) -> list[str]:
    errs: list[str] = []
    iid = str(item.get("id", "<missing>"))
    for k in REQUIRED_FIELDS:
        if k not in item:
            errs.append(f"{iid}: missing required field '{k}'")
    if item.get("track") != "mf_bio_delta_live":
        errs.append(f"{iid}: unexpected track {item.get('track')!r}")
    if item.get("category") not in VALID_CATEGORIES:
        errs.append(f"{iid}: invalid category {item.get('category')!r}")
    if item.get("answer_type") not in VALID_ANSWER_TYPES:
        errs.append(f"{iid}: invalid answer_type {item.get('answer_type')!r}")
    if item.get("expected_answer") not in item.get("accepted_answers", []):
        errs.append(f"{iid}: expected_answer not present in accepted_answers")
    for cit in item.get("citations", []):
        if not CITATION_RE.match(str(cit)):
            errs.append(f"{iid}: invalid citation {cit!r}")
    if PII_RE.search(json.dumps(item, ensure_ascii=False)):
        errs.append(f"{iid}: PII pattern detected")
    return errs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify or refresh MyelofibrosisBench-v2.0 live mf_bio_delta_live items."
    )
    mode_grp = parser.add_mutually_exclusive_group(required=True)
    mode_grp.add_argument(
        "--verify-only",
        action="store_true",
        help="Query live APIs and assert exact match without modifying the JSONL.",
    )
    mode_grp.add_argument(
        "--refresh",
        action="store_true",
        help="Update shifted expected_answer/accepted_answers/as_of_utc in-place from live APIs.",
    )
    parser.add_argument(
        "--jsonl",
        type=Path,
        default=DEFAULT_JSONL,
        help=f"Path to mf_bio_delta_live JSONL (default: {DEFAULT_JSONL})",
    )
    parser.add_argument(
        "--json-report",
        type=Path,
        default=None,
        help="Optional path to write a JSON verification summary report.",
    )
    args = parser.parse_args(argv)

    if not args.jsonl.exists():
        print(f"ERROR: JSONL file not found: {args.jsonl}", file=sys.stderr)
        return 1

    items = [
        json.loads(ln)
        for ln in args.jsonl.read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    if len(items) != len(EXTRACTION_SPECS):
        print(
            f"ERROR: Expected {len(EXTRACTION_SPECS)} items, found {len(items)}",
            file=sys.stderr,
        )
        return 1

    today_utc = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    results: list[dict[str, Any]] = []
    schema_errors: list[str] = []
    mismatches = 0
    refreshed_count = 0

    for item in items:
        schema_errors.extend(validate_item_schema(item))
        iid = item["id"]
        spec = EXTRACTION_SPECS.get(iid)
        if spec is None:
            print(f"ERROR: No live extraction spec for item {iid}", file=sys.stderr)
            return 1

        if spec["source"] == "ctgov":
            data = fetch_ctgov_study(spec["nct"])
            live_val, live_aliases, meta = extract_live_ctgov(data, spec["field"])
        else:
            time.sleep(NCBI_DELAY_S)
            art = fetch_pubmed_article(spec["pmid"])
            live_val, live_aliases, meta = extract_live_pubmed(art, spec)

        stored_val = str(item["expected_answer"])
        matched = live_val == stored_val

        if args.refresh and (not matched or item.get("as_of_utc") != today_utc):
            item["expected_answer"] = live_val
            item["accepted_answers"] = live_aliases
            old_date = str(item.get("as_of_utc", ""))
            item["as_of_utc"] = today_utc
            if old_date and old_date in item["question"]:
                item["question"] = item["question"].replace(old_date, today_utc)
            if old_date and old_date in item["explanation"]:
                item["explanation"] = item["explanation"].replace(old_date, today_utc)
            refreshed_count += 1
            matched = True

        status_str = "LIVE MATCH" if matched else "DRIFT"
        if not matched:
            mismatches += 1
        print(
            f"[{status_str:10s}] {iid} ({spec['source']:6s}) stored={stored_val!r} live={live_val!r}"
        )
        results.append(
            {
                "id": iid,
                "source": spec["source"],
                "stored_answer": stored_val,
                "live_answer": live_val,
                "matched": matched,
                "meta": meta,
            }
        )

    if schema_errors:
        print("\nSCHEMA ERRORS:", file=sys.stderr)
        for err in schema_errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    if args.refresh:
        out_lines = [json.dumps(it, ensure_ascii=False) for it in items]
        args.jsonl.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        print(f"\nRefreshed {refreshed_count} item(s) in {args.jsonl} (as_of_utc={today_utc}).")

    report = {
        "verified_at_utc": datetime.now(timezone.utc).isoformat(),
        "total": len(items),
        "matched": len(items) - mismatches,
        "mismatches": mismatches,
        "items": results,
    }
    if args.json_report is not None:
        args.json_report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    if mismatches == 0:
        print(f"\n{len(items)}/{len(items)} LIVE MATCH verified (schema + citations + zero PII).")
        return 0
    print(f"\nFAILED: {mismatches}/{len(items)} items drifted from live sources.", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
