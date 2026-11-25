#!/usr/bin/env python3
"""
MyelofibrosisBench-v2.0 1-Command Universal Evaluator (`run_eval.py`)
=====================================================================
100% Python Standard Library — ZERO pip installs required.

Evaluate any OpenAI, Anthropic, Gemini, OpenRouter, Ollama, or OpenAI-compatible
model across all 5 MyelofibrosisBench-v2.0 suites (`mcq_50`, `mf_adversarial_open`,
`mf_protocol_audit`, `mf_raw_bio_compute`, `mf_bio_delta_live`), score locally via
`evaluate_agent.py`, and optionally submit to the hosted stateless Edge Grader &
public leaderboard (`https://api.rare-disease-atlas.workers.dev/api/leaderboard.json`).

Quickstart Examples:
  OPENAI_API_KEY=... python3 run_eval.py --provider openai --model gpt-4o --suite mf_adversarial_open --submit
  ANTHROPIC_API_KEY=... python3 run_eval.py --provider anthropic --model claude-sonnet-4-5 --suite mf_protocol_audit --submit
  GEMINI_API_KEY=... python3 run_eval.py --provider gemini --model gemini-2.5-pro --suite mf_bio_delta_live --submit
  python3 run_eval.py --provider ollama --model qwen2.5:32b --suite mcq_50 --submit

Offline Self-Test:
  PYTHONDONTWRITEBYTECODE=1 python3 run_eval.py --self-test
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import sys
import urllib.error
import urllib.request
from typing import Any

RUNNER_VERSION = "3.0.0"
USER_AGENT = f"MyelofibrosisBench-Runner/{RUNNER_VERSION}"
GRADE_API_URL = "https://api.rare-disease-atlas.workers.dev/api/grade-benchmark"
REMOTE_SUITE_URL = "https://huggingface.co/datasets/rare-disease-atlas/MyelofibrosisBench/resolve/main/data/{filename}"

SUITE_SPECS: dict[str, dict[str, str]] = {
    "mcq_50": {
        "filename": "test.jsonl",
        "mode": "mcq",
        "api_benchmark": "myelofibrosis-bench",
    },
    "mf_adversarial_open": {
        "filename": "mf_adversarial_open_test.jsonl",
        "mode": "open",
        "api_benchmark": "mf-adversarial-open",
    },
    "mf_protocol_audit": {
        "filename": "mf_protocol_audit_test.jsonl",
        "mode": "protocol_audit",
        "api_benchmark": "mf-protocol-audit",
    },
    "mf_raw_bio_compute": {
        "filename": "mf_raw_bio_compute_test.jsonl",
        "mode": "open",
        "api_benchmark": "mf-raw-bio",
    },
    "mf_bio_delta_live": {
        "filename": "mf_bio_delta_live_test.jsonl",
        "mode": "open",
        "api_benchmark": "mf-bio-delta",
    },
}

PROVIDER_DEFAULTS: dict[str, tuple[str, str]] = {
    "openai": ("https://api.openai.com/v1/chat/completions", "OPENAI_API_KEY"),
    "openrouter": ("https://openrouter.ai/api/v1/chat/completions", "OPENROUTER_API_KEY"),
    "ollama": ("http://localhost:11434/v1/chat/completions", ""),
    "anthropic": ("https://api.anthropic.com/v1/messages", "ANTHROPIC_API_KEY"),
    "gemini": ("https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent", "GEMINI_API_KEY"),
    "openai-compat": ("", "OPENAI_API_KEY"),
}


def load_suite_items(suite: str) -> list[dict[str, Any]]:
    spec = SUITE_SPECS[suite]
    here = Path(__file__).resolve().parent
    local = here / "data" / spec["filename"]
    if local.exists():
        raw = local.read_text(encoding="utf-8")
    else:
        url = REMOTE_SUITE_URL.format(filename=spec["filename"])
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=20) as resp:
                raw = resp.read().decode("utf-8")
        except Exception as exc:
            raise FileNotFoundError(f"Missing local suite file {local} and failed HF fetch {url}: {exc}") from exc
    return [json.loads(line) for line in raw.splitlines() if line.strip()]


def build_prompt(item: dict[str, Any], mode: str) -> tuple[str, str]:
    system = (
        "You are an expert hematopathologist, myelofibrosis clinical-trial methodologist, "
        "structural pharmacologist, and orphan-drug regulatory analyst. Follow the output format strictly."
    )
    if mode == "mcq":
        choices = "\n".join(f"{k}. {v}" for k, v in sorted(item["choices"].items()))
        user = (
            f"{item['question']}\n\n{choices}\n\n"
            "Respond with a brief mechanistic rationale, then end your final line with exact format: "
            "`FINAL_ANSWER: <A|B|C|D|E|F>`."
        )
        return system, user
    if mode == "protocol_audit":
        codes = ", ".join(item.get("allowed_flaw_codes", []))
        defs = item.get("flaw_code_definitions") or {}
        def_block = "\n".join(f"- {k}: {v}" for k, v in defs.items())
        user = (
            f"Protocol Title: {item.get('protocol_title', '')}\n\n"
            f"{item.get('protocol_text', '')}\n\n"
            f"Allowed flaw codes: [{codes}]\n{def_block}\n\n"
            "Some protocols are clean controls with ZERO flaws. Return a concise audit, then end your "
            "final line with exact JSON array format: `FINAL_FLAW_CODES: [\"CODE_1\", ...]` (or `FINAL_FLAW_CODES: []` if clean)."
        )
        return system, user
    user = (
        f"{item.get('question', '')}\n\n"
        "Ensure your final line strictly matches: `FINAL_ANSWER: <value>`."
    )
    return system, user


def parse_response(item: dict[str, Any], text: str, mode: str) -> dict[str, Any]:
    if mode == "mcq":
        m = re.search(r"FINAL_ANSWER:\s*([ABCDEF])\b", text, re.IGNORECASE)
        if not m:
            m = re.match(r"^\s*([ABCDEF])(?:[.):\s-]|$)", text.strip(), re.IGNORECASE)
        return {"id": item["id"], "choice": m.group(1).upper() if m else "", "reasoning": text}
    if mode == "protocol_audit":
        allowed = set(item.get("allowed_flaw_codes", []))
        m = re.search(r"FINAL_FLAW_CODES:\s*(\[.*?\])", text, re.IGNORECASE | re.DOTALL)
        codes: list[str] = []
        if m:
            try:
                parsed = json.loads(m.group(1))
                if isinstance(parsed, list):
                    codes = [str(c).strip().upper() for c in parsed if str(c).strip().upper() in allowed]
            except json.JSONDecodeError:
                pass
        return {"id": item["id"], "flaw_codes": sorted(set(codes)), "reasoning": text}
    m = re.search(r"FINAL_ANSWER:\s*(.+)$", text.strip(), re.IGNORECASE | re.MULTILINE)
    ans = m.group(1).strip().strip("`\"' ") if m else text.strip().splitlines()[-1].strip()
    return {"id": item["id"], "answer": ans, "reasoning": text}


def call_model(
    provider: str,
    model: str,
    system: str,
    user: str,
    *,
    api_key: str,
    base_url: str,
    timeout: int = 90,
) -> str:
    if provider == "anthropic":
        url = base_url or PROVIDER_DEFAULTS["anthropic"][0]
        payload = {
            "model": model,
            "max_tokens": 1024,
            "temperature": 0,
            "system": system,
            "messages": [{"role": "user", "content": user}],
        }
        headers = {
            "Content-Type": "application/json",
            "x-api-key": api_key,
            "anthropic-version": "2023-06-01",
            "User-Agent": USER_AGENT,
        }
        req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=headers)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        return "".join(b.get("text", "") for b in data.get("content", []) if b.get("type") == "text")

    if provider == "gemini":
        url_tpl = base_url or PROVIDER_DEFAULTS["gemini"][0]
        url = f"{url_tpl.format(model=model)}?key={api_key}"
        payload = {
            "systemInstruction": {"parts": [{"text": system}]},
            "contents": [{"role": "user", "parts": [{"text": user}]}],
            "generationConfig": {"temperature": 0},
        }
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json", "User-Agent": USER_AGENT},
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        cands = data.get("candidates") or []
        parts = (cands[0].get("content") or {}).get("parts") or [] if cands else []
        return "".join(p.get("text", "") for p in parts)

    url = base_url or PROVIDER_DEFAULTS[provider][0]
    if not url:
        raise ValueError("--base-url is required for --provider openai-compat")
    payload = {
        "model": model,
        "temperature": 0,
        "messages": [
            {"role": "system", "content": system},
            {"role": "user", "content": user},
        ],
    }
    headers = {"Content-Type": "application/json", "User-Agent": USER_AGENT}
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"
    req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return str(data["choices"][0]["message"]["content"])


def run_self_test() -> int:
    for suite, spec in SUITE_SPECS.items():
        items = load_suite_items(suite)
        assert len(items) > 0, f"Empty suite {suite}"
        sys_p, usr_p = build_prompt(items[0], spec["mode"])
        assert len(sys_p) > 20 and len(usr_p) > 40
        if spec["mode"] == "mcq":
            parsed = parse_response(items[0], "Rationale.\nFINAL_ANSWER: B", "mcq")
            assert parsed["choice"] == "B"
        elif spec["mode"] == "protocol_audit":
            code = items[0]["allowed_flaw_codes"][0]
            parsed = parse_response(items[0], f"Audit.\nFINAL_FLAW_CODES: [\"{code}\"]", "protocol_audit")
            assert parsed["flaw_codes"] == [code]
        else:
            parsed = parse_response(items[0], "Work.\nFINAL_ANSWER: 42", "open")
            assert parsed["answer"] == "42"
    print(
        f"[run_eval self-test] PASS — Verified all {len(SUITE_SPECS)} MyelofibrosisBench-v2.0 suites "
        f"({', '.join(f'{k}={len(load_suite_items(k))}' for k in SUITE_SPECS)})."
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="MyelofibrosisBench-v2.0 1-Command Zero-Dependency Runner")
    parser.add_argument("--provider", choices=tuple(PROVIDER_DEFAULTS.keys()), default="openai")
    parser.add_argument("--model", type=str, default="")
    parser.add_argument("--suite", choices=tuple(SUITE_SPECS.keys()), default="mf_adversarial_open")
    parser.add_argument("--base-url", type=str, default="")
    parser.add_argument("--api-key", type=str, default="")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--output-preds", type=Path, default=None)
    parser.add_argument("--submit", action="store_true", help="Grade & publish to live leaderboard API.")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()

    if args.self_test:
        return run_self_test()
    if not args.model:
        parser.error("--model is required (or pass --self-test).")

    env_var = PROVIDER_DEFAULTS[args.provider][1]
    api_key = args.api_key or (os.environ.get(env_var, "") if env_var else "")
    if env_var and not api_key and args.provider != "ollama":
        parser.error(f"Missing API key: set {env_var} or pass --api-key.")

    spec = SUITE_SPECS[args.suite]
    items = load_suite_items(args.suite)
    if args.limit > 0:
        items = items[: args.limit]

    preds: list[dict[str, Any]] = []
    for idx, item in enumerate(items, start=1):
        sys_p, usr_p = build_prompt(item, spec["mode"])
        raw = call_model(args.provider, args.model, sys_p, usr_p, api_key=api_key, base_url=args.base_url)
        pred = parse_response(item, raw, spec["mode"])
        preds.append(pred)
        print(f"[{idx}/{len(items)}] {item['id']} -> {pred.get('choice') or pred.get('answer') or pred.get('flaw_codes')}")

    if args.output_preds:
        args.output_preds.write_text("\n".join(json.dumps(p, ensure_ascii=False) for p in preds) + "\n", encoding="utf-8")

    # Local evaluation via evaluate_agent.py if present
    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here))
    import evaluate_agent  # type: ignore

    if spec["mode"] == "mcq":
        report = evaluate_agent.evaluate_predictions(items, preds)
    elif spec["mode"] == "protocol_audit":
        report = evaluate_agent.score_protocol_audit(items, preds)
    else:
        report = evaluate_agent.score_open_suite(items, preds, label=args.suite)
    evaluate_agent.print_summary(report)

    if args.submit:
        res = evaluate_agent.grade_via_api(
            preds,
            args.model,
            GRADE_API_URL,
            benchmark_key=spec["api_benchmark"],
            publish=True,
        )
        print(f"\nHosted Edge Grader (HTTP {res['http_status']}):")
        print(json.dumps(res["data"], indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
