"""Public snapshot checks, cell-level coverage and evidence. Run python -m ccn.review."""
import csv
import hashlib
import json
import platform
import subprocess
import sys
from collections import Counter
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def cell_status(number, expected, actual):
    if number != "text" and actual is None:
        return "not_checked"
    if number != "text":
        actual = " ".join(str(actual).split())
    return "match" if actual == expected else "different"


def evidence():
    from .minimum import certificates, minimum_groups
    from .data import MATERIALS, PAIR_LEVEL
    from .review_evidence import collect
    import numpy as np
    from .graph import base

    if len(certificates()) != 171:
        raise ValueError("minimum_groups.json must contain 171 distinct claims")
    tested = {name: minimum_groups(name)[0] for name in certificates()}
    selected = {k: tested[k] for k in ("base", "without35", "official", "any alternative")}
    if list(selected.values()) != [48, 34, 46, 49]:
        raise ValueError(selected)
    labels = base()[np.triu_indices(len(MATERIALS), 1)]
    totals = np.bincount(labels, minlength=3).tolist()
    source = dict(Counter(row["evidence"] for row in MATERIALS))
    if totals != [123930, 69169, 100662] or source.get("official") != 559:
        raise ValueError((source, totals))
    return {"records": len(MATERIALS), "origin": source, "rules": sum(a <= b for a, b in PAIR_LEVEL),
            "pairs": dict(zip(["compatible", "caution", "incompatible"], totals)),
            "minimum_groups": tested, **collect()}


def run(report):
    if not __debug__:
        raise ValueError("Run without -O or PYTHONOPTIMIZE")
    subprocess.run([sys.executable, "-B", str(ROOT / "tools" / "hashes.py"), "--check"], check=True)
    report["file_check"] = "pass"
    report["packages"] = {p: version(p) for p in ("numpy", "scipy", "networkx")}
    from .check import compare

    rows = []

    def record(number, row, col, want, got):
        rows.append([number, row, col, cell_status(number, want, got), want, got])

    good, bad, excluded = compare(save=RESULTS / "tables.csv", on_cell=record)
    if (RESULTS / "tables.csv").is_file() and rows:
        report["outputs"].append("tables.csv")
    with (RESULTS / "cells.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["table", "row_or_key", "column", "status", "expected", "recomputed",
                    "edition5_table", "edition5_column"])
        for row in rows:
            number, _, col = row[:3]
            target = {"2.5": "2.6", "3.11": "3.15"}.get(number, number)
            w.writerow([*row, target, col + 1 if number == "다.2" and col >= 3 else col])
    report["outputs"].append("cells.csv")
    table_ids = {r[0] for r in rows if r[0] != "text"}
    text = sum(r[0] == "text" for r in rows)
    by_status = Counter(r[3] for r in rows)
    report["coverage"] = {"tables": len(table_ids), "text": text, "matched": good,
                          "differences_or_errors": bad, "not_checked": excluded,
                          "listing_matches": sum(r[0] in ("다.1", "다.2") and r[3] == "match" for r in rows)}
    # The public edition is frozen. A shorter or silently excluded comparison must not pass.
    if ((len(table_ids), text, good, bad, excluded) != (49, 36, 7546, 0, 428)
            or by_status != Counter(match=7546, not_checked=428)):
        raise ValueError("Unexpected coverage or mismatch. Inspect tables.csv and cells.csv.")
    report["evidence"] = evidence()
    from . import claims, edition5_analysis, edition5_search, rg48
    report["claim_index"] = claims.check()
    events = rg48.audit()
    with (RESULTS / "rg48.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(events[0]))
        writer.writeheader()
        writer.writerows(events)
    report["outputs"].append("rg48.csv")
    report["rg48"] = {key: dict(Counter(r[key] for r in events))
                      for key in ("old", "v5", "followup", "method")}
    report["rg48"]["open"] = [r["event_id"] for r in events if r["followup"] == "U"]
    report["analysis"] = edition5_analysis.collect()
    report["search_logs"] = edition5_search.collect()
    report["status"] = "pass"


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / "review.json"
    report = {"status": "incomplete", "schema": 2, "outputs": [], "python": platform.python_version(),
              "platform": platform.system(), "file_check": "not_verified",
              "scope": "Public snapshot only. See REVIEW.md for coverage and interpretation.",
              "outside_this_run": ["full bounds for 98 cases", "retraining", "search replay",
                                   "Table 4.8 independent M/A proofs for K2..14", "private inventory", "chemical validation"]}
    path.write_text(json.dumps(report), encoding="utf-8")
    try:
        report["manifest_sha256"] = hashlib.sha256((ROOT / "SHA256SUMS.txt").read_bytes()).hexdigest()
        run(report)
    except Exception as exc:
        report["status"] = "failed"
        report["error"] = f"{type(exc).__name__}: {exc}"
        print(report["error"], file=sys.stderr)
    path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("results/review.json", report["status"])
    if report["status"] != "pass":
        return 1
    print("공개판 대조 통과 · 최소 군 수 증명서 171건 · 32군 경고 합계 · 22~26군 격리")
    print("Table 4.8 최초 446·836·18 / d13a043 446·850·4 · results/rg48.csv (개정 본표는 python -B followup/adjudication/check.py)")
    print("최신 분류 449·851·0 및 16~21군 증명은 python -m ccn.followup 명령입니다.")
    print("제외한 428칸은 results/cells.csv의 not_checked를 확인하십시오.")
    print("98건 하한과 Table 4.8의 M/A 전제 재증명은 python -m ccn.edition5 명령입니다.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
