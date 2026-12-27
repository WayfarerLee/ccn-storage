"""Run the public fifth-edition verification from a clean checkout."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

from .data import ROOT
from . import bounds, rg48_bounds, rg48_covers

RESULTS = ROOT / "results"


def execute(report, workers, all_checks):
    def run(*args):
        print("python", *args, flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", *args], cwd=ROOT, check=True)
        report["commands"].append(list(args))

    if not __debug__:
        raise ValueError("Disable PYTHONOPTIMIZE")
    run("-m", "ccn.review")
    run("-m", "ccn.price_trace")
    report["manifest_sha256"] = hashlib.sha256((ROOT / "SHA256SUMS.txt").read_bytes()).hexdigest()
    run("webapp/build.py", "--check")
    run("tools/public_recount.py", ".", "--summary")
    if all_checks and not shutil.which("node"):
        raise RuntimeError("Node.js is required for --all")
    with tempfile.TemporaryDirectory() as folder:
        programs = bounds.compiler(folder)
        if not programs:
            raise RuntimeError("C++17 compiler required")
        run("-m", "ccn", "prove", "--workers", str(workers), "--programs", folder)
        # The temporary build directory is specific to this run.
        report["commands"][-1] = report["commands"][-1][:-2]
        with (RESULTS / "bounds.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        if (len(rows) != 98 or len({(r["judgment"], r["groups"]) for r in rows}) != 98
                or any(r["incompatible_pairs_of_allocation"] != r["proved_lower_bound"] for r in rows)):
            raise ValueError("98 lower bounds required")
        report["global_bounds"] = len(rows)
        print("Table 4.8 / K=5..14", flush=True)
        report["covers"] = rg48_covers.verify_prices(programs["price"])
        report["integer_candidates"] = rg48_bounds.verify_middle()
        print("Table 4.8 / K=2..4", flush=True)
        report["branch_nodes"] = rg48_bounds.verify_small(programs["partition"], workers)
        if set(report["branch_nodes"]) != {2, 3, 4}:
            raise ValueError("missing branch proofs")
    report["rg48"] = json.loads((RESULTS / "review.json").read_text(encoding="utf-8"))["rg48"]
    run("-m", "ccn.followup", *(["--slow"] if all_checks else []))
    report["followup"] = json.loads((RESULTS / "followup.json").read_text(encoding="utf-8"))
    if report["followup"]["status"] != "pass":
        raise ValueError("Supplementary proof checks failed")
    run("followup/isolation/verify48.py", ".", "--workers", str(workers))
    with (ROOT / "followup/isolation/results48.csv").open(encoding="utf-8-sig") as f:
        report["isolation48"] = [dict((k, int(v)) for k, v in r.items()) for r in csv.DictReader(f)]
    if all_checks:
        run("-m", "unittest", "-v")
        run("-m", "ccn", "search", "--strict", "--workers", str(workers))
        for seed in (20261103, 20261104, 20261105):
            run("-m", "ccn", "retrain", "--strict", "--seed", str(seed), "--workers", str(workers))
    run("tools/hashes.py", "--check")
    report["status"] = "pass"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    parser.add_argument("--all", action="store_true", help="also run tests, strict fixed-budget replay and retraining")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    RESULTS.mkdir(exist_ok=True)
    file = RESULTS / "edition5.json"
    report = {"status": "incomplete", "commands": [], "workers": args.workers, "all": args.all,
              "scope": "Public computation only. Exclusions and coverage in CLAIMS.csv and review.json."}
    file.write_text(json.dumps(report), encoding="utf-8")
    start = time.monotonic()
    try:
        execute(report, args.workers, args.all)
    except Exception as exc:
        report.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        report["seconds"] = round(time.monotonic() - start, 2)
        file.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print("results/edition5.json", report["status"])


if __name__ == "__main__":
    main()
