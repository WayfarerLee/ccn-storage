"""Supplementary proofs on public data. Run python -m ccn.followup [--slow]."""
import argparse
import csv
import json
import subprocess
import sys
from collections import Counter

from .data import ROOT
from .rg48 import audit

SUP = ROOT / "followup"
OUTPUT = ROOT / "results"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def merge_events(rows, supplement):
    """Keep all earlier ledger columns. Do not modify the cached source list."""
    todo = {r["event_id"]: r for r in rows if r["followup"] == "U"}
    if len(todo) != 4 or len(supplement) != 4:
        raise ValueError("Expected four outstanding cases in d13a043")
    resolved = {}
    for s in supplement:
        eid = f"K{s['k']}-{s['a']}-{s['b']}"
        r = todo.pop(eid, None)
        if r is None or any(r[k] != int(s[k]) for k in ("base_before", "base_after")):
            raise ValueError("Unmatched or duplicate event " + eid)
        lo, hi = int(s["before_min"]), int(s["after_max"])
        if not (0 <= lo <= r["base_before"] and hi >= r["base_after"]):
            raise ValueError("Extrema contradict the primary witness")
        latest = "F" if lo > hi else "W"
        if latest != s["status"] or not (s["before_key"] and s["after_key"]):
            raise ValueError("Invalid evidence " + eid)
        resolved[eid] = dict(latest=latest, before_min=lo, after_max=hi,
                             before_key=s["before_key"], after_key=s["after_key"])
    result = []
    for r in rows:
        data = resolved.get(r["event_id"], dict(latest=r["followup"], before_min="",
                            after_max="", before_key="", after_key=""))
        result.append({**r, **data})
    if todo or len(result) != 1300 or Counter(r["latest"] for r in result) != {"F":449, "W":851}:
        raise ValueError("Incorrect latest event totals")
    return result


def event_rows():
    return merge_events(audit(), read(SUP / "events/events.csv"))


def isolation_rows():
    rows = [{k: int(v) for k, v in r.items()} for name in ("bounds_12_15.csv", "intervals.csv") for r in read(SUP / "isolation" / name)]
    if [r["k"] for r in rows] != list(range(12, 22)) or not all(
        r["free"] < r["lower"] <= r["upper"] for r in rows):
        raise ValueError("Invalid isolation results")
    return rows


def verify(slow=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    OUTPUT.mkdir(exist_ok=True)
    target = OUTPUT / "followup.json"
    report = {"status": "incomplete", "checks": [], "outputs": [],
              "scope": "Public model. Run ccn.edition5 for 98 global bounds and the earlier 446 prerequisites."}

    def save():
        target.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    def run(name, *opts):
        print("Checking", name, *opts, flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", name, *opts], cwd=ROOT, check=True)
        report["checks"].append([name, *opts])

    save()
    try:
        run("tools/hashes.py", "--check")
        run("followup/events/recount.py", ".")
        run("followup/events/prove.py", ".", *(["--slow"] if slow else []))
        events = event_rows()
        report["events"] = {key: {s: sum(row[key] == s for row in events) for s in "FWU"}
                            for key in ("v5", "followup", "latest")}
        run("followup/isolation/verify21.py", ".")
        run("followup/isolation/crosscheck.py", ".")
        run("followup/isolation/exclude.py", ".")
        run("followup/isolation/independent.py", ".")
        run("followup/isolation/small.py", ".")
        report["isolation"] = isolation_rows()
        report["isolation_scope"] = ("Historical K=12..14 intervals and K=15..21 proofs. "
                                     "Use followup/isolation/verify48.py . --full for the current table.")
        run("followup/sensitivity/verify.py", ".")
        cases = read(SUP / "sensitivity/cases.csv")
        report["six"] = {name: dict(Counter(r[name] for r in cases))
                         for name in ("min_groups", "A_cells", "B_cells")}
        with (OUTPUT / "rg48_latest.csv").open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(events[0]))
            writer.writeheader()
            writer.writerows(events)
        report["outputs"].append("rg48_latest.csv")
        report["status"] = "pass"
    except Exception as exc:
        report.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        save()
    print("Table 4.8", report["events"])
    print("PASS results/followup.json and results/rg48_latest.csv")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slow", action="store_true", help="independent exhaustive event covers")
    verify(parser.parse_args().slow)

