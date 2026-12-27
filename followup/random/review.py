"""Regenerate all CCN random inventory trials in a clean workspace, then audit them."""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
TRIALS = "trials.jsonl"
FINGERPRINT = "ba1df0199349ec7350d8c64c48490a01bf0aee23ccef4363644ea94482b71921"


def lf(path):
    return path.read_bytes().replace(b"\r\n", b"\n")


def check(path, digest):
    if sha256(lf(path)).hexdigest() != digest:
        raise ValueError("SHA-256 mismatch in " + path.name)


def validate():
    check(ROOT / "expected.json", "d4826f431f16a49c2e0231bbf78f0ab33b46808782d9baddec808094329b6f17")
    manifest = json.loads(lf(ROOT / "expected.json"))
    if manifest["results"].get(TRIALS) != FINGERPRINT:
        raise ValueError("Expected trial fingerprint missing or changed")
    for section in manifest.values():
        for name, digest in section.items():
            if Path(name).name != name:
                raise ValueError("File names only")
            if name != TRIALS:
                check(ROOT / name, digest)
    print("PASS published inputs, programs and comparison files (LF SHA-256)", flush=True)
    return manifest


def examples(out):
    def key(row):
        return row["scope"], int(row["n"]), int(row["rep"])

    with (out / "exceptions.csv").open(encoding="utf-8-sig") as fp:
        cases = {key(r) for r in csv.DictReader(fp)}
    with (out / "minimum_start.csv").open(encoding="utf-8-sig") as fp:
        cases.add(key(next(r for r in csv.DictReader(fp) if r["changed"] == "1")))
    with (out / "noncolor.jsonl").open("rb") as fp:
        cases.add(key(json.loads(next(fp))))
    with (out / TRIALS).open("rb") as src, (out / "examples.jsonl").open("xb") as dst:
        for line in src:
            t = json.loads(line)
            if t["rep"] == 1 or key(t) in cases:
                dst.write(line)


def review(out, manifest, workers):
    for name, digest in manifest["source"].items():
        (out / name).write_bytes(lf(ROOT / name))
        check(out / name, digest)
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")

    def run(name, *args):
        print("---", name, flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", name, *args],
                       env=env, cwd=out, check=True)

    run("simulate.py", str(workers))
    check(out / TRIALS, FINGERPRINT)
    print("PASS trials.jsonl SHA-256", FINGERPRINT, flush=True)
    run("check_trials.py", "--workers", str(min(workers, 3)))
    run("refine.py", ".", "refined.jsonl", "20000")
    run("check_minimum.py")
    run("matched.py")
    run("sensitivity.py")
    run("summarize.py")
    examples(out)
    for name, digest in manifest["results"].items():
        check(out / name, digest)
    validate()
    print("PASS all 5500 trials, all bounds, 75 revised starts and all",
          len(manifest["results"]), "regenerated files (LF SHA-256)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Keep outputs in a new directory")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    if not 1 <= args.workers <= 32:
        parser.error("Use 1 to 32 workers")
    manifest = validate()
    if args.output is None:
        with TemporaryDirectory(prefix="ccn-random-") as temp:
            review(Path(temp), manifest, args.workers)
    else:
        dest = args.output.resolve()
        dest.mkdir(parents=True, exist_ok=False)
        review(dest, manifest, args.workers)
        print("Verified output directory", dest)


if __name__ == "__main__":
    main()
