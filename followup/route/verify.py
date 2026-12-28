"""Recompute the lower and upper bounds for the decreasing-K experiment.

Run from a clean checkout with Python 3.10+, the pinned packages and C++17.
The full verification includes the underlying 48 optima and unrestricted proofs.
"""
import argparse
import os
from pathlib import Path
import sys
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--full", action="store_true", help="replay verify48.py --full first")
    group.add_argument("--paths-only", action="store_true", help="skip lower-bound proofs")
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        parser.error("Keep assertions and set a positive number of workers")
    for name in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    os.environ["PYTHONHASHSEED"] = "0"
    sys.path.insert(0, str(HERE))
    import route_data

    def replay(script, *params):
        print(">>>", script, *params, flush=True)
        subprocess.run([sys.executable, "-B", "followup/" + script, *params], cwd=ROOT, check=True)

    if args.full:
        replay("isolation/verify48.py", ".", "--workers", str(args.workers), "--full")
    if args.paths_only:
        replay("route/route_data.py")
        return

    table, detail = route_data.costs()
    replay("route/prefix/verify.py", ".")
    from suffix import suffix
    from middle import middle
    from temporal import verify_temporal
    import projection
    import bridge
    small = suffix.solve(ROOT, args.workers)
    f, sizes, reps = projection.families(ROOT, args.workers)
    exact = verify_temporal.verify(ROOT, f, sizes, reps, small[4])
    states = middle.solve(ROOT)
    bounds = bridge.audit(ROOT, f, sizes, reps, states, small[4], exact)
    route_data.report(table, detail, bounds)
    print("PASS fixed origin, 48 successive refinements, bounds and terminal statuses.")
    if not args.full:
        print("Conditional optima used as inputs. Use --full to also prove those optima.")


if __name__ == "__main__":
    main()
