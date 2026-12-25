"""Integer price certificates for the 48-compartment refinement model, K=12..14."""
import json
import sys
from pathlib import Path

from independent import branch_domains, load, require
from verify15 import check


def audit12_14(root):
    graph, names = load(root)
    ds = branch_domains(graph, names)
    path = Path(__file__).with_name("prices12_14.json")
    prices = json.loads(path.read_text(encoding="utf8"))
    lower = {12: 452, 13: 366, 14: 296}
    grid = {(c["k"], tuple(c["branch"])) for c in prices}
    require(len(prices) == len(grid) and grid == {(k, b) for k in lower for b in ds},
            "every K and branch exactly once")
    for c in prices:
        k = c["k"]
        value = check(c, names, graph, ds[tuple(c["branch"])], lower[k] - 1)
        require(value >= lower[k], (k, value))
    print("PASS K=12..14 under 48-compartment refinement, lower bounds", lower)
    return lower


if __name__ == "__main__":
    audit12_14(Path(sys.argv[1]))
