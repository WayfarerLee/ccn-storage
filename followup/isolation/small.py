"""Check branch prices and feasible witnesses for K=12..15. Exact for K=15 after additional exclusions."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from verify_prices import check_price, require

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def verify(root):
    sys.path.insert(0, str(root.resolve()))
    from ccn.conflict import leaves
    from ccn.data import IDS, minimum
    from ccn.graph import graph

    g = graph()
    require(g.shape == (767, 767) and g.sum() == 201324 and not g.diagonal().any()
            and np.array_equal(g,g.T) and np.isin(g,[0,1]).all(), "changed graph")
    found, names = leaves()
    require(set(found) == {("T0752",), ("T0798","T0681"), ("T0798","T0738")}, "branches")
    require(len(set(names)) == 48 and g[np.ix_(names,names)].sum() == 48*47, "clique")
    claims = read("bounds_12_15.csv")
    require([int(r["k"]) for r in claims] == list(range(12,16)), "K")
    certificates = json.loads((HERE / "prices_small.json").read_text(encoding="utf8"))
    grid = {}
    for c in certificates:
        b, k = tuple(c["branch"]), c["k"]
        require((b,k) not in grid, "duplicate price")
        lb, num, den, stats = check_price(c,found[b],names,IDS,g)
        grid[b,k] = lb
        print("K",k,*b,"ceiling",str(num)+"/"+str(den),lb,"nodes",*stats)
    require(set(grid) == {(b,k) for b in found for k in range(12,16)}, "incomplete prices")
    rows = read("witnesses_12_15.csv")
    require([r["target_id"] for r in rows] == list(IDS), "record ids")
    from small_tight import audit12_14
    extra = audit12_14(root)
    for row in claims:
        k = int(row["k"])
        lower = min(grid[b,k] for b in found)
        if k in extra:
            lower = max(lower, extra[k])
        if k == 15:
            from verify15 import audit15
            lower = max(lower, audit15(root))
        group, cell = [np.array([int(r[key+str(k)]) for r in rows]) for key in ("group","color")]
        require(len(set(group)) == k and len(set(cell)) == len(set(zip(group,cell))) == 48, "refinement")
        require(not g[cell[:,None] == cell].any(), "edge in a cell")
        initial = minimum(k)
        free = int(g[initial[:,None] == initial].sum())//2
        upper = int(g[group[:,None] == group].sum())//2
        require((free, lower, upper) == tuple(int(row[key]) for key in ("free","lower","upper")), "claim")
        require(free < lower <= upper, "impossible interval")
        print("PASS K",k,"unrestricted",free,"conditional",lower,upper,"final 0")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))

