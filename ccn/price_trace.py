"""Reconcile the two K=27..31 certificates. No optimizer or floating-point prices."""
import csv
import json
import math
from fractions import Fraction
from pathlib import Path

from .data import IDS, CERTIFICATES, ROOT, minimum, read_json
from .graph import classes, graph, inside

KS = list(range(27, 32))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expand(old, cert):
    """Put both witnesses on the same 767 public records, splitting each class equally."""
    blocks = classes(graph("reduced"))
    price = old["price"]
    weights = cert["prices"]
    for values, keys in [(price, set(IDS)), (weights, {IDS[b[0]] for b in blocks})]:
        require(values.keys() <= keys and all(type(x) is int and x > 0 for x in values.values()),
                "unknown key or invalid price")
    require((old["mu"], old["div"]) == (3, 2520), "record scale")
    require((cert["groups"], cert["graph"], cert["limit"], cert["scale"], cert["triples"])
            == (KS, "reduced", 3, 1, []), "class certificate")
    a = [Fraction(price.get(t, 0), old["div"]) for t in IDS]
    b = [Fraction(0)] * len(IDS)
    for block in blocks:
        for i in block:
            b[i] = Fraction(weights.get(IDS[block[0]], 0), len(block))
    return a, b


def maximum(edges, prices):
    """Exact max of w(S)-e(S). Omit zero prices and merge equal-price false twins
    on the support. For fixed outside choices each twin has the same marginal gain,
    so taking the whole block or none attains the maximum.
    """
    d = math.lcm(*(p.denominator for p in prices))
    support = [i for i, p in enumerate(prices) if p > 0]
    grouped = {}
    for i in support:
        key = (edges[i, support].tobytes(), prices[i])
        grouped.setdefault(key, []).append(i)
    blocks = list(grouped.values())
    loss = [[d * len(s) * len(t) if edges[s[0], t[0]] else 0 for t in blocks] for s in blocks]
    gain = [(i, int(prices[s[0]] * d) * len(s)) for i, s in enumerate(blocks)]
    best = nodes = 0
    witness = ()

    def visit(left, value, chosen):
        nonlocal best, nodes, witness
        nodes += 1
        if value > best:
            best, witness = value, chosen
        # Partition the remaining blocks into cliques. Taking j blocks in a
        # clique costs at least d*j*(j-1)/2. Dropping cross costs gives an upper bound.
        upper = value
        rest = sorted(left, key=lambda t: -t[1])
        while rest:
            clique, other = [], []
            for i, x in rest:
                if all(loss[i][j] for j in clique):
                    upper += max(0, x - d * len(clique))
                    clique.append(i)
                else:
                    other.append((i, x))
            rest = other
        if upper <= best:
            return
        pivot, inc = max(left, key=lambda z: (z[1], sum(bool(loss[z[0]][j]) for j, _ in left)))
        rest = [(j, x) for j, x in left if j != pivot]
        visit([(j, x - loss[pivot][j]) for j, x in rest if x > loss[pivot][j]],
              value + inc, chosen + (pivot,))
        visit(rest, value, chosen)

    visit(gain, 0, ())
    members = [i for k in witness for i in blocks[k]]
    check = sum(prices[i] for i in members) - sum(
        int(edges[i, j]) for i in members for j in members if i < j)
    require(check == Fraction(best, d), "maximizing subset")
    return check, len(blocks), nodes, [IDS[i] for i in members]


def verify(output=None):
    old = read_json(CERTIFICATES / "price_records.json")
    cert, = [c for c in read_json(CERTIFICATES / "bounds.json") if c["name"] == "27-31"]
    a, b = expand(old, cert)
    g, h = graph(), graph("reduced")
    require(len(set(IDS)) == len(IDS) == 767 and not (h & ~g).any()
            and int(g.sum()) == 201324 and int(h.sum()) == 201178, "graphs")
    stats = {}
    for name, w in [("records", a), ("classes", b)]:
        pos = [i for i, p in enumerate(w) if p]
        require(all(g[i, j] == h[i, j] for i in pos for j in pos), "support edges")
        for matrix in (g, h):
            blocks = classes(matrix)
            require(len(blocks) == 172 and sum(bool(w[s[0]]) for s in blocks) == 58
                    and all(len({w[i] for i in s}) == 1 for s in blocks), "full classes")
        mx, n, nodes, witness = maximum(g, w)
        require(sum(w) == 112 and mx == 3, "invalid bound")
        stats[name] = dict(positive=len(pos), full_classes=58, support_blocks=n,
                           total=int(sum(w)), maximum=int(mx), nodes=nodes, maximizing_set=witness)
    counts = [sum(bool(x) and bool(y) for x, y in zip(a, b)),
              sum(bool(x) and not y for x, y in zip(a, b)),
              sum(not x and bool(y) for x, y in zip(a, b)),
              sum(bool(x) and bool(y) and x != y for x, y in zip(a, b))]
    require(counts == [120, 15, 14, 14], "support comparison")
    stats.update(common=counts[0], records_only=counts[1], classes_only=counts[2],
                 common_changed=counts[3], optima={})
    for k in KS:
        labels = minimum(k)
        cost = inside(g, labels)
        require(len(set(labels)) == k and min(labels) > 0 and cost == 112 - 3*k, f"K={k}")
        stats["optima"][k] = cost
    if output:
        path = Path(output)
        path.mkdir(parents=True, exist_ok=True)
        with (path / "price_trace.csv").open("w", newline="", encoding="utf-8-sig") as f:
            rows = csv.writer(f)
            rows.writerow(["id", "record_price", "class_price_per_record", "support"])
            for t, x, y in zip(IDS, a, b):
                rows.writerow([t, str(x), str(y), "both" if x and y else "record" if x else "class" if y else "neither"])
        (path / "price_trace.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    return stats


if __name__ == "__main__":
    print(json.dumps(verify(ROOT / "results"), indent=2))
