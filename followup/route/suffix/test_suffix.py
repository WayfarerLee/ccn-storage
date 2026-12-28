"""Exhaustive tiny instances. Compare the complete sets of optimal partitions."""
from itertools import combinations
import random
import subprocess
import tempfile
from suffix import check, compile_cpp


def canonical(v):
    names = {}
    return tuple(names.setdefault(i, len(names)) for i in v)


def all_parts(n, k, prefix=(), used=0):
    if len(prefix) == n:
        yield prefix
    else:
        for a in range(min(k, used+1)):
            yield from all_parts(n, k, prefix+(a,), max(used, a+1))


def compare(app, k, n, rng):
    pairs = list(combinations(range(n), 2))
    core = set(rng.sample(range(n), rng.randrange(2, n)))
    w = [[0]*n for _ in range(n)]
    for i, j in pairs:
        w[i][j] = w[j][i] = 1 if {i, j} <= core else rng.choice([0, 0, 1, 2, 4, 12])
    i, j = rng.choice([(i, j) for i, j in pairs if not {i, j} <= core])
    w[i][j] += 100662-sum(w[x][y] for x, y in pairs)
    w[j][i] = w[i][j]
    rules = []
    for _ in range(rng.randrange(9)):
        v = rng.sample(range(n), rng.randrange(2, 6))
        a = rng.randrange(1, len(v))
        rules.append((v[:a], v[a:]))

    def allowed(labels):
        for positive, needed in rules:
            group = labels[positive[0]]
            if all(labels[x] == group for x in positive) and not any(labels[x] == group for x in needed):
                return False
        return True

    costs = {p: sum(w[x][y] for x, y in pairs if p[x] == p[y])
             for p in all_parts(n, k) if allowed(p)}
    optimum = min(costs.values())
    want = {p for p in costs if costs[p] == optimum}
    payload = [*(int(x in core) for x in range(n)), *(v for r in w for v in r), len(rules)]
    for pos, required in rules:
        payload.extend([len(pos), len(pos)+len(required), *pos, *required])
    found = set()
    for piece in range(3):
        line = " ".join(map(str, [n, k, optimum+1, piece, 3, 2, *payload]))
        run = subprocess.run([app], text=True, input=line, check=True, capture_output=True)
        lines = run.stdout.splitlines()
        check(lines.pop().startswith(f"complete {piece} 3 "), "piece")
        found.update(canonical(s) for s in lines)
    check(found == want, (n, k, optimum, want-found, found-want))
    return len(found)


if __name__ == "__main__":
    rng = random.Random(4105208)
    with tempfile.TemporaryDirectory() as tmp:
        app = compile_cpp(tmp)
        sizes = [compare(app, k, 7 + i % 3, rng) for k in (2, 3, 4) for i in range(24)]
    print("PASS 72 tiny graphs. Every optimal partition matched, including",
          sum(n > 1 for n in sizes), "instances with ties.")
