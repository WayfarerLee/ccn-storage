"""Compare the compiled verifier against exhaustive partitions of 72 tiny graphs."""
import itertools
import random
import subprocess
import tempfile

from verify4 import check, make_program


def partitions(n):
    """Visit every partition into at most four parts, up to part names."""
    def extend(labels, used):
        if len(labels) == n:
            yield labels
        else:
            for x in range(min(4, used + 1)):
                yield from extend(labels + (x,), max(used, x + 1))
    yield from extend((), 0)


def compare(exe, trial, n, rng):
    pairs = list(itertools.combinations(range(n), 2))
    clique = set(rng.sample(range(n), rng.randrange(2, n)))
    weights = [[0] * n for _ in range(n)]
    for i, j in pairs:
        w = 1 if {i, j} <= clique else rng.choice([0, 0, 0, 1, 2, 5, 50, 100, 300, 1200])
        weights[i][j] = weights[j][i] = w
    # Match the production verifier's input total, leaving clique weights at 1.
    i, j = rng.choice([(i, j) for i, j in pairs if not {i, j} <= clique])
    weights[i][j] += 100662 - sum(weights[v][w] for v, w in pairs)
    weights[j][i] = weights[i][j]
    rules = []
    for _ in range(rng.randrange(1, 14)):
        selected = rng.sample(range(n), rng.randrange(2, 6))
        split = rng.randrange(1, len(selected))
        rules.append((selected[:split], selected[split:]))

    def valid(g):
        for positive, needed in rules:
            h = g[positive[0]]
            if all(g[i] == h for i in positive) and all(g[j] != h for j in needed):
                return False
        return True

    def cost(g):
        return sum(weights[i][j] for i, j in pairs if g[i] == g[j])

    optimum = min(cost(g) for g in partitions(n) if valid(g))
    payload = [*(int(i in clique) for i in range(n)), *(w for r in weights for w in r), len(rules)]
    for positive, needed in rules:
        payload.extend([len(positive), len(positive) + len(needed), *positive, *needed])
    # Only positive thresholds are valid inputs.
    for target in ([optimum, optimum + 1] if optimum else [1]):
        data = " ".join(map(str, [n, 4, target, 0, 1, 0, *payload]))
        result = subprocess.run([exe], input=data.encode("ascii"), capture_output=True)
        words = result.stdout.decode().split()
        context = trial, optimum, target, words
        if target <= optimum:
            check(result.returncode == 0 and words[:3] == ["complete", "0", "1"], context)
        else:
            labels = tuple(map(int, words[2:]))
            check(result.returncode == 3 and words[:1] == ["counterexample"] and
                  len(labels) == n and set(labels) <= set(range(4)) and valid(labels) and
                  cost(labels) == int(words[1]) == optimum, context)
    return optimum


if __name__ == "__main__":
    rng = random.Random(490004)
    with tempfile.TemporaryDirectory(prefix="small4_") as folder:
        app = make_program(folder)
        values = [compare(app, t, 7 + t % 3, rng) for t in range(72)]
    print("PASS exhaustive enumeration vs exact4.cpp on", len(values),
          "small graphs. Positive optima:", sum(x > 0 for x in values))
    print("PASS each optimum + 1 rejected by a verified witness. Every positive optimum passed.")
