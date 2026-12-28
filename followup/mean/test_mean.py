"""Exhaustive tests of the two relaxations and corrupted-certificate checks."""
from itertools import combinations, product
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import numpy as np

import verify as v


def rejects(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise RuntimeError("failed to reject an invalid certificate")


def check_graph(rng, n):
    a = [rng.randint(1, 3) for _ in range(n)]
    gain = [rng.randint(-4, 15) for _ in range(n)]
    penalty = rng.randint(1, 6)
    edges = list(combinations(range(n), 2))
    w = [[0] * n for _ in a]
    for i, j in edges:
        w[i][j] = w[j][i] = rng.randrange(3)
    degree = [sum(i * j for i, j in zip(row, a)) for row in w]

    def utility(x):
        return sum(i * j for i, j in zip(x, gain)) - penalty * sum(
            x[i] * x[j] * w[i][j] for i, j in edges)

    exact = max(utility(x) for x in product(*(range(amt + 1) for amt in a)))
    corner = max(utility(x) for x in product(*((0, amt) for amt in a)))
    v.require(corner == exact, "single block rounding")
    order = [i for i in range(n) if gain[i] > 0]
    rng.shuffle(order)
    v.require(v.upper_dp(a, w, gain, penalty, order) >= exact, "invalid DP upper bound")
    v.prove_cap(a, w, degree, gain, penalty, exact)
    rejects(v.prove_cap, a, w, degree, gain, penalty, exact - 1)
    if n <= 4:
        def two_blocks(choice):
            x, y = zip(*choice)
            cross = sum((x[i] * y[j] + y[i] * x[j]) * w[i][j] for i, j in edges)
            return utility(x) + utility(y) - cross

        all_states = [[(i, j) for i in range(amt + 1) for j in range(amt - i + 1)] for amt in a]
        corners = [[(0, 0), (amt, 0), (0, amt)] for amt in a]
        optimum = max(map(two_blocks, product(*all_states)))
        v.require(max(map(two_blocks, product(*corners))) == optimum, "two-block rounding")


def damaged():
    path = v.HERE / "mean3.npz"
    with np.load(path, allow_pickle=False) as archive:
        fields = {key: archive[key] for key in archive.files}
    a = [1] * v.M
    w = [[0] * v.M for _ in a]
    with TemporaryDirectory() as folder:
        out = Path(folder) / "bad.npz"
        for field, update, message in [
                ("alpha", np.array(1, np.int64), "sign"),
                ("B", np.full_like(fields["B"], 2**62), "overflow"),
                ("p", np.full_like(fields["p"], 10**18), "invalid Gram support"),
                ("tangents", np.array([0], np.int64), "certificate type")]:
            np.savez(out, **{**fields, field: update})
            try:
                v.certify_gram(a, w, out)
            except ValueError as exc:
                v.require(message in str(exc), str(exc))
                continue
            raise RuntimeError(field)


if __name__ == "__main__":
    rng = random.Random(7261823)
    for n in range(2, 8):
        for _ in range(12):
            check_graph(rng, n)
    damaged()
    print("PASS 72 single-block and 36 two-block integer cases, 72 false caps rejected,")
    print("     four malformed integer certificate tests.")
