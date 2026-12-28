"""Check the integer assignment bound against complete permutations."""
import itertools
import random
import numpy as np
from middle import reduced_cost


def check(matrix):
    n = len(matrix)
    opt, penalty = reduced_cost(matrix)
    forced = [[10**9] * n for _ in range(n)]
    for perm in itertools.permutations(range(n)):
        cost = sum(int(matrix[i, j]) for i, j in enumerate(perm))
        for i, j in enumerate(perm):
            forced[i][j] = min(forced[i][j], cost)
    assert opt == min(map(min, forced))
    assert np.array_equal(opt + penalty, np.array(forced))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without python -O")
    rng = random.Random(321526)
    for n in range(1, 8):
        for t in range(12):
            m = t % 4
            check(np.array([[rng.randint(-m, m) for _ in range(n)] for _ in range(n)]))
    print("PASS 84 matrices. The minimum and every forced-edge cost agree with exhaustive assignments.")
