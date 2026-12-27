"""Read-only independent consistency and witness checks for the random inventory experiment.

    python -B check_trials.py
    python -B check_trials.py --root DIRECTORY [--workers 2]

Requires NumPy. The frozen population and rule tables are inputs; this does not
reconstruct the source census, prove absence of a better colouring, certify the
search scores as globally minimal, or test the experimental design.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path
import random

import numpy as np


SCOPES = ('all', 'strict', 'novel', 'holdout')
LABELS = {'Compatible': 0, 'Caution': 1, 'Incompatible': 2}
INPUTS = ('population.csv', 'rules.csv', 'trials.jsonl')


def check(condition, what):
    if not condition:
        raise ValueError(what)


def digest(path):
    with path.open('rb') as stream:
        h = sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def source_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def prepare(root):
    rows = source_rows(root / 'population.csv')
    rows.sort(key=lambda row: int(row['profile_id']))
    check([int(r['profile_id']) for r in rows] == list(range(1, 1116)), 'profile IDs')
    profiles = []
    for row in rows:
        values = [int(x) for x in row['rg_ids'].split(';')]
        check(len(values) == len(set(values)) > 0, 'duplicate or missing group')
        profiles.append(tuple(sorted(values)))
    check(len(set(profiles)) == len(profiles), 'duplicate profile')

    pools = {}
    for scope in SCOPES:
        weights = [int(row[scope]) for row in rows]
        check(all(0 <= n <= int(row['all']) for n, row in zip(weights, rows)),
              'scope weights')
        pools[scope] = np.repeat(np.arange(len(rows), dtype=np.int32), weights)
    check(all(int(row['all']) > 0 for row in rows), 'empty population profile')

    # Construct profile-pair grades by nonzero incidence products. No saved
    # matrices, edge files or stored inventory labels are used to infer grades.
    codes = {g: i for i, g in enumerate(sorted(set().union(*map(set, profiles))))}
    check(len(codes) == 68, 'group universe')
    m = len(codes)
    grade = np.full((m, m), -1, dtype=np.int8)
    for rule in source_rows(root / 'rules.csv'):
        a, b = codes[int(rule['rg_a'])], codes[int(rule['rg_b'])]
        check(grade[a, b] == -1, 'duplicated rule')
        grade[a, b] = grade[b, a] = LABELS[rule['grade']]
    check(grade.min() >= 0, 'missing rule')
    check(np.bincount(grade[np.triu_indices(m)]).tolist() == [1036, 586, 724],
          'grade frequencies')
    rg = [[codes[g] for g in row] for row in profiles]
    member = np.zeros((len(rg),m),float)
    for j,idx in enumerate(rg):member[j,idx]=1
    matrix = np.zeros((len(rg),len(rg)),dtype=np.int8)
    for t in (1,2):matrix[(member @ (grade==t).astype(float) @ member.T)>0]=t
    check(np.array_equal(matrix, matrix.T), 'asymmetric profile grades')
    # Keep the diagonal: two distinct sheets sharing the same groups can be I.
    return pools, matrix


def integer(obj, key):
    value = obj[key]
    check(type(value) is int and value >= 0, 'invalid integer: ' + key)
    return value


def vector(obj, key, length, upper):
    values = obj[key]
    check(type(values) is list and len(values) == length
          and all(type(x) is int and 0 <= x < upper for x in values),
          'invalid vector: ' + key)
    return np.asarray(values, dtype=np.int32)


def pair_counts(matrix, labels=None):
    # Each unordered pair occurs twice; self comparisons have been suppressed.
    sub = matrix if labels is None else matrix[labels[:, None] == labels]
    return int(np.count_nonzero(sub == 2)) // 2, int(np.count_nonzero(sub == 1)) // 2


def unique_keys(items):
    result = dict(items)
    check(len(result) == len(items), 'duplicate JSON key')
    return result


def audit(row, pools, profile_matrix):
    scope = row['scope']
    check(scope in SCOPES, 'unknown scope')
    pool = pools[scope]
    n, rep = integer(row, 'n'), integer(row, 'rep')
    check(1 <= n <= len(pool) and rep >= 1, 'trial dimensions')
    indices = vector(row, 'sample', n, len(pool))
    expected = random.Random(f'ccn-local-v1|{scope}|{n}|{rep}').sample(range(len(pool)), n)
    check(row['sample'] == expected and len(set(expected)) == n, 'sample sequence')
    selected = pool[indices]
    matrix = profile_matrix[selected[:, None], selected]
    np.fill_diagonal(matrix, 0)
    check(len(set(selected.tolist()))==integer(row,'profiles'),'profile count')
    initial = pair_counts(matrix)
    check(initial == (integer(row, 'I'), integer(row, 'C')), 'I or C')

    L, U, G, K = (integer(row, field) for field in ('L', 'U', 'G', 'K'))
    check(1 <= L <= min(U, G) and max(U, G) <= n and K == (U + 1) // 2,
          'L, U, G or K')
    clique = vector(row, 'clique', L, n)
    check(len(set(row['clique'])) == L
          and np.count_nonzero(matrix[np.ix_(clique, clique)] == 2) == L * (L - 1),
          'clique edges')
    colors = vector(row, 'colors', n, U)
    base = vector(row, 'base', n, G)
    size = np.bincount(colors, minlength=U)
    check(size.min() > 0 and np.bincount(base, minlength=G).min() > 0, 'empty group')
    post = pair_counts(matrix, colors)
    check(post == (0, integer(row, 'post_C')), 'final colour I or C')
    check(pair_counts(matrix, base) == (0, integer(row, 'base_C')), 'baseline I or C')

    target_moves = int(np.sort(size)[:U - K].sum())
    check(integer(row, 'M') == target_moves, 'minimum whole-cell moves')
    original = np.arange(U)
    for name in ('hub', 'light', 'plan', 'cap4'):
        mapping = vector(row, name, U, U)
        peak=int(np.bincount(mapping).max())
        check(peak == integer(row,name+'_peak') and (name != 'cap4' or peak <=4),name+' peak')
        kept = mapping == original
        # Every closed cell sends its entire membership to a fixed point.
        # Thus every closure order has one fewer parent at each step, and
        # no record moves twice. Original colours remain separate throughout.
        check(int(kept.sum()) == K and np.array_equal(mapping[mapping], mapping),
              name + ' terminal groups or double transfer')
        check(kept.all() or int(size[kept].min()) >= int(size[~kept].max()),
              name + ' nonminimum closure')
        if name == 'hub':
            check(len(set(mapping[~kept].tolist())) <= 1, name + ' multiple destinations')
        parent = mapping[colors]
        check(np.count_nonzero(parent != colors) == target_moves, name + ' moved count')
        i, c = pair_counts(matrix, parent)
        check(i == integer(row, name + '_I'), name + ' initial I')
        if name != 'hub' or 'hub_C' in row:
            check(c == integer(row, name + '_C'), name + ' initial C')
        check(0 <= i <= initial[0] and post[1] <= c <= initial[1], name + ' nesting')
    return (scope, n, rep), n * (n - 1) // 2


def run(root, workers=1):
    check(workers > 0, 'worker count')
    files = [root / name for name in INPUTS]
    before = [digest(p) for p in files]
    pools, matrix = prepare(root)
    print('PASS 1115 distinct profiles, 68 groups, 2346 unordered rules')
    print('Pool sizes', {name: len(v) for name, v in pools.items()}, flush=True)

    def one(item):
        index, line = item
        try:
            obj = json.loads(line, object_pairs_hook=unique_keys)
            return audit(obj, pools, matrix)
        except Exception as exc:
            raise ValueError(f'trial line {index}: {exc}') from exc

    seen = set()
    checks = Counter()
    pairs = 0
    with files[-1].open(encoding='utf-8-sig') as stream, ThreadPoolExecutor(max_workers=workers) as executor:
        it = enumerate(stream, 1)
        results = map(one, it) if workers == 1 else executor.map(one, it)
        for key, count in results:
            check(key not in seen, 'duplicated (scope, sample size, replicate)')
            seen.add(key)
            checks[key[0]] += 1
            pairs += count
    check(len(seen) > 0, 'empty experiment')
    check(before == [digest(p) for p in files], 'inputs changed during audit')
    for path, signature in zip(files, before):
        print('SHA256', signature, path.name)
    print('PASS', len(seen), 'sample redraws without replacement;', pairs,
          'within-trial pairs including repeated observations across trials')
    print('Observed trial counts', dict(sorted(checks.items())))
    print('PASS all clique witnesses, both colourings and I/C scores')
    print('PASS', 4 * len(seen), 'closure maps, sizes, one-transfer condition, M and supplied costs')
    print('Scope: consistency of observed trials. Coverage, sampling design and global score optimality are separate checks.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, nargs='?')
    parser.add_argument('--root', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    run(args.root or args.directory or Path(__file__).resolve().parent, args.workers)

