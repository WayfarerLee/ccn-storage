# Chemical compatibility network and segregated storage: data and computations

Data, programs, optimality proofs and web app for a doctoral dissertation on segregated storage of chemicals under incomplete reactivity information and limited space. The comments, command output and table titles are in Korean; this page explains how to run and read them.

> Research use only. A "compatible" result is not permission to store two chemicals together.

## Run

Python 3.12 or later (tested with 3.13 on Windows 11).

```
python -m pip install -r requirements.txt
python -m ccn check             # recompute 49 tables and 36 numbers in the text, compare cell by cell (15 s)
python -m ccn prove             # prove that no allocation has fewer incompatible pairs, 1 to 49 groups (C++17 compiler, 4.5 min on 14 cores)
python -m ccn prove --python    # the same for 10 or more groups, no compiler needed (40 s)
python -m ccn search            # rerun 1,200 deterministic search runs (C++17 compiler)
python -m ccn retrain           # retrain the prediction models (scikit-learn, 3.5 min)
python -m unittest              # tests
```

`check` must end with 7,514 equal cells and 0 different cells. Another 381 cells hold text that cannot be computed. Of the equal cells, 4,874 list substances and their groups, so those confirm the data rather than a computation. Exit code 0 means that everything agreed.

Web app: https://wayfarerlee.github.io/ccn-storage/ (or open `docs/index.html`, which works offline): look up a pair, rescore the 49 allocations in the browser, or paste your own allocation.

## What is proved

- 767 records form 293,761 pairs. A pair takes the strictest rating over all combinations of the two records' reactive groups (CAMEO Chemicals 3.1.0).
- 48 groups are necessary and sufficient to separate every incompatible pair: 48 mutually incompatible records, and an allocation to 48 groups with no incompatible pair.
- For every number of groups from 1 to 49, the stored allocation has the smallest possible number of incompatible pairs. Lower bounds come from mutually incompatible sets, from prices on records (a dual certificate, checked over all possible groups), and from exhaustive branching for 2, 3, 4 and the last three pairs of 15 groups.

The search that found the allocations and certificates is not needed to check them.

## Modules

| Module | Purpose |
|---|---|
| `ccn/data.py`, `ccn/graph.py` | read the data, rate pairs, build the incompatibility graphs |
| `ccn/bounds.py`, `proofs/price.cpp`, `proofs/partition.cpp` | lower bounds |
| `ccn/minimum.py` | minimum number of groups under 171 alternative judgments |
| `ccn/isolation.py`, `ccn/conflict.py` | secondary isolation, conflict between the two goals |
| `ccn/index.py` | risk index in exact fractions |
| `ccn/judgments.py`, `ccn/warnings32.py` | 8,192 combinations of disputed judgments, unavoidable hazard warnings |
| `ccn/prediction.py`, `ccn/inventory.py`, `ccn/retrain.py` | group prediction and 25 simulated inventories |
| `ccn/tables.py`, `ccn/facts.py`, `ccn/check.py` | rebuild the tables and compare them with `expected/` |

## Not covered

- Whether the chemical judgments are right. The accuracy of 208 records whose groups were assigned from definitions was not measured.
- A past laboratory inventory of 158 items (Tables 4.35 and 4.36), which cannot be published.
- Claims marked level 4 in the dissertation that are listed in [README.md](README.md).

AI tools were used to write and check the programs. This is not independent verification by human experts, which is why the repository exists.

Code: MIT. Data: rights differ by source, see [LICENSE-DATA.md](LICENSE-DATA.md). The list of substances comes from the [2024 chemical statistics survey](https://icis.mcee.go.kr/search/searchType6.do) published by the National Institute of Chemical Safety, Republic of Korea. CAS Registry Numbers are left out on purpose.
