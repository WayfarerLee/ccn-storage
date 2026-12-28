# Chemical compatibility network and segregated storage: data and computations

[Exact minimum of the three-group mean hazard index](followup/mean/README_KO.md) · [Alternative checks for unrestricted K=5 and 6](followup/free56/)

**[Successive consolidation at the conditional optimum](followup/route/README_KO.md)** · [Results](followup/route/results.csv). Starting at the fixed K=49 layout, every step meets the proved Table 4.14 cost and refines into 48 independent cells. Exact minimum cumulative transfers are certified separately for each stop from 48 through 27. The optima do not all coexist on one route. The minimum to K=1 lies between 1,613 and 1,804 transfers. The exact minimum is unknown. The 82.0% reduction uses a particular sequence of previously saved layouts selected without regard to movement. The new route has more within-cell caution pairs at 47 of 48 stages. See [trade-offs](followup/tradeoff/) and [replay instructions](followup/adjudication/README_KO.md). Run `python -B followup/route/verify.py --workers 6 --full` after installing the requirements and a C++17 compiler.


**[Sequential consolidation, secondary isolation and 5,500 simulated inventories](followup/README_KO.md)** · [Tables 4.40–4.48](followup/manuscript/index.csv)

After installing the pinned requirements, run `python -B followup/reproduce.py` from the repository root. This rebuilds both studies, including all 5,500 simulations from anonymized profile frequencies, and checks nine new tables. Add `--tables-only` for a quick comparison using saved results. The earlier checks below are separate. These simulations evaluate model performance and do not establish physical safety.

Data, programs, optimality proofs and web app for a doctoral dissertation on segregated storage of chemicals under incomplete reactivity information and limited space. The comments, command output and table titles are in Korean; this page explains how to run and read them.

> Research use only. A "compatible" result is not permission to store two chemicals together.

## Review the public snapshot

[Open the browser verification tab](https://wayfarerlee.github.io/ccn-storage/#tab=4). The first button runs the checks locally. The second saves the results as JSON. The page checks 293,761 pair ratings, the 48-clique and a 48-group witness, then rescores all 49 stored assignments. The expandable file panel compares six optional local files with embedded SHA256 fingerprints after CRLF normalization. Selected files stay on the device. The report separates file comparisons from recomputation on embedded records.

Use Python 3.13 in a fresh environment. Record the reviewed Git commit and manuscript edition. The comparison target is the **public snapshot in `expected/`**, which can differ from a later manuscript.

```sh
git clone https://github.com/WayfarerLee/ccn-storage.git
cd ccn-storage
git rev-parse HEAD
python -m pip install -r requirements.txt
python -m ccn.review
python -m unittest -v
```

Read `results/review.json` first. Only use this run's listed outputs when status is `pass`. The report covers file integrity, 171 clique and coloring certificates, seven warning counts in two 32-group assignments and the 48-compartment constraint at 22–26 initial groups. The test suite needs Node.js and a C++17 compiler for all tests to run. Check the skipped count.

- `results/tables.csv` gives per-table totals. Of 7,546 matched cells and text values, 4,874 are list entries from two appendix tables. The 428 excluded cells include numerical claims. Filter `results/cells.csv` by `not_checked`. Table 4.8 is reconstructed event by event. The original fifth edition listed 446 unavoidable decreases, 836 avoidable decreases and 18 unresolved observations. In d13a043, witnesses resolved another 14 as avoidable. [The remaining four cases](followup/events/README.md) add three unavoidable and one avoidable decrease. The [revised Table 4.8](followup/adjudication/table4_8.csv) reports **449 unavoidable, 851 avoidable and 0 open**. These are eventwise statements. Run `python -m ccn.followup` and compare the v5, followup and latest columns of `results/rg48_latest.csv`. See [the claim index](CLAIMS.csv), [proof guide](EDITION5.md) and `results/rg48.csv`. Run `python -m ccn.edition5 --workers 8` to re-prove all 98 bounds and the pair restrictions used in the 446 cases. Add `--all` with Node.js and requirements-retrain.txt installed to run tests, strict search replay and all three retraining seeds.
- `python -m ccn check` runs the 49 tables and 36 text values alone. Unknown table identifiers fail. The public snapshot is not an exhaustive audit of a dissertation.
- `python -m ccn prove` requests 98 lower bounds across two graphs. A C++17 compiler is required for completion. Automatic fallback without a compiler exits 2 after the partial run. Explicit `python -m ccn prove --python` checks 82 cases (1 and 10–49 groups in each graph), omitting 16 cases. Inspect `results/bounds.csv`.
- `python -m ccn search --strict` requires all 1,200 fixed-budget runs to match their stored assignments. Runs limited to 30 ms are rescored only.
- Install `python -m pip install -r requirements-retrain.txt` before `python -m ccn retrain --strict`. This starts at stored features and rules and requires matching saved predictions for the requested seed. The default seed is 20261103. With scikit-learn 1.8.0 all 3,027 predictions matched for each of three models on Windows, Python 3.13.3. With 1.9.0 the corresponding counts were 2,820, 2,835 and 2,459. These are agreement counts, not measures of predictive accuracy.
- Without `--strict`, search and retraining can report discrepancies and still exit successfully. Archive the console output with the commit, environment and results.

## Evidence and scope

- 767 records form 293,761 pairs. A pair takes the strictest rating over all combinations of the two records' reactive groups (CAMEO Chemicals 3.1.0).
- 48 groups are necessary and sufficient to separate every incompatible pair: 48 mutually incompatible records, and an allocation to 48 groups with no incompatible pair.
- For every number of groups from 1 to 49, the stored allocation has the smallest possible number of incompatible pairs. Lower bounds come from mutually incompatible sets, from prices on records (a dual certificate, checked over all possible groups), and from exhaustive branching for 2, 3, 4 and the last three pairs of 15 groups.

Under the fixed public ratings, minimizing the initial incompatible-pair count conflicts with achieving 48 conflict-free cells within existing parent groups for **every K from 2 through 26**. Both objectives are attainable at K=1 and K=27–48. The constrained minima are 28,871 and 13,146 for K=2 and 3, and [465, 370 and 302 for K=12–14](followup/isolation/EXACT12_14.md). The [K=4 proof](followup/isolation/EXACT4.md) and [K=5–11 certificates](followup/isolation/PROOF_EXACT5_11.md) close the last eight intervals. All 48 lower bounds now match their nested allocations. See [all 48 cases](followup/isolation/results48.csv). Reproduce with `python -B followup/isolation/verify48.py . --workers 7 --full`. [Six rating changes](followup/sensitivity/README.md) yield 64 scenarios for two fixed 23-group witnesses. These checks do not validate the chemical ratings.

For initial groups 22–26, completing separation within 48 compartments while preserving parent groups costs 4, 4, 2, 2 and 2 additional initial incompatible pairs, respectively. In 32 groups with 16 incompatible pairs, seven warning codes have a joint minimum count of 54. The individual minima sum to 48 but cannot be attained simultaneously. These statements hold within the specified graph model.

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
- Private data and the associated results in Tables 4.35–4.37 and Figure 4.15.
- Claims marked level 4 in the dissertation that are listed in [README.md](README.md).

AI tools were used to write and check the programs. This is not independent verification by human experts, which is why the repository exists.

Code: MIT. Data: rights differ by source, see [LICENSE-DATA.md](LICENSE-DATA.md). The list of substances comes from the [2024 chemical statistics survey](https://icis.mcee.go.kr/search/searchType6.do) published by the National Institute of Chemical Safety, Republic of Korea. CAS Registry Numbers are left out on purpose.
