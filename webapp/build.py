"""docs/index.html을 만든다. 공개 입력과 증명서, expected/의 논문 표, followup/의 후속 검산 결과를 담는다.

    python webapp/build.py           다시 만든다
    python webapp/build.py --check   지금 있는 파일이 다시 만든 것과 같은지 확인한다
"""
import hashlib
import csv
from html import escape
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ccn.data import ALTERNATIVE, DATA, GROUPS, MATERIALS, OFFICIAL, PAIR_HAZARDS, PAIR_LEVEL, ROOT, minimum, read_json, table  # noqa: E402
from ccn.followup import event_rows  # noqa: E402

ORDER = ["R1", "G", "R3", "F", "T", "E", "C", "R4", "R2", "UR"]

# Immutable historical intervals, followup/isolation/results48.csv at 605e4e0.
# Current bounds always come from the CSV in the working tree.
ISO_PRIOR = {
    4: (7396, 7560), 5: (4512, 4623), 6: (2931, 2992), 7: (1932, 2042),
    8: (1408, 1474), 9: (1031, 1103), 10: (751, 804), 11: (545, 599),
}


def isolation_results(paper):
    """Validate the new table against the unrestricted values in Appendix B."""
    fields = ("k", "free", "lower", "upper", "extra_min", "extra_max")
    source = table(ROOT / "followup" / "isolation" / "results48.csv")
    if len(source) != 48 or any(tuple(row) != fields for row in source):
        raise ValueError("Expected 48 rows and six columns in results48.csv")
    rows = [{key: int(row[key]) for key in fields} for row in source]
    if [row["k"] for row in rows] != list(range(1, 49)):
        raise ValueError("Unexpected K ordering in results48.csv")
    for row in rows:
        k, free, lower, upper, a, b = (row[key] for key in fields)
        if not (int(paper[str(k)][0].replace(",", "")) == free <= lower <= upper
                and (a, b) == (lower - free, upper - free)):
            raise ValueError(f"Inconsistent costs in results48.csv, K={k}")
        if k in ISO_PRIOR:
            old_lower, old_upper = ISO_PRIOR[k]
            if lower < old_lower or upper != old_upper:
                raise ValueError(f"Review the historical comparison, K={k}")
    # All conditional optima are now proved. Do not silently publish an older CSV.
    if ([r["k"] for r in rows if r["extra_min"] > 0] != list(range(2, 27)) or
            any(r["lower"] != r["upper"] for r in rows)):
        raise ValueError("Update the interpretation of the 48-compartment results")
    return rows


def route_results(isolation):
    """Keep fixed paths separate from the optimum for each stopping point."""
    fields = ("k", "conditional", "published_step", "published_total", "route_step",
              "route_total", "lower", "upper", "status")
    source = table(ROOT / "followup" / "route" / "results.csv")
    if len(source) != 48 or any(tuple(row) != fields for row in source):
        raise ValueError("Expected 48 route transitions and nine columns")
    rows = []
    previous = {"published_total": 0, "route_total": 0}
    for k, item in zip(range(48, 0, -1), source):
        row = {key: int(item[key]) for key in fields[:-1]}
        row["status"] = item["status"]
        if row["k"] != k or row["conditional"] != isolation[k - 1]["lower"]:
            raise ValueError(f"Route conflicts with Table 4.14, K={k}")
        for name in ("published", "route"):
            step, total = name + "_step", name + "_total"
            if not (1 <= row[step] <= 767 and row[total] == previous[total] + row[step]):
                raise ValueError(f"Inconsistent {name} movement, K={k}")
        lo, hi = row["lower"], row["upper"]
        if not (49 - k <= lo <= hi <= min(row["route_total"], row["published_total"]) and
                row["status"] == ("exact" if lo == hi else "open")):
            raise ValueError(f"Inconsistent stopping bounds, K={k}")
        rows.append(row)
        previous = row
    # These endpoint comparisons are interpreted in the published text.
    endpoints = {r["k"]: r["lower"] for r in rows if r["status"] == "exact"}
    if (set(endpoints) != set(range(27, 49)) or rows[-1]["published_total"] != 10025 or
            [endpoints[k] for k in (34, 33, 32, 28, 27)] != [20, 38, 70, 78, 101]):
        raise ValueError("Review the stopping-point comparisons")
    return rows


def integrated_tables():
    output = []
    for item in table(ROOT / "followup/manuscript/index.csv"):
        title = escape(item["table"] + " " + item["title"])
        with (ROOT / item["csv"]).open(encoding="utf-8-sig", newline="") as fp:
            rows = list(csv.reader(fp))
        output.append(f'<details><summary>{title}</summary><div style="overflow-x:auto"><table aria-label="{title}">')
        for i, row in enumerate(rows):
            tag = "th" if i == 0 else "td"
            output.append("<tr>" + "".join(f"<{tag}>{escape(value)}</{tag}>" for value in row) + "</tr>")
        output.append("</table></div></details>")
    return "\n".join(output)


def robust_data():
    folder = ROOT / "followup" / "robust"
    out = {}
    for s in table(folder / "summary.csv"):
        name = s["scope"]
        out[name] = dict(q=int(s["minimum"]), I=int(s["I"]), m={}, rows={})
    for row in table(folder / "relocation.csv"):
        if row["condition"] == "union":
            out[row["scope"]]["m"][row["start"]] = int(row["moves"])
    for row in table(folder / "nested.csv"):
        if row["lower"] != row["upper"]:
            raise ValueError("unresolved nested optimum")
        out[row["scope"]]["rows"][row["k"]] = [int(row["lower"]), int(row["original_I"])]
    for row in table(folder / "sequence.csv"):
        if int(row["k"]) <= 49:
            out[row["scope"]]["rows"][row["k"]] += [int(row[f]) for f in ("union_I", "exact_I", "cell_C")]
    if len(out) != 6 or any(len(v["m"])!=2 or len(v["rows"])!=49 or any(len(r)!=5 for r in v["rows"].values()) for v in out.values()):
        raise ValueError("robust coverage")
    return out


def build():
    groups = table(DATA / "groups.csv")
    hazards = {r["hazard"]: r["name_ko"] for r in table(DATA / "hazards.csv")}
    labels = [minimum(k).tolist() for k in range(1, 50)]
    rows = [[r["id"], r["name_ko"], sorted(GROUPS[i]), sorted(ALTERNATIVE.get(r["id"], ())) or 0, int(OFFICIAL[i]),
             r["representative_form"].replace("CAMEO 자료명으로 대표 형태 고정", "공식 카드의 대표 형태"), [v[i] for v in labels]] for i, r in enumerate(MATERIALS)]
    rules = {f"{a}~{b}": [level, [h for h in ORDER if h in PAIR_HAZARDS[a, b]]] for (a, b), level in PAIR_LEVEL.items() if a <= b}
    paper = {t["table"]: t["rows"] for t in read_json(ROOT / "expected" / "tables.json")}
    values = {a[0]: [a[1], a[3], b[4], b[5]] for a, b in zip(paper["나.1"], paper["나.2"])}
    clique = next(t["clique"] for t in read_json(ROOT / "certificates" / "minimum_groups.json")
                  if t["name"] == "base")
    sources = ["data/materials.csv", "data/group_pairs.csv", "data/alternative_groups.csv",
               "certificates/minimum_groups.json", "certificates/allocations/minimum.csv",
               "expected/tables.json"]
    fingerprints = {path: hashlib.sha256((ROOT / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                    for path in sources}
    html = (HERE / "template.html").read_text(encoding="utf-8")
    html = html.replace("__REVIEW_CODE__", (HERE / "review.js").read_text(encoding="utf-8"))
    # These tables show public results. Replaying their proofs requires Python.
    fields = ("event_id", "k", "a", "b", "base_before", "base_after", "old", "v5", "followup",
              "method", "lower", "upper", "before_id", "after_id", "before", "after",
              "latest", "before_min", "after_max", "before_key", "after_key")
    events = [{key: row[key] for key in fields} for row in event_rows()]
    isolation = isolation_results(values)
    cases = table(ROOT / "followup" / "sensitivity" / "cases.csv")
    if [int(r["mask"]) for r in cases] != list(range(64)):
        raise ValueError("incomplete follow-up results")
    metrics = ("changed", "added", "incompatible", "min_groups", "A_initial", "A_cells", "B_initial", "B_cells")
    scenarios = [dict(ids=r["ids"], **{key: int(r[key]) for key in metrics}) for r in cases]
    parts = dict(__ROBUST__=robust_data(), __REC__=rows, __REL__=rules, __KO__={r["group"]: r["name_ko"] for r in groups}, __EN__={r["group"]: r["name_en"] for r in groups},
                 __WN__={h: hazards[h] for h in ORDER}, __PAPER__=values,
                 __CLIQUE__=clique, __SOURCE_HASHES__=fingerprints, __RG_EVENTS__=events,
                 __ISO_ROWS__=[r for r in isolation if 12 <= r["k"] <= 21],
                 __ISO48__=isolation, __ISO_PRIOR__=ISO_PRIOR, __SIX_CASES__=scenarios,
                 __ROUTE49__=route_results(isolation))
    for key, value in parts.items():
        if html.count(key) != 1:
            raise ValueError(key)
        html = html.replace(key, json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
    return html.replace("__INTEGRATED_TABLES__", integrated_tables())


if __name__ == "__main__":
    out, html = ROOT / "docs" / "index.html", build()
    if "--check" in sys.argv:
        same = out.exists() and out.read_text(encoding="utf-8") == html
        print("docs/index.html:", "같음" if same else "다름. python webapp/build.py 를 실행하십시오.")
        sys.exit(not same)
    out.parent.mkdir(exist_ok=True)
    out.write_text(html, encoding="utf-8", newline="\n")
    print(f"docs/index.html {len(html.encode()):,}바이트")
