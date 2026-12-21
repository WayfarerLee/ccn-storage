"""docs/index.html을 만든다. 자료는 저장소의 data/ 와 certificates/ 에서 읽고, 견줄 값은 expected/ 의 논문 표에서 읽는다.

    python webapp/build.py           다시 만든다
    python webapp/build.py --check   지금 있는 파일이 다시 만든 것과 같은지 확인한다
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ccn.data import ALTERNATIVE, DATA, GROUPS, MATERIALS, OFFICIAL, PAIR_HAZARDS, PAIR_LEVEL, ROOT, minimum, read_json, table  # noqa: E402
from ccn.rg48 import audit  # noqa: E402

ORDER = ["R1", "G", "R3", "F", "T", "E", "C", "R4", "R2", "UR"]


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
    # Include only the public per-event results. Proofs run in Python, not in the browser.
    fields = ("event_id", "k", "a", "b", "base_before", "base_after", "old", "v5", "followup",
              "method", "lower", "upper", "before_id", "after_id", "before", "after")
    events = [{key: row[key] for key in fields} for row in audit()]
    parts = dict(__REC__=rows, __REL__=rules, __KO__={r["group"]: r["name_ko"] for r in groups}, __EN__={r["group"]: r["name_en"] for r in groups},
                 __WN__={h: hazards[h] for h in ORDER}, __PAPER__=values,
                 __CLIQUE__=clique, __SOURCE_HASHES__=fingerprints, __RG_EVENTS__=events)
    for key, value in parts.items():
        if html.count(key) != 1:
            raise ValueError(key)
        html = html.replace(key, json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
    return html


if __name__ == "__main__":
    out, html = ROOT / "docs" / "index.html", build()
    if "--check" in sys.argv:
        same = out.exists() and out.read_text(encoding="utf-8") == html
        print("docs/index.html:", "같음" if same else "다름. python webapp/build.py 를 실행하십시오.")
        sys.exit(not same)
    out.parent.mkdir(exist_ok=True)
    out.write_text(html, encoding="utf-8", newline="\n")
    print(f"docs/index.html {len(html.encode()):,}바이트")
