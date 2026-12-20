"""다시 계산한 표와 본문 수치를 논문에 적힌 값(expected/)과 하나씩 견준다."""
import csv
import time
from .data import ROOT, read_json


def compare(say=print, only=None, save=None):
    """(같은 칸, 다른 칸, 계산 대상이 아닌 칸)의 수를 돌려준다."""
    from .tables import TABLES
    good = bad = skipped = 0
    report = []
    for t in read_json(ROOT / "expected" / "tables.json"):
        number = t["table"]
        if only and number not in only:
            continue
        start, wrong, equal, text, rows = time.time(), [], 0, 0, []
        try:
            rows = TABLES[number]()
            if [len(r) for r in rows] != [len(r) for r in t["rows"]]:
                wrong.append(f"행이나 열의 수가 다름: {len(rows)}행 / {len(t['rows'])}행")
                rows = []
        except Exception as e:                                       # 한 표가 실패해도 나머지를 계속 확인한다
            wrong.append(f"{type(e).__name__}: {e}")
        for i, (a, b) in enumerate(zip(rows, t["rows"])):
            for j, (x, y) in enumerate(zip(a, b)):
                if x is None:
                    text += 1
                elif " ".join(str(x).split()) == y:
                    equal += 1
                else:
                    wrong.append(f"{i + 1}행 {j + 1}열: 계산 {x!r}, 논문 {y!r}")
        good, bad, skipped = good + equal, bad + len(wrong), skipped + text
        say(f"{'다름' if wrong else '같음'}  Table {number:<5} 같은 칸 {equal:>5,}  글 칸 {text:>3}  {time.time() - start:5.1f}초  {t['title']}")
        for w in wrong[:8]:
            say("        " + w)
        report.append([number, t["title"], equal, len(wrong), text])
    if not only:
        from .facts import facts
        start, want, got = time.time(), read_json(ROOT / "expected" / "text.json"), facts()
        wrong = [f"{k}: 계산 {got.get(k)!r}, 논문 {want.get(k)!r}" for k in {**want, **got} if got.get(k) != want.get(k)]
        good, bad = good + len(want) - sum(got.get(k) != v for k, v in want.items()), bad + len(wrong)
        say(f"{'다름' if wrong else '같음'}  본문의 수치  같은 값 {sum(got.get(k) == v for k, v in want.items()):>4,}  {time.time() - start:15.1f}초")
        for w in wrong:
            say("        " + w)
        report.append(["text", "본문의 수치", sum(got.get(k) == v for k, v in want.items()), len(wrong), 0])
    if save:
        save.parent.mkdir(parents=True, exist_ok=True)
        with open(save, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f)
            w.writerow(["table", "title", "cells_equal", "cells_different", "text_cells_not_checked"])
            w.writerows(report)
    say(f"표 {sum(r[0] != 'text' for r in report)}개{'' if only else '와 본문 수치'}: 같은 칸 {good:,}, 다른 칸 {bad:,}, 계산 대상이 아닌 글 칸 {skipped:,}")
    return good, bad, skipped
