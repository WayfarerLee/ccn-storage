"""다시 계산한 표와 본문 수치를 논문에 적힌 값(expected/)과 하나씩 견준다."""
import csv
import time
from .data import ROOT, read_json


def compare(say=print, only=None, save=None, on_cell=None):
    """(같은 칸, 다른 칸 또는 검사 오류, 계산 대상이 아닌 칸)의 수. only=None이면 전체를 검사한다."""
    from .tables import TABLES
    expected = read_json(ROOT / "expected" / "tables.json")
    numbers = {t["table"] for t in expected}
    if not numbers or len(numbers) != len(expected):
        say("expected/tables.json의 표 목록이 비었거나 표 번호가 중복되었습니다.")
        return 0, 1, 0
    requested = set(TABLES) | numbers if only is None else set(only)
    if not requested:
        say("대조할 표를 하나 이상 지정하십시오.")
        return 0, 1, 0
    missing = requested - (numbers & TABLES.keys())
    if missing:
        say("대조할 수 없는 표 번호: " + ", ".join(repr(n) for n in sorted(missing)))
        return 0, len(missing), 0
    good = bad = skipped = 0
    report = []
    for t in expected:
        number = t["table"]
        if number not in requested:
            continue
        start, wrong, equal, text, rows = time.time(), [], 0, 0, []
        try:
            rows = TABLES[number]()
            if [len(r) for r in rows] != [len(r) for r in t["rows"]]:
                wrong.append(f"행이나 열의 수가 다름: {len(rows)}행 / {len(t['rows'])}행")
                rows = []
        except Exception as e:                                       # 한 표가 실패해도 나머지를 계속 확인한다
            wrong.append(f"{type(e).__name__}: {e}")
            rows = []
        for i, (a, b) in enumerate(zip(rows, t["rows"])):
            for j, (x, y) in enumerate(zip(a, b)):
                if on_cell is not None:
                    on_cell(number, i + 1, j + 1, y, x)
                if x is None:
                    text += 1
                elif " ".join(str(x).split()) == y:
                    equal += 1
                else:
                    wrong.append(f"{i + 1}행 {j + 1}열: 계산 {x!r}, 논문 {y!r}")
        if not equal and not wrong:
            wrong.append("대조한 칸이 없습니다.")
        good, bad, skipped = good + equal, bad + len(wrong), skipped + text
        say(f"{'다름' if wrong else '같음'}  Table {number:<5} 같은 칸 {equal:>5,}  검산 제외 칸 {text:>3}  {time.time() - start:5.1f}초  {t['title']}")
        for w in wrong[:8]:
            say("        " + w)
        report.append([number, t["title"], equal, len(wrong), text])
    if only is None:
        from .facts import facts
        start, want, got = time.time(), read_json(ROOT / "expected" / "text.json"), facts()
        if on_cell is not None:
            for key in sorted(want.keys() | got.keys()):
                on_cell("text", key, "", want.get(key), got.get(key))
        equal = sum(k in got and got[k] == v for k, v in want.items())
        wrong = [f"{k}: 계산 {got.get(k)!r}, 논문 {want.get(k)!r}" for k in {**want, **got}
                 if k not in want or k not in got or got[k] != want[k]]
        if not want and not got:
            wrong.append("대조할 본문 수치가 없습니다.")
        good, bad = good + equal, bad + len(wrong)
        say(f"{'다름' if wrong else '같음'}  본문의 수치  같은 값 {equal:>4,}  {time.time() - start:15.1f}초")
        for w in wrong:
            say("        " + w)
        report.append(["text", "본문의 수치", equal, len(wrong), 0])
    if save:
        save.parent.mkdir(parents=True, exist_ok=True)
        with open(save, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f)
            w.writerow(["table", "title", "cells_equal", "cells_different", "text_cells_not_checked"])
            w.writerows(report)
    say(f"표 {sum(r[0] != 'text' for r in report)}개{'' if only else '와 본문 수치'}: 같은 칸 {good:,}, 다른 칸 {bad:,}, 검산 제외 칸 {skipped:,}")
    return good, bad, skipped
