"""공개판의 셀 기록과 실패 보고를 시험한다. 실제 전체 검산은 별도로 실행한다."""
import csv
import io
import json
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from ccn import check, review, tables


class PublicCertificates(unittest.TestCase):
    def test_all_171_graphs_and_representative_witnesses(self):
        data = review.evidence()
        self.assertEqual(len(data["minimum_groups"]), 171)
        self.assertEqual(data["rules"], 2346)
        self.assertEqual(data["warnings7"]["joint_lower"], 54)
        self.assertEqual([r["delta"] for r in data["isolation"]["rows"]], [4, 4, 2, 2, 2])


class PublicReview(unittest.TestCase):
    def setUp(self):
        folder = self.enterContext(tempfile.TemporaryDirectory())
        self.results = Path(folder) / "results"
        self.enterContext(patch.object(review, "RESULTS", self.results))
        self.report = self.results / "review.json"
        # 파일 목록의 검증은 별도 시험에 맡기고 여기서는 성공과 실패를 모두 재현한다.
        self.file_check = self.enterContext(patch.object(review, "subprocess")).run
        self.evidence = self.enterContext(patch.object(review, "evidence"))

    def failed_report(self):
        error = io.StringIO()
        with redirect_stdout(io.StringIO()), redirect_stderr(error):
            code = review.main()
        self.assertEqual(code, 1)
        result = json.loads(self.report.read_text(encoding="utf-8"))
        self.assertEqual(result["status"], "failed")
        self.assertTrue(result["error"])
        self.assertIn(result["error"], error.getvalue())
        self.evidence.assert_not_called()
        return result

    def test_48_breakdown_is_unchecked_and_total_is_recomputed(self):
        # 4.8만 계산한 실행은 합계가 맞더라도 공개판 전체 검산을 통과할 수 없다.
        compare = check.compare
        with patch.object(check, "compare", side_effect=lambda **kw: compare(only={"4.8"}, **kw)):
            result = self.failed_report()
        coverage = result["coverage"]
        self.assertEqual((coverage["tables"], coverage["text"]), (1, 0))
        self.assertEqual((coverage["matched"], coverage["differences_or_errors"], coverage["not_checked"]),
                         (1, 0, 11))
        with (self.results / "cells.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 12)
        self.assertEqual({r["table"] for r in rows}, {"4.8"})
        counts = [(r["row_or_key"], r["status"], r["expected"], r["recomputed"])
                  for r in rows if r["column"] == "2"]
        self.assertEqual(counts, [
            ("1", "not_checked", "446", ""),
            ("2", "not_checked", "776", ""),
            ("3", "not_checked", "78", ""),
            ("4", "match", "1,300", "1,300"),
        ])

    def test_missing_input_replaces_an_old_success(self):
        self.results.mkdir()
        self.report.write_text('{"status": "pass"}', encoding="utf-8")
        with patch.object(review, "ROOT", self.results.parent):
            result = self.failed_report()
        self.assertIn("FileNotFoundError", result["error"])
        self.assertIn("SHA256SUMS.txt", result["error"])
        self.assertNotEqual(result["file_check"], "pass")
        self.file_check.assert_not_called()

    def test_failed_file_check_stops_before_comparison(self):
        self.file_check.side_effect = subprocess.CalledProcessError(1, ["hashes.py", "--check"])
        with patch.object(check, "compare") as compare:
            result = self.failed_report()
        compare.assert_not_called()
        self.assertNotEqual(result["file_check"], "pass")
        self.assertNotIn("coverage", result)

    def test_totals_without_cell_records_do_not_pass(self):
        with patch.object(check, "compare", return_value=(7514, 0, 381)):
            result = self.failed_report()
        self.assertEqual(result["coverage"]["tables"], 0)

    def test_text_key_and_table_column_are_distinct(self):
        records = []
        reference = [{"table": "3.3", "title": "예", "rows": [["a b", "1"]]}]
        with patch.dict(tables.TABLES, {"3.3": lambda: [[" a  b ", "2"]]}, clear=True), \
                patch.object(check, "read_json", side_effect=[reference, {"기록": "767건"}]), \
                patch("ccn.facts.facts", return_value={}):
            totals = check.compare(say=lambda _: None, on_cell=lambda *row: records.append(row))
        self.assertEqual(totals, (1, 2, 0))
        self.assertEqual(records, [
            ("3.3", 1, 1, "a b", " a  b "),
            ("3.3", 1, 2, "1", "2"),
            ("text", "기록", "", "767건", None),
        ])
        self.assertEqual([review.cell_status(number, expected, actual)
                          for number, _, _, expected, actual in records],
                         ["match", "different", "different"])


if __name__ == "__main__":
    unittest.main()
