"""검산할 값이 없거나 일부만 검사했을 때의 종료 상태와 보고 범위를 확인한다."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from ccn import __main__ as cli, bounds, check, tables


def command(*args):
    output = []
    with patch.object(sys, "argv", ["ccn", *args]), patch.object(cli, "say", output.append):
        return cli.main(), "\n".join(output)


class TableSelection(unittest.TestCase):
    def test_unknown_table_alone_and_with_a_valid_number(self):
        for args in [("9.999",), ("3.3", "9.999")]:
            with self.subTest(args=args):
                code, output = command("check", *args)
                self.assertNotEqual(code, 0)
                self.assertIn("9.999", output)
                self.assertNotIn("모두 맞습니다", output)

    def test_valid_selection(self):
        code, output = command("check", "3.3")
        self.assertEqual(code, 0)
        self.assertIn("같은 칸 16, 다른 칸 0, 검산 제외 칸 4", output)
        self.assertNotIn("본문 수치", output)

    def test_empty_selection_and_invalid_reference_lists(self):
        self.assertGreater(check.compare(lambda _: None, only=set())[1], 0)
        one = {"table": "3.3", "title": "예", "rows": [["1"]]}
        for reference in ([], [one, one], [one]):
            with self.subTest(reference=reference), patch.object(check, "read_json", return_value=reference):
                self.assertGreater(check.compare(lambda _: None)[1], 0)

    def test_empty_and_unchecked_tables(self):
        for want, got in (([], []), ([["1"]], [[None]])):
            reference = [{"table": "3.3", "title": "예", "rows": want}]
            with self.subTest(got=got), patch.object(check, "read_json", return_value=reference), \
                    patch.dict(tables.TABLES, {"3.3": lambda: got}):
                code, output = command("check", "3.3")
                self.assertNotEqual(code, 0)
                self.assertIn("대조한 칸이 없습니다", output)

    def test_empty_text_does_not_pass_on_table_values_alone(self):
        reference = [{"table": "3.3", "title": "예", "rows": [["1"]]}]
        with patch.dict(tables.TABLES, {"3.3": lambda: [["1"]]}, clear=True), \
                patch.object(check, "read_json", side_effect=[reference, {}]), \
                patch("ccn.facts.facts", return_value={}):
            self.assertEqual(check.compare(lambda _: None), (1, 1, 0))


class ProofScope(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.enterContext(patch.object(cli, "RESULTS", self.folder))
        self.compiler = self.enterContext(patch.object(bounds, "compiler", return_value=None))
        # 실제 증명서의 검사와 분리하여 CLI의 범위와 비교만 시험한다.
        self.low = {name: {k: (0, "예") for k in range(1, 50)} for name in ("reduced", "without35")}
        self.enterContext(patch.object(bounds, "lower_bounds", return_value=self.low))
        self.enterContext(patch.object(tables, "cost", return_value=0))
        self.enterContext(patch.object(tables, "without35", return_value=0))

    def test_automatic_fallback_is_incomplete(self):
        code, output = command("prove")
        self.assertEqual(code, 2)
        self.assertIn("부분 검산", output)
        self.assertNotIn("모두 맞습니다", output)

    def test_explicit_python_mode_and_csv(self):
        code, output = command("prove", "--python")
        self.assertEqual(code, 0)
        self.compiler.assert_not_called()
        self.assertIn("같음 82, 다름 0, 확인하지 않음 16", output)
        self.assertIn("2~9군", output)
        with (self.folder / "bounds.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 98)
        for row in rows:
            omitted = 2 <= int(row["groups"]) <= 9
            self.assertEqual(row["proved_lower_bound"], "" if omitted else "0")

    def test_one_group_mismatch_is_not_skipped(self):
        self.low["without35"][1] = (1, "예")
        code, output = command("prove", "--python")
        self.assertEqual(code, 1)
        self.assertIn("다름 1", output)

    def test_complete_mode_checks_all_groups(self):
        self.compiler.return_value = {"price": "price", "partition": "partition"}
        code, output = command("prove")
        self.assertEqual(code, 0)
        self.assertIn("같음 98, 다름 0, 확인하지 않음 0", output)
        self.low["reduced"][2] = (1, "예")
        self.assertEqual(command("prove")[0], 1)

    def test_missing_programs(self):
        code, output = command("prove", "--programs", str(self.folder))
        self.assertEqual(code, 2)
        self.assertIn("price", output)
        self.assertFalse((self.folder / "bounds.csv").exists())


if __name__ == "__main__":
    unittest.main()
