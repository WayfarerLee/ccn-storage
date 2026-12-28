"""Coverage, public file links and failure behavior of the evidence map."""
import ast
import csv
import io
import json
import unittest
from unittest.mock import Mock, patch

from ccn import claims


class ClaimIndex(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = list(csv.reader(io.StringIO(claims.PATH.read_text(encoding="utf-8-sig"))))
        cls.items = cls.data[1:]
        cls.by_id = {r[1]: r for r in cls.items}

    def test_edition_inventory(self):
        self.assertEqual(self.data[0], list(claims.HEADER))
        self.assertEqual(claims.check(), {"tables": 96, "figures": 21, "calculation_tables": 49,
                                         "text": 36, "additional": 35, "rows": 188})
        self.assertEqual(len(self.items), len(self.by_id))
        for kind, prefix, sizes in [
            ("표", "Table", zip("12345가나다라마", (5, 7, 21, 48, 1, 3, 2, 3, 3, 3))),
            ("그림", "Fig.", zip("1234", (3, 1, 2, 15))),
        ]:
            ids = {f"{prefix} {ch}.{i}" for ch, count in sizes for i in range(1, count + 1)}
            self.assertEqual({r[1] for r in self.items if r[8] == kind}, ids)
        self.assertEqual(claims._render(claims.rows()), claims.PATH.read_bytes().replace(b"\r\n", b"\n"))

    def test_expected_keys_and_renumbering(self):
        tables = json.loads((claims.ROOT / "expected/tables.json").read_text(encoding="utf-8"))
        text = json.loads((claims.ROOT / "expected/text.json").read_text(encoding="utf-8"))
        self.assertCountEqual([r[2] for r in self.items if r[2] != claims.DASH], [t["table"] for t in tables])
        self.assertCountEqual([r[0] for r in self.items if r[8] == "본문"], list(text))
        self.assertEqual(self.by_id["Table 2.6"][2], "2.5")
        self.assertEqual(self.by_id["Table 3.15"][2], "3.11")
        for key in ("Table 2.5", "Table 3.11"):
            self.assertEqual(self.by_id[key][2], claims.DASH)
        self.assertIn("식별정보", self.by_id["Table 다.2"][7])
        self.assertIn("43칸", self.by_id["Table 가.1"][7])

    def test_proof_and_source_links(self):
        declared = {}
        for row in self.items:
            for ref in row[4].split(" | "):
                if ref == claims.DASH:
                    continue
                module, func = ref.rsplit(".", 1)
                if module not in declared:
                    source = claims.ROOT.joinpath(*module.split(".")).with_suffix(".py")
                    tree = ast.parse(source.read_text(encoding="utf-8-sig"))
                    declared[module] = {node.name for node in tree.body if isinstance(node, ast.FunctionDef)}
                self.assertIn(func, declared[module], ref)
        event = self.by_id["Table 4.8"]
        self.assertIn("followup/adjudication/table4_8.csv", event[5])
        self.assertIn("449·851·0", event[7])
        self.assertIn("ccn.rg48.audit", event[4])
        self.assertIn("certificates/rg48_witnesses.csv", event[5])
        self.assertIn("certificates/bounds.json", event[5])
        self.assertEqual(event[6], "python -m ccn.edition5 --workers 8")
        self.assertFalse(any(row[9] == "계산판 대응" for row in self.items if row[8] == "그림"))

    def test_supplement(self):
        from followup.tables import tables, render
        data = list(tables())
        self.assertEqual([i for i, *_ in data], list(range(40, 49)))
        for i, title, _, body in data:
            row = self.by_id[f"Table 4.{i}"]
            self.assertEqual(row[0], title)
            self.assertEqual(row[9], "통합판 재현")
            self.assertEqual(render(body), (claims.ROOT / "followup" / "manuscript" / f"4.{i}.csv").read_text(encoding="utf-8-sig"))
        self.assertEqual(sum(len(line) for *_, body in data for line in body[1:]), 321)

    def test_excluded_rows(self):
        ids = {"Table 4.35", "Table 4.36", "Table 4.37", "Fig. 4.15"}
        self.assertEqual({r[1] for r in self.items if r[9] == claims.PRIVATE}, ids)
        for key in ids:
            row = self.by_id[key]
            self.assertEqual((row[0], row[7]), (claims.PRIVATE, claims.PRIVATE))
            self.assertEqual(row[2:7], [claims.DASH] * 5)

    def test_windows_newlines(self):
        path = Mock()
        path.is_file.return_value = True
        path.read_bytes.return_value = claims._render(self.items).replace(b"\n", b"\r\n")
        with patch.object(claims, "PATH", path):
            self.assertEqual(claims.check()["rows"], len(self.items))

    def test_stale_map_is_rejected(self):
        path = Mock()
        path.is_file.return_value = True
        path.read_bytes.return_value = claims._render(self.items[:-1])
        with patch.object(claims, "PATH", path), self.assertRaisesRegex(ValueError, "CLAIMS.csv"):
            claims.check()


if __name__ == "__main__":
    unittest.main()
