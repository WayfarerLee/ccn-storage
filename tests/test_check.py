"""표의 대조가 틀린 값을 정말로 찾아내는지, 저장소 밖을 건드리지 않는지 확인한다."""
import subprocess
import sys
import unittest
from unittest import mock
import numpy as np
from ccn import check, tables
from ccn.data import IDS, ROOT, allocation, minimum, read_json

WATCH = r"""
import os, sys
root, seen = os.path.realpath(sys.argv[1]), []
def watch(event, args):
    if event in ("open", "os.listdir", "os.scandir") and args and isinstance(args[0], (str, bytes)):
        seen.append(os.path.realpath(os.fsdecode(args[0])))
    if event.startswith("socket.") and event not in ("socket.__new__",):
        seen.append("SOCKET " + event)
sys.path.insert(0, root)
import networkx, scipy.optimize, scipy.sparse, numpy
sys.addaudithook(watch)
from ccn import tables
for n in ("1.4", "3.3", "3.5", "4.1", "4.2", "4.5", "4.6", "4.9", "4.13", "4.20", "4.24", "4.28", "나.1", "다.2", "다.3"):
    tables.TABLES[n]()
libraries = [os.path.realpath(p) for p in {sys.prefix, sys.base_prefix, os.path.dirname(os.path.dirname(numpy.__file__)), os.path.dirname(os.path.dirname(scipy.__file__)), os.path.dirname(os.path.dirname(networkx.__file__))}]
outside = sorted({p for p in seen if not any(os.path.normcase(p).startswith(os.path.normcase(x)) for x in [root, *libraries]) and os.path.basename(p).lower() not in ("nul", "null")})
print(len(seen), outside)
sys.exit(bool(outside))
"""


class Check(unittest.TestCase):
    def test_every_expected_table_has_a_program(self):
        self.assertEqual({t["table"] for t in read_json(ROOT / "expected" / "tables.json")}, set(tables.TABLES))

    def test_wrong_allocation_is_found(self):
        """23군 배치에서 기록 하나를 옮기면 표가 달라져야 한다."""
        changed = minimum(23).copy()
        changed[IDS.index("T0681")] = changed[0]
        tables.cost.cache_clear()
        with mock.patch.object(tables, "minimum", lambda k: changed if k == 23 else allocation("minimum", f"K{k}")):
            _, bad, _ = check.compare(lambda s: None, {"4.5"})
        tables.cost.cache_clear()
        self.assertGreater(bad, 0)
        self.assertEqual(check.compare(lambda s: None, {"4.5"})[1], 0)

    def test_allocations_cannot_be_changed_by_accident(self):
        with self.assertRaises(ValueError):
            minimum(5)[0] = 3
        self.assertTrue(np.array_equal(np.unique(minimum(5)), np.arange(1, 6)))

    def test_reads_only_the_repository(self):
        r = subprocess.run([sys.executable, "-B", "-c", WATCH, str(ROOT)], capture_output=True, text=True, encoding="utf-8", env=None)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
