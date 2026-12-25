"""Mutations are confined to temporary copies. Run this script with the repo root."""
import csv
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main(root):
    from verify import HERE, HEADER, load_json, rows, verify
    with TemporaryDirectory() as tmp:
        target = Path(tmp)

        def reject(expected):
            try:
                verify(root, target)
            except ValueError as error:
                if str(error) == expected:
                    print("PASS rejected", expected)
                    return
                raise
            raise RuntimeError(f"accepted corruption: {expected}")

        def save_proofs(proofs):
            (target / "certificates.json").write_text(json.dumps(proofs), encoding="utf-8")

        table = rows(HERE / "cases.csv")

        def save_table():
            with (target / "cases.csv").open("w", encoding="utf-8", newline="") as out:
                w = csv.DictWriter(out, fieldnames=HEADER)
                w.writeheader()
                w.writerows(table)

        save_proofs(load_json(HERE / "certificates.json"))
        table[1]["A_cells"] = "48"
        save_table()
        reject("case row 1")
        table[1]["A_cells"] = "49"
        save_table()

        proofs = load_json(HERE / "certificates.json")
        proofs["A06_00"]["clique"] = ["T0025", "T0052"]
        save_proofs(proofs)
        reject("clique A06_00")

        proofs = load_json(HERE / "certificates.json")
        left, right = proofs["A06_00"]["cells"]
        right.append(left.pop(left.index("T0752")))
        save_proofs(proofs)
        reject("cell conflict A06_00")

        proofs = load_json(HERE / "certificates.json")
        proofs["A01_00"]["cells"][0].pop()
        save_proofs(proofs)
        reject("cell coverage A01_00")

        proofs = load_json(HERE / "certificates.json")
        proofs["A01_00"]["cells"][0].append("T0001")
        save_proofs(proofs)
        reject("duplicate key T0001")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
