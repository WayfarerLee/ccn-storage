"""Additional K26 lower bound after all verify.py K27 checks pass."""
import json

def check26(pc, proof, price_path):
    # A route with 103 moves must reach K=27 using 101, and retire
    # a parent of size exactly 2. At 101 only ordinary case B survives.
    d = pc.refine(pc.D[1], pc.U)
    # Each heavy anchor is alone, so a forced companion has to stay in its parent.
    if any(sum(D == {a} for D in d.values()) < 3 for a in pc.H):
        raise ValueError("a heavy parent might hold just two records")
    # If a parent has size two, it is the unique pair of U anchors.
    # They started under distinct names so at most one record can be retained.
    data = [(A,j,min(1,n) if len(A)==2 else n)
            for A,j,n in pc.columns27(1) if not (pc.B[19] in A and len(A)>1)]
    prices = json.loads(price_path.read_text(encoding="utf8"))
    proof(prices, data, 27, 103, "size-two")
    print("PASS ordinary K=27 with a size-two parent needs >=103 direct moves.")
    print("PASS K=26 needs >=104 cumulative moves (101+3 or >=102+2).")
