"""SHA256SUMS.txt를 만들거나 확인한다. 줄바꿈(CRLF)의 차이는 같은 것으로 본다.

    python tools/hashes.py            다시 만든다
    python tools/hashes.py --check    지금 있는 파일과 견준다
"""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIST = ROOT / "SHA256SUMS.txt"
SKIP = {".git", "results", "__pycache__", ".venv", "venv"}


def sums():
    out = {}
    for f in sorted(ROOT.rglob("*")):
        part = f.relative_to(ROOT)
        if f.is_file() and not SKIP & set(part.parts) and f != LIST:
            data = f.read_bytes()
            out[part.as_posix()] = hashlib.sha256(data if f.suffix == ".npz" else data.replace(b"\r\n", b"\n")).hexdigest()
    return out


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    now = sums()
    if "--check" in sys.argv:
        saved = dict(reversed(line.split("  ", 1)) for line in LIST.read_text(encoding="utf-8").splitlines())
        wrong = sorted(k for k in {**now, **saved} if now.get(k) != saved.get(k))
        print(f"파일 {len(now)}개: " + ("모두 같음" if not wrong else "다름 " + ", ".join(wrong)))
        sys.exit(bool(wrong))
    LIST.write_text("".join(f"{h}  {n}\n" for n, h in now.items()), encoding="utf-8", newline="\n")
    print(f"SHA256SUMS.txt: 파일 {len(now)}개")
