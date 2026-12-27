"""Verify the included content manifest. No network or dependencies."""
from hashlib import sha256
from pathlib import Path


def main():
    base=Path(__file__).resolve().parents[1]
    lines=(base/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest,rel=line.split("  ",1)
        item=(base/rel).resolve()
        if not item.is_relative_to(base) or not item.is_file():
            raise SystemExit("Missing or invalid path "+rel)
        if sha256(item.read_bytes()).hexdigest()!=digest:
            raise SystemExit("Digest mismatch "+rel)
    print("PASS",len(lines),"content files")


if __name__=="__main__":
    main()
