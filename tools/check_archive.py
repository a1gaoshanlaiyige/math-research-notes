"""Check the published snapshot without executing any of its proofs or examples."""
from pathlib import Path
import hashlib
import re
import sys

sys.dont_write_bytecode = True
from build_catalog import ROOT, items, render

def main():
    seen = set()
    for row in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        m = re.fullmatch(r"([a-f0-9]{64})  ([a-zA-Z0-9_./-]+)",row)
        if not m or m[2] in seen:
            raise SystemExit("Bad checksum entry: "+row)
        rel = Path(m[2])
        if rel.is_absolute() or ".." in rel.parts:
            raise SystemExit("Invalid path: "+m[2])
        src=ROOT/rel
        if src.is_symlink() or ROOT not in src.resolve().parents or not src.is_file():
            raise SystemExit("Missing or invalid file: "+m[2])
        if hashlib.sha256(src.read_bytes()).hexdigest()!=m[1]:
            raise SystemExit("Checksum mismatch: "+m[2])
        seen.add(m[2])
    if not seen:
        raise SystemExit("Missing manifest entries")
    records=items()
    for p,body in render(records).items():
        if (ROOT/p).read_text(encoding="utf-8")!=body:
            raise SystemExit("Stale index: "+p)
    missing={d["path"] for d in records}-seen
    if missing:
        raise SystemExit("Unlisted documents: "+str(sorted(missing)))
    print(f"PASS: {len(seen)} checksums and {len(records)} catalog entries.")
if __name__=="__main__":
    main()
