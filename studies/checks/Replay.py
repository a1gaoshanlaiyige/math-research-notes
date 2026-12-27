"""Replay this edition from any directory. Requires Python 3.10+, NumPy and Node.js.
The only JavaScript blocks selected for execution are the five listed in
embedded.json, with exact content digests. Review scripts before running.
"""

import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
here = Path(__file__).resolve().parent
root = here.parent
notes = root / "notes"
digest = lambda data: hashlib.sha256(data).hexdigest()


def run(args):
    return subprocess.check_output(args, text=True, cwd=root)


def py(name):
    return run([sys.executable, "-IB", str(here / name)])


def embedded():
    manifest = json.loads((here / "embedded.json").read_text())
    done = 0
    for filename in sorted((notes / "algebra").glob("*.md")):
        blocks = re.findall(
            r"\x60{3}javascript\s*\n(.*?)\n\x60{3}", filename.read_text(), re.S
        )
        for number, code in enumerate(blocks, 1):
            key = f"{filename.stem}#{number}"
            row = manifest[key]
            assert digest(code.encode()) == row["sha256"], key
            output = subprocess.check_output(
                ["node", "--no-addons", "-"], input=code, cwd=root, text=True
            )
            assert [json.loads(r) for r in output.splitlines()] == row["rows"], key
            done += 1
    assert done == len(manifest) == 5
    print("Five embedded programs, nine output rows checked.", flush=True)


def main():
    rows = list(
        csv.DictReader((root / "FILES.tsv").read_text().splitlines(), delimiter="\t")
    )
    assert len(rows) == 61
    assert {
        p.relative_to(notes).as_posix()
        for p in notes.rglob("*")
        if p.is_file() and not p.name.startswith(".") and "__pycache__" not in p.parts
    } == {r["path_under_notes"] for r in rows}
    for r in rows:
        assert digest((notes / r["path_under_notes"]).read_bytes()) == r["sha256"]
    print("All 61 entries match FILES.tsv.", flush=True)
    embedded()
    ideals = py("Ideals.py")
    assert sum(map(int, re.findall(r" checked (\d+)", ideals))) == 4101
    assert sum(map(int, re.findall(r" nonzero proper (\d+)", ideals))) == 1152
    assert ideals.count("14 top monomial nonmembers confirmed") == 3
    print("4,101 graded comparisons and 42 nonmembership tests passed.", flush=True)
    print(py("Roundness.py"), end="")
    print(py("Hessian.py"), end="")
    print(py("Paths.py"), end="", flush=True)
    print(py("Curvature.py"), end="", flush=True)
    stats = py("../notes/logic/pa-wire-audit8-standalone.py")
    assert sum(map(int, re.findall(r" accepted=(\d+)", stats))) == 2358
    assert "8: accepted=1702 distinct=1272 new=1220" in stats
    print(stats, end="")
    print(
        "Replay complete. All numerical and finite checks have the scope in EDITORIAL.md."
    )


if __name__ == "__main__":
    main()
