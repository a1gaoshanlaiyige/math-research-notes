"""Run the eight self-contained finite checks. Python 3.10+, no dependencies."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TRACKS = ("toral-rank", "schoenflies", "kissing-5", "kaplansky",
          "ramsey", "hilbert-16", "farrell-jones", "borel")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tracks", nargs="*", help="default: " + " ".join(TRACKS))
    parser.add_argument("-v", "--verbose", action="store_true", help="show all checks")
    args = parser.parse_args()
    names = args.tracks or TRACKS
    if set(names) - set(TRACKS):
        parser.error("unknown track (use --help for the list)")
    if not __debug__:
        parser.error("assertions required: run without -O or PYTHONOPTIMIZE")
    failed = []
    for name in names:
        print(f"Checking {name} ...", flush=True)
        result = subprocess.run(
            [sys.executable, "-I", "-B", str(HERE / name / "check.py")],
            capture_output=True, text=True, cwd=HERE,
        )
        if args.verbose or result.returncode:
            print(result.stdout, end="")
        if result.stderr:
            print(result.stderr, end="", file=sys.stderr)
        if result.returncode:
            failed.append(name)
            print(f"FAIL {name} (exit {result.returncode})")
        else:
            print(f"PASS {name}")
    print(f"{len(names)-len(failed)}/{len(names)} finite checks passed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
