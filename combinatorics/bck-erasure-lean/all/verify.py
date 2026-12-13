#!/usr/bin/env python3
"""Recheck BCK All from sources alone. Python 3.8+, official Lean 4.26.0, no mathlib."""
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
MANIFEST = "1dcaa921303658e6c5d407de8e7bdf3dd145ba6fa1ade0c002e8a4cba1204e94"
TOOLCHAIN = b"leanprover/lean4:v4.26.0\n"
TARGETS = {"Erasure.Star.exact_all_13", "Erasure.Star.exact_ten",
           "Erasure.Star.Table.upper_last", "Erasure.Star.exact_twelve",
           "Erasure.Star.exact_private_all"}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
LEAN = os.environ.get("LEAN", "lean")
if os.path.dirname(LEAN):
    LEAN = str(Path(LEAN).resolve())


def require(condition, message):
    if not condition:
        raise SystemExit("ERROR: " + message)


def read_sources():
    manifest = (ROOT / "SHA256SUMS").read_bytes()
    require(sha256(manifest).hexdigest() == MANIFEST, "unexpected SHA256SUMS")
    require((ROOT / "lean-toolchain").read_bytes() == TOOLCHAIN, "unexpected lean-toolchain")
    files = {}
    for line in manifest.decode("ascii").splitlines():
        digest, name = line.split("  ")
        require(re.fullmatch(r"[A-Z][A-Za-z0-9]*\.lean", name) and name not in files, name)
        data = (ROOT / name).read_bytes()
        require(sha256(data).hexdigest() == digest, "hash mismatch: " + name)
        files[name] = data
    require(len(files) == 230 and sum(map(len, files.values())) == 1531593, "source count/size")
    require({f.name for f in ROOT.glob("*.lean")} == set(files), "additional or missing source")
    return files


def main():
    files = read_sources()
    with tempfile.TemporaryDirectory(prefix="bck-all-") as d:
        cwd = Path(d)
        (cwd / "lean-toolchain").write_bytes(TOOLCHAIN)
        for name, data in files.items():
            (cwd / name).write_bytes(data)
        env = dict(os.environ, LEAN_PATH=".")

        def invoke(*args):
            result = subprocess.run([LEAN, *args], cwd=cwd, env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    encoding="utf-8")
            print(result.stdout, end="", flush=True)
            require(result.returncode == 0, "Lean failed: " + " ".join(args))
            require("warning:" not in result.stdout, "Lean warning")
            return result.stdout

        require("version 4.26.0," in invoke("--version"), "expected Lean 4.26.0")
        seen = set()
        count = 0
        for i, name in enumerate(files, 1):
            print("[{}/230] {}".format(i, name), flush=True)
            output = invoke("-o", name[:-5] + ".olean", name)
            for line in output.splitlines():
                if not line.strip():
                    continue
                m = re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])", line)
                require(m, "unexpected output: " + line)
                axioms = set(m.group(2).split(", ")) if m.group(2) else set()
                require(axioms <= ALLOWED, "unexpected axiom: " + line)
                seen.add(m.group(1))
                count += 1
        require(TARGETS <= seen and count == 328, "missing axiom audits")
    print("PASS: 230 sources, 328 axiom audits, exact_private_all (all n and all mode sequences).")


if __name__ == "__main__":
    main()
