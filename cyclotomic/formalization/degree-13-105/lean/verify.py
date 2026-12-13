#!/usr/bin/env python3
"""Pin Lean, build only local sources, match exact theorem and axiom reports."""
import argparse
from hashlib import sha256
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "Tensor105.tensor105_degree13",
    "Cyclo105.minpoly_105",
    "Cyclo105.dim_105",
    "Cyclo105.lattice",
    "Cyclo105.column_roots",
    "Cyclo105.column_unique",
    "Cyclo105.integer_embedding",
    "Cyclo105.primitive_witness",
    "Cyclo105.cyclotomic_degree13",
    "Cyclo105.powers_injective",
    "Cyclo105.formula",
    "Cyclo105Audit.concrete",
}
BASIC = {"propext", "Quot.sound", "Classical.choice"}
TENSOR_SHA = "20c71b86dbbc5e4d4026a52b62db4e37aee6b7c03d0ee8de25ed04e87c695ff1"


def run(args, wd, env, negative=False):
    p = subprocess.run(args, cwd=wd, env=env, stdin=subprocess.DEVNULL,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       encoding="utf-8")
    if negative:
        if not p.returncode or "is false" not in p.stdout:
            raise SystemExit("unexpected negative control result:\n" + p.stdout)
        print("Negative control OK: the altered exponent rule was rejected.")
        return
    print(p.stdout, end="", flush=True)
    if p.returncode or "warning:" in p.stdout or "error:" in p.stdout:
        raise SystemExit("check failed: " + " ".join(args))
    return p.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", action="store_true",
                        help="also require rejection of a non-bijective CRT exponent rule")
    a = parser.parse_args()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        if not re.fullmatch(r"[\w.-]+", rel) or rel in (".", ".."):
            raise SystemExit("unexpected filename in SHA256SUMS")
        if sha256((ROOT / rel).read_bytes()).hexdigest() != digest:
            raise SystemExit("unexpected source hash: " + rel)
    if sha256((ROOT / "Tensor105.lean").read_bytes()).hexdigest() != TENSOR_SHA:
        raise SystemExit("Tensor105.lean is not the frozen source.")
    print("Source SHA-256 checks OK (including the frozen Tensor105).", flush=True)
    lean = shutil.which("lean")
    if not lean:
        raise SystemExit("Lean 4.26.0 must be on PATH.")
    env = os.environ.copy()
    paths = [str(Path(p).resolve()) for p in env.get("LEAN_PATH", "").split(os.pathsep) if p]
    if not any((Path(p) / "Mathlib/NumberTheory/NumberField/Cyclotomic/Basic.olean").is_file()
               for p in paths):
        raise SystemExit("Mathlib 4.26.0 required. Use lake env python3 verify.py (see README).")
    for script in ("check_data.py", "check_bridge.py"):
        run([sys.executable, "-B", str(ROOT / script)], ROOT, env)
    with tempfile.TemporaryDirectory(prefix="cyclo105-") as folder:
        wd = Path(folder)
        for name in ("lean-toolchain", "Tensor105.lean", "Cyclo105.lean", "Audit.lean"):
            shutil.copyfile(ROOT / name, wd / name)
        env["LEAN_PATH"] = os.pathsep.join([str(wd), *paths])
        version = run([lean, "--version"], wd, env)
        if not re.search(r"version 4\.26\.0,", version):
            raise SystemExit("expected Lean 4.26.0")
        opts = [lean, "--trust=0", "--threads=1"]
        for file in ("Tensor105.lean", "Cyclo105.lean", "Audit.lean"):
            text = (wd / file).read_text(encoding="utf-8")
            if re.search(r"\b(?:sorry|admit|axiom|native_decide|unsafe|partial|extern)\b", text):
                raise SystemExit("disallowed source marker in " + file)
        print("Fresh build: Tensor105.lean", flush=True)
        run(opts + ["-o", "Tensor105.olean", "Tensor105.lean"], wd, env)
        print("Fresh build: Cyclo105.lean", flush=True)
        run(opts + ["-o", "Cyclo105.olean", "Cyclo105.lean"], wd, env)
        print("Checking the concrete real-hull theorem and dependencies: Audit.lean", flush=True)
        report = run(opts + ["Audit.lean"], wd, env)
        matches = re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", report)
        if {name for name, _ in matches} != EXPECTED or len(matches) != len(EXPECTED):
            raise SystemExit("missing or duplicate axiom reports")
        for name, deps in matches:
            got = {x.strip() for x in deps.split(",") if x.strip()}
            basic_only = {"Tensor105.tensor105_degree13", "Cyclo105.powers_injective"}
            if got != (BASIC - {"Classical.choice"} if name in basic_only else BASIC):
                raise SystemExit(f"unexpected axioms: {name}: {got}")
        if a.negative:
            src = (wd / "Cyclo105.lean").read_text(encoding="utf-8")
            src = src.split("/-- Lexicographic coordinates", 1)[0] + "end Cyclo105\n"
            old = "21 * (j.val % 5)"
            if src.count(old) != 1:
                raise SystemExit("cannot locate intended perturbation")
            (wd / "Negative.lean").write_text(src.replace(old, "15 * (j.val % 5)"),
                                               encoding="utf-8")
            run(opts + ["Negative.lean"], wd, env, negative=True)
    print("PASS: exact statements and " + str(len(EXPECTED)) + " axiom reports.")


if __name__ == "__main__":
    main()
