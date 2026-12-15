"""Rebuild the supplement and both frozen imports in a fresh directory.

Use Lean and Mathlib 4.26.0. From a configured project, run
    lake env python3 verify_lean.py --negative
No proof is accepted from precompiled local supplement modules.
"""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent
OLD = ARCHIVE / "cyclotomic/formalization/degree-13-105/lean"
FROZEN = {
    "Tensor105": "20c71b86dbbc5e4d4026a52b62db4e37aee6b7c03d0ee8de25ed04e87c695ff1",
    "Cyclo105": "347da64ea7a890bde5a3d30fffaa79c2713305f54b4c3179fd156987884ccb6b",
}
REPORTS = {
    "Boundary": ("ArrayBoundary", "Inclusion.forced_even five_not_in_fifteen "
                 "order_five_exists quadratic_not_in_fifteen"),
    "ParityFace": ("ParityFace", "axisSize denominator_even witness_lines obstruction size_3_5_7"),
    "RealFace": ("ParityFace", "zeroFace_compact zeroFace_extreme obstructed_vertex"),
    "Polar105": ("Polar105", "roots grid_injective grid_image clears_iff even_vertex nonintegral_vertex"),
    "HalfVertex": ("HalfVertex", "rules unique_difference extreme certificate"),
    "Orbit105": ("Orbit105", "label_count distinct many_vertices"),
}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]")
REJECT = re.compile(r"\b(sorry|admit|axiom|native_decide|unsafe|partial|extern)\b")
CONTROLS = (
    ("Boundary", "B.card = 125 ∧ IsOA B", "B.card = 126 ∧ IsOA B", "126"),
    ("HalfVertex", "#v[0, 3, 2, 2, 1, 6, 0", "#v[1, 3, 2, 2, 1, 6, 0", "is false"),
    ("Orbit105", "Fintype.card Label = 3628800", "Fintype.card Label = 3628801", "is false"),
)


def require(ok, reason):
    if not ok:
        raise SystemExit(reason)


def prepare(folder):
    checks = {}
    for line in (ARCHIVE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        checks[name] = digest
    for module in (*FROZEN, *REPORTS, "lean-toolchain"):
        src = (OLD if module in FROZEN else HERE) / (
            module if module == "lean-toolchain" else module + ".lean")
        rel = src.relative_to(ARCHIVE).as_posix()
        data = src.read_bytes()
        digest = sha256(data).hexdigest()
        require(digest == checks.get(rel), "Unexpected hash for " + rel)
        require(digest == FROZEN.get(module, digest), "Frozen import changed: " + rel)
        require(not REJECT.search(data.decode("utf-8")), "Unexpected proof marker: " + rel)
        (folder / src.name).write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", action="store_true", help="also test three corrupted copies")
    parser.add_argument("--setup", action="store_true",
                        help="fetch the required Mathlib cache with Lake and run inside lake env")
    opts = parser.parse_args()
    env = os.environ.copy()
    if opts.setup:
        lake = shutil.which("lake")
        require(lake, "Install Lean 4.26.0 with Lake first")
        modules = set()
        for name in (*FROZEN, *REPORTS):
            folder = OLD if name in FROZEN else HERE
            text = (folder / (name + ".lean")).read_text(encoding="utf-8")
            modules.update(re.findall(r"^import (Mathlib[.\w]+)$", text, re.M))
        env["MATHLIB_NO_CACHE_ON_UPDATE"] = "1"
        subprocess.run([lake, "exe", "cache", "get", *sorted(modules)], cwd=HERE,
                       env=env, check=True)
        cmd = [lake, "env", sys.executable, str(HERE / "verify_lean.py")]
        if opts.negative:
            cmd.append("--negative")
        raise SystemExit(subprocess.run(cmd, cwd=HERE, env=env).returncode)
    lean = shutil.which("lean")
    require(lean, "Lean 4.26.0 not found")
    paths = [Path(p).resolve() for p in env.get("LEAN_PATH", "").split(os.pathsep) if p]
    require(any((p / "Mathlib/Analysis/Convex/KreinMilman.olean").is_file() for p in paths),
            "Run in the Lake environment with Mathlib 4.26.0. See README.md.")
    with tempfile.TemporaryDirectory(prefix="math-notes-") as directory:
        folder = Path(directory)
        prepare(folder)
        env["LEAN_PATH"] = os.pathsep.join([directory] + [str(p) for p in paths])
        version = subprocess.check_output([lean, "--version"], cwd=folder, env=env, text=True)
        require(re.search(r"version 4\.26\.0,", version), "Expected Lean 4.26.0")
        print(version.strip(), flush=True)

        def compile_file(file, build=False):
            cmd = [lean, "--trust=0", "-DwarningAsError=true"]
            if build:
                cmd += ["-o", file.stem + ".olean"]
            return subprocess.run(cmd + [file.name], cwd=folder, env=env,
                                  stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, encoding="utf-8")

        total = 0
        for name in (*FROZEN, *REPORTS):
            file = folder / (name + ".lean")
            print("Building", file.name, flush=True)
            proc = compile_file(file, True)
            require(proc.returncode == 0, "Build failed\n" + proc.stdout)
            expected = set()
            if name in REPORTS:
                ns, names = REPORTS[name]
                expected = {ns + "." + s for s in names.split()}
            matches = REPORT.findall(proc.stdout)
            require({key for key, _ in matches} == expected and len(matches) == len(expected),
                    "Unexpected report set\n" + proc.stdout)
            for key, raw in matches:
                axioms = {s.strip() for s in raw.split(",") if s.strip()}
                require(axioms <= ALLOWED, "Unexpected axioms: " + key + " " + raw)
            print(proc.stdout, end="", flush=True)
            total += len(matches)

        if opts.negative:
            for name, before, after, marker in CONTROLS:
                text = (folder / (name + ".lean")).read_text(encoding="utf-8")
                require(text.count(before) == 1, "Missing target in " + name)
                file = folder / ("Corrupt" + name + ".lean")
                file.write_text(text.replace(before, after), encoding="utf-8")
                proc = compile_file(file)
                require(proc.returncode != 0 and "error" in proc.stdout and marker in proc.stdout,
                        "Unexpected negative control result for " + name + "\n" + proc.stdout)
                print("Rejected altered copy of", name, flush=True)
        print(f"PASS: 8 fresh builds, {total} axiom reports, "
              f"{len(CONTROLS) if opts.negative else 0} negative controls.")


if __name__ == "__main__":
    main()
