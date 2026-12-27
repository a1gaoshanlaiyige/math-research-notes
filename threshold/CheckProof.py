"""Build the 18 Lean inputs in a fresh directory, audit and run two negative tests.

Requires Python 3.10+, Lean 4.26.0, Lake and the pinned dependencies.
After following README.md run: python3 CheckProof.py
No part of this project is read from a previously compiled project module.
"""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
LIBRARIES = "Basic Model Commuting Collection Fiber Descent Lift Bridge LastFiber Edges " \
            "Reduction Universal ExampleGroup ExampleCounts ExampleClass Example"
SOURCES = [Path("Threshold", m + ".lean") for m in LIBRARIES.split()]
SOURCES += [Path("Threshold.lean"), Path("Audit.lean")]
MATHLIB = "2df2f0150c275ad53cb3c90f7c98ec15a56a1a67"
REQUIRED = [
    "Threshold.by_reduction",
    "Threshold.class3_iff",
    "Threshold.collect",
    "Threshold.descent",
    "Threshold.fixed_fiber",
    "Threshold.Diagram.fixed",
    "Threshold.Diagram.fiber_upper",
    "Threshold.Edges.finish",
    "Threshold.class_three_ingleton",
    "Threshold.class_bound",
    "Threshold.Binary.cardG",
    "Threshold.Binary.ratio_two",
    "Threshold.Binary.violates",
    "Threshold.Binary.class_le",
    "Threshold.Binary.class_gt",
    "Threshold.class_four_example",
    "Threshold.binary_class",
    "Threshold.Binary.cardC",
    "Threshold.Binary.cardD",
    "Threshold.exact_witness",
    "Threshold.threshold",
]
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, why):
    if not ok:
        raise SystemExit(why)


def read(*command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def dependencies(work):
    lock = json.loads((ROOT / "lake-manifest.json").read_text(encoding="utf-8"))
    packages = ROOT / lock["packagesDir"]
    wanted = {p["name"]: p["rev"] for p in lock["packages"]}
    require(wanted.get("mathlib") == MATHLIB, "Unexpected Mathlib revision in lockfile")
    # Lake handles the Lean toolchain and installation of the external dependencies.
    paths = read("lake", "env", "printenv", "LEAN_PATH").split(os.pathsep)
    lean = shutil.which("lean", path=read("lake", "env", "printenv", "PATH"))
    require(lean, "Cannot locate Lean in the Lake environment")
    version = read(lean, "--version")
    require(re.search(r"version 4\.26\.0\b", version), version)
    print(version, flush=True)
    libpaths = []
    for name, rev in wanted.items():
        folder = packages / name
        require(read("git", "-C", str(folder), "rev-parse", "HEAD") == rev,
                "Dependency differs from the pin: " + name)
        require(not read("git", "-C", str(folder), "status", "--porcelain", "--untracked-files=no"),
                "Tracked files modified in " + name)
        libpaths.append((folder / ".lake/build/lib/lean").resolve())
    print("Git revisions match for all", len(wanted), "packages, including Mathlib", MATHLIB)
    # Keep the external libraries in Lake order. Drop all other search paths,
    # including the project's own .lake directory and the caller's LEAN_PATH.
    libdirs = [(ROOT / p).resolve() for p in paths if p]
    kept = [p for p in libdirs if p in libpaths]
    require(set(kept) == set(libpaths), "Incomplete dependency paths")
    env = os.environ.copy()
    env["LEAN_PATH"] = os.pathsep.join(map(str, [work, *kept]))
    env.setdefault("LEAN_NUM_THREADS", "2")
    return lean, env


def compile_source(lean, env, work, source, *, negative=False):
    result = subprocess.run([lean, "-t0", "-DwarningAsError=true", "-o",
                             str(source.with_suffix(".olean")), str(source)],
                            cwd=work, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if not negative:
        require(result.returncode == 0, f"{source} failed:\n{result.stdout}")
    return result


def audit(report, names):
    statements = re.findall(r"'([\w.]+)' depends on axioms:\s*\[([^\]]*)\]", report)
    require(names == REQUIRED, "Unexpected audit list")
    require([n for n, _ in statements] == names, "Incomplete audit:\n" + report)
    for name, raw in statements:
        used = {a.strip() for a in raw.split(",")}
        require(used <= AXIOMS, f"Unexpected dependency: {name} {used}")
    print(report.rstrip())


def negative_test(lean, env, work, source, before, after, theorem):
    # The temporary copy is changed only after the complete positive build.
    path = work / source
    text = path.read_text(encoding="utf-8")
    require(text.count(before) == 1, "Mutation target changed: " + before)
    changed = text.replace(before, after)
    start = changed[:changed.index("theorem " + theorem + " ")].count("\n") + 1
    lines = changed.splitlines()
    end = next((n for n, line in enumerate(lines, 1) if n > start and
                line.startswith(("theorem ", "end "))), len(lines) + 1)
    path.write_text(changed, encoding="utf-8")
    result = compile_source(lean, env, work, source, negative=True)
    errors = re.findall(r"(?m)^" + re.escape(str(source)) + r":(\d+):\d+: error:", result.stdout)
    require(result.returncode > 0 and any(start <= int(n) < end for n in errors),
            f"Expected an error inside {theorem}:\n{result.stdout}")
    print("Rejected incorrect statement in", theorem, flush=True)


def main():
    with tempfile.TemporaryDirectory(prefix="threshold-") as fresh:
        work = Path(fresh).resolve()
        (work / "Threshold").mkdir()
        lean, env = dependencies(work)
        for path in SOURCES:
            shutil.copyfile(ROOT / path, work / path)
            print("Checking", path, flush=True)
            result = compile_source(lean, env, work, path)
        names = re.findall(r"^#print axioms ([\w.]+)$",
                           (work / "Audit.lean").read_text(encoding="utf-8"), re.M)
        audit(result.stdout, names)
        negative_test(lean, env, work, Path("Threshold.lean"), "↔ 4 ≤ n", "↔ 3 ≤ n", "threshold")
        negative_test(lean, env, work, Path("Threshold/ExampleCounts.lean"),
                      "2 * (Nat.card A * Nat.card B", "3 * (Nat.card A * Nat.card B", "ratio_two")
    print("Passed: 18 Lean inputs, 21 axiom reports, 2 negative tests.")


if __name__ == "__main__":
    main()
