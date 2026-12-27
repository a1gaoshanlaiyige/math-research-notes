"""Build the 18 Lean inputs in a fresh directory, audit and run three negative tests.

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
LIBRARIES = "Quartic Margins Center Regular Small Bound Attain Variance Stability Rigidity Exceptional Constants Rounding Mixed Approximation Uniform"
SOURCES = [Path("Cubic", m + ".lean") for m in LIBRARIES.split()]
SOURCES += [Path("Cubic.lean"), Path("Audit.lean")]
MATHLIB = "2df2f0150c275ad53cb3c90f7c98ec15a56a1a67"
REQUIRED = [
    "Cubic.pair_gap",
    "Cubic.quartic",
    "Cubic.row_margins",
    "Cubic.fourth_bounds",
    "Cubic.col_sum",
    "Cubic.center_rows",
    "Cubic.center_cols",
    "Cubic.dot_center",
    "Cubic.projection",
    "Cubic.center_bound",
    "Cubic.skew2_eq",
    "Cubic.H_scale",
    "Cubic.H_pos",
    "Cubic.gap_pos",
    "Cubic.eliminate",
    "Cubic.deficit",
    "Cubic.upper_regular",
    "Cubic.amgm_three",
    "Cubic.product_bound",
    "Cubic.plane_coordinates",
    "Cubic.plane_three",
    "Cubic.plane_four",
    "Cubic.small",
    "Cubic.two",
    "Cubic.upper",
    "Cubic.one_special",
    "Cubic.spike_moment",
    "Cubic.spike_sum",
    "Cubic.spike_norm",
    "Cubic.spike_cube",
    "Cubic.spike_skew",
    "Cubic.outer",
    "Cubic.three_square",
    "Cubic.sharp",
    "Cubic.variance",
    "Cubic.residual",
    "Cubic.weighted",
    "Cubic.stability",
    "Cubic.factor_at_equality",
    "Cubic.amp_pos",
    "Cubic.amp_sq",
    "Cubic.margin_eq",
    "Cubic.two_masses",
    "Cubic.recover",
    "Cubic.positive_equality",
    "Cubic.alignment",
    "Cubic.equality_three",
    "Cubic.equality_four",
    "Cubic.dimensions",
    "Cubic.constants",
    "Cubic.score_formula",
    "Cubic.one_sided",
    "Cubic.scores",
    "Cubic.prod_mass",
    "Cubic.rounding",
    "Cubic.project_dot",
    "Cubic.project_bound",
    "Cubic.mixed_unit",
    "Cubic.mixed_lower",
    "Cubic.residual_norm",
    "Cubic.compare_cubes",
    "Cubic.contrast_properties",
    "Cubic.margin_loss",
    "Cubic.basic_facts",
    "Cubic.norm_loss",
    "Cubic.distance_bound",
    "Cubic.stability_ordered",
    "Cubic.uniform_stability",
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
        require(
            read("git", "-C", str(folder), "rev-parse", "HEAD") == rev,
            "Dependency differs from the pin: " + name,
        )
        require(
            not read(
                "git",
                "-C",
                str(folder),
                "status",
                "--porcelain",
                "--untracked-files=no",
            ),
            "Tracked files modified in " + name,
        )
        libpaths.append((folder / ".lake/build/lib/lean").resolve())
    print(
        "Git revisions match for all",
        len(wanted),
        "packages, including Mathlib",
        MATHLIB,
    )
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
    result = subprocess.run(
        [
            lean,
            "-t0",
            "-DwarningAsError=true",
            "-o",
            str(source.with_suffix(".olean")),
            str(source),
        ],
        cwd=work,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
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
    start = changed[: changed.index("theorem " + theorem + " ")].count("\n") + 1
    lines = changed.splitlines()
    end = next(
        (
            n
            for n, line in enumerate(lines, 1)
            if n > start and line.startswith(("theorem ", "end "))
        ),
        len(lines) + 1,
    )
    path.write_text(changed, encoding="utf-8")
    result = compile_source(lean, env, work, source, negative=True)
    errors = re.findall(
        r"(?m)^" + re.escape(str(source)) + r":(\d+):\d+: error:", result.stdout
    )
    require(
        result.returncode > 0 and any(start <= int(n) < end for n in errors),
        f"Expected an error inside {theorem}:\n{result.stdout}",
    )
    print("Rejected incorrect statement in", theorem, flush=True)


def main():
    with tempfile.TemporaryDirectory(prefix="cubic-") as fresh:
        work = Path(fresh).resolve()
        (work / "Cubic").mkdir()
        lean, env = dependencies(work)
        for path in SOURCES:
            shutil.copyfile(ROOT / path, work / path)
            print("Checking", path, flush=True)
            result = compile_source(lean, env, work, path)
        names = re.findall(
            r"^#print axioms ([\w.]+)$",
            (work / "Audit.lean").read_text(encoding="utf-8"),
            re.M,
        )
        audit(result.stdout, names)
        negative_test(
            lean,
            env,
            work,
            Path("Cubic/Small.lean"),
            "(3 * form x y u v a b / 4)^2 ≤ 1 / 18",
            "(3 * form x y u v a b / 4)^2 ≤ 1 / 19",
            "product_bound",
        )
        negative_test(
            lean,
            env,
            work,
            Path("Cubic/Attain.lean"),
            "cube equilateral ^ 2 = 1/18",
            "cube equilateral ^ 2 = 1/17",
            "three_square",
        )
        negative_test(
            lean,
            env,
            work,
            Path("Cubic/Uniform.lean"),
            "2400 * (1 - cube A / a)",
            "0 * (1 - cube A / a)",
            "stability_ordered",
        )
    print("Passed: 18 Lean inputs, 68 axiom reports, 3 negative tests.")


if __name__ == "__main__":
    main()
