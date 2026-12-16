"""Rebuild the seven Lean modules for the density theorem under lake env.

The first three modules use the standard library. The last four need
Mathlib 4.26.0. See README.md for the dependency lock and the commands.
"""

import os
import re
import shutil
import subprocess
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ArithmeticCertificate": "b7cbf966966209de7d2edd2aa5a9675495a8c27f3aa926f513f755be05a1f40f",
    "Unary": "ea0f157e088c28ec0b650a705543c103d843135b717ba1bb687839bf4c415041",
    "RowTemplate": "8994c3c2b111cc2f125c24b0cf476b124882cdf8c31eeb446a258ab62e1d711a",
    "Frequencies": "7aba92bc68af338c158d97b9f1d362977fc7fd428313c4e11467b1e8206d33f6",
    "RadixDensity": "cb37b438c2cc6ccb1d860c1b44f43a1fe6c3fbcfc7f948aad62841a6395e3fab",
    "Discrepancy": "4eba21852e4e4953035b76dc2e58afeeea7bcca53b95bfdd8f03abdb2f9fa0a4",
    "Examples": "20aacad3fbbc0df13fa38355c2266bf96ab1f60a62100357f8597ff54b9f3968",
}
NAMES = {
    "OneValuation.one_val",
    "OneValuation.matrix_iff",
    "OneValuation.matrix_spectrum",
    "OneValuation.least_exponent",
    "OneValuation.Flat.one_val",
    "OneValuation.Flat.theorem_one",
    "OneValuation.Flat.matrix_spectrum",
    "OneValuation.Flat.Unary.close_count",
    "OneValuation.Flat.Unary.close_holds",
    "RadixRows.Compile.template_count",
    "RadixRows.Compile.sound",
    "RadixRows.Compile.complete",
    "RadixRows.Compile.one_val_selector",
    "RadixRows.selects",
    "RadixRows.tail_count",
    "RadixRows.prefix_error",
    "RadixRows.point_limit",
    "RadixRows.weight_eq",
    "RadixRows.has_sum_weights",
    "RadixRows.complementary",
    "RadixRows.truncation",
    "RadixRows.missing_iff",
    "RadixRows.density_one",
    "RadixRows.density_zero",
    "RadixRows.density_transfer",
    "RadixRows.tracks_system",
    "RadixRows.one_valuation_density",
    "RadixRows.point_error",
    "RadixRows.cutoff_error",
    "RadixRows.Examples.fits_fourth",
    "RadixRows.Examples.delayed_iff",
    "RadixRows.Examples.delayed_limit",
    "RadixRows.Examples.delayed_gaps",
    "RadixRows.Examples.single_domain",
    "RadixRows.Examples.even_domain",
    "RadixRows.Examples.square_domain",
    "RadixRows.Examples.single_density",
}
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(
    r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]+)\])"
)
COUNTS = ["(1069, 1)", "(1689, 1)", "(1690, 1)", "(2528, 1)"]
CONTROLS = (
    (
        "RowTemplate",
        "(.lt (Y 0) (.plus (R 1 1) (Y 1)))",
        "(.lt (Y 0) (R 1 1))",
        "dropped the column in the upper division bound",
        ("omega could not prove", "↑(x 1) * ↑(y 1)"),
    ),
    (
        "RadixDensity",
        "∃ p : PP Unit, p.countV = 1 ∧ ∀ e",
        "∃ p : PP Unit, p.countV = 0 ∧ ∀ e",
        "claimed zero valuation atoms",
        ("Application type mismatch", ".countV = 1", ".countV = 0"),
    ),
    (
        "Examples",
        "((e : ℝ)+1)*(e+2)",
        "((e : ℝ)+1)*(e+3)",
        "changed the singleton density",
        ("Type mismatch", "↑e + 2", "↑e + 3"),
    ),
    (
        "Discrepancy",
        "M + (4 * (m:ℝ) + 2) * k + N * tail m",
        "(4 * (m:ℝ) + 2) * k + N * tail m",
        "ignored the initial exceptions",
        ("linarith failed", "exc : total", "correct :"),
    ),
    (
        "RadixDensity",
        "density W < (∑ j ∈ F, weight j) + weight n",
        "density W ≤ (∑ j ∈ F, weight j) + weight n",
        "weakened the strict missing-label test",
        ("Type mismatch", "density W <", "density W ≤"),
    ),
)


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def read_inputs(work):
    for module, expected in SOURCES.items():
        folder = HERE.parent if module == "ArithmeticCertificate" else HERE
        src = folder / (module + ".lean")
        data = src.read_bytes()
        require(sha256(data).hexdigest() == expected, "Unexpected hash for " + src.name)
        (work / src.name).write_bytes(data)


def check_module(module, log, seen):
    lines = [line for line in log.splitlines() if line.strip()]
    if module == "Examples":
        require(lines[-4:] == COUNTS, "Compiled counts changed\n" + log)
        lines = lines[:-4]
    for line in lines:
        result = REPORT.fullmatch(line)
        require(result, "Unexpected Lean output " + line)
        name, axioms = result.groups()
        require(name in NAMES - seen, "Duplicate or unlisted report " + name)
        used = set(axioms.split(", ")) if axioms else set()
        require(used <= AXIOMS, "Unexpected axiom set " + str(used))
        seen.add(name)
    print(log.rstrip())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--negative", action="store_true", help="also compile five corrupted copies"
    )
    args = parser.parse_args()
    lean = shutil.which("lean")
    require(lean, "Lean 4.26.0 is required.")
    env = dict(os.environ)
    paths = [Path(p).resolve() for p in env.pop("LEAN_PATH", "").split(os.pathsep) if p]
    env.pop("LEAN_SRC_PATH", None)
    env["ELAN_TOOLCHAIN"] = "leanprover/lean4:v4.26.0"
    version = subprocess.check_output([lean, "--version"], env=env, text=True)
    require("version 4.26.0," in version, "Need Lean 4.26.0. Got " + version)
    print(version.strip())
    for name in (
        "Analysis/SpecificLimits/Basic",
        "Topology/Algebra/InfiniteSum/Order",
        "Tactic/Linarith",
        "Tactic/Ring",
    ):
        module = "Mathlib/" + name + ".olean"
        require(any((path / module).is_file() for path in paths), "Missing " + module)
    with TemporaryDirectory(prefix="radix-density-") as tmp:
        work = Path(tmp).resolve()
        read_inputs(work)

        def compile_one(file, *other):
            return subprocess.run(
                [lean, "--trust=0", "-DwarningAsError=true", *other, file],
                check=False,
                cwd=work,
                env=env,
                encoding="utf-8",
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=600,
            )

        seen = set()
        env["LEAN_PATH"] = str(work)
        for name in SOURCES:
            if name == "Frequencies":
                env["LEAN_PATH"] = os.pathsep.join(map(str, (work, *paths)))
            result = compile_one(name + ".lean", "-o", name + ".olean")
            require(result.returncode == 0, result.stdout)
            check_module(name, result.stdout, seen)
        require(seen == NAMES, "Missing reports " + str(sorted(NAMES - seen)))
        print(
            f"PASS. {len(SOURCES)} fresh builds, {len(seen)} axiom reports, 4 compiled examples."
        )
        if args.negative:
            for i, (module, before, after, label, diagnostic) in enumerate(CONTROLS):
                src = (work / (module + ".lean")).read_text(encoding="utf-8")
                require(src.count(before) == 1, "Ambiguous change " + label)
                test = work / f"Control{i}.lean"
                test.write_text(src.replace(before, after), encoding="utf-8")
                result = compile_one(test.name)
                require(
                    result.returncode == 1
                    and all(word in result.stdout for word in diagnostic),
                    "Unexpected result for " + label + "\n" + result.stdout,
                )
                print("Rejected as expected. " + label)


if __name__ == "__main__":
    main()
