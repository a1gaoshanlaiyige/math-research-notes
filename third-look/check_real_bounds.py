"""Check the two BCK lower bounds with Lean 4.26.0 and Mathlib v4.26.0.

Run under lake env with the companion repository as the positional argument.
See RealBounds.md for fixed versions and the optional corrupted-input tests.
"""

import os
import re
import shutil
import subprocess
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
VERSION = "4.26.0"
# Import order. Companion files are from fba399f2293135bff9d5c30a7f2acdfb17201c41.
INPUTS = {
    "C6.lean": "df98e735127f6ef9cec4821e3dee2756e4dc1bc7968592e96a45a9f9468cec67",
    "Slices.lean": "14222e676ba6c739fa6bc1b8d9d878b442fe00cb60da08a132411aa1302f79c5",
    "Affine.lean": "82363d8ef263496a140580c17d6a5f5d2f6c8cb2d09fda66ec4dbe47502cb0c8",
    "Finite.lean": "dfbe93ef7a05cc3610629ca47c4893675f313c3b104e4900f250e2f705319316",
    "Unbounded.lean": "33de0e88b05484f15a84216a66822c39f6690b9415a1ac23cb3b00ff980c2367",
    "formalization/p1/Parabolas.lean": "336134f009ad2606def7467ecc6e01102bd9a3eedc09538efb8a6f0b706f2aea",
    "formalization/p1/Witnesses.lean": "c5d889d52b2765c238e7afbb82ef5817791c464e480b1bcecce4289b692d6ba5",
    "formalization/p1/Counts.lean": "9fc3b3ee60b80033ca45929f00993db6ef0e54e305389cdfe1898680c6099a5f",
    "formalization/p1/Primes.lean": "0edbe58007724bb7ae99922e23e355f6e98e179dad1b8d1517ef188eacd7f751",
    "formalization/p1/Interval.lean": "7ded260aa635a11e2131cde2c8446df556c7c79bf91f65cf564714c147e06ac3",
    "LogBound.lean": "5c54e11fbba1d86e1164f5189b3b8644fa0fc29a445ec743bb8002e24caa17c6",
    "RealBounds.lean": "d039c469f827144712e5581e9be0fdd3aab287a4cffcb76b7134ebff34d8cb37",
}
EXPECTED = {
    "BCK.Cycles.primary",
    "BCK.Cycles.merge_val",
    "BCK.Cycles.merge_zero",
    "BCK.Cycles.r_zero",
    "BCK.Cycles.coverage",
    "BCK.Cycles.distinct",
    "BCK.Cycles.prescription",
    "BCK.Cycles.table",
    "BCK.Cycles.secondary",
    "BCK.Slices.fold_spec",
    "BCK.Slices.total_peel",
    "BCK.Slices.sliced",
    "BCK.Slices.private_witness",
    "BCK.Affine.noRectangle",
    "BCK.Affine.read_param",
    "BCK.Affine.param_read",
    "BCK.Encoding.bits",
    "BCK.Encoding.lift_bits",
    "BCK.Finite.forbidden",
    "BCK.Finite.id_forbidden",
    "BCK.Finite.toBool",
    "BCK.Finite.with_counts",
    "BCK.affine_counts",
    "BCK.Grid.noRectangle",
    "BCK.Grid.edge_coords",
    "BCK.Grid.counts",
    "BCK.Grid.balanced",
    "BCK.unbounded",
    "BCK.not_linear",
    "BCK.bool_not_linear",
    "P1.field_sidon",
    "P1.sidon3",
    "P1.sidon5",
    "P1.opposite",
    "P1.forced",
    "P1.erased_check",
    "P1.all_erased",
    "P1.corner_table",
    "P1.private_square",
    "P1.ordinary",
    "P1.switches",
    "P1.counts",
    "P1.odd_field",
    "P1.q3",
    "P1.q5",
    "P1.q5_ordinary",
    "P1.q5_switched",
    "P1.large_examples",
    "P1.large_prime",
    "P1.prime_sidon",
    "P1.prime_examples",
    "P1.beat_powers",
    "P1.Interval.prime_between",
    "BCK.Budget.copies",
    "BCK.Budget.lines",
    "BCK.Budget.prime_block",
    "BCK.Budget.all_large_strong",
    "BCK.Budget.all_large",
    "BCK.Budget.natural_log_budget",
    "BCK.Budget.simultaneous_lower_bounds",
    "BCK.Budget.Extremal.Private.injective",
    "BCK.Budget.Extremal.maximum",
    "BCK.Budget.Extremal.Private.chain",
    "BCK.Budget.Extremal.Private.full_support",
    "BCK.Budget.Extremal.nrd_lower_bounds",
}
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(
    r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]+)\])"
)
CONTROLS = (
    (
        "reversed logarithmic inequality",
        "(n : ℝ) * (log n - log 2) ≤",
        "(n : ℝ) * (log n - log 2) ≥",
        ("'calc' expression has type", "log 2) ≤", "log 2) ≥"),
    ),
    (
        "changed Boolean constant",
        "(1 / 9 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (NRD",
        "(1 / 8 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (NRD",
        ("Application type mismatch", "(1 / 9 - ε)", "(1 / 8 - ε)", "NRD (bitPass n)"),
    ),
    (
        "included relative error one",
        "(hd : δ < 1)",
        "(hd : δ ≤ 1)",
        ("Application type mismatch", "δ ≤ 1", "δ < 1", "sub_pos.mpr hd"),
    ),
)


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def prepare(companion, work):
    for name, expected in INPUTS.items():
        path = (ROOT if name == "RealBounds.lean" else companion) / name
        require(path.is_file(), "Missing input " + str(path))
        data = path.read_bytes()
        require(
            sha256(data).hexdigest() == expected,
            "Changed input " + name + ". Use LF endings.",
        )
        (work / path.name).write_bytes(data)


def check_reports(log, seen):
    for line in log.splitlines():
        if not line.strip():
            continue
        match = REPORT.fullmatch(line)
        require(match, "Unexpected Lean output " + line)
        name, body = match.groups()
        require(name in EXPECTED - seen, "Unexpected or duplicate report " + name)
        used = set(body.split(", ")) if body else set()
        require(used <= AXIOMS, "Unexpected axioms " + str(used - AXIOMS))
        seen.add(name)
        print(line)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("companion", type=Path, help="path to bck-nonredundancy")
    parser.add_argument(
        "--negative", action="store_true", help="also try three modified inputs"
    )
    args = parser.parse_args()
    lean = shutil.which("lean")
    require(lean, "Install Lean 4.26.0 first")
    paths = [
        Path(p).resolve()
        for p in os.environ.get("LEAN_PATH", "").split(os.pathsep)
        if p
    ]
    for module in (
        "Analysis/SpecialFunctions/Log/Basic",
        "Tactic/Linarith",
        "Tactic/Ring",
    ):
        name = "Mathlib/" + module + ".olean"
        require(any((p / name).is_file() for p in paths), "Use lake env with " + name)
    env = dict(os.environ)
    env.pop("LEAN_SRC_PATH", None)
    env["ELAN_TOOLCHAIN"] = "leanprover/lean4:v" + VERSION
    version = subprocess.check_output([lean, "--version"], env=env, text=True)
    require("version " + VERSION + "," in version, version)
    print(version.strip())
    with TemporaryDirectory(prefix="bck-bounds-") as tmp:
        work = Path(tmp).resolve()
        prepare(args.companion, work)
        env["LEAN_PATH"] = str(work)

        def compile_file(source, *extra):
            return subprocess.run(
                [lean, "--trust=0", "-DwarningAsError=true", *extra, source],
                check=False,
                cwd=work,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                encoding="utf-8",
                timeout=600,
            )

        seen = set()
        for name in INPUTS:
            source = Path(name).name
            if source == "RealBounds.lean":
                require(len(seen) == 58, "Expected 58 companion reports")
                env["LEAN_PATH"] = os.pathsep.join(map(str, (work, *paths)))
            result = compile_file(source, "-o", Path(source).stem + ".olean")
            require(result.returncode == 0, result.stdout)
            check_reports(result.stdout, seen)
        require(seen == EXPECTED, "Missing reports " + str(sorted(EXPECTED - seen)))
        print(
            f"PASS. Rebuilt {len(INPUTS)} Lean files and checked {len(seen)} reports."
        )
        if args.negative:
            original = (work / "RealBounds.lean").read_text(encoding="utf-8")
            for i, (label, before, after, expected) in enumerate(CONTROLS):
                require(original.count(before) == 1, "Ambiguous edit " + label)
                test = work / f"Control{i}.lean"
                test.write_text(original.replace(before, after), encoding="utf-8")
                result = compile_file(test.name)
                require(
                    result.returncode == 1
                    and all(s in result.stdout for s in expected),
                    "Unexpected result for " + label + "\n" + result.stdout,
                )
                print("Rejected as expected. " + label)


if __name__ == "__main__":
    main()
