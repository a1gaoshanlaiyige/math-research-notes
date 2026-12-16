"""Check seven Lean reports for the independent one-valuation reconstruction.

Run python3 check_certificate.py [--negative]. Use the official Lean 4.26.0
distribution. Only Std is needed. The tests use fresh temporary directories.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
SOURCE = "ArithmeticCertificate.lean"
SHA = "b7cbf966966209de7d2edd2aa5a9675495a8c27f3aa926f513f755be05a1f40f"
VERSION = "4.26.0"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORTS = {
    "OneValuation." + theorem
    for theorem in (
        "one_val",
        "matrix_iff",
        "matrix_spectrum",
        "least_exponent",
        "Flat.one_val",
        "Flat.theorem_one",
        "Flat.matrix_spectrum",
    )
}


def require(ok, msg):
    if not ok:
        raise SystemExit(msg)


def compile_source(lean, text, env):
    with TemporaryDirectory(prefix="one-valuation-") as tmp:
        path = Path(tmp) / SOURCE
        path.write_text(text, encoding="utf-8")
        return subprocess.run(
            [lean, "--trust=0", "-DwarningAsError=true", SOURCE],
            cwd=tmp,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            encoding="utf-8",
            timeout=180,
        )


def check_reports(log):
    seen = set()
    for line in log.splitlines():
        if not line.strip():
            continue
        match = re.fullmatch(
            r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]+)\])",
            line,
        )
        require(match, "Unexpected Lean output " + line)
        name, body = match.groups()
        require(name in REPORTS - seen, "Unexpected or duplicate report " + name)
        used = set(body.split(", ")) if body else set()
        require(used <= ALLOWED, "Unexpected axioms " + str(used - ALLOWED))
        print(line)
        seen.add(name)
    require(seen == REPORTS, "Missing reports " + str(REPORTS - seen))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--negative", action="store_true", help="also try two altered sources")
    args = parser.parse_args()
    lean = shutil.which("lean")
    require(lean, "Lean 4.26.0 is required")
    env = {k: v for k, v in os.environ.items() if k not in {"LEAN_PATH", "LEAN_SRC_PATH"}}
    env["ELAN_TOOLCHAIN"] = "leanprover/lean4:v" + VERSION
    version = subprocess.check_output([lean, "--version"], cwd=ROOT, env=env, text=True)
    require("version " + VERSION + "," in version, version)
    print(version.strip())
    data = (ROOT / SOURCE).read_bytes()
    require(sha256(data).hexdigest() == SHA, "Source checksum mismatch. Use LF line endings.")
    text = data.decode("utf-8")
    require(
        not re.search(r"\b(sorry|admit|unsafe|axiom|native_decide|sorryAx)\b", text),
        "Unexpected proof token",
    )
    result = compile_source(lean, text, env)
    require(result.returncode == 0, result.stdout)
    check_reports(result.stdout)
    print("PASS. All seven reports use only the listed standard axioms.")
    if args.negative:
        for label, original, changed, evidence in (
            (
                "zero valuation atoms",
                "∃ p : PP Slot, p.countV = 1 ∧",
                "∃ p : PP Slot, p.countV = 0 ∧",
                ("Application type mismatch", "countV = 1", "countV = 0"),
            ),
            (
                "reversed valuation arguments",
                "(.val Z P)",
                "(.val P Z)",
                ("unsolved goals", "Val B Z P", "Val B P Z"),
            ),
        ):
            require(text.count(original) == 1, "Ambiguous edit " + label)
            test = compile_source(lean, text.replace(original, changed), env)
            require(
                test.returncode == 1 and all(s in test.stdout for s in evidence),
                "Unexpected result for " + label + "\n" + test.stdout,
            )
            print("Rejected as expected. " + label)


if __name__ == "__main__":
    main()
