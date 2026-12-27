"""Rebuild and audit the five Lean sources in a fresh directory. Python 3.10+."""
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
NOTES = HERE.parents[1] / "information-theory" / "lean"
OK = {"propext", "Classical.choice", "Quot.sound"}
SOURCES = [
    ("ingleton-family/IngletonFamily", "21470f278f84ff802649ee4d2256ded169c122a05720b046e50157e82c33e29b",
     "IngletonFamily", "full_family power_family power_order_offenders count_unique"),
    ("ingleton-family/IngletonClass", "1ab5cc36b496bc92a003f482a1547a9a31608e80fe28f2a8594bc5ae03c85579",
     "IngletonFamily.ClassProof", "exact_class ExactClass.minimum classified_offenders odd_nilpotent_offender"),
    ("ingleton-products/IngletonProducts", "2e479b20135b516a8ecdccf190936f63ef34bad694676f3fa7e3d3d0307d82cb",
     "IngletonProducts", "six_pair_criterion abelian_exclusion"),
    ("ingleton-wreath/IngletonWreath", "1ccd1b4bc796cdd04527c5e5b03cb327115342a309d249ffd802315851490f4f",
     "IngletonWreath", "odd_order_counterexample count_unique"),
    ("Amplification", "f2471c974b72ecb0d4686247944232e6723bff018e21c8f26b2d2e640bbc8de3",
     "Amplification", "all_ten amplification expanded_test cyclic_amplification cyclic_test arbitrarily_large "
     "common_conjugator overlap_safe no_gain violation_iff exists_violation_iff all_cases unchanged"),
]


def main():
    lean = shutil.which(os.environ.get("LEAN", "lean"))
    if not lean:
        raise SystemExit("Install Lean 4.26.0 or set LEAN to its executable.")
    lean = os.path.abspath(lean)
    with TemporaryDirectory(prefix="marked-") as work:
        tmp = Path(work)
        (tmp/"lean-toolchain").write_text("leanprover/lean4:v4.26.0\n", encoding="ascii")

        def run(*args, negative=False):
            p = subprocess.run([lean, *args], cwd=work, env=dict(os.environ, LEAN_PATH="."),
                               encoding="utf-8", stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if negative:
                if p.returncode <= 0 or not re.search(r"WrongFactor\.lean:\d+:\d+: error:", p.stdout):
                    raise SystemExit("Expected a Lean diagnostic for the changed equality.\n"+p.stdout)
            elif p.returncode or "warning:" in p.stdout:
                raise SystemExit("Unexpected Lean output.\n"+p.stdout)
            return p.stdout

        version = run("--version")
        if "version 4.26.0," not in version:
            raise SystemExit("Expected Lean 4.26.0. Found "+version)
        print(version.strip(), flush=True)
        flags = ["--trust=0", "-DwarningAsError=true"]
        total = 0
        for rel, digest, namespace, targets in SOURCES:
            name = Path(rel).name
            src = HERE / (name+".lean")
            if not src.is_file():
                src = NOTES / (rel+".lean")
            data = src.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                raise SystemExit("Source digest mismatch in "+name)
            (tmp/(name+".lean")).write_bytes(data)
            output = run(*flags, "-o", name+".olean", name+".lean")
            needed = {namespace+"."+x for x in targets.split()}
            for line in output.splitlines():
                if not line.strip():
                    continue
                match = re.fullmatch(r"'([^']+)' depends on axioms: \[(.*)\]", line)
                if not match or match[1] not in needed or not set(match[2].split(", ")) <= OK:
                    raise SystemExit("Unexpected report: "+line)
                needed.remove(match[1])
                print(line, flush=True)
                total += 1
            if needed:
                raise SystemExit(f"Missing reports for {sorted(needed)}")
        # No change to either the source tree or a trusted digest. Deliberately
        # replace the stabilizer order with the full group order in a fresh copy.
        src = (tmp/"Amplification.lean").read_text(encoding="utf-8")
        key = "num (stab ρ)*top v*bot u = t*top u*bot v"
        if src.count(key) != 1:
            raise SystemExit("Negative test no longer points at the right equality.")
        wrong = src.replace(key, "t*top v*bot u = t*top u*bot v")
        (tmp/"WrongFactor.lean").write_text(wrong, encoding="utf-8")
        diag = run(*flags, "WrongFactor.lean", negative=True)
        fail_line = src.count("\n", 0, src.index("  ac_rfl", src.index(key)))+1
        if not re.search(rf"WrongFactor\.lean:{fail_line}:\d+: error: .*equality", diag):
            raise SystemExit("Expected the factor comparison to fail.\n"+diag)
        print(f"PASS: {len(SOURCES)} files, {total} axiom reports. Changed factor rejected.")


if __name__ == "__main__":
    main()
