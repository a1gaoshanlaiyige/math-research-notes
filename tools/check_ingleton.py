"""Run all four Ingleton checks with stock Lean 4.26.0 and no project cache."""
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1] / "information-theory" / "lean"
CHECKS = [
    ("ingleton-family/IngletonFamily.lean", "21470f278f84ff802649ee4d2256ded169c122a05720b046e50157e82c33e29b", 4),
    ("ingleton-family/IngletonClass.lean", "1ab5cc36b496bc92a003f482a1547a9a31608e80fe28f2a8594bc5ae03c85579", 4),
    ("ingleton-products/IngletonProducts.lean", "2e479b20135b516a8ecdccf190936f63ef34bad694676f3fa7e3d3d0307d82cb", 2),
    ("ingleton-wreath/IngletonWreath.lean", "1ccd1b4bc796cdd04527c5e5b03cb327115342a309d249ffd802315851490f4f", 2),
]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REQUIRED = {"IngletonFamily.full_family", "IngletonFamily.ClassProof.classified_offenders",
            "IngletonFamily.ClassProof.odd_nilpotent_offender", "IngletonWreath.odd_order_counterexample",
            "IngletonProducts.six_pair_criterion", "IngletonProducts.abelian_exclusion"}

def main():
    lean = shutil.which(os.environ.get("LEAN", "lean"))
    if not lean:
        raise SystemExit("Lean 4.26.0 is required. Set LEAN to the executable path.")
    lean = os.path.abspath(lean)
    with TemporaryDirectory(prefix="ingleton-") as d:
        temp = Path(d)
        (temp / "lean-toolchain").write_text("leanprover/lean4:v4.26.0\n",encoding="ascii")
        def run(*args):
            proc = subprocess.run([lean,*args],cwd=d,env=dict(os.environ,LEAN_PATH="."),
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding="utf-8")
            print(proc.stdout,end="",flush=True)
            if proc.returncode or "warning:" in proc.stdout:
                raise SystemExit("Lean reported a problem.")
            return proc.stdout
        if "version 4.26.0," not in run("--version"):
            raise SystemExit("Expected Lean 4.26.0")
        seen=set()
        for rel,expected,count in CHECKS:
            data=(ROOT/rel).read_bytes()
            if hashlib.sha256(data).hexdigest()!=expected:
                raise SystemExit("Source digest mismatch: "+rel)
            name=Path(rel).name
            (temp/name).write_bytes(data)
            opts=["--trust=0"]
            if name=="IngletonFamily.lean":
                opts.extend(["-o","IngletonFamily.olean"])
            output=run(*opts,name)
            reports=[line for line in output.splitlines() if line.strip()]
            if len(reports)!=count:
                raise SystemExit("Wrong audit count: "+name)
            for line in reports:
                match=re.fullmatch(r"'([^']+)' depends on axioms: \[(.*)\]",line)
                if not match or not set(match[2].split(", "))<=ALLOWED or match[1] in seen:
                    raise SystemExit("Unexpected audit: "+line)
                seen.add(match[1])
        if not REQUIRED<=seen:
            raise SystemExit("A required theorem is missing.")
        print(f"PASS: {len(CHECKS)} Lean sources, {len(seen)} axiom reports.")

if __name__=="__main__":
    main()
