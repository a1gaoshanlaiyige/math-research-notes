"""Run finite checks in the research notes. Python 3.10+."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TRACKS = ("toral-rank", "schoenflies", "kissing-5", "kaplansky",
          "ramsey", "hilbert-16", "farrell-jones", "borel")


def programs(name, extended):
    yield ("check.py",)
    if name == "toral-rank":
        yield ("eight_check.py",)
        yield ("nine_check.py",)
        yield ("ten_check.py",)
        yield ("pencil_check.py",)
        yield ("modules_check.py",)
        yield ("spectrum_check.py",)
        yield ("relaxation_check.py",)
        yield ("frontier_check.py",)
        yield ("flag_check.py",)
        yield ("koszul_check.py",)
        yield ("odd_check.py",)
        yield ("traces_check.py",)
        yield ("asymptotic_check.py",)
        yield ("eleven_check.py",)
        yield ("shear_check.py",)
        yield ("profile_check.py",)
        yield ("gap_check.py",)
        yield ("lowslice_check.py",)
        yield ("highslice_check.py",)
        yield ("det_check.py",)
        yield ("active_check.py",)
        yield ("minors_check.py",)
        yield ("power_check.py",)
        yield ("weighted_check.py",)
        yield ("shadows_check.py",)
        yield ("six_check.py",)
        yield ("linear_check.py",)
        yield ("residue_check.py",)
        yield ("isotropic_check.py",)
        yield ("individual_check.py",)
        yield ("both_check.py",)
        yield ("hyperplane_check.py",)
        yield ("rankcone_check.py",)
        yield ("sampling_check.py",)
        yield ("mixed_check.py",)
        yield ("degreecone_check.py",)
        yield ("rigidity_check.py",)
        yield ("planes_check.py",)
        yield ("curvature_check.py",)
        yield ("blocks_check.py",)
        if extended:
            yield ("density_check.py",)
            yield ("pairs_check.py",)
            yield ("forty_check.py",)
            yield ("midpoints_check.py",)
            yield ("transfer_check.py",)
            yield ("conepair_check.py",)
            yield ("symmetric_check.py",)
            yield ("frontier49_check.py",)
            yield ("tensor_check.py",)
            yield ("shadow_check.py",)
            yield ("codim_check.py",)
            yield ("codim_check.py", "odd")
            yield ("codim_check.py", "10", "3")
            yield ("pencil_check.py", "8")
    elif name in ("schoenflies", "kissing-5", "kaplansky", "ramsey"):
        yield ("second_check.py",)
        if name == "schoenflies":
            yield ("cubic_check.py",)
        if name == "ramsey":
            yield ("higher_check.py",)
            yield ("seven_check.py",)
            yield ("eight_check.py",)
            yield ("nine_check.py",)
            yield ("uniform_check.py",)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tracks", nargs="*", help="default: " + " ".join(TRACKS))
    parser.add_argument("-v", "--verbose", action="store_true", help="show all checks")
    parser.add_argument("--extended", action="store_true",
                        help="include PD10 certificates through 48 and 69, and large PD7 matrices (NumPy, SciPy, several minutes, >1.5 GiB)")
    args = parser.parse_args()
    names = args.tracks or TRACKS
    if set(names) - set(TRACKS):
        parser.error("unknown track (use --help for the list)")
    if not __debug__:
        parser.error("assertions required: run without -O or PYTHONOPTIMIZE")
    checks = [(name, cmd) for name in names for cmd in programs(name, args.extended)]
    failed = []
    for name, cmd in checks:
        label = name + "/" + " ".join(cmd)
        print(f"Checking {label} ...", flush=True)
        # Keep the script's own directory on sys.path for local check.py imports.
        result = subprocess.run(
            [sys.executable, "-E", "-B", str(HERE / name / cmd[0]), *cmd[1:]],
            capture_output=True, text=True, cwd=HERE / name,
        )
        if args.verbose or result.returncode:
            print(result.stdout, end="")
        if result.stderr:
            print(result.stderr, end="", file=sys.stderr)
        if result.returncode:
            failed.append(label)
            print(f"FAIL {label} (exit {result.returncode})")
        else:
            print(f"PASS {label}")
    print(f"{len(checks)-len(failed)}/{len(checks)} finite checks passed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
