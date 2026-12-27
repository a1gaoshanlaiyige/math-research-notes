"""Run the round 9 checks, including integer certificates for ranks 73 to 78."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    checks = {
        "ramsey": ["stability_check", "noise_check", "triangle_check", "rigidity_check", "hermite_check"],
        "toral-rank": ["center_check", "schur_check", "parity_check", "pencil78_replay"],
    }
    for folder, names in checks.items():
        for name in names:
            print(f"Checking {folder}/{name}.py", flush=True)
            subprocess.run([sys.executable, "-S", "-B", str(root/folder/(name+".py"))],
                           check=True, cwd=root/folder)
    print("Round 9: all nine checks passed.")


if __name__ == "__main__":
    main()
