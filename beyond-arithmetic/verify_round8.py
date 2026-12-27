"""Rebuild the rank tables and check round 8 with the Python standard library."""
from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent / 'toral-rank'
    for name in ('frontier49', 'kernel49', 'finite49', 'middle73', 'bridge'):
        print(f"Checking {name}_check.py", flush=True)
        subprocess.run([sys.executable, "-S", "-B", str(directory / (name + '_check.py'))],
                       check=True, cwd=directory)
    print('Round 8 checks passed, including 158 strict integer certificates.')


if __name__ == '__main__':
    main()
