"""Check the ninth set of PD10 calculations with Python's standard library."""
from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent / 'toral-rank'
    for name in ('four51', 'finite51', 'moving51', 'direction', 'cascade', 'twostep'):
        script = directory / (name + '_check.py')
        print("Checking", script.name, flush=True)
        subprocess.run([sys.executable, '-S', '-B', str(script)], cwd=directory, check=True)
    print("Round 9 checks passed, including 90 strict rank-51 certificates.")


if __name__ == '__main__':
    main()
