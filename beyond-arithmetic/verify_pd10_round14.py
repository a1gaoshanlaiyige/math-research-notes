"""Run the five finite checks for round 14. Only Python's standard library is needed."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for name in ('uniform2', 'powers14', 'balance', 'windowblock', 'sharp'):
        script = name + '_check.py'
        print('Checking', script, flush=True)
        subprocess.run([sys.executable, '-E', '-S', '-B', script], cwd=root, check=True)
    print('All five finite checks passed. These checks do not verify the general proofs.')


if __name__ == '__main__':
    main()
