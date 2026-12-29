"""Run all round 15 finite checks. Use only Python's standard library."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for stem in ('moment15', 'perturb15', 'slice15', 'joint15', 'substitute15'):
        name = stem + '_check.py'
        print('Checking', name, flush=True)
        subprocess.run([sys.executable, '-E', '-S', '-B', name], cwd=root, check=True)
    print('All five round 15 checks passed. These are not general proof verifications.')


if __name__ == '__main__':
    main()
