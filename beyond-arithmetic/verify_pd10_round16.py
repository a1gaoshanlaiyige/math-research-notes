"""Run all round 16 finite checks using only the Python standard library."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for stem in ('free16', 'filter16', 'graph16', 'central16', 'couple16'):
        name = stem + '_check.py'
        print('Checking', name, flush=True)
        subprocess.run([sys.executable, '-E', '-S', '-B', name], cwd=root, check=True)
    print('All five round 16 checks passed. These checks do not verify the general proofs.')


if __name__ == '__main__':
    main()
