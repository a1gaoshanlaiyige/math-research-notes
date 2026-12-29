"""Run round 18 finite checks with Python >=3.10. Only standard library needed."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for stem in ('project18', 'heat18', 'five18', 'dense18', 'ratio18'):
        name = stem + '_check.py'
        print('Checking', name, flush=True)
        subprocess.run([sys.executable, '-E', '-S', '-B', name], cwd=root, check=True)
    print('All five round 18 checks passed. These checks do not verify the general proofs.')


if __name__ == '__main__':
    main()
