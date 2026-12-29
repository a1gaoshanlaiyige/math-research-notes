"""Regenerate the six round 17 checks. Requires Python >=3.10 and a C++17 compiler."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for stem in ('local17', 'cubic17', 'tree17', 'spectrum17', 'middle17', 'ratio17'):
        name = stem + '_check.py'
        print('Checking', name, flush=True)
        subprocess.run([sys.executable, '-E', '-S', '-B', name], cwd=root, check=True)
    print('All six round 17 checks passed. These checks do not verify the general proofs.')


if __name__ == '__main__':
    main()
