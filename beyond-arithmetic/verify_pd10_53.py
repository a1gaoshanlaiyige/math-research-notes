"""Replay the PD10 rank 52, rank 53, two-odd rank 91 and threshold checks."""
from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent / 'toral-rank'
    for name in ('wide', 'finite52', 'moving52', 'edge53', 'finite53', 'moving53',
                 'eight91', 'threshold'):
        script = directory / (name + '_check.py')
        print('Checking', script.name, flush=True)
        subprocess.run([sys.executable, '-S', '-B', str(script)], cwd=directory, check=True)
    print('Passed. Rank 52 (84), rank 53 (130), rank 91 with h=2 (33), and threshold checks.')


if __name__ == '__main__':
    main()
