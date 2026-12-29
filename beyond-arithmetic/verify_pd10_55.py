"""Rebuild the 249 new certificates for independent rank 55 over the rationals."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for module in ('wide', 'finite55', 'edge55', 'moving55'):
        print('Checking', module, flush=True)
        arg = '55' if module == 'wide' else ''
        code = f'import {module}_check as c; c.verify({arg})'
        subprocess.run([sys.executable, '-S', '-B', '-c', code], cwd=root, check=True)
    print('Passed 249 new rank 55 certificates (14 + 82 + 11 + 142).')


if __name__ == '__main__':
    main()
