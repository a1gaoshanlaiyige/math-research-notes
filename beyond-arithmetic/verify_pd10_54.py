"""Rebuild the 148 new certificates for independent rank 54 over the rationals."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / 'toral-rank'
    for module in ('wide', 'finite54', 'edge54', 'moving54'):
        print('Checking', module, flush=True)
        arg = '54' if module == 'wide' else ''
        code = f'import {module}_check as c; c.verify({arg})'
        subprocess.run([sys.executable, '-S', '-B', '-c', code], cwd=root, check=True)
    print('Passed 148 new rank 54 certificates (14 + 42 + 11 + 81).')


if __name__ == '__main__':
    main()
