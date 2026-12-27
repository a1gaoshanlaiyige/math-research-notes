"""Re-run the exact checks added in round 7, including stored integer witnesses."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    checks = {
        'ramsey': ['coupling_check', 'prefixes_check', 'span_check', 'minimum'],
        'toral-rank': ['four_check', 'freeflags_check', 'symprofile_check', 'rank_replay'],
    }
    for folder,names in checks.items():
        for name in names:
            print(f"Checking {folder}/{name}.py", flush=True)
            subprocess.run([sys.executable, "-S", "-B", str(root/folder/(name+".py"))],
                           check=True, cwd=root/folder)
    print('Round 7: all eight checks passed.')


if __name__ == '__main__':
    main()
