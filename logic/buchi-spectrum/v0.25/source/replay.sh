#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum -c SHA256SUMS
run=$(mktemp -d)
trap 'rm -rf -- "$run"' EXIT
cp *.py *.json tests.sh expected.txt "$run/"
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
cd -- "$run"
bash tests.sh | tee output.txt
cmp output.txt expected.txt
echo "OK: exact transcript in clean directory"
