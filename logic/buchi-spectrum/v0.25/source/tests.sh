#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C.UTF-8
python3 -BS sentence.py 2 1 1 > new.json
cmp example.json new.json
python3 -BS sentence.py 2 1 1 --tiles tiles.json > new.json
cmp example.json new.json
python3 -BS polar.py > new.json
cmp parity.json new.json
python3 -BS audit.py < example.json
python3 -BS audit.py < parity.json
python3 -BS sentence.py 3 2 1 --even | python3 -BS audit.py
python3 -BS polar.py --promote 3 2 1 | python3 -BS audit.py
for args in "1 1 1" "2 0 1" "2 1 0"; do
    if python3 -BS sentence.py $args > /dev/null 2>&1; then exit 1; fi
done
python3 -BSu windows.py
python3 -BSu test_polar.py
python3 -BSu test_rect.py
echo 'OK: all selected tests passed'
