"""PD10 ranks 73-78: verify sparse dual witnesses with the standard library.

Only the multipliers, row indices and choices of interpolation nodes are input.
The index sets, coefficients, objectives and auxiliary upper bounds are rebuilt.
"""
import argparse
import base64
import json
import lzma
from pathlib import Path

import pencil78_check
from dual_check import _integer_bound, _integer_rows
from flag_check import check
from transfer_check import Fourth


def read(r):
    path = Path(__file__).with_name(f"pd10-pencil-{r}.cert")
    packed = base64.b85decode(b"".join(path.read_bytes().split()))
    return json.loads(lzma.decompress(packed))


def verify(r):
    records = read(r)
    count = {73: 16, 74: 16, 75: 16, 76: 16,
             77: 18, 78: 18}[r]
    check(len(records) == count, "certificate count")
    remaining = iter(records)
    values = []

    def replay(names, fixed, obj, rank, upper):
        ncols, nrows, weights, additions = next(remaining)
        check((r, len(names), len(fixed)) == (rank, ncols, nrows), "model size")
        rows = fixed[:]
        dual = [0]*len(rows)
        for j, w in weights:
            check(type(j) is int and 0 <= j < nrows and not dual[j], "row index")
            dual[j] = w
        col = Fourth(names, r)
        for w, e, triples in additions:
            check(type(e) is int and 2 <= e < r, "transfer degree")
            check(all(len(t) == 3 and all(type(i) is int for i in t)
                      for t in triples), "transfer indices")
            rows.append(col.transfer(e, triples))
            dual.append(w)
        objective, scaled, scale, active = _integer_rows(names, rows, obj, r)
        value = _integer_bound(names, r, scaled, objective, scale, active,
                               dual, {2: r}, upper or {}, integer=True)
        check(value > 2**r, (r, len(values)+1, value))
        values.append(value)
        return value

    pencil78_check.verify(r, replay=replay)
    check(len(values) == count, "unconsumed certificates")
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    ranks = parser.parse_args().ranks or [73, 74, 75, 76, 77, 78]
    if not set(ranks) <= {73, 74, 75, 76, 77, 78}:
        parser.error("supported ranks: 73 74 75 76 77 78")
    print("Integer certificates:", sum(map(verify, ranks)))
