"""PD10 at independent rank 51 with 2 b3 + b5 = 4. See FOUR51.md."""
import argparse
import base64
import json
import lzma
from pathlib import Path
from textwrap import wrap

from compressed_check import compressed
from dual_check import _integer_bound, _integer_rows
from finite49_check import late, window, single
from flag_check import add, check, contraction_sum
from middle73_check import Fiber, slots, search
from shadow_check import top_image
from transfer_check import Fourth, clear, products, load_model, third_column
from math import comb


class Four(Fiber):
    def trace(self, obj, bounds, choices):
        r = self.r
        check(len(choices) == len(list(slots(r, bounds))), "support count")
        row = add(obj, {0: 2**r}, 2*r+2, 8-(2*r+2))
        row = add(row, top_image(self.names, r), 50, -4)
        row = add(row, contraction_sum(self.names, r), 1, -200*(1+len(bounds)))
        for i, (d, p, q) in zip(choices, slots(r, bounds)):
            check(type(i) is int and (i == 0 or 4-p <= i <= q), "support index")
            row = add(row, self.cost(d, p, q, i), 1, 200)
        return clear(row)

    def recommend(self, bounds, xx):
        def value(row):
            return sum(float(w/2**self.r)*xx[i] for i, w in row.items())

        return [min([0, *range(4-p, q+1)], key=lambda i: value(self.cost(d, p, q, i)))
                for d, p, q in slots(self.r, bounds)]


def four_cases():
    r = 51
    names, common, obj = load_model(r, False, search=False)
    idx = {v: i for i, v in enumerate(names)}
    common.extend(late(r, idx))
    for a in range(2, 7):
        for b in range(a+2, 9):
            if a+b <= 10:
                common.extend(row for row in window(r, idx, a, b)
                              if min(row.values(), default=0) < 0)
    for case, m, k in (("k0", 2, 0), ("k2 m0", 0, 2), ("zero", 1, 1), ("products", 1, 1)):
        rows = common+[{0: -m, idx[3]: 1}, {0: m, idx[3]: -1},
                       {0: -2*k, idx[5]: 1}, {0: 2*k, idx[5]: -1}]
        if k:
            third_column(names, rows, r, k)
        if case == "zero":
            rows.extend({idx[3, q, 2]: -1} for q in range(1, r+1))
        if case == "products":
            rows.extend({0: -comb(r-1, q-1), idx[3, q, 2]: 1} for q in range(1, r+1))
            rows.extend(single(r, idx))
        for label, ext, fixed, upper in products(names, rows, obj, r, False):
            if label == "products":
                break
            yield (case, label), ext, fixed, obj, upper, ()
        check(label == "products", "last step")
        if case != "products":
            yield (case, "final"), names, fixed, obj, {}, ()
            continue
        yield (case, "second"), names, fixed+list(compressed(names, r, 1, 14)), obj, {}, ()
        bounds = (20, 15, 13, 9, 12)
        yield (case, "third"), names, fixed+list(compressed(names, r, 2, 6)), obj, {}, bounds
        yield (case, "final"), names, fixed, obj, {}, bounds+(7,)


def replay(r, names, fixed, obj, upper, fiber, bounds, data):
    ncols, nrows, weights, more = data
    check((ncols, nrows) == (len(names), len(fixed)), "model size")
    rows = fixed[:]
    dual = [0]*nrows
    for i, w in weights:
        check(type(i) is int and 0 <= i < nrows and not dual[i], "row index")
        dual[i] = w
    col = Fourth(names, r)
    for w, e, items in more:
        check(type(e) is int, "row type")
        if e:
            check(2 <= e < r and items and all(len(t) == 3 and all(type(i) is int
                  for i in t) for t in items), "transfer")
            rows.append(col.transfer(e, items))
        else:
            check(bool(bounds), "no multiplier bounds")
            rows.append(fiber.trace(obj, bounds, items))
        dual.append(w)
    objective, scaled, scale, active = _integer_rows(names, rows, obj, r)
    return _integer_bound(names, r, scaled, objective, scale, active, dual,
                          {2: r}, upper, integer=True)


def verify(generate=False):
    cert = Path(__file__).with_name("four51.cert")
    records = [] if generate else json.loads(lzma.decompress(
        base64.b85decode(b"".join(cert.read_bytes().split()))))
    values = []
    for label, names, fixed, obj, upper, bounds in four_cases():
        fiber = Four(names, 51)
        if generate:
            print("Searching", label, flush=True)
            initial = fixed
            if label[1] == "p2 i1 d20":
                # These preliminary cases need only the basic rank table.
                start = len(load_model(51, False, search=False)[1])
                initial = fixed[:]
                stop = next(i for i in range(start, len(fixed))
                            if set(fixed[i]) == {0, names.index(3)})
                initial[start:stop] = [{}]*(stop-start)
            records.append(search(51, names, initial, obj, upper, fiber, bounds))
        value = replay(51, names, fixed, obj, upper, fiber, bounds, records[len(values)])
        check(value > 2**51, (label, value))
        values.append((value, label))
        print(*label, 10**6*value//2**51, flush=True)
    check(len(values) == len(records) == 30, "certificate count")
    print("Rank 51, h=4, 30 strict certificates. Minimum", min(values))
    if generate:
        packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
        cert.write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), 100))+'\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true", help="regenerate with SciPy")
    verify(parser.parse_args().search)
