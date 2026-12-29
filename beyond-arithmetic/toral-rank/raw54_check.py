"""Second arithmetic audit of the 173 new PD10 certificates.

Use the same mathematical rows and node rules, but no rounded residuals,
matrix builder, or scaled-variable bound routine. Work in raw coordinates.
"""
import base64
import json
import lzma
from math import comb, lcm
from pathlib import Path

import edge54_check
import finite54_check
import moving54_check
import paired108_check
import wide_check
from transfer_check import Fourth


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def audit(r, label, model, record):
    names, rows, objective, upper = model
    cols, count, weights, nodes = record
    require((len(names), len(rows)) == (cols, count), label)
    require(len(set(names)) == cols, label)
    used = set()
    terms = []
    for index, weight in weights:
        require(type(index) is int and 0 <= index < count and index not in used, label)
        used.add(index)
        terms.append((weight, rows[index]))
    column = Fourth(names, r)
    for weight, e, triples in nodes:
        require(type(e) is int and 2 <= e < r and triples, label)
        require(all(len(t) == 3 and all(type(i) is int for i in t) for t in triples), label)
        terms.append((weight, column.transfer(e, triples)))

    # Read the unit in which the stored multiplier was quoted. The row and
    # the unknown dimensions themselves stay unscaled throughout the audit.
    units = [comb(r, a[1]) if isinstance(a, tuple) and type(a[0]) is int else 1
             for a in names]
    require(all(units), label)
    total = 2**r
    denominators = []
    for w, row in terms:
        require(type(w) is int and w > 0, label)
        norm = max(abs(c)*units[j] for j, c in row.items())
        require(type(norm) is int and norm > 0, label)
        denominators.append(10**18*norm)
    common = lcm(total, *denominators)
    # common times (L/2^r - 1 - sum of the weighted inequalities).
    rem = [objective.get(j, 0)*(common//total) for j in range(cols)]
    rem[0] -= common
    for (w, row), denominator in zip(terms, denominators):
        mul = w*(common//denominator)
        for j, c in row.items():
            require(type(c) is int, label)
            rem[j] -= c*mul

    # Only substitute upper bounds on variables with a negative coefficient.
    # The four primary variables are n-r, m, ell and 2k.
    primary = {p: names.index(p) for p in (2, 3, 4, 5)}
    free = {0, *primary.values()}
    targets = {'VU': 4, 'H4U': 4, 'H6U': 2}
    for j, name in enumerate(names):
        if j in free or rem[j] >= 0:
            continue
        if name in upper:
            cap = upper[name]
        else:
            if name in targets:
                p = targets[name]
                size = 1
            else:
                require(isinstance(name, tuple) and len(name) == 3, label)
                p, q, page = name
                require(p in primary and page in (2, 3, 4, 5, 6, 'U'), label)
                size = comb(r, q)
            cap = {primary[p]: size}
            if p == 2:
                cap[0] = r*size
        require(set(cap) <= free, label)
        for i, coefficient in cap.items():
            require(type(coefficient) is int, label)
            rem[i] += rem[j]*coefficient
        rem[j] = 0
    require(rem[0] > 0 and min(rem[1:]) >= 0, label)
    return 10**6 + (10**6*rem[0])//common


def group(r, filename, branch_list, expected):
    path = Path(__file__).with_name(filename+'.cert')
    records = json.loads(lzma.decompress(base64.b85decode(b''.join(path.read_bytes().split()))))
    values = []
    for label, *rest in branch_list:
        model = rest[0] if r == 108 else rest
        values.append((audit(r, label, model, records.pop(label)), label))
    require(not records and len(values) == expected, filename)
    print(filename, expected, 'minimum floor ppm and branch', min(values), flush=True)


def main():
    finite54_check.mixed()
    edge54_check.mixed()
    group(54, 'wide54', wide_check.cases(54), 14)
    group(54, 'finite54', finite54_check.systems(), 42)
    group(54, 'edge54', edge54_check.systems(), 11)
    group(54, 'moving54', moving54_check.systems(), 81)
    group(108, 'paired108', paired108_check.cases(), 25)
    print('All 173 common-denominator checks passed.')


if __name__ == '__main__':
    main()
