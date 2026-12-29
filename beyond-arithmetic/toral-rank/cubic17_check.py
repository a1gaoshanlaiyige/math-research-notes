"""Re-enumerate the integer identity and check the extremal component over Z."""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

# Mask tuples, integer coefficients, and upper bounds without K_3,3.
TABLE = {
    (): (3966144, 1),
    (3, 3): (40992, 8),
    (3, 3, 3): (8936, 6),
    (3, 5, 6): (1840, 48),
    (3, 5, 7): (1660, 8),
    (3, 3, 5, 6): (1060, 16),
    (3, 5, 10, 13): (120, 192),
    (3, 5, 6, 7): (80, 24),
    (7, 7, 7): (60, 0),
    (3, 5, 10, 12): (40, 192),
    (3, 5, 9, 14): (20, 192),
    (3, 3, 5, 10, 12): (10, 384),
    (3, 5, 6, 9, 10): (10, 384),
    (3, 3, 12, 13): (10, 384),
}
COUNTS = [1, 1, 3, 12, 59, 341, 2227, 15814, 119127, 933651, 7480698]


def recompute():
    with TemporaryDirectory() as tmp:
        source = Path(__file__).resolve().with_name('cubic17_moments.cpp')
        binary = Path(tmp)/'moments'
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                        str(source), '-o', str(binary)], check=True)
        lines = subprocess.check_output([str(binary)], text=True).splitlines()
    assert lines[0].split() == ['walks', *map(str, COUNTS)]
    result = {}
    for line in lines[1:]:
        *key, value = line.split()
        shape = () if key == ['root'] else tuple(map(int, key))
        assert shape not in result
        result[shape] = int(value)
    assert result == {s: v[0] for s, v in TABLE.items()}
    print('Cubic moments, all walk counts and 14 coefficients checked.')


def table_bounds():
    special = {(3, 3), (3, 3, 3), (3, 5, 7), (3, 3, 5, 6),
               (3, 5, 6, 7), (7, 7, 7)}
    top = sum(c*b for c, b in TABLE.values())
    assert top == 4514256
    rho = 1 - F(top, 14400*1024)
    assert rho == F(71051, 102400) == F(11, 16)+F(651, 102400)
    complete = TABLE[()][0]
    for shape, (c, b) in TABLE.items():
        if not shape:
            continue
        left, right = max(shape).bit_length(), len(shape)
        if shape not in special:
            assert b >= 3*2**(left+right-2)
        if max(left, right) <= 3:
            complete += c*12
    assert complete == 4608000
    assert 1-F(complete, 14400*1024) == F(11, 16)


def wedge(rows):
    q = 1 << sum(map(len, rows))
    size = q*len(rows)
    adjoint = [[] for _ in range(size)]
    matrix = [[] for _ in range(size)]
    edge = 0
    for i, cols in enumerate(rows):
        for j in cols:
            b = 1 << edge
            for s in range(q):
                if s & b:
                    continue
                x, y = j*q+s, i*q+s+b
                sign = (-1)**((s & (b-1)).bit_count())
                adjoint[y].append((x, sign))
                matrix[x].append((y, sign))
            edge += 1
    return matrix, adjoint


def apply(op, v):
    w = {}
    for j, z in v.items():
        for i, a in op[j]:
            w[i] = w.get(i, 0)+a*z
    return {i: z for i, z in w.items() if z}


def trace_from_injections(rows):
    # Compare with (3) independently, enumerating injections in both colours.
    k = len(rows)
    total = F(TABLE[()][0])
    for shape, (c, _) in TABLE.items():
        if not shape:
            continue
        a, b = max(shape).bit_length(), len(shape)
        count = 0
        edges = [(i, j) for j, m in enumerate(shape) for i in range(a) if m & (1<<i)]
        for left in permutations(range(k), a):
            for right in permutations(range(k), b):
                count += int(all(right[j] in rows[left[i]] for i, j in edges))
                count += int(all(left[i] in rows[right[j]] for i, j in edges))
        total += F(c*count, 2*k)
    return total


def trace_test(rows, complete):
    m, a = wedge(rows)
    size = len(m)
    def gram(v):
        return apply(m, apply(a, v))
    trace, trace_square = 0, 0
    for i in range(size):
        v = {i: 1}
        for j in range(1, 6):
            b = gram(v)
            v = {h: z*j for h, z in v.items()}
            for h, z in b.items():
                v[h] = v.get(h, 0)-z
            v = {h: z for h, z in v.items() if z}
        if complete:
            assert not gram(v)
        trace += v.get(i, 0)
        trace_square += sum(z*z for z in v.values())
    assert F(1024*trace_square, size) == trace_from_injections(rows)
    if complete:
        assert (size, trace) == (1536, 57600)
        assert size-trace//120 == 1056
        assert 1024*trace_square == 4608000*size
    else:
        # Cube graph. Test a second trace without assuming an integral spectrum.
        assert F(trace_square, size*14400) == F(29729, 102400)
    print('Direct integer trace, dimension', size, 'normalized trace', F(trace_square, size*14400))


if __name__ == '__main__':
    recompute()
    table_bounds()
    trace_test([list(range(3)) for _ in range(3)], True)
    trace_test([[j for j in range(4) if i!=j] for i in range(4)], False)
