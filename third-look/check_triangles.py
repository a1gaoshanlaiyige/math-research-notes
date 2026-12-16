"""Independently recover the printed surface certificates from hexadecimal faces.

Python 3.10+, standard library. The optional argument overrides the manuscript
path. No code from the manuscript is run. Exhaustion uses the published counts
of irreducible triangulations cited in the manuscript. The general interchange
and pumping arguments are outside the finite check.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import re
import sys


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pair(a, b):
    return (a, b) if a < b else (b, a)


def read(word):
    require(len(word) % 3 == 0, "Face length")
    faces = [tuple(int(t, 16) for t in word[k : k + 3]) for k in range(0, len(word), 3)]
    require(len(set(faces)) == len(faces), "Repeated face")
    require(all(a < b < c for a, b, c in faces), "Noncanonical face")
    return tuple(sorted(faces))


def classify(faces, base=None):
    """Transport face orientations on each vertex star. For a 3-cycle use the
    resulting orientation cocycle and solve the mod-2 boundary system to
    distinguish nonseparating cycles, disc boundaries and essential separators.
    """
    stars = defaultdict(set)
    incidence = defaultdict(list)
    for j, (a, b, c) in enumerate(faces):
        for v in (a, b, c):
            stars[v].add(j)
        for edge, sign in (((a, b), 0), ((b, c), 0), ((a, c), 1)):
            incidence[edge].append((j, sign))
    n = len(stars)
    require(set(stars) == set(range(n)), "Vertex labels")
    require(all(len(v) == 2 for v in incidence.values()), "Edge not in two faces")
    transport = defaultdict(lambda: defaultdict(list))
    graph = defaultdict(set)
    for (a, b), ((i, s), (j, t)) in incidence.items():
        graph[a].add(b)
        graph[b].add(a)
        for v in (a, b):
            transport[v][i].append((j, 1 ^ s ^ t))
            transport[v][j].append((i, 1 ^ s ^ t))
    orientation = []
    for v in range(n):
        first = min(stars[v])
        signs = {first: 0}
        stack = [first]
        while stack:
            j = stack.pop()
            for k, change in transport[v][j]:
                val = signs[j] ^ change
                if k not in signs:
                    signs[k] = val
                    stack.append(k)
                require(signs[k] == val, "Inconsistent vertex star")
        require(signs.keys() == stars[v] and len(signs) >= 3, "Disconnected link")
        orientation.append(signs)
    twist = {}
    for (a, b), ((i, _), (j, _)) in incidence.items():
        twist[a, b] = orientation[a][i] ^ orientation[b][i]
        require(twist[a, b] == orientation[a][j] ^ orientation[b][j], "Edge transition")
    if base is not None:
        chi, orientable = base
        require(n - len(incidence) + len(faces) == chi, "Euler characteristic")
        require(all(len(graph[a] & graph[b]) >= 3 for a, b in incidence), "Contractible edge")
        signs = {0: 0}
        queue = [0]
        for v in queue:
            for w in graph[v]:
                if w not in signs:
                    signs[w] = signs[v] ^ twist[pair(v, w)]
                    queue.append(w)
        require(len(signs) == n, "Disconnected surface")
        require(
            orientable == all(signs[a] ^ signs[b] == z for (a, b), z in twist.items()),
            "Orientation",
        )
    bit = {e: 1 << j for j, e in enumerate(incidence)}
    pivots = {}

    def reduce(v, a):
        while v and v.bit_length() in pivots:
            w, b = pivots[v.bit_length()]
            v ^= w
            a ^= b
        return v, a

    def boundary(t):
        return sum(bit[e] for e in combinations(t, 2))

    for i, f in enumerate(faces):
        v, a = reduce(boundary(f), 1 << i)
        if v:
            pivots[v.bit_length()] = (v, a)
    require(len(pivots) == len(faces) - 1, "Mod-2 boundary rank")

    def disc(mask):
        subset = [f for j, f in enumerate(faces) if (mask >> j) & 1]
        return (
            len(set().union(*subset))
            - len({e for f in subset for e in combinations(f, 2)})
            + len(subset)
            == 1
        )

    result = {}
    face_set = set(faces)
    for t in combinations(range(n), 3):
        if t in face_set or not all(e in bit for e in combinations(t, 2)):
            continue
        v, a = reduce(boundary(t), 0)
        odd = sum(twist[e] for e in combinations(t, 2)) % 2
        if v:
            result[t] = 0 if odd else 1
        else:
            require(not odd, "One-sided separator")
            if not (disc(a) or disc(~a)):
                result[t] = 2
    return result


def canonical(faces):
    """Start with all ordered flags. Extend labels across ordered boundary edges."""
    opposite = defaultdict(list)
    for f in faces:
        for a, b in combinations(f, 2):
            opposite[a, b].append(sum(f) - a - b)

    def rooted(a, b, c):
        names = {a: 0, b: 1, c: 2}
        seen = set()
        tasks = [(a, b, c), (b, c, a), (c, a, b)]
        for i, j, k in tasks:
            edge = pair(i, j)
            if edge in seen:
                continue
            seen.add(edge)
            u, v = opposite[edge]
            w = v if u == k else u
            names.setdefault(w, len(names))
            tasks.extend(((i, w, j), (w, j, i)))
        require(len(seen) == len(opposite), "Flag propagation")
        return tuple(sorted(tuple(sorted(names[v] for v in f)) for f in faces))

    return min(rooted(*perm) for f in faces for perm in permutations(f))


def cuts(faces, targets=None):
    """Build the two link arcs and the actual faces after a split."""
    n = max(max(f) for f in faces) + 1
    for v in range(n):
        link = defaultdict(set)
        for f in faces:
            if v in f:
                a, b = set(f) - {v}
                link[a].add(b)
                link[b].add(a)
        require(all(len(x) == 2 for x in link.values()), "Link degree")
        seq = [min(link)]
        seq.append(min(link[seq[0]]))
        while len(seq) < len(link):
            seq.append(next(iter(link[seq[-1]] - {seq[-2]})))
        require(len(set(seq)) == len(link) and seq[0] in link[seq[-1]], "Noncyclic link")
        for i, j in combinations(range(len(seq)), 2):
            p, q = seq[i], seq[j]
            anchor = tuple(sorted((v, p, q)))
            if targets is not None and anchor not in targets:
                continue
            out = set(faces)
            for k in range(i, j):
                a, b = seq[k : k + 2]
                out.remove(tuple(sorted([v, a, b])))
                out.add(tuple(sorted([n, a, b])))
            for x in (p, q):
                out.add(tuple(sorted([v, x, n])))
            yield (
                v,
                n,
                anchor,
                set(seq[i : j + 1]),
                set(seq[: i + 1] + seq[j:]),
                tuple(sorted(out)),
            )


def lift(types, cut, recompute):
    v, n, anchor, arc, other, child = cut
    descendants = {}
    for t in types:
        if v not in t:
            descendants[t] = t
            continue
        rim = set(t) - {v}
        if rim <= other:
            descendants[t] = t
        if rim <= arc:
            descendants[tuple(sorted(rim | {n}))] = t
    counts = Counter(descendants.values())
    require(
        {t for t, num in counts.items() if num == 2} == ({anchor} & types.keys()),
        "Wrong doubled triangle",
    )
    result = {x: types[t] for x, t in descendants.items()}
    if recompute:
        require(result == classify(child), "Lift and direct topological test disagree")
    return result, descendants


def rows(faces, types, counter, reverse):
    """Independent derivation by tracing each extant triangle to its original triple.
    All first splits are reconstructed from face data. Further splits use the link
    test. A second pass reverses the type order. All three surfaces have at most
    two types present per base.
    """
    order = (2, 1, 0) if reverse else (0, 1, 2)
    n = max(max(f) for f in faces) + 1

    def walk(surface, labels, ancestors, used, order):
        multiplicity = Counter(ancestors.values())
        require(all(m in (1, 2) for m in multiplicity.values()), "Unexpected multiplicity")
        b = Counter(types[t] for t in multiplicity)
        yield n, tuple(b[j] for j in range(3)), tuple(sorted(used))
        selected = {t for t, r in labels.items() if r in order}
        first = not used
        if not selected and not (first and not reverse):
            return
        for cut in cuts(surface, None if first and not reverse else selected):
            t, child = cut[2], cut[5]
            direct = first and not reverse
            kids, previous = lift(labels, cut, direct)
            if direct:
                counter["all"] += 1
                if t in labels:
                    counter["best"] = max(counter["best"], len(kids) - n - 1)
            if t not in selected:
                continue
            r = labels[t]
            origin = {x: ancestors[y] for x, y in previous.items()}
            numbers = Counter(origin.values())
            if any(val == 2 and numbers[k] != 2 for k, val in multiplicity.items()):
                continue
            counter["accepted"] += 1
            yield from walk(child, kids, origin, used + (r,), order[order.index(r) + 1 :])

    yield from walk(faces, types, {t: t for t in types}, (), order)


def dominates(x, y):
    i, b, r = x
    k, c, s = y
    return (
        set(s) <= set(r)
        and all(j in r or b[j] >= c[j] for j in range(3))
        and i + sum(max(c[j] - b[j], 0) for j in r) <= k
    )


def survivors(raw):
    return {y for y in raw if not any(x != y and dominates(x, y) for x in raw)}


def printed(text):
    tables = defaultdict(set)
    current = None
    for line in text.splitlines():
        match = re.fullmatch(r"\|([^|]*)\|(\d+)\|(\d+,\d+,\d+)\|([012]+|–)\|", line)
        if match:
            name, i, b, r = match.groups()
            current = name.strip() or current
            row = (int(i), tuple(map(int, b.split(","))), tuple(map(int, r.replace("–", ""))))
            require(row not in tables[current], "Printed duplicate")
            tables[current].add(row)
    return tables


def main():
    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1]
        / "combinatorics/finite-certificates-for-essential-triangles.md"
    )
    text = path.read_text(encoding="utf-8")
    tables = re.findall(r'audit\("""([0-9a-f\s]+)"""', text)
    published = printed(text)
    expected = [
        ("Torus", (0, True), 21, 2886, 21, 11, 37, 2),
        ("Projective plane", (1, False), 2, 138, 10, 2, 5, 2),
        ("Klein bottle", (0, False), 29, 4163, 21, 12, 315, 20),
    ]
    require(len(tables) == 3 and set(published) == {p[0] for p in expected}, "Table selection")
    for raw, (name, surface, num, total, peak, offset, size, left) in zip(tables, expected):
        bases = [read(word) for word in raw.split()]
        seen, forward, backward = set(), set(), set()
        counter = Counter()
        counter["best"] = -100
        maximum = 0
        for faces in bases:
            labels = classify(faces, surface)
            seen.add(canonical(faces))
            maximum = max(maximum, len(labels))
            require(len(set(labels.values())) <= 2, "Unexpected third type")
            forward.update(rows(faces, labels, counter, False))
            backward.update(rows(faces, labels, counter, True))
        require(len(seen) == len(bases) == num, "Irreducible representatives")
        require(
            (counter["all"], maximum, counter["best"]) == (total, peak, offset), "Split counts"
        )
        keep = survivors(forward)
        require((len(forward), len(keep)) == (size, left), "Certificate counts")
        require(keep == survivors(backward) == published[name], "Mismatch with printed rows")
        print(
            name,
            "bases",
            num,
            "splits",
            total,
            "base peak",
            maximum,
            "split offset",
            offset,
            "rows",
            size,
            "survivors in both orders",
            len(keep),
            flush=True,
        )


if __name__ == "__main__":
    main()
