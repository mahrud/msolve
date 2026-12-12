"""Independent checks for the weight orbit manuscript (Python 3.9+).

The input to compute() consists of the variable count, homogeneous
squarefree quadrics, a prime (zero for integer arithmetic), and a length
limit. No group, characters, Schreyer frame or Betti numbers are supplied.
Optional callbacks label the output and project it to a coarser grading.
This reference implementation enumerates a graph automorphism group.
It is intended for the examples in the paper, where the groups have
modest order.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, lcm
from random import Random


def add(row, key, value, p):
    x = row.get(key, 0) + value
    if p:
        x %= p
    if x:
        row[key] = x
    else:
        row.pop(key, None)


def reduced(rows, p, pivots=None):
    """Reduced basis in a fixed column order, using unit pivots over Z.

    With prescribed pivots, return None if that coordinate projection
    fails to be an isomorphism onto the full coordinate lattice.
    """
    work = []
    for row in rows:
        v = {}
        for t, c in row.items():
            add(v, t, c, p)
        if v:
            work.append(v)
    result = {}
    order = sorted(set().union(*work)) if pivots is None else pivots
    for t in order:
        while True:
            q = min((v for v in work if t in v),
                    key=lambda v: abs(v[t]), default=None)
            if q is None or p or abs(q[t]) == 1:
                break
            # Euclidean row additions preserve the integral row lattice.
            for v in work:
                if v is not q and t in v:
                    c = -(v[t] // q[t])
                    for u, a in q.items():
                        add(v, u, c * a, p)
            if not any(t in v and v is not q for v in work):
                if pivots is not None:
                    return None
                raise ValueError("Nonunit pivot in the quadratic equations")
        if q is None:
            if pivots is not None:
                return None
            continue
        work.remove(q)
        if p:
            inv = pow(q[t], -1, p)
            q = {u: a * inv % p for u, a in q.items()}
        elif q[t] == -1:
            q = {u: -a for u, a in q.items()}
        for v in work + list(result.values()):
            if t in v:
                c = -v[t]
                for u, a in q.items():
                    add(v, u, c * a, p)
        result[t] = q
    return None if any(work) else result


def smith(rows, target):
    """Diagonalize over Z by unimodular row and column operations."""
    a = [[row.get(t, 0) for t in target] for row in rows]
    factors = []
    while a and a[0]:
        nz = [(abs(x), i, j) for i, v in enumerate(a)
              for j, x in enumerate(v) if x]
        if not nz:
            break
        d, i, j = min(nz)
        a[0], a[i] = a[i], a[0]
        for v in a:
            v[0], v[j] = v[j], v[0]
        if a[0][0] < 0:
            a[0] = [-x for x in a[0]]
        for i in range(1, len(a)):
            c = a[i][0] // d
            if c:
                a[i] = [x - c * y for x, y in zip(a[i], a[0])]
        for j in range(1, len(a[0])):
            c = a[0][j] // d
            if c:
                for v in a:
                    v[j] -= c * v[0]
        if any(a[0][1:]) or any(v[0] for v in a[1:]):
            continue  # next pivot will be smaller
        bad = next((v for v in a[1:] if any(x % d for x in v)), None)
        if bad is not None:
            a[0] = [x + y for x, y in zip(a[0], bad)]
            continue
        factors.append(d)
        a = [v[1:] for v in a[1:]]
    assert all(b % a == 0 for a, b in zip(factors, factors[1:]))
    return factors


# Four bits per exponent. Integer comparison reverses grevlex in a fixed
# degree, and addition represents multiplication through degree fifteen.
def variable(i):
    return 1 << (4 * i)


def indices(squarefree):
    while squarefree:
        bit = squarefree & -squarefree
        yield (bit.bit_length() - 1) // 4
        squarefree -= bit


def permute(m, g):
    return sum(variable(g[i]) for i in indices(m))


def check_basis(n, basis, p):
    """All noncoprime critical pairs of squarefree quadrics have degree 3."""
    for row in basis.values():
        for term in row:
            supp = tuple(indices(term))
            assert len(supp) == 2 and sum(variable(i) for i in supp) == term
    products = {}
    for row in basis.values():
        for i in range(n):
            v = {t + variable(i): c for t, c in row.items()}
            products.setdefault(min(v), []).append(v)
    for rows in products.values():
        for v in rows[1:]:
            while v:
                t = min(v)
                if t not in products:
                    raise ValueError("The basis needs higher degree elements")
                c = -v[t]
                for u, a in products[t][0].items():
                    add(v, u, c * a, p)


def rational_rref(rows, n):
    rows = [list(map(Fraction, row)) for row in rows]
    keys = []
    for j in range(n):
        r = len(keys)
        k = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if k is None:
            continue
        rows[k], rows[r] = rows[r], rows[k]
        rows[r] = [x / rows[r][j] for x in rows[r]]
        for i, row in enumerate(rows):
            if i != r and row[j]:
                rows[i] = [x - row[j] * y for x, y in zip(row, rows[r])]
        keys.append(j)
    return dict(zip(keys, rows))


def projector(n, basis):
    """Return the rational projector onto the space of diagonal gradings."""
    def differences():
        for lead, row in basis.items():
            for m in row:
                if m != lead:
                    a = [0] * n
                    for i in indices(m):
                        a[i] += 1
                    for i in indices(lead):
                        a[i] -= 1
                    yield a

    relations = rational_rref(differences(), n)
    D = []
    for j in range(n):
        if j not in relations:
            v = [Fraction(0)] * n
            v[j] = Fraction(1)
            for i, row in relations.items():
                v[i] = -row[j]
            D.append(v)

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    r = len(D)
    system = [[dot(x, y) for y in D] + x for x in D]
    solved = rational_rref(system, r)
    right = [solved[i][r:] for i in range(r)]
    P = [[dot(x, y) for y in zip(*right)] for x in zip(*D)]
    scale = lcm(*(c.denominator for row in P for c in row))
    return r, tuple(tuple(int(scale * c) for c in row) for row in P)


def permutations(P, basis):
    """Enumerate isometries respecting the support of the quadratic space."""
    n = len(P)
    seen = set().union(*basis.values())
    units = {m for m, row in basis.items() if len(row) == 1}

    def color(i, j):
        m = variable(i) + variable(j)
        return i == j, P[i][j], m in seen, m in units

    colors = [[color(i, j) for j in range(n)] for i in range(n)]
    masks = [defaultdict(int) for i in range(n)]
    for i in range(n):
        for j in range(n):
            masks[i][colors[i][j]] |= 1 << j
    profiles = list(map(Counter, colors))
    allowed = [sum(1 << j for j in range(n) if profiles[i] == profiles[j])
               for i in range(n)]

    def extend(g, next_masks):
        i = len(g)
        if i == n:
            yield g
            return
        choices = next_masks[0]
        while choices:
            bit = choices & -choices
            choices -= bit
            j = bit.bit_length() - 1
            remaining = [a & masks[j][colors[i][u]]
                         for u, a in enumerate(next_masks[1:], i + 1)]
            if all(remaining):
                yield from extend(g + (j,), remaining)

    yield from extend((), allowed)


def sign_lift(g, basis, p):
    """Check diagonal equivalence with signs using a common pivot chart."""
    rows = ({permute(m, g): c for m, c in row.items()} for row in basis.values())
    other = reduced(rows, p, basis)
    if other is None:
        return None
    equations = {}
    for t, row in basis.items():
        if row.keys() != other[t].keys():
            return None
        for m, a in row.items():
            b = other[t][m]
            if a != b and ((a + b) % p if p else a + b):
                return None
            x, y = t ^ m, int(a != b)
            while x:
                pivot = x & -x
                if pivot not in equations:
                    equations[pivot] = x, y
                    break
                h, c = equations[pivot]
                x, y = x ^ h, y ^ c
            if not x and y:
                return None
    signs = 0
    for pivot in sorted(equations, reverse=True):
        x, y = equations[pivot]
        if (bin(x & signs).count("1") + y) % 2:
            signs |= pivot
    for t, row in basis.items():
        for m, c in row.items():
            a = (-1) ** bin((t ^ m) & signs).count("1")
            diff = a * other[t][m] - c
            assert (diff % p if p else diff) == 0
    return signs


def closure(seed, generators, action):
    orbit, todo = {seed}, [seed]
    while todo:
        u = todo.pop()
        for g in generators:
            v = action(u, g)
            if v not in orbit:
                orbit.add(v)
                todo.append(v)
    return orbit


def discover(P, basis, p):
    identity = tuple(range(len(P)))
    group = {identity}
    generators = []
    candidates = 0
    for g in permutations(P, basis):
        candidates += 1
        if g not in group and sign_lift(g, basis, p) is not None:
            generators.append(g)
            group = closure(identity, generators, lambda h, f: tuple(h[i] for i in f))
    assert len(group) <= candidates
    return generators, candidates, len(group)


def frame_counts(edges):
    """Count the entire frame by ordered edges, grouping chains of singles."""
    counts = Counter()

    def visit(edges, singles, depth):
        for i in range(singles + 1):
            counts[depth + i, 2 * depth + i] += comb(singles, i)
        for j, edge in enumerate(edges):
            extra = 0
            for e in edges[:j]:
                if e & edge:
                    extra |= e & ~edge
            rest = [e for e in edges[:j] if not e & (edge | extra)]
            visit(rest, singles + bin(extra).count("1"), depth + 1)

    visit(list(edges), 0, 0)
    return counts


def schreyer(basis, length):
    """Each entry consists of the parent, own monomial, and total lift."""
    levels = [[(0, 0, 0)], [(0, m, m) for m in basis]]
    blocks = [None, {0: list(range(len(basis)))}]
    for i in range(2, length + 1):
        level, children = [], defaultdict(list)
        for siblings in blocks[-1].values():
            previous = []
            for j in siblings:
                _, m, total = levels[-1][j]
                quotients = {v & ~m for v in previous}
                previous.append(m)
                singles = {q for q in quotients if q & (q - 1) == 0}
                pairs = {q for q in quotients if not any(t & q for t in singles)}
                for q in sorted(singles) + sorted(pairs):
                    assert q and not q & total
                    children[j].append(len(level))
                    level.append((j, q, total + q))
        levels.append(level)
        blocks.append(children)
    return levels, blocks


def differential(basis, levels, blocks, p):
    """Lift only the requested columns. Every reduction must end at zero."""
    @lru_cache(None)
    def lift(i, j):
        parent, own, _ = levels[i][j]
        if i == 1:
            return {(0, m): c for m, c in basis[own].items()}
        answer = {(parent, own): 1}
        image = {(a, v + own): c for (a, v), c in lift(i - 1, parent).items()}

        def order(term):
            a, v = term
            return -(levels[i - 2][a][2] + v), a

        while image:
            a, v = max(image, key=order)
            supp = v | (v >> 1) | (v >> 2) | (v >> 3)
            q = next(k for k in blocks[i - 1][a]
                     if levels[i - 1][k][1] & ~supp == 0)
            mult = v - levels[i - 1][q][1]
            c = -image[a, v]
            add(answer, (q, mult), c, p)
            for (b, u), z in lift(i - 1, q).items():
                add(image, (b, u + mult), c * z, p)
            assert (a, v) not in image
        assert answer[parent, own] == 1 and max(answer, key=lambda t: (
            -(levels[i - 1][t[0]][2] + t[1]), t[0])) == (parent, own)
        return answer
    return lift


def compute(n, rows, p, limit, describe=None, project=None):
    """Compute graded Betti numbers through limit using the detected action."""
    if not 1 <= limit <= 6:
        raise ValueError("Packed exponents require a short prefix")
    basis = reduced(rows, p)
    check_basis(n, basis, p)
    rank, P = projector(n, basis)
    generators, tested, size = discover(P, basis, p)
    print(f"p={p}, variables={n}, grading rank={rank}, "
          f"candidates={tested}, certified={size}")
    levels, blocks = schreyer(basis, limit + 1)
    lift = differential(basis, levels, blocks, p)

    @lru_cache(None)
    def weight(m):
        if not m:
            return (0,) * n
        bit = m & -m
        return tuple(a + b for a, b in zip(weight(m - bit), P[next(indices(bit))]))

    data, degrees = {}, {}
    for i, level in enumerate(levels[1:], 1):
        for j, (_, _, m) in enumerate(level):
            w = weight(m)
            if w not in data:
                data[w] = [[] for _ in levels]
                degrees[w] = bin(m).count("1")
            data[w][i].append(j)

    def scalar(i, w):
        for j in data[w][i]:
            yield {a: c for (a, v), c in lift(i, j).items() if v == 0}

    visited = set()
    table = Counter({(0, 0): 1})
    coarse = Counter()
    jumps = defaultdict(Counter)
    total = Counter()
    unresolved = Counter()
    costs = Counter()
    orbits = 0
    example = False
    for seed in data:
        if seed in visited:
            continue
        # The inverse permutations generate the same group.
        orbit = closure(seed, generators, lambda w, g: tuple(w[i] for i in g))
        orbits += 1
        visited.update(orbit)
        d = degrees[seed]
        for w in orbit:
            if w in data:
                for i in range(1, limit + 1):
                    if data[w][i] and data[w][i + 1]:
                        total[i, d] += 1
        if not orbit <= data.keys():
            # Some weight has zero terms throughout the prefix.
            continue
        sums = dict.fromkeys(orbit, 0)
        previous = 0
        for i in range(1, limit + 1):
            for w in orbit:
                sums[w] = len(data[w][i]) - sums[w]
            lo = max(sums[w] - min(len(data[w][i]), len(data[w][i + 1]))
                     for w in orbit)
            hi = min(sums.values())
            assert lo <= hi
            value = hi
            if lo < hi:
                w = min(orbit, key=lambda v: (len(data[v][i + 1]), v))
                matrix = list(scalar(i + 1, w))
                target = data[w][i]
                assert all(row.keys() <= set(target) for row in matrix)
                if p:
                    r = len(reduced(matrix, p))
                    nonunits = Counter()
                else:
                    diagonal = smith(matrix, target)
                    r = len(diagonal)
                    nonunits = Counter(a for a in diagonal if a > 1)
                    for a, count in nonunits.items():
                        for j in (i, i + 1):
                            if j <= limit:
                                jumps[a][j, d] += len(orbit) * count
                value = sums[w] - r
                unresolved[i, d] += 1
                costs[i, d] += len(data[w][i + 1])
                if describe:
                    print("  i,d", (i, d), describe(w), "orbit", len(orbit),
                          "F", [len(a) for a in data[w][1:]],
                          "bounds", (lo, hi), "rank", r, "B", value,
                          "nonunit", dict(nonunits))
                    if d == 4:
                        for t in target:
                            print("    row", [v.get(t, 0) for v in matrix])
            elif describe and not example and any(
                    data[w][i] and data[w][i + 1] for w in orbit):
                types = Counter((len(data[v][i]), len(data[v][i + 1]), sums[v])
                                for v in orbit)
                if 1 < len(types) <= 4:
                    print("  point interval", (i, d), describe(seed), "orbit",
                          len(orbit), "triples", dict(types), "B", value)
                    example = True
            assert lo <= value <= hi and value + previous >= 0
            if value + previous:
                table[i, d] += len(orbit) * (value + previous)
                if project:
                    for w in orbit:
                        coarse[i, project(w)] += value + previous
            previous = value
    print("  frame", [len(level) for level in levels], "weights", len(data),
          "orbits", orbits, "lifted columns", lift.cache_info().currsize)
    print("  (i,d), overlapping weights, scalar ranks, source columns")
    for pair in sorted(total):
        print(" ", pair, total[pair], unresolved[pair], costs[pair])
    print("  Betti", sorted(table.items()))
    if project:
        print("  Projected Betti numbers in positive levels")
        for (i, a), b in sorted(coarse.items()):
            if a == tuple(sorted(a, reverse=True)):
                print(" ", i, a, b)
    for a in sorted(jumps):
        print("  jump for primes dividing", a, sorted(jumps[a].items()))
    return dict(table), size, jumps


def plucker(k, n):
    """Generate the alternating relations in colexicographic coordinates."""
    labels = list(combinations(range(n), k))
    labels.sort(key=lambda t: t[::-1])
    variables = {a: variable(i) for i, a in enumerate(labels)}
    rows = []
    for a in combinations(range(n), k - 1):
        for b in combinations(range(n), k + 1):
            row = Counter()
            for j, u in enumerate(b):
                if u in a:
                    continue
                x = variables[tuple(sorted(a + (u,)))]
                y = variables[b[:j] + b[j + 1:]]
                row[x + y] += (-1) ** (j + sum(i > u for i in a))
            if any(row.values()):
                rows.append(dict(row))
    return len(labels), rows


def diagonal(r, m, limit):
    """Small diagonal in the product of r copies of projective (m-1)-space."""
    rows = [{variable(i * m + a) + variable(j * m + b): 1,
             variable(j * m + a) + variable(i * m + b): -1}
            for i, j in combinations(range(r), 2)
            for a, b in combinations(range(m), 2)]

    def row_degrees(w):
        # The projector fixes the row indicators. Its denominator is r*m.
        sums = [sum(w[i * m:(i + 1) * m]) for i in range(r)]
        assert all(x % (r * m) == 0 for x in sums)
        return tuple(x // (r * m) for x in sums)

    return compute(r * m, rows, 0, limit, project=row_degrees)


def main():
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions")
    n, rows = plucker(3, 7)
    counts = frame_counts(reduced(rows, 0))
    h = [1, 22, 113, 190, 113, 22, 1]
    numerator = Counter()
    for (i, d), f in counts.items():
        numerator[d] += (-1)**i * f
    assert sum(counts.values()) == 216792386 and max(counts)[0] == 22
    assert max(numerator) == 28
    for d in range(29):
        assert numerator[d] == sum((-1)**j * comb(22, j) * h[d - j]
                                   for j in range(23) if 0 <= d - j < len(h))
    print("Full frame", sum(counts.values()), "h-vector", h)

    def describe(w):
        # Decode the weights solely to label the rows of the printed table.
        triples = sorted(combinations(range(7), 3), key=lambda t: t[::-1])
        a = [sum(x for x, t in zip(w, triples) if j in t) for j in range(7)]
        assert all(x % 10 == 0 for x in a)
        return "".join(str(x // 10) for x in sorted(a, reverse=True))

    rational, order, jumps = compute(n, rows, 0, 3, describe)
    assert order == 5040
    assert jumps == {2: {(2, 4): 28, (3, 4): 28},
                     3: {(3, 5): 567}, 6: {(3, 5): 140}}
    for p, extra, linear, quadratic in [(2, 28, 4557, 3472),
                                         (3, 0, 4529, 4039),
                                         (32003, 0, 4529, 3332)]:
        betti, order, _ = compute(n, rows, p, 3)
        expected = {(0, 0): 1, (1, 2): 140, (2, 3): 1246,
                    (3, 4): linear, (3, 5): quadratic}
        if extra:
            expected[2, 4] = extra
        predicted = Counter(rational)
        for a in jumps:
            if a % p == 0:
                predicted.update(jumps[a])
        assert betti == expected == dict(predicted) and order == 5040
    g = list(range(n))
    Random(31).shuffle(g)
    shuffled = [{permute(m, g): c for m, c in row.items()} for row in rows]
    basis = reduced(shuffled, 32003)
    r, P = projector(n, basis)
    _, tested, size = discover(P, basis, 32003)
    print("Shuffled labels, grading rank, candidates, certified", r, tested, size)
    assert r == 7 and size == 5040
    betti, order, jumps = diagonal(3, 4, 6)
    assert order == 144 and not jumps
    assert betti == {(0, 0): 1, (1, 2): 18, (2, 3): 52, (3, 4): 60,
                     (4, 5): 24, (4, 6): 10, (5, 7): 12, (6, 8): 3}
    betti, order, jumps = diagonal(5, 5, 3)
    assert order == 28800 and jumps == {3: {(3, 5): 1}}
    assert betti == {(0, 0): 1, (1, 2): 100, (2, 3): 800, (3, 4): 3075}


if __name__ == "__main__":
    main()
