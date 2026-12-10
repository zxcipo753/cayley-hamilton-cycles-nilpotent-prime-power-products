#!/usr/bin/env python3
"""Check the finite examples in the manuscript using exact integer arithmetic."""
from itertools import combinations, product
from math import gcd, isqrt, prod


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


class Group:
    """Multiplication table of a small group. The first coordinate tuple is the identity."""

    def __init__(self, elements, multiply):
        self.elements = tuple(elements)
        self.index = {g: i for i, g in enumerate(self.elements)}
        self.size = len(self.elements)
        self.mul = [[self.index[multiply(g, h)] for h in self.elements] for g in self.elements]
        indices = list(range(self.size))
        require(self.mul[0] == indices and [row[0] for row in self.mul] == indices, "identity")
        require(all(len(set(row)) == self.size for row in self.mul), "left translation")
        self.inv = [row.index(0) for row in self.mul]
        require(all(self.mul[u][i] == 0 for i, u in enumerate(self.inv)), "two-sided inverse")

    def walk(self, steps, start=0):
        vertices = [start]
        for s in steps:
            vertices.append(self.mul[vertices[-1]][s])
        return vertices

    def subgroup(self, generators):
        steps = set(generators) - {0}
        seen = {0}
        queue = [0]
        while queue:
            row = self.mul[queue.pop()]
            for s in steps:
                if row[s] not in seen:
                    seen.add(row[s])
                    queue.append(row[s])
        return seen

    def commutator(self, x, y):
        return self.walk((self.inv[x], self.inv[y], x, y))[-1]

    def commutator_subgroup(self, normal):
        return self.subgroup({self.commutator(x, y) for x in normal for y in range(self.size)})

    def steps(self, basis, word):
        return [basis[i - 1] if i > 0 else self.inv[basis[-i - 1]] for i in word]


def direct(left, right):
    return Group(product(range(left.size), range(right.size)),
                 lambda g, h: (left.mul[g[0]][h[0]], right.mul[g[1]][h[1]]))


def heisenberg():
    def multiply(g, h):
        x, y, z = g
        a, b, c = h
        return ((x + a) % 3, (y + b) % 3, (z + c + x*b) % 3)

    return Group(product(range(3), repeat=3), multiply)


def wreath_product():
    def multiply(g, h):
        base = tuple((g[j] + h[(j - g[3]) % 3]) % 3 for j in range(3))
        return base + ((g[3] + h[3]) % 3,)

    return Group(product(range(3), repeat=4), multiply)


def group_243():
    def multiply(g, h):
        a, b, c, u, v = g
        x, y, z, s, t = h
        return tuple(i % 3 for i in (a+x, b+y, c+z, u+s+a*y, v+t+a*z))

    return Group(product(range(3), repeat=5), multiply)


def quaternion_or_dihedral(quaternion):
    # i^a j^b with j i j^{-1} = i^{-1}; j^2 = i^2 in Q8 and j^2 = 1 in D4.
    def multiply(g, h):
        a, b = g
        c, d = h
        return ((a + (-1)**b * c + (2*b*d if quaternion else 0)) % 4, b ^ d)

    return Group(product(range(4), range(2)), multiply)


def decode(text):
    """The letters a,b,... name the basis in order. Capitals denote inverses."""
    return tuple((ord(c.lower()) - ord("a") + 1) * (1 if c.islower() else -1) for c in text)


def counts(word, rank):
    return tuple(word.count(i) - word.count(-i) for i in range(1, rank + 1))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * a * determinant([row[:j] + row[j+1:] for row in rows[1:]])
               for j, a in enumerate(rows[0]))


def check_prime(q):
    require(q > 1 and all(q % d for d in range(2, isqrt(q) + 1)), f"{q} is not prime")


def check_series(group, basis, p, sizes):
    require(len(group.subgroup(basis)) == group.size, "basis generation")
    term = set(range(group.size))
    derived = group.commutator_subgroup(term)
    powers = {group.walk([x]*p)[-1] for x in term}
    phi = group.subgroup(derived | powers)
    require(group.size == len(phi) * p**len(basis), "Frattini rank")
    require(all(group.walk([x]*p)[-1] == 0 for x in derived), "derived subgroup exponent")
    require(all(group.mul[x][y] == group.mul[y][x] for x in derived for y in derived),
            "derived subgroup commutativity")
    actual = [group.size]
    for _ in sizes[1:]:
        term = group.commutator_subgroup(term)
        actual.append(len(term))
    require(actual == sizes and actual[-1] == 1, "lower central series")
    return phi


def signed_words(group, basis, pattern, p, expected_counts, expected_minor):
    """Check each directed cycle, every deleted label, and every maximal minor."""
    rank = len(basis)
    words, cuts, rows = {}, {}, []
    for signs in product((-1, 1), repeat=rank):
        word = tuple(i * signs[i-1] for i in decode(pattern))
        vertices = group.walk(group.steps(basis, word))
        require(len(word) == group.size and vertices[-1] == 0 and
                len(set(vertices[:-1])) == group.size, "signed Hamilton word")
        v = counts(word, rank)
        require(tuple(a*s for a, s in zip(v, signs)) == expected_counts, "signed counts")
        require(all(a % p == 0 for a in v), "Frattini divisibility")
        rows.append(tuple(a // p for a in v))
        words[signs] = word
        for j, sign in enumerate(signs, start=1):
            k = word.index(sign*j)
            path = word[k+1:] + word[:k]
            vertices = group.walk(group.steps(basis, path))
            endpoint = -sign*j
            require(len(set(vertices)) == group.size and
                    vertices[-1] == group.steps(basis, [endpoint])[0], "cut path")
            cuts[signs, endpoint] = path
    minors = [abs(determinant(mat)) for mat in combinations(rows, rank)]
    require(gcd(*minors) == expected_minor and max(minors) <= (group.size // p)**rank,
            "maximal minors or Hadamard bound")
    return words, cuts


def check_lift(group, basis, increments, word, base, total, expand=False):
    """Trace one quotient word. Expand the orbit only for small examples."""
    require(total % base == 0 and len(word) == group.size * base, "quotient size")
    steps = group.steps(basis, word)
    shifts = [increments[abs(i)-1] * (1 if i > 0 else -1) for i in word]
    edges = tuple(zip(steps, shifts, strict=True))

    def trace(modulus, repetitions):
        seen = bytearray(group.size * modulus)
        x = z = 0
        for _ in range(repetitions):
            for s, dz in edges:
                index = x * modulus + z
                require(not seen[index], "premature return in lifted word")
                seen[index] = 1
                x, z = group.mul[x][s], (z + dz) % modulus
        require((x, z) == (0, 0), "word did not close")
        require(sum(seen) == repetitions * len(word), "orbit size")

    trace(base, 1)
    voltage = sum(shifts) % total
    require(voltage % base == 0, "voltage outside kernel")
    order = total // gcd(total, voltage)
    if expand:
        trace(total, order)
    return voltage, order, len(word) * order


def check_layers(group, basis, cuts, connector, endpoints, q, scale, expected,
                 *, pure=False, original_counts=None):
    """List the endpoint in each layer, always taking the connector in its positive sense."""
    rank = len(basis)
    require(len(endpoints) == q, "number of layers")
    ends = group.steps(basis, endpoints)
    require(group.walk(group.mul[t][connector] for t in ends)[-1] == 0, "return product")
    increments = [q*scale*i for i in range(1, rank+1)] + [1]
    total = q if pure else q*q
    results = []
    for switch in ([False] if pure else [False, True]):
        word = []
        for k, endpoint in enumerate(endpoints):
            signs = [-1]*rank
            signs[abs(endpoint)-1] = -1 if endpoint > 0 else 1
            if k == 0 and switch:
                require(endpoint == 1 and rank >= 2, "prescribed switch endpoint")
                signs[-1] = 1
            word.extend(cuts[tuple(signs), endpoint])
            word.append(rank+1)
        if not switch and original_counts is not None:
            require(counts(word, rank) == original_counts, "total horizontal counts")
        results.append(check_lift(group, basis+[connector], increments, word, q, total,
                                  expand=group.size*total <= 200_000))
    require(results == expected, f"layer certificates: {results}")
    print(f"|P|={group.size}, modulus={total}, quotient={group.size*q}: {results}")


def check_odd_products():
    group = heisenberg()
    basis = [group.index[1, 0, 0], group.index[0, 1, 0]]
    check_series(group, basis, 3, [27, 3, 1])
    words, cuts = signed_words(group, basis, "aabaababb"*3, 3, (15, 12), 40)
    rows = [counts(w, 2) for w in words.values()]
    differences = []
    for signs, adjacent in combinations(words, 2):
        shared = [j for j in range(2) if signs[j] == adjacent[j]]
        if len(shared) == 1:
            j = shared[0]
            endpoint = -(j+1)*signs[j]
            left = counts(cuts[signs, endpoint], 2)
            right = counts(cuts[adjacent, endpoint], 2)
            differences.append(tuple(a-b for a, b in zip(left, right)))
    twists = 0
    for q in (7, 11, 83):
        check_prime(q)
        for w in product(range(q), repeat=2):
            if w == (0, 0):
                continue
            require(any(dot(v, w) % q for v in rows), "undetected unit twist")
            require(any(dot(v, w) % q for v in differences), "no same-endpoint switch")
            twists += 1
    require(twists == 7056, "twist count")
    endpoints = group.steps(basis, (1, -1, 2, -2))
    for connector in range(group.size):
        reached = {0}
        factors = [group.mul[t][connector] for t in endpoints]
        for _ in range(4):
            nxt = {group.mul[x][f] for x in reached for f in factors}
            require(len(nxt) > len(reached), "exact-length growth")
            reached = nxt
        require(len(reached) == group.size, "saturation at length four")
    print("Heisenberg group: minor gcd 40, 7056 twists, all 27 translates saturate at length 4")
    direct_lift = check_lift(group, basis, [1, 2], words[-1, -1], 1, 83**2, expand=True)
    require(direct_lift == (6850, 6889, 186003), "direct Heisenberg lift")
    connector = group.commutator(*basis)
    require(group.elements[connector] == (0, 0, 1), "Heisenberg commutator")
    ends = [1]*80 + [-2, 1, 2]
    check_layers(group, basis, cuts, connector, ends, 83, 0, [(0, 1, 2241)], pure=True)
    check_layers(group, basis, cuts, connector, ends, 83, 9, [(0, 1, 2241), (1411, 83, 186003)])

    group = wreath_product()
    basis = [group.index[0, 0, 0, 1], group.index[1, 0, 0, 0]]
    phi = check_series(group, basis, 3, [81, 9, 3, 1])
    plane = {i for i, (a, b, c, k) in enumerate(group.elements) if k == 0 and (a+b+c) % 3 == 0}
    diagonal = {group.index[i, i, i, 0] for i in range(3)}
    require(phi == plane and group.commutator_subgroup(plane) == diagonal, "wreath lower terms")
    connector = group.commutator(*basis)
    require(connector in phi and group.commutator(connector, basis[0]) != 0, "noncentral connector")
    block = "babbaabaa"
    prefixes = group.walk(group.steps(basis, decode(block)))
    block_powers = group.walk([prefixes[-1]]*9)
    require(len(set(block_powers[:-1])) == 9 and block_powers[-1] == 0 and
            group.elements[block_powers[3]] == (1, 1, 1, 0), "wreath block order")
    coordinates = []
    for v in prefixes[:-1]:
        shift = group.elements[v][3]
        a, b, c, k = group.elements[group.mul[block_powers[shift]][v]]
        require(k == 0, "wreath coset representative")
        coordinates.append(((b-a) % 3, (c-a) % 3))
    require(coordinates == [(0, 0), (2, 2), (0, 2), (2, 1), (1, 0),
                            (2, 0), (1, 2), (0, 1), (1, 1)], "wreath prefix cosets")
    negate = [group.index[-a % 3, -b % 3, -c % 3, k] for a, b, c, k in group.elements]
    reflect = [group.index[a, c, b, -k % 3] for a, b, c, k in group.elements]
    for perm, signed_basis in ((negate, (1, -2)), (reflect, (-1, 2))):
        require([perm[t] for t in basis] == group.steps(basis, signed_basis), "wreath basis images")
        require(len(set(perm)) == group.size and
                all(perm[group.mul[x][y]] == group.mul[perm[x]][perm[y]]
                    for x in range(group.size) for y in range(group.size)), "wreath automorphism")
    _, cuts = signed_words(group, basis, block*9, 3, (45, 36), 360)
    check_prime(733)
    require(733 > max(80, (81//3)**2) == 729, "wreath product prime bound")
    ends = [1]*728 + [2, 1, 1, -1, -2]
    check_layers(group, basis, cuts, connector, ends, 733, 341,
                 [(0, 1, 59373), (532158, 733, 43520409)], original_counts=(-32166, -26316))

    group = group_243()
    basis = [group.index[1, 0, 0, 0, 0], group.index[0, 1, 0, 0, 0], group.index[0, 0, 1, 0, 0]]
    check_series(group, basis, 3, [243, 9, 1])
    require([group.elements[group.commutator(basis[0], t)] for t in basis[1:]] ==
            [(0, 0, 0, 1, 0), (0, 0, 0, 0, 1)], "independent central commutators")
    a, b, c = "bcabaabcc", "bcabaabaa", "bcabaabca"
    pattern = (a + b*2 + (c + b*2)*2)*3
    words, cuts = signed_words(group, basis, pattern, 3, (123, 81, 39), 57564)
    q = 531457
    check_prime(q)
    require(q > max(242, (243//3)**3) == 531441, "rank-three prime bound")
    result = check_lift(group, basis, [1, 5, 17], words[-1, -1, -1], 1, q*q)
    require(result == (282446541658, 282446542849, 68634509912307), "rank-three direct lift")
    print(f"|P|=243: counts (123,81,39), minor gcd 57564, direct lift {result}")
    check_prime(251)
    require(251 >= group.size and gcd(57564, 251) == 1, "basis-specific prime")
    ends = [1]*248 + [-2, 1, 2]
    check_layers(group, basis, cuts, group.commutator(*basis[:2]), ends, 251, 152,
                 [(0, 1, 60993), (44427, 251, 15309243)])


def check_central_splice():
    d = quaternion_or_dihedral(False)
    group = direct(d, d)
    r, s = d.index[1, 0], d.index[0, 1]
    basis = [group.index[r, 0], group.index[s, 0], group.index[0, r], group.index[0, s]]
    phi = check_series(group, basis, 2, [64, 4, 1])
    r2 = d.mul[r][r]
    require(phi == group.subgroup([group.index[r2, 0], group.index[0, r2]]),
            "Frattini coordinates in the dihedral product")
    require(len(phi) == 4 and all(group.commutator(v, t) == 0 for v in phi for t in basis),
            "central Frattini subgroup")
    u = group.index[d.mul[r][r], d.mul[r][r]]
    require(u in phi and u != 0 and group.mul[u][u] == 0, "central involution")
    modulus = 25
    shifts = [5, 10, 15, 20]
    path = decode("bCbabCbACbcdcbCCbCbAbCbCbdcdbdC")
    x = z = 0
    columns = []
    cosets = set()
    for j in range(len(path) + 1):
        cosets.add(min(x, group.mul[x][u]))
        column = []
        first = (x, z)
        for _ in range(50):
            column.append((x, z))
            x, z = group.mul[x][u], (z + 1) % modulus
        require((x, z) == first and len(set(column)) == 50, "central column")
        columns.append(column)
        if j < len(path):
            letter = path[j]
            x = group.mul[x][group.steps(basis, [letter])[0]]
            z = (z + (1 if letter > 0 else -1)*shifts[abs(letter)-1]) % modulus
    require(len(cosets) == len(columns) == 32, "Hamilton path in the quotient")

    def edge(v, w):
        return tuple(sorted((v, w)))

    edges = {edge(col[i-1], col[i]) for col in columns for i in range(50)}
    for j, (left, right) in enumerate(zip(columns, columns[1:])):
        k = j % 2
        for col in (left, right):
            e = edge(col[k], col[k+1])
            require(e in edges, "splice edge missing")
            edges.remove(e)
        edges.update([edge(left[k], right[k]), edge(left[k+1], right[k+1])])
    allowed = {(t, v) for t, v in zip(basis, shifts)} | {(u, 1)}
    allowed |= {(group.inv[t], -v % modulus) for t, v in allowed}
    adjacency = {}
    for v, w in edges:
        step = (group.mul[group.inv[v[0]]][w[0]], (w[1] - v[1]) % modulus)
        require(step in allowed, "edge outside the prescribed Cayley graph")
        adjacency.setdefault(v, set()).add(w)
        adjacency.setdefault(w, set()).add(v)
    require(len(adjacency) == 1600 and all(len(row) == 2 for row in adjacency.values()), "degrees")
    start = (0, 0)
    previous, vertex = start, min(adjacency[start])
    visited = {start}
    while vertex not in visited:
        visited.add(vertex)
        previous, vertex = vertex, next(v for v in adjacency[vertex] if v != previous)
    require(vertex == start and len(visited) == 1600, "spliced Hamilton cycle")
    print("Central splice: 32 columns of size 50, one cycle on 1600 vertices")


def check_quaternion():
    quat = quaternion_or_dihedral(True)
    i, j = quat.index[1, 0], quat.index[0, 1]
    minus_one = quat.index[2, 0]
    phi = check_series(quat, [i, j], 2, [8, 2, 1])
    require(phi == {0, minus_one}, "quaternion Frattini subgroup")
    parity = [sum(coords) % 2 for coords in quat.elements]
    require(all(parity[quat.mul[x][y]] == (parity[x] ^ parity[y]) for x in range(8)
                for y in range(8)), "quaternion parity character")
    steps = quat.steps([i, j], (1, -1, 2, -2))
    require(parity[minus_one] == 0 and all(parity[quat.mul[t][minus_one]] == 1 for t in steps),
            "odd-length obstruction")
    require(max(len(quat.subgroup([x])) for x in range(8)) == 4, "quaternion element orders")
    check_prime(17)
    words, _ = signed_words(quat, [i, j], "ab"*4, 2, (4, 4), 8)
    require(check_lift(quat, [i, j], [1, 2], words[-1, -1], 1, 17**2, expand=True)[2] == 2312,
            "quaternion unit-basis lift")

    h = heisenberg()
    x, y = h.index[1, 0, 0], h.index[0, 1, 0]
    group = direct(h, quat)
    basis = [group.index[x, i], group.index[y, j]]
    require(len(group.subgroup(basis)) == 216, "mixed generators")
    word = group.steps(basis, decode("aabaababb"*3))
    end_h, end_q = group.elements[group.walk(word)[-1]]
    require(end_h == 0 and len(quat.subgroup([end_q])) == 4, "noncyclic-kernel voltage")
    lifted = group.walk(word*4)
    require(lifted[-1] == 0 and len(set(lifted[:-1])) == 108, "108-vertex cycle")

    def projection(vertex):
        v, w = group.elements[vertex]
        a, b, _ = h.elements[v]
        e, f = quat.elements[w]
        return ((4*a + 3*e) % 6, (4*b + 3*f) % 6)

    torus = [projection(v) for v in range(216)]
    fibre = {v for v in range(216) if torus[v] == (0, 0)}
    require(len(set(torus)) == 36 and fibre == group.commutator_subgroup(range(216)),
            "abelianization and its kernel")
    for vertex in range(216):
        for step, offset in zip(basis, ((1, 0), (0, 1))):
            target = tuple((a+b) % 6 for a, b in zip(torus[vertex], offset))
            require(torus[group.mul[vertex][step]] == target, "torus projection")

    def rows(signs):
        return "".join(("a" if s == "+" else "A")*5 + "b" for s in signs)

    patterns = [rows("+++---"), rows("++++++"), rows("++-+--"),
                "aBABaB" "ABBaba" "bbbbba" "bbaBBa" "bbbAAb" "baBaba"]
    powers = [(0, 0), (0, 1), (2, 0), (2, 1)]
    for pattern, (c, e), order in zip(patterns, powers, (1, 2, 3, 6), strict=True):
        word = group.steps(basis, decode(pattern))
        walk = group.walk(word)
        require(len(word) == 36 and len({torus[v] for v in walk[:-1]}) == 36 and walk[-1] in fibre,
                "torus Hamilton word")
        require(group.elements[walk[-1]] == (h.index[0, 0, c], quat.index[2*e, 0]),
                "torus voltage coordinates")
        require(len(group.subgroup([walk[-1]])) == order, "torus voltage order")
        seen = set()
        components = 0
        for start in sorted(fibre):
            if start in seen:
                continue
            orbit = group.walk(word*order, start)
            vertices = set(orbit[:-1])
            require(orbit[-1] == start and len(vertices) == 36*order and seen.isdisjoint(vertices),
                    "torus lift component")
            seen.update(vertices)
            components += 1
        require(components == 6//order and len(seen) == 216, "torus lift partition")
    print("Quaternion parity character checked; H3 quotient lift 108; torus lifts 36, 72, 108, 216")


def check_squarefree():
    directions = ((0, 1), (1, -2), (1, 0), (1, 2), (2, -1), (2, 1))
    expected = {(s*3*a, s*3*b) for a, b in directions for s in (-1, 1)}
    directions_and_steps = ((1, (1, 0)), (-1, (-1, 0)), (2, (0, 1)), (-2, (0, -1)))
    observed = set()

    def visit(vertex, word, seen):
        for letter, (dx, dy) in directions_and_steps:
            target = ((vertex[0] + dx) % 3, (vertex[1] + dy) % 3)
            if len(word) == 8:
                if target == (0, 0):
                    observed.add(counts(word + (letter,), 2))
            elif target not in seen:
                visit(target, word + (letter,), seen | {target})

    visit((0, 0), (), {(0, 0)})
    require(observed == expected and len(observed) == 12, "exhaustive torus counts")
    offsets = dict(directions_and_steps)
    for pattern, target in (("aabbaaBAB", (3, 0)), ("aabaabaab", (6, 3))):
        x = y = 0
        seen = set()
        for letter in decode(pattern):
            seen.add((x, y))
            dx, dy = offsets[letter]
            x, y = (x+dx) % 3, (y+dy) % 3
        require(len(seen) == 9 and (x, y) == (0, 0) and counts(decode(pattern), 2) == target,
                "torus count representative")
    primes = (11, 13, 17, 19, 23, 29, 31)
    for q in primes:
        check_prime(q)
    modulus = prod(primes)
    z = (797453425, 284679604)
    require(modulus == 955049953 and gcd(9, modulus) == gcd(*z, modulus) == 1, "CRT generation")
    for (a, b), q in zip(directions, primes[:-1], strict=True):
        require(z[0] % q == -b % q and z[1] % q == a % q, "blocking prime")
    require(all(t % 31 == 1 for t in z), "spare prime")
    require(all(gcd(dot(v, z), modulus) > 1 for v in observed), "generating voltage survived")
    # Modulo the first lifted generator, the remaining coordinates are C3 and C_divisor.
    divisor = gcd(z[0], modulus)
    column_size = 3 * (modulus // divisor)
    quotient_step_order = 3 * (divisor // gcd(z[1], divisor))
    require(column_size >= 3 and column_size * quotient_step_order == 9*modulus,
            "central columns in the squarefree example")
    print("Squarefree kernel 955049953: 12 based count vectors, all blocked")


if __name__ == "__main__":
    check_odd_products()
    check_central_splice()
    check_quaternion()
    check_squarefree()
    print("PASS")
