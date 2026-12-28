#!/usr/bin/env python3
"""Exact finite examples for 2-Element Centrality and Definable Field Sections.

Python 3.8 or newer, standard library only. The checks run under -O too.
Section numbers refer to the accompanying article. Finite examples test
identities and hypotheses, and do not establish conclusions about Morley rank.
"""

from collections import Counter
from itertools import combinations, permutations, product


def check(condition, message):
    if not condition:
        raise AssertionError(message)


# Sections 5 and 7. Torus quotients, involutions and midpoint fibers.
def affine_reflections(p):
    zero = (0, 0)
    points = set(product(range(p), repeat=2))

    def add(a, b):
        return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)

    def scale(n, a):
        return (n * a[0] % p, n * a[1] % p)

    def q(a):
        return (-a[1] % p, a[0])

    def mid(a, b):
        return scale(pow(2, -1, p), add(a, b))

    # In the affine action the involution centered at c is y -> 2c-y.
    def reflect(c, a):
        return add(scale(2, c), scale(-1, a))

    exceptional = 0
    axes = set()
    for u in points - {zero}:
        perp = q(u)
        if (u[0] * perp[1] - u[1] * perp[0]) % p == 0:
            exceptional += 1
            # An invertible map fixing u cannot send a proportional q(u) to -q(u).
            continue
        theta = {}
        for a, b in points:
            theta[add(scale(a, u), scale(b, perp))] = add(scale(a, u), scale(-b, perp))
        check(set(theta) == points and theta[u] == u, "unique linear reflection")
        f = {x for x in points if theta[x] == x}
        fprime = {x for x in points if theta[x] == scale(-1, x)}
        axes.add(frozenset(f))
        check(len(f) == len(fprime) == p and f & fprime == {zero}, "two axes")
        fibers = Counter()
        for x in points:
            check(theta[theta[x]] == x, "line reflection squares")
            check(theta[q(x)] == scale(-1, q(theta[x])), "q transports the axes")
            c = mid(x, theta[x])
            check(c in f and reflect(c, x) == theta[x], "midpoint projection")
            check(add(x, scale(-1, c)) in fprime, "perpendicular fiber")
            fibers[c] += 1
        check(set(fibers) == f and set(fibers.values()) == {p}, "all fibers")
    check(exceptional == (2 * (p - 1) if p % 4 == 1 else 0), "eigenvectors at split primes")
    check(len(axes) == p + 1 - exceptional // (p - 1), "unoriented directions")
    print(
        f"F{p}^2: {len(axes)} reflection axes, {exceptional} excluded nonzero directions as vectors"
    )


def two_torsion_check():
    # Enumerate all 2x2 matrices squaring to 1 over Z/8.
    # At finite precision a last-bit change of -I can preserve its fixed 2-torsion.
    census = Counter()
    failures = []
    for a, b, c, d in product(range(8), repeat=4):
        if any(t % 8 for t in (a * a + b * c - 1, b * (a + d), c * (a + d), d * d + b * c - 1)):
            continue

        def image(x, y):
            return ((a * x + b * y) % 8, (c * x + d * y) % 8)

        fixed = {v for v in product(range(8), repeat=2) if image(*v) == v}
        moves = any(image(x, y) != (x, y) for x, y in product((0, 4), repeat=2))
        has_order_eight = any(x % 2 or y % 2 for x, y in fixed)
        if moves:
            check(
                has_order_eight, "action moving a 2-torsion point has a fixed primitive vector"
            )
        if not has_order_eight and (a, b, c, d) != (7, 0, 0, 7):
            failures.append((a, b, c, d))
            for e, f, g, h in product((0, 8), repeat=4):
                u, v, w, z = a + e, b + f, c + g, d + h
                check(
                    any(
                        t % 16
                        for t in (
                            u * u + v * w - 1,
                            v * (u + z),
                            w * (u + z),
                            z * z + v * w - 1,
                        )
                    ),
                    "no square-one lift to the next level",
                )
        census[moves, has_order_eight] += 1
    check((5, 0, 0, 5) in failures, "5I at finite level")
    check(
        census == {(True, True): 48, (False, True): 58, (False, False): 70},
        "complete square-one census",
    )
    check(len(failures) == 69 and 15 % 8 == 7 and 15**2 % 16 == 1, "inversion lifts")
    print(
        f"C8^2: {len(failures)} non-inverting cases without a primitive fixed vector, none lift to C16^2"
    )
    print("C8^2 square-one matrices (move 2-torsion, fix primitive vector):", dict(census))


def small_matrix_examples():
    # A noncentral involution and its translate by a unipotent in PSL2.
    for p in (5, 13):
        one = (1, 0, 0, 1)
        sl = {v for v in product(range(p), repeat=4) if (v[0] * v[3] - v[1] * v[2]) % p == 1}

        def neg(v):
            return tuple(-a % p for a in v)

        def project(v):
            return min(v, neg(v))

        def mult(x, y):
            a, b, c, d = x
            e, f, g, h = y
            return (
                (a * e + b * g) % p,
                (a * f + b * h) % p,
                (c * e + d * g) % p,
                (c * f + d * h) % p,
            )

        def pmul(x, y):
            return project(mult(x, y))

        def comm(x, y):
            return pmul(x, y) == pmul(y, x)

        check(len(sl) == p * (p * p - 1), "SL2 census")
        check(
            {x for x in sl if x != one and mult(x, x) == one} == {neg(one)},
            "unique central involution",
        )
        roots = {x for x in sl if mult(x, x) == neg(one)}
        cyclic = {frozenset((one, neg(one), x, neg(x))) for x in roots}
        check(len(cyclic) == p * (p + 1) // 2, "distinct cyclic subgroups sharing -I")
        invols = {project(x) for x in roots}
        check(len(invols) == len(cyclic), "projective involutions")
        a = next(z for z in range(p) if z * z % p == p - 1)
        i = project((a, 0, 0, -a % p))
        x = (1, 1, 0, 1)
        check(
            i in roots and mult(i, x) != mult(x, i) and not comm(i, x),
            "noncentral fourth root upstairs and noncentral involution downstairs",
        )
        j = pmul(i, x)
        check(i in invols and j in invols and pmul(i, j) == x, "two involution factorization")
        check(not any(comm(x, k) for k in invols), "no commuting involution")
        check(not any(comm(i, k) and comm(j, k) for k in invols), "missing neighbor")
        print(
            f"SL2(F{p}): {len(cyclic)} order-four groups over -I. PSL2: a pair with no common neighbor."
        )


def solvable_torus_control(p):
    # B = F_p^2 ⋊ C8. Its generator t acts with eigenvalues a,a^-1
    # of order four. w interchanges coordinates and inverts t.
    a = next(u for u in range(p) if u * u % p == p - 1)
    points = list(product(range(p), repeat=2))
    one = (0, 0, 0)
    i = (0, 0, 4)
    t = (0, 0, 1)

    def mul(g, h):
        x, y, k = g
        u, v, m = h
        return ((x + pow(a, k, p) * u) % p, (y + pow(a, -k, p) * v) % p, (k + m) % 8)

    def inverse(g):
        x, y, k = g
        return mul((0, 0, -k % 8), (-x % p, -y % p, 0))

    def w(g):
        return (g[1], g[0], -g[2] % 8)

    group = [(x, y, k) for x, y in points for k in range(8)]
    check({g for g in group if mul(g, g) == one} == {one, i}, "unique involution")
    check(w(t) == inverse(t) and w(i) == i, "sign and central involution")
    for g in group:
        for h in (t, (1, 0, 0), (0, 1, 0)):
            check(w(mul(g, h)) == mul(w(g), w(h)), "reflection on generators")
    vectors = [(x, y, 0) for x, y in points]
    conjugates = {mul(mul(inverse(g), t), g) for g in vectors}
    check(len(conjugates) == p * p, "distinct conjugate cyclic groups")
    diffs = {mul(inverse(g), w(g)) for g in vectors} - {one}
    check(len(diffs) == p - 1, "nonzero differences")
    for y in diffs:
        # If w inverts y, wy is an involution in the extension, as is iw.
        check(mul(w(y), y) == one, "w and wy give y")
        for x in (y, mul(i, y)):
            check(all(mul(x, h) != mul(h, x) for h in conjugates), "no covering conjugate")
        check(mul(mul(i, y), mul(i, y)) == mul(y, y), "same square")
        power = one
        for _ in range(p):
            power = mul(power, mul(i, y))
        check(power == i, "recovery from the twisted product")
    print(
        f"Solvable C8 action over F{p}: {len(diffs)} differences escape all {len(conjugates)} conjugates"
    )


def nonabelian_fixed_control(p):
    # E = F_p ⋊ (F_p^*)^2 has odd order for these primes. The point
    # involutions belong to the affine extension, outside E.
    scalars = {a * a % p for a in range(1, p)}
    e = {(a, b) for a in scalars for b in range(p)}
    u = {(1, b) for b in range(p)}
    j = {(p - 1, 2 * c % p) for c in range(p)}
    one = (1, 0)

    def mul(g, h):
        return (g[0] * h[0] % p, (g[0] * h[1] + g[1]) % p)

    check(len(e) % 2 and not e & j and len(scalars) > 1, "odd affine subgroup")
    check(any(mul(g, h) != mul(h, g) for g in e for h in u), "nonabelian fixed model")
    stabilizers = {i: {g for g in e if mul(g, i) == mul(i, g)} for i in j}
    check(
        set().union(*stabilizers.values()) == e - (u - {one}), "non-full union of fixed groups"
    )
    for i in j:
        fixed = stabilizers[i]
        check(
            len(fixed) == len(scalars) and fixed & u == {one},
            "nontrivial stabilizer, free translations",
        )
        check(
            all(mul(a, b) == mul(b, a) for a in fixed for b in fixed), "abelian fixed subgroup"
        )
        check(all(fixed & stabilizers[k] == {one} for k in j - {i}), "malnormal fixed subgroup")
        check({mul(mul(i, g), i) for g in e} == e, "point involution normalizes odd group")
        for a in u - {one}:
            check(mul(mul(i, a), mul(i, a)) == one, "inversion on the abelian normal subgroup")
            check({g for g in e if mul(g, a) == mul(a, g)} == u, "translation centralizer")
        for k in j - {i}:
            x = mul(i, k)
            check(x in u - {one}, "product on line")
            check({h for h in j if mul(h, x) in j} == j, "all fixed points lie on the line")
    print(
        f"Odd affine group of order {len(e)}: {p*(p-1)} ordered pairs, line size {p}, stabilizer {len(scalars)}"
    )


def torus_quotient_control(p, d, n):
    # A cyclic group T of order d*2^n acts on V=F_p^2 with kernel T_n.
    # Test every involution of B/T_n, all lifts and all neighbors t^r w.
    # Here d is a power of two >1 dividing p-1.
    z = next(a for a in range(1, p) if pow(a, d, p) == 1 and pow(a, d // 2, p) == p - 1)
    order = d * (1 << n)

    def mul(g, h):
        x, y, k = g
        u, v, j = h
        return ((x + pow(z, k, p) * u) % p, (y + pow(z, -k, p) * v) % p, (k + j) % order)

    def inv(g):
        x, y, k = g
        return mul((0, 0, -k % order), (-x % p, -y % p, 0))

    def action(g, r):
        # (t^r w) g (t^r w)^-1, an involutive automorphism.
        x, y, k = g
        return (pow(z, r, p) * y % p, pow(z, -r, p) * x % p, -k % order)

    def project(g):
        return g[:2] + (g[2] % d,)

    unit = (0, 0, 0)
    qinv = {(x, y, d // 2) for x, y in product(range(p), repeat=2)}
    square_one = {
        g for g in product(range(p), range(p), range(d)) if project(mul(g, g)) == unit
    }
    check(square_one == qinv | {unit}, "all quotient involutions")
    check(
        {k for k in range(order) if pow(z, k, p) == 1} == set(range(0, order, d)),
        "central subgroup T_n",
    )
    fixed, moved = 0, 0
    for a in qinv:
        for r in range(order):
            b = project(action(a, r))
            check(b in qinv and project(action(b, r)) == a, "involution action descends")
            xy = project(mul(a, b))
            if a == b:
                fixed += 1
                check(xy == unit, "coincident quotient points")
            else:
                moved += 1
                check(
                    xy[2] == 0 and xy != unit and project(mul(b, a)) != xy, "no commuting pair"
                )
                # Every conjugate of T has a generator acting on V by diag(z,1/z).
                check(
                    (z * xy[0] % p, pow(z, -1, p) * xy[1] % p) != xy[:2],
                    "translation escapes every torus",
                )
            for k in range(d // 2, order, d):
                lift = a[:2] + (k,)
                y = mul(inv(lift), action(lift, r))
                check(
                    action(y, r) == inv(y) and project(y) == xy,
                    "inverted difference at every lift",
                )
    check(
        fixed == order * p and moved == order * p * (p - 1), "count reflected quotient points"
    )
    print(
        f"T_{n} central in F{p}^2 semidirect C{order}: {moved} moved pairs, {1<<n} lifts each, all escape"
    )


# Sections 6-9. Reflections, fixed sets, and the two projective examples.
def linear_plane(p):
    def mul(g, h):
        a, b, c, d = g
        e, f, k, l = h
        return (
            (a * e + b * k) % p,
            (a * f + b * l) % p,
            (c * e + d * k) % p,
            (c * f + d * l) % p,
        )

    def act(g, u):
        a, b, c, d = g
        x, y = u
        return ((a * x + b * y) % p, (c * x + d * y) % p)

    def neg(g):
        return tuple(-a % p for a in g)

    def inv(g):
        a, b, c, d = g
        t = pow((a * d - b * c) % p, -1, p)
        return tuple(t * z % p for z in (d, -b, -c, a))

    def span(u):
        return frozenset((u[0] * a % p, u[1] * a % p) for a in range(p))

    return mul, act, neg, inv, span


def rotation_control(p):
    # All square-one maps anticommuting with q, not just examples from axes.
    mul, act, neg, inv, span = linear_plane(p)
    one = (1, 0, 0, 1)
    q = (0, p - 1, 1, 0)
    vectors = set(product(range(p), repeat=2)) - {(0, 0)}
    reflections = {
        g
        for g in product(range(p), repeat=4)
        if mul(g, q) == neg(mul(q, g)) and mul(g, g) == one
    }
    rotations = {mul(s, t) for s in reflections for t in reflections}
    split = p % 4 == 1
    check(len(rotations) == len(reflections) == p + (-1 if split else 1), "rotation census")
    check(
        all(
            mul(a, b) in rotations and mul(a, b) == mul(b, a)
            for a in rotations
            for b in rotations
        ),
        "abelian rotation group",
    )
    check(
        all(mul(mul(s, h), s) == inv(h) for s in reflections for h in rotations),
        "each reflection inverts all rotations",
    )
    eigenspaces = {span(u) for u in vectors if act(q, u) in span(u)}
    check(len(eigenspaces) == (2 if split else 0), "split eigenlines")
    check(
        all(all(act(h, u) in space for h in rotations for u in space) for space in eigenspaces),
        "rotation eigenlines",
    )
    for u in vectors:
        count = sum(act(s, u) == u for s in reflections)
        check(
            count == (0 if span(u) in eigenspaces else 1),
            "unique axis exactly off the eigenlines",
        )
    # If the field is nonsplit there is no common eigenline. If split,
    # eigenlines exist but the required pointwise reflection does not.
    check(
        not any(all(mul(s, h) == mul(h, s) for h in rotations) for s in reflections),
        "no reflection centralizes this rotation group",
    )
    n4 = sum(mul(mul(h, h), mul(h, h)) == one for h in rotations)
    check(n4 == 4, "four rotations of order dividing four")
    print(
        f"Rotation group over F{p}: {len(rotations)} rotations, {len(eigenspaces)} eigenlines, "
        f"{len(reflections)} axes, {n4} fourth roots of 1"
    )


def quaternion_control():
    # Unique involution does not imply that all 2-elements are central.
    # H=Q8, rho normalizes H, and the involutions of rho H cover all six directions.
    p = 5
    mul, act, neg, inv, span = linear_plane(p)
    one = (1, 0, 0, 1)
    i = neg(one)
    q = (2, 0, 0, 3)
    h = (0, 1, 4, 0)
    rho = (1, 0, 0, 4)
    sigma = mul(rho, h)
    cyclic = {one, i, q, neg(q)}
    group = cyclic | {mul(c, h) for c in cyclic}
    check(len(group) == 8 and {mul(a, b) for a in group for b in group} == group, "Q8 closure")
    check({a for a in group if mul(a, a) == one} == {one, i}, "unique involution")
    check(
        {a for a in group if all(mul(a, g) == mul(g, a) for g in group)} == {one, i},
        "Q8 center",
    )
    check(
        mul(h, h) == i and mul(q, q) == i and mul(h, q) == neg(mul(q, h)),
        "two noncentral fourth roots",
    )
    coset = {mul(rho, a) for a in group}
    check({mul(a, rho) for a in group} == coset, "rho normalizes Q8")
    sigmas = {a for a in coset if mul(a, a) == one}
    check(rho in sigmas and sigma in sigmas and len(sigmas) == 6, "six reflections")
    vectors = set(product(range(p), repeat=2)) - {(0, 0)}
    check(all(act(g, u) != u for g in group - {one} for u in vectors), "free quaternion action")
    for u in vectors:
        unique = [a for a in sigmas if act(a, u) == u]
        check(len(unique) == 1, "quaternion axes partition")
        check(
            {v for v in vectors if act(unique[0], v) == v} == span(u) - {(0, 0)},
            "axis fixed pointwise",
        )
    check(
        all(mul(c, rho) == mul(rho, c) and mul(mul(sigma, c), sigma) == inv(c) for c in cyclic),
        "rho centralizes C and sigma inverts C",
    )
    check(
        mul(rho, sigma) == h and mul(q, q) != one and mul(h, q) != mul(q, h),
        "without central 2-elements the rotation argument fails",
    )
    print(
        "Q8 over F5: one involution, six axes cover 24 nonzero vectors, noncentral fourth roots"
    )


def reflected_line_control(p):
    # Affine point symmetries P_a(y)=2a-y. X is horizontal and s reflects in X.
    points = set(product(range(p), repeat=2))
    outside = {a for a in points if a[1]}
    fixed = points - outside

    def point(a, b):
        return ((2 * a[0] - b[0]) % p, (2 * a[1] - b[1]) % p)

    def s(a):
        return (a[0], -a[1] % p)

    def difference(a, b):
        return ((2 * a[0] - 2 * b[0]) % p, (2 * a[1] - 2 * b[1]) % p)

    images = {a: frozenset(point(a, u) for u in fixed) for a in outside}
    check(all(line.isdisjoint(fixed) for line in images.values()), "reflected lines disjoint")
    check(
        Counter(images.values())
        == Counter({frozenset((x, y) for x in range(p)): p for y in range(1, p)}),
        "p reflections per parallel",
    )
    collisions = 0
    for a, b in permutations(outside, 2):
        x = difference(a, b)
        check((images[a] == images[b]) == (s(x) == x), "line collision iff s fixes product")
        if images[a] != images[b]:
            continue
        collisions += 1
        y = difference(a, s(a))
        midpoint = (a[0], 0)
        check(
            point(midpoint, a) == s(a) and y != (0, 0) and s(y) != y,
            "midpoint and inverted product",
        )
        check(
            x != (0, 0) and s(x) == x and (x[0] * y[1] - x[1] * y[0]) % p != 0,
            "independent directions",
        )
        # Products are translations. They commute, but s does not fix the
        # full translation centralizer, so the pointwise fixation in (7) fails at every collision.
        check(
            point(midpoint, point(x, midpoint)) in fixed, "line closed under point reflection"
        )
    check(collisions == p * (p - 1) ** 2, "ordered collisions of reflected lines")
    print(
        f"Affine plane F{p}: {collisions} ordered collisions, each violates centralizer fixation"
    )


def even_type_control():
    # SL2(F4), with field F2[t]/(t^2+t+1). Integers encode the two coefficients.
    def f(a, b):
        v = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
        return v ^ 7 if v & 4 else v

    def mul(x, y):
        a, b, c, d = x
        e, g, h, k = y
        return (f(a, e) ^ f(b, h), f(a, g) ^ f(b, k), f(c, e) ^ f(d, h), f(c, g) ^ f(d, k))

    def inv(x):
        a, b, c, d = x
        return (d, b, c, a)

    sl = {g for g in product(range(4), repeat=4) if f(g[0], g[3]) ^ f(g[1], g[2]) == 1}
    one = (1, 0, 0, 1)
    w = (0, 1, 1, 0)
    tor = (2, 0, 0, 3)
    u = {(1, b, 0, 1) for b in range(4)}
    syl = {frozenset(mul(mul(inv(g), x), g) for x in u) for g in sl}
    check(len(sl) == 60 and len(syl) == 5, "SL2(4) and Sylow groups")
    check(
        w in sl and tor in sl and mul(mul(tor, tor), tor) == one and tor != one,
        "element of order three",
    )
    check(
        mul(w, w) == one and mul(mul(w, tor), mul(w, tor)) == one,
        "two involution factorization",
    )
    for v in syl:
        central = {a for a in sl if all(mul(a, b) == mul(b, a) for b in v)}
        check(
            central == v and tor not in central, "all unipotent centralizers miss the product"
        )
    print("SL2(F4): order-three product outside all five Sylow 2-centralizers")


def projective_exceptional_pairs(p):
    # A PGL2 involution in odd characteristic has trace zero. Use the full
    # projective group so that both split and nonsplit involutions occur.
    mul, _, _, _, _ = linear_plane(p)

    def det(t):
        a, b, c, d = t
        return (a * d - b * c) % p

    def normalize(t):
        c = pow(next(x for x in t if x), -1, p)
        return tuple(c * x % p for x in t)

    def commutes(a, b):
        return normalize(mul(a, b)) == normalize(mul(b, a))

    invs = {
        normalize((a, b, c, -a % p))
        for a, b, c in product(range(p), repeat=3)
        if (a * a + b * c) % p
    }
    check(len(invs) == p * p, "full projective involution set")
    neighbors = {i: {j for j in invs if j != i and commutes(i, j)} for i in invs}
    types = Counter()
    for i, j in permutations(invs, 2):
        x = mul(i, j)
        a, b, c, d = x
        disc = ((a + d) ** 2 - 4 * det(x)) % p
        common = neighbors[i] & neighbors[j]
        check(bool(common) == bool(disc), "exceptional pairs exactly the unipotent products")
        if disc:
            t = (a + d) * pow(2, -1, p) % p
            axis = normalize(((a - t) % p, b, c, (d - t) % p))
            check(axis in common, "trace-free part is a common neighbor")
            types["split" if pow(disc, (p - 1) // 2, p) == 1 else "nonsplit"] += 1
        else:
            check(
                not any(commutes(x, k) for k in invs), "unipotent has no commuting involution"
            )
            types["unipotent"] += 1
    check(
        types["unipotent"] == p * (p * p - 1) and sum(types.values()) == p * p * (p * p - 1),
        "PGL2 ordered pair census",
    )
    print(
        f"PGL2(F{p}): ordered distinct pairs {dict(sorted(types.items()))}, exceptional fraction 1/{p}"
    )
    return sum(types.values()), types["split"], types["nonsplit"], types["unipotent"]


# Sections 3-4. Torus automorphisms and scalar normalizers.
def odd_norm_control():
    # GL(3,Z/4) -> GL(3,2) has elementary abelian kernel. Odd-order
    # elements have the same order as their reduction, namely 1, 3 or 7.
    one = (1, 0, 0, 0, 1, 0, 0, 0, 1)
    vectors = set(product(range(4), repeat=3))
    primitive = {v for v in vectors if any(c % 2 for c in v)}
    order_two = {v for v in vectors if v != (0, 0, 0) and not any(c % 2 for c in v)}

    def mul(g, h):
        return tuple(
            (g[k] * h[l] + g[k + 1] * h[l + 3] + g[k + 2] * h[l + 6]) % 4
            for k in (0, 3, 6)
            for l in range(3)
        )

    def act(g, v):
        return tuple((g[k] * v[0] + g[k + 1] * v[1] + g[k + 2] * v[2]) % 4 for k in (0, 3, 6))

    count = Counter()
    size = 0
    for g in product(range(4), repeat=9):
        a, b, c, d, e, f, h, j, k = g
        if (a * (e * k - f * j) - b * (d * k - f * h) + c * (d * j - e * h)) % 2 == 0:
            continue
        size += 1
        powers = [one]
        for order in range(1, 8):
            power = mul(powers[-1], g)
            if power == one:
                break
            powers.append(power)
        if power != one or order % 2 == 0:
            continue
        fixed = {v for v in order_two if act(g, v) == v}
        norm = tuple(sum(col) % 4 for col in zip(*powers))
        check(
            mul(g, norm) == norm and all(act(norm, v) == v for v in fixed), "odd norm is fixed"
        )
        for v in fixed:
            root = tuple(t // 2 for t in v)
            lifted = act(norm, root)
            check(
                lifted in primitive
                and act(g, lifted) == lifted
                and tuple(2 * t % 4 for t in lifted) == v,
                "norm lifts an invariant involution to an invariant fourth root",
            )
        count[order, len(fixed)] += 1
    check(
        size == 168 * 512 and count == {(1, 7): 1, (3, 1): 3584, (7, 0): 3072},
        "odd orders on 4-torsion",
    )
    print(f"GL(3,Z/4): {size} matrices, (odd order, fixed involutions) {dict(count)}")


def scalar_normalizer_control(p):
    # Direct centralizer, normalizer and commutator checks in the full projective group.
    mul, _, _, inv, _ = linear_plane(p)

    def normalize(g):
        c = pow(next(x for x in g if x), -1, p)
        return tuple(c * x % p for x in g)

    def prod(g, h):
        return normalize(mul(g, h))

    def conjugate(x, g):
        return prod(mul(inv(g), x), g)

    group = {
        normalize((a, b, c, d))
        for a, b, c, d in product(range(p), repeat=4)
        if (a * d - b * c) % p
    }
    one = (1, 0, 0, 1)
    i = (1, 0, 0, p - 1)
    x = (1, 1, 0, 1)
    check(
        len(group) == p * (p * p - 1) and conjugate(x, i) == inv(x),
        "ambient group and inverted product",
    )
    central = lambda a: {g for g in group if prod(g, a) == prod(a, g)}
    translations = central(x)
    check(
        translations == {(1, t, 0, 1) for t in range(p)}, "full centralizer equals translations"
    )
    # x generates the translations, so preserving it up to membership suffices.
    normalizer = {g for g in group if conjugate(x, g) in translations}
    complement = normalizer & central(i)
    check(len(complement) == p - 1 and len(normalizer) == p * (p - 1), "normalizer orders")
    check(
        {prod(a, b) for a in translations for b in complement} == normalizer,
        "semidirect decomposition",
    )
    for u in translations - {one}:
        check(
            central(u) == translations and not ((central(u) & complement) - {one}),
            "centralizer equality and scalar freeness",
        )
    for b in complement - {one}:
        check(
            {prod(inv(u), conjugate(u, b)) for u in translations} == translations,
            "surjective commutator map, nonnilpotence",
        )
    # Proposition 7.3 concerns products of distinct points. Compare
    # first factors of the translation x and first factors of 1.
    involutions = {g for g in group - {one} if prod(g, g) == one}
    first = {a for a in involutions if prod(a, x) in involutions}
    check(first == {prod(i, t) for t in translations}, "translation factor coset")
    check(
        first < involutions and all(prod(a, a) == one for a in involutions),
        "equal-point products have every involution as a first factor",
    )
    print(f"PGL2(F{p}): |A|={len(translations)}, |N|={len(normalizer)}, |P|={len(complement)}")


def plane_bases(p, r, s):
    """One basis per r-plane, in reduced row echelon form."""
    n = r + s
    for pivots in combinations(range(n), r):
        free = [
            (i, k) for i, j in enumerate(pivots) for k in range(j + 1, n) if k not in pivots
        ]
        for values in product(range(p), repeat=len(free)):
            rows = [[int(k == j) for k in range(n)] for j in pivots]
            for (i, k), value in zip(free, values):
                rows[i][k] = value
            yield tuple(map(tuple, rows))


def grassmannian_control(p, r, s):
    """Appendix A.1. Compute stabilizers by testing images of a basis."""
    params = list(product(range(p), repeat=r * s))
    coefficients = list(product(range(p), repeat=r))
    census = Counter()
    for rows in plane_bases(p, r, s):
        space = {
            tuple(sum(a * b for a, b in zip(c, col)) % p for col in zip(*rows))
            for c in coefficients
        }
        projection = {v[r:] for v in space}
        j = next(d for d in range(min(r, s) + 1) if p**d == len(projection))
        check(len(space) == p**r, "basis must span an r-plane")

        def apply(matrix, v):
            return (
                tuple(
                    (v[k] + sum(matrix[k * s + l] * v[r + l] for l in range(s))) % p
                    for k in range(r)
                )
                + v[r:]
            )

        stabilizer = sum(all(apply(t, v) in space for v in rows) for t in params)
        check(stabilizer == p ** (r * s - j * j), "upper block stabilizer dimension")
        check(
            (stabilizer == 1) == (r == s and j == r),
            "regularity exactly on equal-block complements",
        )
        census[stabilizer] += 1

    numerator = denominator = 1
    for k in range(r):
        numerator *= p ** (r + s) - p**k
        denominator *= p**r - p**k
    check(sum(census.values()) * denominator == numerator, "Grassmannian cardinality")
    if (r, s) == (1, 2):
        check(census == {p: p * (p + 1), p * p: 1}, "projective plane stabilizers")
    if r == s:
        check(census[1] == p ** (r * s), "one regular orbit on complements")
    print(
        f"Gr({r},{r+s}) over F{p}: stabilizer order to plane count {dict(sorted(census.items()))}"
    )


def chart_words(p):
    """Appendix A.2. Compare word actions on the projective line and its chart."""
    # Use p for infinity. Each swap requires a finite, nonzero input.
    identity = tuple(range(p + 1))
    symbols = {
        "t": (1, 1, 0, 1),
        "u": (1, p - 1, 0, 1),
        "m": (2, 0, 0, 1),
        "n": (pow(2, -1, p), 0, 0, 1),
        "w": (0, 1, 1, 0),
    }
    mul = linear_plane(p)[0]
    tables = {
        "t": tuple((x + 1) % p for x in range(p)) + (p,),
        "u": tuple((x - 1) % p for x in range(p)) + (p,),
        "m": tuple(2 * x % p for x in range(p)) + (p,),
        "n": tuple(pow(2, -1, p) * x % p for x in range(p)) + (p,),
        "w": (p,) + tuple(pow(x, -1, p) for x in range(1, p)) + (0,),
    }
    count = relations = 0
    smallest = p
    for length in range(1, 6):
        for word in product(symbols, repeat=length):
            perm = identity
            matrix = (1, 0, 0, 1)
            domain = set(range(p))
            for letter in word:
                if letter == "w":
                    domain = {x for x in domain if perm[x] != 0}
                perm = tuple(tables[letter][x] for x in perm)
                matrix = mul(symbols[letter], matrix)
                check(all(perm[x] != p for x in domain), "prefix leaves the chart")
            # Each swap can exclude at most one more input.
            check(len(domain) >= p - word.count("w") >= 3, "three points on this domain")
            smallest = min(smallest, len(domain))
            a, b, c, d = matrix
            for x in domain:
                den = (c * x + d) % p
                check(
                    den != 0 and (a * x + b - perm[x] * den) % p == 0,
                    "chart and matrix disagree",
                )
            fixes_domain = all(perm[x] == x for x in domain)
            check(
                (perm == identity) == fixes_domain == (b == c == 0 and a == d != 0),
                "projective identity from three distinct points",
            )
            relations += int(perm == identity)
            count += 1
    check(count == 3905 and relations == 64 and smallest == p - 3, "chart word census")
    print(
        f"Chart over F{p}: {count} words, {relations} relations, minimum domain size {smallest}"
    )


def main():
    odd_norm_control()
    two_torsion_check()
    small_matrix_examples()
    for p in (5, 13):
        solvable_torus_control(p)
    for params in ((5, 4, 1), (5, 4, 2), (7, 2, 3), (17, 8, 2)):
        torus_quotient_control(*params)
    for p in (7, 11, 19):
        nonabelian_fixed_control(p)
    for p in (3, 5, 7, 11, 13):
        affine_reflections(p)
    for p in (3, 5, 7, 11, 13, 17, 19):
        rotation_control(p)
    quaternion_control()
    for p in (3, 7, 11):
        reflected_line_control(p)
    even_type_control()

    # Appendix B. Ordered distinct pairs, split, nonsplit, unipotent.
    table = {
        3: (72, 12, 36, 24),
        5: (600, 180, 300, 120),
        7: (2352, 840, 1176, 336),
        11: (14520, 5940, 7260, 1320),
        13: (28392, 12012, 14196, 2184),
    }
    totals = Counter()
    columns = ("pairs", "split", "nonsplit", "exceptions")
    for p, row in table.items():
        counts = projective_exceptional_pairs(p)
        check(counts == row, f"projective counts at p={p}")
        totals.update(dict(zip(columns, counts)))
        scalar_normalizer_control(p)
    check(
        tuple(totals[key] for key in columns) == (45936, 18984, 22968, 3984),
        "projective totals",
    )
    print(f"Ordered pairs: {totals['pairs']}, exceptions: {totals['exceptions']}")
    for p in (3, 5, 7):
        for r, s in ((1, 1), (1, 2), (2, 1)):
            grassmannian_control(p, r, s)
    grassmannian_control(3, 2, 2)
    for p in (11, 13):
        chart_words(p)
    print("PASS: all finite checks completed.")


if __name__ == "__main__":
    main()
