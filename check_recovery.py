#!/usr/bin/env python3
"""Exact finite checks for Low-degree recovery of summands in an additive basis.

Run with Python 3.10+ and no external dependencies. Output is deterministic.
The checks verify finite identities and do not establish the asymptotic bounds.
"""
from collections import Counter
import itertools as it
import json
from math import comb, factorial, prod


def require(ok, *info):
    if not ok:
        raise ArithmeticError(info)


def check_moments(r, p):
    """Enumerate all ordered choices, including cancellation and repetitions."""
    curve = [tuple(pow(x, j, p) for j in range(1, r + 1)) for x in range(p)]
    inv = [None] + [pow(j, -1, p) for j in range(1, r + 1)]
    targets = {}
    recovered = 0
    for z, *xs in it.product(range(p), repeat=r):
        P = tuple((sum(col) - t) % p for col, t in zip(zip(*(curve[x] for x in xs)), curve[z]))
        # Newton recursion gives the truncated exponential independently of
        # the product formula for the numerator and denominator.
        e = [1]
        for j in range(1, r + 1):
            t = sum((-1) ** (k - 1) * P[k - 1] * e[j - k] for k in range(1, j + 1))
            e.append(t * inv[j] % p)
        require((e[r] + z * e[r - 1]) % p == 0, "last coefficient", r, p, z, xs)
        require(e[r - 1] == prod(x - z for x in xs) % p, "product", r, p, z, xs)
        if z in xs:
            require(e[r - 1] == 0, "cancellation", r, p, z, xs)
            continue
        require(-e[r] * pow(e[r - 1], -1, p) % p == z, "recovery", r, p, z, xs)
        label = z, tuple(sorted(xs))
        require(targets.setdefault(P, label) == label, "collision", r, p, P)
        recovered += 1
    require(recovered == p * (p - 1) ** (r - 1), "ordered count", p, r)
    require(factorial(r - 1) * len(targets) >= recovered, "lower bound", p, r)
    require(len(targets) == p * comb(p + r - 3, r - 1), "exact count", p, r)
    return dict(p=p, r=r, tuples=p**r, recoverable_tuples=recovered, targets=len(targets))


def rank_mod(rows, p):
    """Stream rows, storing a normalized row for each pivot."""
    pivots = {}
    for row in rows:
        a = {j: t % p for j, t in enumerate(row) if t % p}
        while a:
            j = min(a)
            if j not in pivots:
                inv = pow(a[j], -1, p)
                pivots[j] = {k: v * inv % p for k, v in a.items()}
                break
            c = a[j]
            for k, v in pivots[j].items():
                t = (a.get(k, 0) - c * v) % p
                if t:
                    a[k] = t
                else:
                    a.pop(k, None)
    return len(pivots)


def grid(n, i, p, sheared):
    """Return zero followed by a linear basis obtained by elementary row operations."""
    basis = [[int(j == k) for k in range(n)] for j in range(n)]
    if sheared:
        for j in range(n):
            basis[j] = [(1 + (i + j) % (p - 1)) * v % p for v in basis[j]]
            if n > 1:
                k = (j + 1) % n
                basis[j] = [(a + (i + 2 * j + 1) * b) % p for a, b in zip(basis[j], basis[k])]
        basis.reverse()
    require(rank_mod(basis, p) == n, "basis", basis, p)
    return [(0,) * n] + [tuple(x) for x in basis]


def check_grid(n, r, p, sheared):
    """Find ALL scalar identities on this anchored product by elimination.

    Unknown coefficients are those of each entry of each D_i of degree
    <= r-2 and of the scalar b of degree <= r. We impose one equation per
    point of the product. Common D_i = D, b(P) = D(P)P always work, so it
    suffices to compare the nullity against the number of coefficients of D.
    """
    grids = [grid(n, i, p, sheared) for i in range(r)]
    low = [e for e in it.product(range(r - 1), repeat=n) if sum(e) <= r - 2]
    all_b = [e for e in it.product(range(r + 1), repeat=n) if sum(e) <= r]

    def rows():
        for xs in it.product(*grids):
            P = tuple(sum(col) % p for col in zip(*xs))
            mon = {e: prod(pow(t, j, p) for t, j in zip(P, e)) % p for e in all_b}
            yield [x * mon[e] for xi in xs for x in xi for e in low] + [-mon[e] for e in all_b]

    cols = n * r * len(low) + len(all_b)
    rank = rank_mod(rows(), p)
    expected = n * comb(n + r - 2, n)
    require(cols - rank == expected, "nullity", n, r, p, sheared, cols, rank, expected)
    return dict(n=n, r=r, p=p, sheared=sheared, rows=(n + 1)**r, columns=cols,
                rank=rank, nullity=cols - rank)


def check_carries(n, r, p):
    def digits(t):
        return tuple(t // p**j % p for j in range(n))

    elements = list(range(p**n))
    alphabet = [digits(x) for x in elements]
    left, right, integer, vector = {}, {}, Counter(), Counter()
    for xs in it.product(elements, repeat=r):
        total = sum(xs)
        columns = [sum(col) for col in zip(*(alphabet[x] for x in xs))]
        S = tuple(z % p for z in columns)
        c = 0
        carries = []
        for z in columns:
            c = (c + z) // p
            require(0 <= c < r, "carry", xs)
            carries.append(c)
        require(c == total // p**n, "last carry", xs)
        pattern = tuple(carries)
        require(tuple((t + a) % p for t, a in zip(S, [0] + carries)) == digits(total),
                "incoming carries", xs)
        require(left.setdefault((pattern, S), total) == total, "vector to integer", xs)
        require(right.setdefault((pattern, total), S) == S, "integer to vector", xs)
        integer[total] += 1
        vector[S] += 1
    Z = sum(v * v for v in integer.values())
    V = sum(v * v for v in vector.values())
    require(V <= r**n * Z, "energy", n, r, p)
    return dict(n=n, r=r, p=p, tuples=p**(n*r), integer_energy=Z, digit_energy=V)


def check_integer_block(r, p):
    w = (p - 1) // (2 * r)
    boxes = {}
    for x in range(p):
        v = tuple(pow(x, j, p) for j in range(1, r + 1))
        corner = tuple(t - t % (w + 1) for t in v)
        boxes.setdefault(corner, {})[x] = tuple(t - a for t, a in zip(v, corner))
    ell = max(boxes, key=lambda a: len(boxes[a]))
    I = boxes[ell]
    m = len(I)
    require(m > 1, "box", p)
    q = tuple((r + 1) * w - (r - 2) * a for a in ell)

    def decode(v):
        return sum(t * p**j for j, t in enumerate(v))

    plus = {x: decode([w + t for t in d]) for x, d in I.items()}
    minus = {x: decode([2 * w - t for t in d]) for x, d in I.items()}
    B = sorted(set(plus.values()) | set(minus.values()))
    require(4 * r * min(B) >= p**r and r * max(B) <= p**r, "range", p)
    targets = set()
    for z in I:
        for xs in it.combinations_with_replacement([x for x in I if x != z], r - 1):
            t = minus[z] + sum(plus[x] for x in xs)
            P = tuple((t // p**j - a) % p for j, a in enumerate(q))
            expected = tuple((sum(pow(x, j, p) for x in xs) - pow(z, j, p)) % p
                             for j in range(1, r + 1))
            require(P == expected and t < p**r, "shift", p, z, xs)
            targets.add(t)
    require(len(targets) == m * comb(m + r - 3, r - 1), "integer target count", r, p)
    counts = Counter()
    for xs in it.combinations_with_replacement(B, r):
        weight = factorial(r) // prod(factorial(k) for k in Counter(xs).values())
        counts[sum(xs)] += weight
    E = sum(a * a for a in counts.values())
    require(sum(counts.values()) == len(B)**r, "block multiset weights", p)
    require(E <= 2**(2*r) * factorial(r) * p**r, "block energy", p)
    return dict(p=p, r=r, m=m, corner=ell, size=len(B), energy=E, targets=len(targets))


def check_degree(r, p):
    """No numerator-denominator pair of degree below r^2 fits the sampled last digit."""
    from random import Random
    rng = Random(2317 + r)
    d = r*r - 1
    exps = [e for e in it.product(range(d + 1), repeat=r) if sum(e) <= d]
    count = 2 * len(exps)
    sample_size = 2 * count

    def rows():
        for _ in range(sample_size):
            z = rng.randrange(p)
            xs = [(z + rng.randrange(1, p)) % p for _ in range(r - 1)]
            P = [(sum(pow(x, j, p) for x in xs) - pow(z, j, p)) % p
                 for j in range(1, r + 1)]
            mon = [prod(pow(t, j, p) for t, j in zip(P, e)) % p for e in exps]
            # Solve N(P) = -z^r Q(P) on the sample.
            yield mon + [pow(z, r, p) * u for u in mon]

    rank = rank_mod(rows(), p)
    require(rank == count, "short rational coordinate", r, p, count, rank)
    return dict(p=p, r=r, degree=d, rows=sample_size, columns=count, rank=rank)


def check_series(r, p, exhaustive):
    """Check the converse in R = F_p[T]/T^(r+1), varying the common positive curve."""
    one = (1,) + (0,) * r
    T = (0, 1) + (0,) * (r - 1)

    def mul(a, b):
        return tuple(sum(a[j] * b[i-j] for j in range(i + 1)) % p for i in range(r + 1))

    def add(a, b, k=1):
        return tuple((x + k * y) % p for x, y in zip(a, b))

    def powers(a):
        result = [one]
        for _ in range(r):
            result.append(mul(result[-1], a))
        return result

    def log_one(a):
        out = (0,) * (r + 1)
        for k, v in enumerate(powers(a)[1:], 1):
            out = add(out, v, (-1)**(k-1) * pow(k, -1, p))
        return out

    def exp(a):
        out = one
        for k, v in enumerate(powers(a)[1:], 1):
            out = add(out, v, pow(factorial(k), -1, p))
        return out

    def scale(a, k):
        return tuple(x * k % p for x in a)

    def family():
        if exhaustive:
            yield from it.product(range(p), repeat=r-1)
        else:
            yield (0,) * (r-1)
            yield (1,) * (r-1)
            yield tuple(range(2, r + 1))

    zero = (0,) * (r + 1)
    negative = [scale(log_one(scale(T, t)), -1) for t in range(p)]
    checked = good = curves = 0
    for coeff in family():
        U = (0, 1) + coeff
        U_powers = powers(U)

        def top(a):
            # Express in the triangular basis 1,U,...,U^r.
            for j in range(r):
                a = add(a, U_powers[j], -a[j])
            return a[r]

        curves += 1
        positive = [log_one(scale(U, u)) for u in range(p)]
        for c in range(p):
            # L = U / (1 - cU). Check the asserted translation identity.
            L = zero
            for k in range(1, r + 1):
                L = add(L, U_powers[k], pow(c, k-1, p))
            for s in range(p):
                require(log_one(scale(L, s)) == add(positive[(s-c) % p], positive[-c], -1),
                        "translated curve", r, p, coeff, c, s)

        targets = set()
        for xs in it.combinations_with_replacement(range(p), r-1):
            Y = zero
            expected = one
            for x in xs:
                Y = add(Y, positive[x])
                expected = mul(expected, add(one, U, x))
            for t in range(p):
                P = add(Y, negative[t])
                E = exp(P)
                require(mul(E, add(one, T, t)) == expected, "factorization", P, t, xs)
                num, den = top(E), top(mul(T, E))
                require((num + t * den) % p == 0, "pencil", P, t)
                checked += 1
                if den:
                    require(-num * pow(den, -1, p) % p == t, "inverse", P, t)
                    require(P not in targets, "ordered multiset", P, t, xs)
                    targets.add(P)
                    good += 1
        require(targets, "no regular examples", U)
    return dict(p=p, r=r, exhaustive=exhaustive, common_curves=curves,
                multisets_checked=checked, recovered=good)


def main():
    moments = [check_moments(r, p) for r, p in
               [(2, 3), (2, 13), (3, 5), (3, 13), (4, 5), (4, 11), (5, 7), (6, 7)]]
    grids = [check_grid(n, r, p, s)
             for n in (1, 2, 3) for r in (2, 3, 4, 5)
             for p in (next(q for q in (3, 5, 7) if q > r), 11) for s in (False, True)]
    carries = [check_carries(n, r, p) for n, r, p in
               [(3, 2, 3), (2, 3, 5), (2, 4, 5), (1, 5, 7)]]
    blocks = [check_integer_block(r, p) for r, p in
              [(2, 5), (2, 101), (3, 19), (3, 1009), (4, 1009), (4, 10007), (5, 10007)]]
    degrees = [check_degree(2, 17), check_degree(3, 41)]
    series = [check_series(r, p, full) for r, p, full in
              [(2, 5, True), (3, 5, True), (4, 5, True), (5, 7, False), (6, 7, False)]]
    summary = dict(series_checked=sum(a['multisets_checked'] for a in series),
                   series_recovered=sum(a['recovered'] for a in series),
                   block_targets=sum(a['targets'] for a in blocks),
                   moment_tuples=sum(a["tuples"] for a in moments),
                   recovered_targets=sum(a["targets"] for a in moments),
                   grids=len(grids), grid_equations=sum(a["rows"] for a in grids),
                   carry_tuples=sum(a["tuples"] for a in carries))
    print(json.dumps(dict(summary=summary, moments=moments, grids=grids, carries=carries,
                         blocks=blocks, degrees=degrees, series=series),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
