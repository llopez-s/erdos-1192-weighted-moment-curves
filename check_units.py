"""Exact finite checks for A finite density equality and products of truncated units.

Run with Python 3.10+ without -O. No third-party modules required.
The output is deterministic and independent of the mathematical proof.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, factorial, isqrt, prod
import json


def supports(r, k, previous=(0,)):
    """The j-th positive position is at most r*(j-1)+1."""
    if len(previous) == k + 1:
        yield previous
        return
    for i in range(previous[-1] + 1, r * (len(previous) - 1) + 2):
        yield from supports(r, k, previous + (i,))


def equality_tests(sets, r, k, current):
    n = r*k
    full = (1 << (n+1)) - 1
    assert current.bit_count() == (r-1)*k+1
    cuts = [t for t in range(1, n+1)
            if r*((current & ((2 << t)-1)).bit_count()-1) == (r-1)*t]
    assert cuts[-1] == n and cuts[0] % r == 0
    b = cuts[0] // r
    count = 0
    for selection in range(1, 1 << (r-1)):
        mask = 1
        for slot, s in enumerate(sets):
            if selection & (1 << slot):
                nxt = mask
                for a in s[1:]:
                    nxt |= mask << a
                mask = nxt & full
        for t in range(1, n+1):
            delta = r*((mask & ((2 << t)-1)).bit_count()-1)-selection.bit_count()*t
            assert delta >= 0 and (delta == 0) == (t in cuts)
        count += 1
    for x, y in zip([0]+cuts, cuts):
        assert y-x >= r*b
        if y-x == r*b:
            for s in sets:
                assert [v-x for v in s if x < v <= y] == list(range(1, b+1))
    return b, count


def free_size(r, k):
    """Exhaust even supports with no terminal cardinality imposed."""
    n = r*k
    supports_all = [2*x+1 for x in range(1 << n)
                    if all(r*(x & ((1 << t)-1)).bit_count() >= t
                           for t in range(1, n+1))]
    total = hits = 0
    allowed = (2 << n)-1
    for group in combinations_with_replacement(supports_all, r-1):
        total += 1
        masks = 1
        if any(s.bit_count() > (r-1)*k+1 for s in group):
            continue
        sets = [tuple(j for j in range(n+1) if s >> j & 1) for s in group]
        for s in sets:
            nxt = masks
            for j in s[1:]:
                nxt |= masks << j
            masks = nxt & allowed
            if masks.bit_count() > (r-1)*k+1:
                break
        else:
            assert all(len(s) == k+1 for s in sets)
            equality_tests(sets, r, k, masks)
            hits += 1
    return dict(r=r, k=k, supports=len(supports_all), families=total, equalities=hits)


def magic(r, b):
    """Degree matrices, counted one row at a time."""
    from functools import lru_cache

    def rows(total, caps):
        if len(caps) == 1:
            if total <= caps[0]:
                yield (total,)
            return
        for x in range(min(caps[0], total)+1):
            for rest in rows(total-x, caps[1:]):
                yield (x,) + rest

    @lru_cache(None)
    def fill(caps):
        if sum(caps) == b:
            return 1
        return sum(fill(tuple(sorted(a-x for a, x in zip(caps, row))))
                   for row in rows(b, caps))

    return fill((b,)*r)


def prefix_test(r, k):
    n = r * k
    full = (1 << (n + 1)) - 1
    threshold = (r - 1) * k + 1  # including zero
    inputs = list(supports(r, k))
    assert len(inputs) == comb(n, k) // (n - k + 1)
    first, asym = Counter(), 0
    families = partial_sums = 0

    def visit(indices, current):
        nonlocal families, asym, partial_sums
        left = r - 1 - len(indices)
        start = indices[-1] if indices else 0
        if current.bit_count() > threshold:
            # Adding a set containing 0 cannot remove any sum.
            families += comb(len(inputs) - start + left - 1, left)
            return
        if left:
            for j in range(start, len(inputs)):
                result = current
                for a in inputs[j][1:]:
                    result |= current << a
                visit(indices + (j,), result & full)
            return
        families += 1
        assert current.bit_count() == threshold
        sets = [inputs[j] for j in indices]
        b, tested = equality_tests(sets, r, k, current)
        partial_sums += tested
        first[b] += 1
        asym += len(set(sets)) > 1

    visit((), 1)
    assert families == comb(len(inputs) + r - 2, r - 1)
    return dict(r=r, k=k, supports=len(inputs), families=families,
                first=dict(sorted(first.items())), asymmetric=asym, partial_sums=partial_sums)


def ceildiv(a, b):
    return -((-a) // b)


def induction_test(max_r, max_i, max_l):
    cases = prefix = tail = 0
    for r in range(3, max_r + 1):
        m = r - 2
        for d in (0, 1):  # ordinary X or reflected X
            for i in range(1-d, max_i+1):
                for h in range(1, (r-1)*(i+d)):
                    H = h - (r-1)*d
                    u = r*i - H
                    e = max(d, h-i)
                    J = r*e // (r-1)
                    assert u > i and J <= h
                    for l in range(1, max_l+1):
                        cases += 1
                        k = l + i + d
                        L = r*l + J
                        assert u+L <= r*k
                        assert ceildiv((r-1)*L, r) == (r-1)*l+e
                        B = H + m*h - (1-d)*m
                        assert B >= 0
                        assert min(u, ceildiv((r-1)*u+B, r)) == (r-1)*(k-l)-e

                        def companions(t):
                            ordinary = min(t, k, ceildiv(t+h, r))
                            special = min(t, k-1, ceildiv(t+h-m, r))
                            return (m-1+d)*ordinary + (1-d)*special

                        for t in range(1, u+1):
                            prefix += 1
                            total = min(t, k-d, ceildiv(t+H, r)) + companions(t)
                            assert r * total >= min(r*t, (r-1)*t + B)
                        for s in range(1, L+1):
                            tail += 1
                            total = min(l, ceildiv(s, r)) + companions(s-1)
                            assert r*total >= (r-1)*s
                            if s > r*l:
                                j = s-r*l
                                z = ceildiv((r-1)*j, r)
                                a = (z-d) // m
                                assert a <= i+d-1
                                assert j-1+h >= r*a
                                if m-1+d:
                                    assert j-1+h > r*a
                                assert m*a + m-1+d >= z
    return dict(max_r=max_r, max_i=max_i, max_l=max_l,
                cases=cases, prefix=prefix, tail=tail)


def mul(a, b, q):
    out = list(a)
    for i, v in enumerate(b):
        if v:
            out[i] += v
            for j in range(len(out)-i-1):
                out[i+1+j] += v*a[j]
    return tuple(c % q for c in out)


def inv(a, q):
    out = []
    for i, v in enumerate(a):
        out.append((-v - sum(a[j]*out[i-1-j] for j in range(i))) % q)
    assert not any(mul(a, out, q))
    return tuple(out)


def convolve(distribution, values, q):
    out = Counter()
    for a, times in distribution.items():
        for b in values:
            out[mul(a, b, q)] += times
    return out


def rank(rows, q):
    pivots = {}
    for row in rows:
        a = list(row)
        for i in range(len(a)):
            x = a[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = [v*pow(x, -1, q) % q for v in a]
                break
            a = [(s-x*t) % q for s, t in zip(a, pivots[i])]
    return len(pivots)


def jet_example(q, r, k):
    n = r*k
    zero = (0,)*n
    points = [tuple(c if j == 0 else 0 for c in values for j in range(r))
              for values in product(range(q), repeat=k)]
    assert zero in points
    counts = Counter({zero: 1})
    for _ in range(r-1):
        counts = convolve(counts, points, q)
    W = rank(counts, q) + 1
    assert W == (r-1)*k+1
    assert len(counts) <= comb(q+r-2, r-1)*q**((k-1)*(r-1))
    dist = convolve(counts, points, q)
    assert sum(dist.values()) == q**n
    energy = sum(x*x for x in dist.values())
    del dist
    # Compare against a separate enumeration of the constant tuples.
    expected = 0
    for const in combinations_with_replacement(range(q), r):
        perms = factorial(r) // prod(factorial(f) for f in Counter(const).values())
        expected += perms**2 * q**((k-1)*(2*r-len(set(const))))
    assert expected == energy
    mixed = convolve(counts, [inv(a, q) for a in points], q)
    assert sum(mixed.values()) == q**n
    lower = r*comb(q, r)*q**((k-1)*r)
    assert lower <= len(mixed) <= q**k*len(counts)
    return dict(q=q, r=r, k=k, size=q**n, energy=energy,
                strict=energy < q**(n+1), span=W, positive=len(counts),
                covered=len(mixed), generic=lower)


def standard(q, r, b):
    """Polynomial model including differently translated input spaces."""
    n = r*b
    points = [f + (0,)*(n-b) for f in product(range(q), repeat=b)]
    # Translate by reciprocals of elements of the same model so that
    # every factor is an affine space containing 1.
    dist = Counter({(0,)*n: 1})
    base = dist
    for j in range(1, r):
        w = inv(points[j % len(points)], q)
        translated = [mul(w, f, q) for f in points]
        assert (0,)*n in translated and rank(translated, q) == b
        dist = convolve(dist, translated, q)
        base = convolve(base, points, q)
        assert Counter(dist.values()) == Counter(base.values())
        assert rank(dist, q) == j*b
        if j == 2:
            pair_energy = sum(a*a for a in base.values())
            assert pair_energy == (b+1)*q**(2*b)-b*q**(2*b-1)
    possible = len(base)
    assert possible <= comb(q**b+r-2, r-1)
    # The last b high coefficients are independent choices in X.
    assert len({a[:(r-1)*b] for a in base}) == possible
    final = convolve(base, points, q)
    energy = sum(a*a for a in final.values())
    assert energy >= pair_energy**(r//2)*q**(b*(r % 2))
    H = magic(r, b)
    assert (q-comb(r, 2)**2)*H*q**(n-1) <= energy <= H*q**n
    generic = 0
    inverse = [inv(a, q) for a in points]
    covered = convolve(base, inverse, q)
    for count in covered.values():
        generic += count == factorial(r-1)
    assert possible*q**b - q**(n-1) <= len(covered) <= possible*q**b
    return dict(q=q, r=r, b=b, size=q**n, energy=energy,
                strict=energy < q**(n+1), positive=possible, degree_matrices=H,
                multiset_bound=comb(q**b+r-2, r-1),
                mixed=len(covered), multiplicity_factorial=generic)


def equal_blocks(q, r, b, intervals):
    """Full convolution in the examples with two or three intervals."""
    u = r*b
    n = intervals*u
    low = [c+(0,)*(u-b) for c in product(range(q), repeat=b)]
    model = list(product(low, repeat=intervals))
    points = [sum(v, ()) for v in model]
    dist = Counter({(0,)*n: 1})
    for j in range(1, r):
        dist = convolve(dist, points, q)
        assert rank(dist, q) == j*intervals*b
    positive = len(dist)
    final = convolve(dist, points, q)
    energy = sum(a*a for a in final.values())
    assert sum(final.values()) == q**n
    del final
    result = dict(q=q, r=r, b=b, intervals=intervals, size=q**n,
                  energy=energy, strict=energy < q**(n+1), positive=positive)
    if intervals == 3:
        # Only the other hypotheses are imposed. The strict one must fail.
        assert energy >= q**(n+(r-3)*b+1)
        return result
    assert intervals == 2
    coverage = convolve(dist, [inv(a, q) for a in points], q)
    assert sum(coverage.values()) == q**n
    low_pos = len({a[:u] for a in dist})
    low_mixed = Counter(a[:u] for a in coverage)
    full_lifts = sum(v == q**u for v in low_mixed.values())
    assert len(coverage) <= q**u*low_pos*q**b
    assert full_lifts >= low_pos*q**b - 3*q**(u-1) - 2*q**u//(q-1)
    result.update(mixed=len(coverage), low_positive=low_pos,
                  low_mixed=len(low_mixed), full_lifts=full_lifts)
    return result


def lift_example(q, r, b):
    """Count low targets with a full-rank high map for the inverse model."""
    u = r*b
    low = [f + (0,)*(u-b) for f in product(range(q), repeat=b)]
    inverses = {f: inv(f, q) for f in low}
    high_columns = {}
    for f, g in inverses.items():
        high_columns[f] = [(0,)*j + (1,) + g[:u-1-j] for j in range(b)]
    generators = list(combinations_with_replacement(low, r-1))
    positive = set()
    full = set()
    mixed = set()
    checked = 0
    for group in generators:
        f = (0,)*u
        columns = []
        for v in group:
            f = mul(f, v, q)
            columns += high_columns[v]
        positive.add(f)
        for denominator in low:
            y = mul(f, inverses[denominator], q)
            mixed.add(y)
            if y not in full:
                checked += 1
                # The derivative, divided by the unit output, sends the
                # high variations to their signed sum divided by each f.
                # Negating all columns of the denominator preserves rank.
                if rank(columns + high_columns[denominator], q) == u:
                    full.add(y)
    assert len(full) >= len(positive)*q**b - 3*q**(u-1) - 2*q**u//(q-1)
    assert len(mixed) <= len(positive)*q**b
    return dict(q=q, r=r, b=b, size=q**u, positive=len(positive),
                mixed=len(mixed), full_lifts=len(full), ranks=checked)


def factor_types(n, b, last=(1, 1)):
    """Sorted (degree, multiplicity) for distinct irreducible factors."""
    if not n:
        yield ()
        return
    for degree in range(last[0], min(b, n)+1):
        for power in range(1, n//degree+1):
            item = degree, power
            if item >= last:
                for rest in factor_types(n-degree*power, b, item):
                    yield (item,) + rest


def distributions(kind, r, b):
    """Enumerate exponent allocations. Track just the lcm for each list."""
    caps = [b]*r
    peaks = []

    def step(i):
        if i == len(kind):
            assert not any(caps)
            yield tuple(peaks)
            return
        degree, power = kind[i]

        def fill(j, remaining, peak):
            if j == r:
                if not remaining:
                    peaks.append(peak)
                    yield from step(i+1)
                    peaks.pop()
                return
            for amount in range(min(caps[j]//degree, remaining)+1):
                caps[j] -= amount*degree
                yield from fill(j+1, remaining-amount, max(peak, amount))
                caps[j] += amount*degree
        yield from fill(0, power, 0)
    return Counter(step(0))


def by_factorization(q, r, b):
    """Exact counts for one and two intervals via monic factorization patterns.

    With the monic product fixed, the rank of the high-output difference
    for two ordered factorizations is the degree of the lcm of all 2r
    monic factors. Divide through by the product. Each of the resulting
    spaces consists of proper fractions with denominator dividing one
    factor. Their sum consists of all proper fractions with denominator
    dividing the lcm, by partial fraction expansion at prime powers.
    """
    assert b <= 3 and q >= 2 and all(q % d for d in range(2, 1+isqrt(q)))
    primes = {1: q, 2: (q*q-q)//2, 3: (q**3-q)//3}
    u = r*b
    single = double = products = ordered = 0
    for kind in factor_types(u, b):
        counts = Counter(d for d, e in kind)
        if any(c > primes[d] for d, c in counts.items()):
            continue
        choices = prod(comb(primes[d], c)*factorial(c) for d, c in counts.items())
        choices //= prod(factorial(c) for c in Counter(kind).values())
        lists = distributions(kind, r, b)
        count = sum(lists.values())
        if not count:
            continue
        ordered += choices*count
        products += choices
        single += choices*count**2
        for a, times in lists.items():
            for z, mult in lists.items():
                rank_value = sum(d*max(v, w) for (d, _), v, w in zip(kind, a, z))
                double += choices*times*mult*q**(2*u-rank_value)
    assert ordered == q**u
    H = magic(r, b)
    assert (q-comb(r, 2)**2)*H*q**(u-1) <= single <= H*q**u
    assert double >= single*q**u
    return dict(q=q, r=r, b=b, products=products, single=single,
                double=double, double_size=q**(2*u), double_strict=double < q**(2*u+1))


def run():
    assert __debug__, "Run without -O."
    prefixes = [prefix_test(r, k) for r, kmax in
                [(3, 6), (4, 4), (5, 3), (6, 3)] + [(r, 2) for r in range(7, 12)]
                for k in range(1, kmax+1)]
    jets = [jet_example(q, r, k) for q, r, k in
            [(2, 3, 1), (7, 3, 1), (13, 3, 1), (31, 4, 1),
             (2, 3, 2), (3, 3, 2), (5, 3, 2), (7, 3, 2), (3, 4, 2)]]
    models = [standard(q, r, b) for q, r, b in
              [(2, 3, 2), (3, 3, 2), (5, 3, 2), (7, 3, 2),
               (2, 3, 3), (3, 3, 3), (2, 3, 4), (3, 4, 2), (2, 5, 2)]]
    free = [free_size(r, k) for r, k in [(3, 2), (3, 3), (4, 2), (5, 1)]]
    blocks = [equal_blocks(q, r, b, intervals) for q, r, b, intervals in
              [(2, 3, 2, 2), (3, 3, 2, 2), (2, 4, 2, 2), (2, 3, 3, 2),
               (2, 3, 1, 3), (3, 3, 1, 3), (2, 4, 1, 3), (2, 3, 2, 3)]]
    lifts = [lift_example(q, r, b) for q, r, b in
             [(2, 3, 2), (3, 3, 2), (5, 3, 2), (7, 3, 2), (2, 4, 2), (2, 3, 3)]]
    for small, direct in zip([lifts[i] for i in (0, 1, 4, 5)], blocks):
        assert small["mixed"] == direct["low_mixed"]
        assert small["positive"] == direct["low_positive"]
        assert small["full_lifts"] <= direct["full_lifts"]
    patterns = [by_factorization(q, r, b) for q, r, b in
                [(2, 3, 2), (3, 3, 2), (2, 4, 2), (2, 3, 3),
                 (17, 3, 1), (1009, 3, 2), (1000003, 3, 3),
                 (1000003, 4, 2)]]
    for pattern, direct in zip(patterns, blocks[:4]):
        assert pattern["double"] == direct["energy"]
        assert by_factorization(direct["q"], direct["r"]-1,
                                direct["b"])["products"] == direct["low_positive"]
    for row in models:
        if row["b"] <= 3:
            assert by_factorization(row["q"], row["r"], row["b"])["single"] == row["energy"]
    assert all(t["double_strict"] for t in patterns[4:])
    return dict(patterns=patterns, prefixes=prefixes, families=sum(row["families"] for row in prefixes),
                partial_sums=sum(row["partial_sums"] for row in prefixes),
                free=free, blocks=blocks, lifts=lifts,
                induction=induction_test(16, 10, 3), jets=jets, models=models)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print(json.dumps(run(), indent=2))
