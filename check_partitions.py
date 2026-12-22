"""Finite checks for Partitions, repeated summands and the mean square
of an additive basis. Python 3.10+ standard library, no external data.

All inequalities below are checked with integers or rational numbers.
For the Fourier moments we compute the constant coefficient by convolution.
This is a finite regression, not part of the proof.
"""
from array import array
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import factorial, prod, isqrt
import json
import random

def plus(a, b):
    return [x+y for x, y in zip(a, b, strict=True)]

def scale(a, k):
    return [k*x for x in a]

def ref(a):
    return a[:1] + a[:0:-1]

def conv(a, b):
    m = len(a)
    out = [0]*m
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[(i+j) % m] += x*y
    return out

def fold(rows):
    x = rows[0]
    for y in rows[1:]:
        x = conv(x, y)
    return x

def coeff(a, r):
    return fold([a]*r)[0]

def sq(a):
    return sum(x*x for x in a)

def energy(a, r):
    return sq(fold([a]*r))

def diff(a):
    return conv(a, ref(a))

def make_parts(total, sizes, gen):
    """Split integer units in random orders, allowing overlapping supports."""
    left = list(total)
    for k in sizes:
        part = [0]*len(left)
        ix = list(range(len(left)))
        gen.shuffle(ix)
        for i in ix:
            t = min(left[i], k)
            left[i] -= t
            part[i] += t
            k -= t
        assert k == 0
        yield part

def weighted(m, r, gen, report):
    # Common denominator for the first input and all its submeasures.
    M = 2**18
    base = [gen.randrange(1, 200) for _ in range(m)]
    mu = [M*x//sum(base) for x in base]
    mu[0] += M - sum(mu)
    other = [[gen.randrange(6) for _ in range(m)] for _ in range(r-1)]
    for h in other:
        h[0] += 1
    rho = fold(other)
    den = sum(rho)
    Kpower = prod(Fraction(energy(a, r), sum(a)**(2*r))
                  for a in [mu]+other)
    E = energy(mu, r)
    F = diff(mu)   # numerator, denominator M^2
    assert coeff(F, r) == E
    total_v = [0]*m
    lhs = Fraction()
    rhs = Fraction()
    aggregate = Fraction()
    # Powers of two give an exact common denominator M^4 for every v_j.
    for j in range(5):
        h = 2**j
        exponents = [gen.randint(h, min(2*h-1, 18))
                     for _ in range(2 if j == 0 else gen.randint(2, 6))]
        sizes = []
        for e in exponents:
            if sum(sizes)+M//(2**e) <= M:
                sizes.append(M//(2**e))
        if not sizes:
            continue
        parts = list(make_parts(mu, sizes, gen))
        v = [0]*m
        u = [0]*m
        P = Fraction()
        volume = 0
        for a in parts:
            W = sum(a)
            assert W*(2**(2*h)) > M >= W*(2**h)
            z = diff(a)
            u = plus(u, z)
            v = plus(v, scale(conv(z, z), (M//W)**2))
            # The grouping of the other r-1 inputs can depend on a.
            rows = [[0]*m for _ in range(3)]
            for i, x in enumerate(rho):
                k = gen.randrange(4)
                if k < 3:
                    rows[k][i] = x
            for b in rows:
                if not sum(b):
                    continue
                sums = [fold([ref(row) if sign else row
                              for sign, row in zip(signs, [a, a, b])])
                        for signs in product(range(2), repeat=3)]
                norm = sq(sums[0])
                assert all(sq(s) == norm for s in sums)
                # Select the best outcome and its highest-mass locations.
                count = gen.randint(1, m)
                hit = max(sum(sorted(s, reverse=True)[:count]) for s in sums)
                p = Fraction(hit, M*W*den)
                assert hit*hit <= count*norm
                lhs += p*p/count
                rhs += Fraction(norm, (M*W*den)**2)
                P += p
                volume += count
                report["prediction_cells"] += 1
                report["sign_checks"] += len(sums)
        if volume:
            aggregate += P*P/volume
        assert all(x <= y for x, y in zip(u, F))
        a1 = coeff(v, r)
        a2 = conv(fold([v]*(r-1)), u)[0] * M**2
        a3 = conv(fold([v]*(r-1)), F)[0] * M**2
        assert a1 <= a2 <= a3
        assert sum(energy(a, r) for a in parts) <= E
        if r % 2 == 0:
            assert coeff(v, r//2) <= (2**h)**(3*r-2)*E
        total_v = plus(total_v, v)
        report["bands"] += 1
    assert coeff(total_v, r) <= 6**r*E*M**(2*r)
    exact = Fraction(conv(total_v, diff(rho))[0], M**4*den**2)
    assert aggregate <= lhs <= rhs <= exact
    assert exact**r <= 6**r*Kpower
    report["families"] += 1

def variable(n, r, gen, report):
    # Unnormalized indicator functions. Cells choose both the position
    # to repeat and all signs. All sums use ordinary integers.
    A = sorted(gen.sample(range(3*n), n))
    E = sum(v*v for v in Counter(sum(t) for t in product(A, repeat=r)).values())
    lhs = Fraction()
    for M in (2, 4, 16, 256):
        if M > n:
            break
        grids = []
        for i in range(r):
            perm = gen.sample(A, n)
            size = max(1, n//M)
            groups = [perm[t:t+size] for t in range(0, n, size)]
            grids.append(groups[:min(len(groups), 4)])
        for C in product(*grids):
            best = None
            for i in range(r):
                if not n < len(C[i])*M*M <= n*M:
                    continue
                for signs in product((1, -1), repeat=r+1):
                    vals = {0}
                    for B, sign in zip(C+(C[i],), signs):
                        vals = {x+sign*y for x in vals for y in B}
                    t = (len(vals), i, signs)
                    if best is None or t < best:
                        best = t
                    report["signed_sumsets"] += 1
            if best is not None:
                lhs += Fraction(prod(map(len, C))**2, best[0])
                report["variable_cells"] += 1
    assert lhs <= 6*r*E
    report["integer_families"] += 1

def lift(roles, m, p):
    r = len(roles)
    assert p > r*m and all(p%d for d in range(2, isqrt(p)+1))
    inv = pow(m, -1, p)
    out = []
    for i, row in enumerate(roles):
        assert len(row) == m
        new = []
        for k, point in enumerate(row):
            t = i*m + k
            col = [pow(t, j, p) for j in range(r)]
            for v in range(p):
                new.append(tuple(x+m*((v*d-x)*inv % p)
                                 for x, d in zip(point, col)))
        assert len(set(new)) == m*p
        out.append(new)
    return out

def enc(point, m):
    z = 0
    for x in reversed(point):
        z = z*m+x
    return z

def group_sum(points, m):
    return tuple(sum(col) % m for col in zip(*points))

def group_energy(points, m, r):
    freq = array("I", [0])*(m**r)
    integers = array("I", [0])*(r*m**r)
    values = [enc(a, m) for a in points]
    for t in combinations_with_replacement(range(len(points)), r):
        mult = factorial(r)//prod(factorial(k) for k in Counter(t).values())
        bucket = enc(group_sum([points[j] for j in t], m), m)
        freq[bucket] += mult
        integers[sum(values[j] for j in t)] += mult
    assert sum(freq) == sum(integers) == len(points)**r
    Eg, Ei = sq(freq), sq(integers)
    assert Ei <= r**r*Eg and Eg <= (2*r+3)**r*Ei
    return Eg

def lifted_energy(row, m, p, r):
    # Only invoked at the small parent stage.
    tab = {}
    for t in product(range(m), repeat=r):
        k = group_sum([row[j] for j in t], m)
        tab.setdefault(k, []).append(set(t))
    return sum(p**(2*r-min(r, len(s | t)))
               for vals in tab.values() for s in vals for t in vals)

def partition(row, moduli, N):
    t = next(i for i, k in enumerate(moduli) if k >= N)
    old, new, m = moduli[t-1], moduli[t], moduli[-1]
    L = new//N
    p = new//old
    width = m//new
    parts = []
    for prefix in range(old):
        for a in range(0, p, L):
            lo = (p*prefix+a)*width
            hi = (p*prefix+min(p, a+L))*width
            parts.append(row[lo:hi])
    assert [x for part in parts for x in part] == row
    assert len(parts) <= 3*N and max(map(len, parts))*N <= m
    return parts

def test_class(C, i, signs, m, N, r):
    vals = {(0,)*r}
    cells = C+[C[i]]
    for A, sign in zip(cells, signs):
        vals = {tuple((x+sign*y) % m for x, y in zip(v, b))
                for v in vals for b in A}
    assert len(vals)*N**r <= 2*m**r
    # A second computation uses integer sumsets as bit sets.
    bits = 1
    for A, sign in zip(cells, signs):
        steps = [sign*enc(b, m) for b in A]
        shift = min(steps)
        out = 0
        for step in steps:
            out |= bits << (step-shift)
        bits = out
    assert bits.bit_count() <= (2*r+3)**r * len(vals)

def construction(r, primes, gen, report):
    m = 1
    roles = [[(0,)*r] for _ in range(r)]
    moduli = [1]
    for p in primes:
        nxt = lift(roles, m, p)
        for old, new in zip(roles, nxt):
            Eg = group_energy(new, m*p, r)
            assert lifted_energy(old, m, p, r) == Eg
            Eold = group_energy(old, m, r)
            assert Eg >= p**r*(Eold+(r**(r-1)-1)*m**r)
            report["lifted_energies"] += 1
            report["energy_comparisons"] += 2
        roles, m = nxt, m*p
        moduli.append(m)
    Q = m**r
    seen = bytearray(Q)
    offsets = {sum(x*m**(j+1) for j, x in enumerate(t))
               for t in product(range(r), repeat=r)}
    for t in product(*roles):
        y = enc(group_sum(t, m), m)
        assert not seen[y]
        seen[y] = 1
        h = sum(enc(x, m) for x in t)-y
        assert h in offsets and 0 <= h <= 2*(r-1)*Q
    assert all(seen)
    report["mixed_targets"] += Q
    for N in range(2, m+1):
        grid = [partition(row, moduli, N) for row in roles]
        for j in range(3):
            C = [gen.choice(gen.choice(grid)) for _ in range(r)]
            test_class(C, gen.randrange(r), gen.choices((-1, 1), k=r+1), m, N, r)
            report["sampled_classes"] += 1
        report["partition_scales"] += 1
    if Q <= 2000:
        X = (8*r+8)*Q
        b = X//(2*r)
        D = {enc(x, m) for row in roles for x in row}
        shifts = {0} | {k*Q-h for k in range(2*X//Q+1)
                         for h in offsets if k*Q >= h}
        A = {b+x+y for x in D for y in shifts}
        assert 4*r*min(A) >= X and max(A) <= 3*X
        bits = 1
        for _ in range(r):
            out = 0
            for a in A:
                out |= bits << a
            bits = out
        assert ((bits >> X) & ((1 << X)-1)) == (1 << X)-1
        report["integer_targets"] += X

def full_block(r, X, primes, report):
    # Independently follow the choices all the way from X to r-tuples.
    m = 1
    roles = [[(0,)*r] for _ in range(r)]
    for p in primes:
        roles = lift(roles, m, p)
        m *= p
    Q = m**r
    assert (8*r+8)*Q <= X
    b = X//(2*r)
    D = {enc(x, m) for row in roles for x in row}
    offsets = {sum(x*m**(j+1) for j, x in enumerate(t))
               for t in product(range(r), repeat=r)}
    shifts = {0} | {k*Q-h for k in range(2*X//Q+1)
                     for h in offsets if k*Q >= h}
    A = {b+x+y for x in D for y in shifts}
    assert 4*r*min(A) >= X and max(A) <= 3*X
    inverse = [None]*Q
    for t in product(*roles):
        y = enc(group_sum(t, m), m)
        assert inverse[y] is None
        first, *others = [enc(a, m) for a in t]
        h = first+sum(others)-y
        assert h in offsets and all(b+a in A for a in others)
        inverse[y] = (b+first-h, (r-1)*b+sum(others))
    for z in range(X, 2*X):
        k, y = divmod(z-r*b, Q)
        first, rest = inverse[y]
        first += k*Q
        assert first in A and first+rest == z
    report["recursive_blocks"] += 1
    report["recursive_targets"] += X
    report["recursive_lifts"] += len(primes)

def choose_modulus(r, X, report, full=False):
    primes = []
    # At depth j, T_j = (X/(8*r+8)/(4*r)**(r*(2**j-1)))**(1/(r*2**j)).
    # Integer powers test every comparison exactly, including endpoints.
    def step(k):
        a = (8*r+8)*(4*r)**(r*(k-1))
        d = r*k
        def size(m):
            return a*m**d
        if X <= size(4*r):
            m = 1
        else:
            old = step(2*k)
            lo, hi = 1, 2
            while size(2*hi*old) <= X:
                lo, hi = hi, 2*hi
            while hi-lo > 1:
                t = (lo+hi)//2
                if size(2*t*old) <= X:
                    lo = t
                else:
                    hi = t
            p = hi
            while any(not p%u for u in range(2, isqrt(p)+1)):
                p += 1
            assert size(p*old) <= X < size(2*p*old)
            assert r*old < p <= (4*r)**3*old
            m = p*old
            primes.append(p)
            report["prime_steps"] += 1
        assert size(m) <= X <= size(4*r*m)
        return m
    m = step(1)
    Q = m**r
    assert (8*r+8)*Q <= X <= (8*r+8)*(4*r)**r*Q
    if full:
        assert prod(primes) == m
        full_block(r, X, primes, report)
    report["prime_targets"] += 1

def example():
    # A constant of one fails in the Fourier lemma for r=2.
    mu = [Fraction(1, 2), Fraction(1, 2), 0]
    v = [0]*3
    for parts in (2, 4):
        for i in range(parts):
            a = [Fraction(int(j == i%2), parts) for j in range(3)]
            v = plus(v, scale(conv(diff(a), diff(a)), parts**2))
    assert v == [Fraction(3, 4), 0, 0]
    assert coeff(v, 2)/energy(mu, 2) == Fraction(3, 2)

def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    g = random.Random(1192)
    stats = Counter()
    example()
    for r in range(2, 10):
        q = 8*r+8
        tests = {q, q+1}
        for e in (1, 2, 4):
            cut = q*(4*r)**(r*(2*e-1))
            tests.update((cut-1, cut, cut+1))
        tests.update(q*2**j for j in range(1, 24*r+1))
        extra = {2: 6316057, 3: 65539, 4: 3145733}.get(r)
        if extra is not None:
            tests.add(extra)
        for X in sorted(tests):
            choose_modulus(r, X, stats, X == extra)
    for r in range(2, 7):
        for m in (5, 6, 8, 11, 12, 16, 23):
            for _ in range(5):
                weighted(m, r, g, stats)
    for r in (2, 3, 4):
        for n in (5, 8, 11, 16, 19):
            variable(n, r, g, stats)
    for r, primes in [(2,[3]), (2,[3,7]), (3,[5]), (3,[5,17]), (4,[5])]:
        construction(r, primes, g, stats)
    print(json.dumps(dict(stats), sort_keys=True, indent=2))

if __name__ == "__main__":
    main()
