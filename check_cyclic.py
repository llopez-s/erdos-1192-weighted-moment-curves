"""Exact finite checks for Periods and common Fourier support of mixed cyclic sums.

Python 3.10+, standard library. Run without -O. No experiment is used
as a premise of the general proofs. All comparisons use integers or fractions.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd, lcm, prod
import json
import random


@lru_cache(None)
def prime_powers(n):
    answer = []
    p = 2
    while p * p <= n:
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if k:
            answer.append((p, k))
        p += 1
    if n > 1:
        answer.append((n, 1))
    return tuple(answer)


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@lru_cache(None)
def units(n):
    return tuple(i for i in range(n) if gcd(i, n) == 1)


def phi(n):
    return prod(p ** (k - 1) * (p - 1) for p, k in prime_powers(n))


@lru_cache(None)
def character_sum(n, d):
    # Sum of all exact-order n characters evaluated at d, by subgroup subtraction.
    return (n if d % n == 0 else 0) - sum(
        character_sum(m, d) for m in divisors(n) if m < n
    )


def divide(a, b):
    # Polynomials in ascending order. The divisor is monic.
    assert b[-1] == 1
    a = list(a)
    q = [0] * max(0, (len(a) - len(b) + 1))
    for j in reversed(range(len(q))):
        q[j] = a[j + len(b) - 1]
        for h, bh in enumerate(b):
            a[j + h] -= bh * q[j]
    return tuple(q), tuple(a[:len(b) - 1])


@lru_cache(None)
def cyclotomic(n):
    q = (-1,) + (0,) * (n - 1) + (1,)
    for d in divisors(n):
        if d < n:
            q, rem = divide(q, cyclotomic(d))
            assert not any(rem)
    assert len(q) - 1 == phi(n)
    return q


def convolution(a, b):
    n = len(a)
    out = [0] * n
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                out[(i + j) % n] += u * v
    return tuple(out)


def convolve_all(sets):
    a = sets[0]
    for b in sets[1:]:
        a = convolution(a, b)
    return a


def square(a):
    return sum(u * u for u in a)


def orbit_sums(a):
    # Unnormalized sum of |hat a|^2 at each order.
    n = len(a)
    c = convolution(a, a[:1] + a[:0:-1])
    sums = {}
    for d in divisors(n):
        sums[d] = sum(v * character_sum(d, dx) for dx, v in enumerate(c))
        assert sums[d] >= 0
        assert (sums[d] > 0) == any(divide(a, cyclotomic(d))[1])
    assert sum(sums.values()) == n * square(a)
    return sums


@lru_cache(None)
def data(a, r):
    c = convolve_all((a,) * r)
    energy = square(c)
    v = square(a)
    k_power = F(energy, v ** r)
    g = {d: F(s, phi(d) * v) for d, s in orbit_sums(a).items()}
    assert 1 <= sum(phi(d) * x ** r for d, x in g.items()) / len(a) <= k_power
    return k_power, g


def periods(a):
    n = len(a)
    return sum(a == a[j:] + a[:j] for j in range(n))


def dilation(a, u):
    n = len(a)
    return tuple(a[(u * j) % n] for j in range(n))


def check_dilations(sets, masses):
    # One unit may be fixed. The same dilation of every factor
    # permutes each orbit and preserves its squared Fourier sum.
    n = len(sets[0])
    tot = Counter()
    count = 0
    for us in product(units(n), repeat=len(sets) - 1):
        inputs = [sets[0]] + [dilation(a, u) for a, u in zip(sets[1:], us)]
        tot.update(orbit_sums(convolve_all(inputs)))
        count += 1
    for d in divisors(n):
        assert tot[d] == count * n * prod(map(square, sets)) * masses[d]
    return count


def check_family(sets, totals, dilate=False):
    r, n = len(sets), len(sets[0])
    R = convolve_all(sets)
    H = periods(R)
    kp, gs = zip(*(data(a, r) for a in sets))
    kr = prod(kp)
    assert kr >= 1
    masses = {d: F(phi(d), n) * prod(g[d] for g in gs) for d in divisors(n)}
    common = [d for d, v in masses.items() if v > 0]
    assert H * lcm(*common) == n
    # Independent check on the actual, possibly nonconstant, convolution.
    for d in divisors(n):
        assert any(divide(R, cyclotomic(d))[1]) == (d in common)
    assert 1 <= sum(masses.values())
    assert sum(masses.values()) ** r <= kr
    for p, k in prime_powers(n):
        for h in range(1, k + 1):
            t = sum(v for d, v in masses.items() if d % (p ** (k - h + 1)) == 0)
            # Check even the stronger inequality with the geometric loss omitted
            # when it holds. For the actual theorem, use the rational upper
            # bound below on (1-p^(-alpha))^r.
            if t < 1:
                loss_upper = one_minus_upper(p, r)
                assert ((1 - t) * h * loss_upper ** r) ** r * p ** (r - 1) <= r ** r * kr
                if ((1 - t) * h) ** r * p ** (r - 1) > r ** r * kr:
                    totals['unweakened_estimate_would_fail'] += 1
            if H % p ** h == 0:
                assert t == 0
                totals['prime_power_periods'] += 1
            totals['windows'] += 1
    if dilate:
        totals['relative_dilations'] += check_dilations(sets, masses)
        totals['families_with_dilation_checks'] += 1
    totals['families'] += 1
    totals['constant'] += int(H == n)
    totals['proper_nontrivial_period'] += int(1 < H < n)
    totals['full_order_absent'] += int(n not in common)
    totals['aperiodic_full_order_absent'] += int(H == 1 and n not in common)


@lru_cache(None)
def one_minus_upper(p, r):
    # Return 1 - floor(2^64 p^(-(r-1)/r))/2^64.
    D = 2 ** 64
    lo, hi = 0, D
    while hi - lo > 1:
        a = (lo + hi) // 2
        if a ** r * p ** (r - 1) <= D ** r:
            lo = a
        else:
            hi = a
    return F(D - lo, D)


def check_sets():
    totals = Counter()
    for r, last in ((2, 8), (3, 5), (4, 4)):
        for n in range(2, last + 1):
            sets = list(product(range(2), repeat=n))[1:]
            for family in combinations_with_replacement(sets, r):
                check_family(family, totals, dilate=n <= 4)
    return dict(totals)


def check_weights(rng):
    totals = Counter()
    for n in (6, 8, 9, 10, 12, 15, 18, 20, 24, 30, 36, 60):
        for r in (2, 3, 4):
            for j in range(12):
                family = []
                for i in range(r):
                    size = n if i or j % 3 == 0 else rng.choice(divisors(n)[:-1])
                    a = tuple(rng.randrange(5) for _ in range(size))
                    if not any(a):
                        a = (1,) + a[1:]
                    family.append(a * (n // size))
                check_family(family, totals, dilate=(j == 0 and n <= 12))
    return dict(totals)


def check_sampler():
    # Directly enumerate the law of the sum of independently dilated
    # differences and compare with the characteristic function at each cutoff.
    totals = Counter()
    for p, k, r in (
        (2, 3, 2), (2, 3, 3), (2, 3, 4), (2, 2, 5), (2, 4, 3),
        (3, 2, 3), (3, 3, 2), (5, 2, 2), (7, 1, 4),
    ):
        n = p ** k
        w = [phi(p ** j) for j in range(k + 1)]
        dilated = {}
        for d in range(n):
            frequencies = Counter((u * d) % n for u in units(n))
            dilated[d] = tuple(frequencies[i] for i in range(n))
        for ds in product(range(n), repeat=r):
            counts = convolve_all([dilated[d] for d in ds])
            pr = F(counts[0], phi(n) ** r)
            high = [F(w[j], n) * prod(
                F(character_sum(p ** j, d), w[j]) for d in ds
            ) for j in range(k + 1)]
            for a in range(k + 1):
                divisible = all(d % p ** a == 0 for d in ds)
                value = F(p ** a, n) * divisible + sum(high[a + 1:])
                assert value == pr * divisible
                totals['cases'] += 1
                totals['zero'] += int(value == 0)
                totals['positive'] += int(value > 0)
            totals['ordered_difference_tuples'] += 1
    return dict(totals)


@lru_cache(None)
def kernel(p, k, r, h):
    # Return two disjointly labelled measures (they may overlap in support).
    n = p ** k
    w = [phi(p ** j) for j in range(k + 1)]
    main, rest = Counter(), Counter()
    for b in range(1, h + 1):
        a = max(0, k + 1 - b)
        for j in range(a + 1, k + 1):
            main[(j,) * r] += F(w[j], n * h)
        for js in product(range(a + 1), repeat=r):
            mass = F(prod(w[j] for j in js), n * h * (p ** a) ** (r - 1))
            (main if min(js) == a else rest)[js] += mass
    for j in range(k + 1):
        assert main[(j,) * r] <= F(w[j] * max(h - k + j, 0), n * h)
        for i in range(r):
            assert sum(v for law in (main, rest)
                       for js, v in law.items() if js[i] == j) == F(w[j], n)
    return dict(main), dict(rest)


def check_local(rng):
    totals = Counter()
    for p, k in ((2, 1), (2, 4), (3, 3), (5, 2), (23, 3), (1009, 2)):
        for r in range(2, 6):
            w = [phi(p ** j) for j in range(k + 1)]
            for h in range(1, k + 3):
                main, rest = kernel(p, k, r, h)
                totals['local_laws'] += 1
                for step in range(15):
                    if step == 0:
                        xs = [(1,) * (k + 1)] * r
                    elif step <= k + 1:
                        xs = [tuple(int(j == (step + i - 1) % (k + 1))
                                    for j in range(k + 1)) for i in range(r)]
                    else:
                        xs = [tuple(rng.randrange(1, 21) * (p ** (k-j) if step % 2 else 1)
                                    for j in range(k + 1)) for i in range(r)]
                    def evaluate(law):
                        return sum((v * prod(x[j] for j, x in zip(js, xs))
                                    for js, v in law.items()), F(0))
                    M, B = evaluate(main), evaluate(rest)
                    norms = [sum(w[j] * x[j] ** r for j in range(k + 1)) for x in xs]
                    nr = F(prod(norms), p ** (k * r))
                    assert (M + B) ** r <= nr
                    W = sum(F(sum(w[j] * x[j] ** r * min(h, k - j)
                                  for j in range(k + 1)), u) for x, u in zip(xs, norms))
                    assert M ** r <= (1 - W / (r * h)) ** r * nr
                    ell = one_minus_upper(p, r)
                    assert (B * h * ell ** r) ** r * p ** (r - 1) <= r ** r * nr
                    for t in (0, 1, 2, 3):
                        bound = 1 + F((r - 1) * t ** r, h * p) / ell ** r
                        assert (M + t ** (r - 1) * B) ** r <= bound ** r * nr
                        totals['weighted_comparisons'] += 1
                    totals['unweighted_comparisons'] += 1
    return dict(totals)


def check_products(rng):
    totals = Counter()
    for n in (6, 12, 18, 30, 60, 72):
        for r in (2, 3):
            for h in (1, 2, 4):
                # Full tensor, tested on inputs with no product restriction.
                tensor = {((1,) * r, 0): F(1)}
                for p, k in prime_powers(n):
                    combined = Counter()
                    for (ds, count), v in tensor.items():
                        for j, law in enumerate(kernel(p, k, r, h)):
                            for levels, prob in law.items():
                                new = tuple(d * p ** a for d, a in zip(ds, levels))
                                combined[(new, count + j)] += v * prob
                    tensor = combined
                assert sum(tensor.values()) == 1
                totals['tensor_laws'] += 1
                for sample in range(6):
                    masks = [tuple(rng.randrange(3) for _ in range(n)) for i in range(r)]
                    masks = [a if any(a) else (1,) * n for a in masks]
                    kp, gs = zip(*(data(a, r) for a in masks))
                    nr = prod(sum(F(phi(d), n) * g[d] ** r for d in divisors(n))
                              for g in gs)
                    assert nr <= prod(kp)
                    values = Counter()
                    for (ds, count), v in tensor.items():
                        if count == 0:
                            assert len(set(ds)) == 1
                        values[count] += v * prod(g[d] for g, d in zip(gs, ds))
                    assert 1 <= sum(values.values())
                    assert sum(values.values()) ** r <= nr
                    t = 2
                    lifted = sum(t ** ((r - 1) * j) * v for j, v in values.items())
                    bound = prod(1 + F((r - 1) * t ** r, h * p) / one_minus_upper(p, r) ** r
                                 for p, k in prime_powers(n))
                    assert lifted ** r <= bound ** r * nr
                    totals['tensor_comparisons'] += 1
    return dict(totals)


def check_real():
    # An explicit failure of the prime-period inequality for real weights.
    # Work with exact Fourier coefficients, scaling the first list by 1/p.
    p, m, r = 65537, 5, 2
    assert prime_powers(p) == ((p, 1),)
    first = [max(0, m + 1 - min(j, p - j)) for j in range(p)]
    second = [2*m+1 if j == 0 else int(min(j, p-j) > m) for j in range(p)]
    assert [j for j in range(p) if first[j] and second[j]] == [0]
    kr = prod(F(p * sum(v ** (2*r) for v in x), square(x) ** r)
              for x in (first, second))
    # Since sqrt(p)>256, the lower bound in the period inequality
    # would exceed (1-1/256)^2 * 256/2 > 127.
    assert 110 ** 2 < kr < 111 ** 2 < 127 ** 2
    assert p > 256 ** 2 and F(255, 256) ** 2 * 128 > 127
    return dict(p=p, m=m, r=r, k_squared=str(kr))


def peaks(r, word):
    # Assignments are read from most to least significant, zero-based.
    h = len(word)
    positions = [0] * r
    best = [0] * r
    for j, i in enumerate(word, 1):
        positions[i] += r
        best[i] = max(best[i], positions[i] - j)
    return sum(best), max(best), max(m + n - h for m, n in zip(best, positions))


def union_word(r, h):
    # Build from low to high, then reverse.
    L, b = divmod(h, r)
    start = tuple(range(b))
    if L == 0:
        return start[::-1]
    return (start * 2 + tuple(range(r)) * (L - 1) + tuple(range(b, r)))[::-1]


def target_peaks(r, h):
    b = h % r
    t = min(h, r - 1)
    return r * t - t * (t + 1) // 2, r - 1, (r - 1 if b == 0 else 2*r-b-1)


def check_words():
    totals = Counter()
    for r in range(2, 33):
        for h in range(1, 7*r+2):
            target = target_peaks(r, h)
            periodic = tuple(i % r for i in range(h))
            assert peaks(r, periodic)[:2] == target[:2]
            assert peaks(r, union_word(r, h))[2] == target[2]
            totals['constructed_pairs'] += 1
            if r <= 10 and r ** h <= 125000:
                best = [r*h*2] * 3
                for word in product(range(r), repeat=h):
                    actual = peaks(r, word)
                    for i in range(3):
                        best[i] = min(best[i], actual[i])
                    totals['assignment_words'] += 1
                assert tuple(best) == target
                totals['exhausted_pairs'] += 1
    return dict(totals)


def blocks_two(r, h, p):
    # floor((j - 1/r) log_2 p) = floor(log_2(p^(rj-1)))/r rounded down.
    prev = 0
    for j in range(1, h + 2):
        c = ((pow(p, j*r-1).bit_length() - 1) // r if j <= h
             else pow(p, h).bit_length()-1)
        assert prev <= c
        yield c - prev
        prev = c


def check_two():
    totals = Counter()
    for p in (3, 5, 7, 11, 23, 31, 41, 97, 257, 1021):
        assert prime_powers(p) == ((p, 1),)
        for r in range(2, 13):
            for h in range(1, 31):
                c = 0
                for j, steps in enumerate(blocks_two(r, h, p)):
                    # End of binary run and start of next one. Use r-th powers.
                    if steps == 0:
                        totals['empty_runs'] += 1
                    P = p ** j
                    assert P ** ((r-1)*r) <= 2 ** ((r-1)*r*(c+1)) * p ** (r-1)
                    assert 2 ** (c*r) <= P ** r * p ** (r-1)
                    c += steps
                    assert 2 ** (c*r) <= P ** r * p ** (r-1)
                    totals['binary_runs'] += 1
                assert 2 ** c <= p ** h < 2 ** (c+1)
                totals['schedules'] += 1
    return dict(totals)


def make_tree(r, entries, rng):
    n = 1
    sets = [[0] for _ in range(r)]
    for q, row in reversed(entries):
        for i in range(r):
            sets[i] = ([x + v*n for x in sets[i] for v in range(q)]
                       if i == row else [x + rng.randrange(q)*n for x in sets[i]])
        n *= q
    return n, sets


def power_energy(points, n, r):
    hist = Counter({0: 1})
    for _ in range(r):
        out = Counter()
        for x, v in hist.items():
            for y in points:
                out[(x+y) % n] += v
        hist = out
    return sum(v*v for v in hist.values())


def check_trees(rng):
    totals = Counter()
    examples = []
    for r in range(2, 6):
        trials = []
        for p in (2, 3, 5):
            for h in range(1, 10):
                if p ** h > 1800:
                    continue
                trials.append(tuple((p, i % r) for i in range(h)))
                trials.append(tuple((p, i) for i in union_word(r, h)))
                if p != 2:
                    word = []
                    for j, count in enumerate(blocks_two(r, h, p)):
                        word.extend([(2, i) for i in range(1, r)] * count)
                        if j < h:
                            word.append((p, 0))
                    if prod(q for q, _ in word) <= 5000:
                        trials.append(tuple(word))
        for qs in ((4, 3, 6), (2, 2, 5, 6), (6, 8, 3), (3, 4, 3, 2)):
            for _ in range(6):
                trials.append(tuple((q, rng.randrange(r)) for q in qs))
        for entries in trials:
            n, sets = make_tree(r, entries, rng)
            hit = Counter(sum(xs) % n for xs in product(*sets))
            assert len(hit) == n and max(hit.values()) == 1
            totals['trees'] += 1
            totals['targets'] += n
            totals['with_composite_radix'] += int(any(q in (4, 6, 8) for q, _ in entries))
            totals['with_radix_dividing_r'] += int(any(r % q == 0 for q, _ in entries))
            energies = []
            for i, points in enumerate(sets):
                energy = power_energy(points, n, r)
                energies.append(energy)
                D, U, cost = 1, 1, F(1)
                for q, row in entries:
                    D *= q
                    if row == i:
                        U *= q
                    counts = Counter(x % (n // D) for x in points)
                    assert set(counts.values()) == {U}
                    cost += F(U ** r, D)
                    totals['projection_counts'] += 1
                assert len(points) == U
                assert one_minus_upper(2, r) ** r * cost * U ** r <= energy
                totals['individual_energies'] += 1
            if n in (243, 512, 625) and r == 3:
                union = sorted(set().union(*sets))
                ue = power_energy(union, n, r)
                assert max(energies) <= ue <= r ** (2*r) * max(energies)
                examples.append(dict(n=n, r=r, energies=energies, union=ue,
                                     rows=''.join(str(i+1) for _, i in entries),
                                     sizes=list(map(len, sets))))
    return dict(totals=totals, sample=examples)


def check_intervals():
    # Sum over the N translations of each subgroup. Compare the coefficient
    # vectors of the two trigonometric polynomials N*V_I and verify the
    # Jensen inequality after taking powers, by cyclic convolution.
    totals = Counter()
    for n, groups in ((30, {2: 3, 3: 2, 5: 1}), (42, {6: 2, 14: 1}),
                      (105, {3: 2, 5: 3, 7: 1}), (210, {6: 3, 10: 2, 21: 1})):
        v = tuple(sum(count * D for D, count in groups.items() if j % (n//D) == 0)
                  for j in range(n))
        for x in sorted({1, 2, 3, n//4, n//2, 2*n//3, n-1, n}):
            summed = [0] * n
            for D, count in groups.items():
                for offset in range(n//D):
                    points = range(offset, x, n//D)
                    # These representatives each occur for D of the N shifts.
                    for a, b in product(points, repeat=2):
                        summed[(a-b) % n] += count * D
                    totals['subgroup_shifts_counted_with_multiplicity'] += D * count
            corr = Counter((a-b) % n for a, b in product(range(x), repeat=2))
            assert summed == [a * corr[j] for j, a in enumerate(v)]
            assert summed[0] == x * sum(D * count for D, count in groups.items())
            totals['coefficient_comparisons'] += n
            for r in range(2, 6):
                assert convolve_all((summed,) * r)[0] <= x ** r * convolve_all((v,) * r)[0]
                totals['moment_comparisons'] += 1
    # A finite example with no full-order coefficient and trivial stabilizer.
    n = 30
    a = tuple(int(j % 15 == 0 or j % 10 == 1) for j in range(n))
    orbits = orbit_sums(a)
    assert sum(a) == 5 and periods(a) == 1
    assert max(d for d, v in orbits.items() if v) == n // 2
    totals['aperiodic_example_modulus'] = n
    return dict(totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all assertions are checked.")
    rng = random.Random(1192)
    result = {
        'sampler': check_sampler(),
        'subsets': check_sets(),
        'integer_weights': check_weights(rng),
        'local': check_local(rng),
        'products': check_products(rng),
        'real_weight_example': check_real(),
        'prime_power': check_words(),
        'two_primes': check_two(),
        'digit_trees': check_trees(rng),
        'cosets': check_intervals()
    }
    print(json.dumps(result, indent=2, sort_keys=True))
