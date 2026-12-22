#!/usr/bin/env python3
"""Exact finite checks for Uniform projections, additive energy and a bound
in growing dimension. Standard library only, Python 3.10+ without -O.
Small-prime experiments are outside the large-prime range of the paper.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt, prod
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def dot(x, y, p):
    return sum(a * b for a, b in zip(x, y)) % p


def sub(x, y, p):
    return tuple((a - b) % p for a, b in zip(x, y))


def scale(a, v, p):
    return tuple(a * x % p for x in v)


def direction(v, p):
    return scale(pow(next(a for a in v if a), -1, p), v, p)


def direct(points, slopes, p):
    return sum(len({dot(v, s, p) for v in points}) == p for s in slopes)


def coset_pencil(points, p, n):
    """Test the equality configuration by trying all centers."""
    if (p - 1) % n:
        return False
    H = {pow(a, n, p) for a in range(1, p)}
    for center in points:
        rays = defaultdict(set)
        for x in points:
            if x != center:
                z = sub(x, center, p)
                rays[direction(z, p)].add(next(a for a in z if a))
        # Given affine spanning, n rays then have linearly independent directions.
        if len(rays) == n and all(A == {min(A) * t % p for t in H}
                                 for A in rays.values()):
            return True
    return False


def frames(p, n):
    """All p-point sets containing a fixed affine frame, with multiplicities
    from that choice of normalization. Every spanning set has such an image.
    """
    base = [(0,) * n] + [tuple(int(i == j) for j in range(n)) for i in range(n)]
    forms = [(1,) + a for a in permutations(range(2, p), n - 1)]
    # A good form is injective on the frame and can be scaled to ell(e_1)=1.
    left = p - n - 1
    assert 0 <= left <= 3
    others = [] if not left else [v for v in product(range(p), repeat=n) if v not in base]
    masks, values = [], []
    for v in others:
        row = [dot(v, s, p) for s in forms]
        mask = sum(1 << i for i, x in enumerate(row) if x and x not in forms[i])
        masks.append(mask)
        values.append(row)
    freq = Counter()
    best, winner = -1, None
    target = Fraction(factorial(n) * (p - 1) ** (n - 1), n**n)
    equality_count = exceptional_equality = 0

    def record(total, extra):
        nonlocal best, winner, equality_count, exceptional_equality
        freq[total] += 1
        if total > best:
            best, winner = total, base + [others[i] for i in extra]
            assert direct(winner, forms, p) == best
        if total * target.denominator == target.numerator:
            equality_count += 1
            points = base + [others[i] for i in extra]
            exceptional_equality += int(not coset_pencil(points, p, n))

    if left == 0:
        record(len(forms), ())
    elif left == 1:
        for i, mask in enumerate(masks):
            record(mask.bit_count(), (i,))
    elif left == 2:
        # Among surviving evaluations there are just two possible unused
        # values. Mark those taking the smaller of the two.
        first = [min(set(range(1, p)) - set(s)) for s in forms]
        low = [sum(1 << i for i, x in enumerate(row) if x == first[i])
               for row in values]
        for j in range(len(others)):
            for i in range(j):
                ok = masks[i] & masks[j] & (low[i] ^ low[j])
                record(ok.bit_count(), (i, j))
    else:
        # Three values remain. Precompute pairwise injectivity masks.
        ok = []
        for j, row in enumerate(values):
            ok.append([masks[i] & masks[j] &
                       sum(1 << k for k, x in enumerate(row) if values[i][k] != x)
                       for i in range(j)])
        for k, mk in enumerate(ok):
            for j in range(1, k):
                mj, common = ok[j], mk[j]
                if common:
                    for i in range(j):
                        record((common & mk[i] & mj[i]).bit_count(), (i, j, k))
                else:
                    # All j triples with these two largest indices give zero.
                    freq[0] += j
    assert sum(freq.values()) == comb(p**n - n - 1, left)
    # Independent first-moment check. For a fixed admissible form the
    # remaining fibers are complete affine hyperplanes and disjoint.
    assert sum(i * a for i, a in freq.items()) == len(forms) * p**((n - 1) * left)
    # For two distinct normalized forms, match the two lists of missing labels.
    # Each matching gives disjoint joint fibers, each of size p^(n-2).
    assert sum(i * (i - 1) * a for i, a in freq.items()) == (
        len(forms) * (len(forms) - 1) * factorial(left) * p**((n - 2) * left))
    assert best == direct(winner, forms, p)
    return dict(p=p, n=n, frames=sum(freq.values()), histogram=dict(sorted(freq.items())),
                maximum=best, comparison=str(target), equality=equality_count,
                noncoset_equality=exceptional_equality, example=winner)


def frame_tests():
    rows = [frames(p, n) for p in (5, 7) for n in range(3, p)]
    return dict(total=sum(row["frames"] for row in rows), cases=rows)


def determinant(a, b, c):
    return sum(a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] -
                       b[(i + 2) % 3] * c[(i + 1) % 3]) for i in range(3))


def normals(p):
    for i in range(3):
        for v in product(range(p), repeat=2 - i):
            yield (0,) * i + (1,) + v


def secants():
    examined = transverse = moments = 0
    examples = []
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        ps = range(p)
        twisted = [((t, t*t % p, t**3 % p), (1, 2*t, 3*t*t)) for t in ps]
        quartic = [((t, (t*t+1) % p, (t**4+t) % p), (1, 2*t, 4*t**3+1)) for t in ps]
        plane1 = [((t, t*t % p, 0), (1, 2*t, 0)) for t in ps]
        plane2 = [((t, 0, (t*t+1) % p), (1, 0, 2*t)) for t in ps]
        line1 = [((t, 0, 0), (1, 0, 0)) for t in ps]
        line2 = [((0, t, 1), (0, 1, 0)) for t in ps]
        rows = list(normals(p))
        A = [v for v, _ in twisted]
        B = [v for v, _ in quartic]
        assert len(set(A + B)) == 2*p
        good_a = [s for s in rows if len({dot(s, z, p) for z in A}) == p]
        good_ab = [s for s in rows if max(Counter(dot(s, z, p) for z in A+B).values()) == 2]
        cubic_energy = sum(c*c for c in Counter(
            tuple((u[i]+v[i]+w[i]) % p for i in range(3))
            for u, v, w in product(A, repeat=3)).values())
        # Newton identities for the first three power sums imply equality of multisets.
        assert cubic_energy == p + 9*p*(p-1) + 36*comb(p, 3)
        peak = []
        for left, right, cap in ((twisted, twisted, 9), (twisted, quartic, 12),
                                 (plane1, plane2, 4), (line1, line2, 1)):
            weights = Counter()
            for x, u in left:
                for y, v in right:
                    examined += 1
                    z = sub(x, y, p)
                    if determinant(z, u, v) % p:
                        weights[direction(z, p)] += 1
            W = sum(weights.values())
            transverse += W
            peak.append(max(weights.values(), default=0))
            assert 0 < W and peak[-1] <= cap
            X = {s: sum(c for v, c in weights.items()
                        if (s[0]*v[0]+s[1]*v[1]+s[2]*v[2]) % p == 0) for s in rows}
            # Expand the nonzero projective rows and add the zero form.
            assert W + (p-1)*sum(X.values()) == p*p*W
            assert W*W + (p-1)*sum(c*c for c in X.values()) == (
                p*W*W + p*(p-1)*sum(c*c for c in weights.values()))
            moments += 2
            if left is twisted and right is twisted:
                assert all(X[s] == 0 for s in good_a)
            if left is twisted:
                assert all(X[s] <= p for s in good_ab)
        examples.append(dict(p=p, peak=peak, cubic_energy=cubic_energy,
                             good_cubic=len(good_a), good_mixed=len(good_ab)))
    return dict(pairs=examined, transverse=transverse, identities=moments, cases=examples)


def pencils():
    rows = []
    monomials = test_count = 0
    for p in (7, 13, 19, 31, 37, 61, 97, 103):
        H = sorted({pow(x, 3, p) for x in range(1, p)})
        A = [(0, 0, 0)] + [scale(a, e, p) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
                           for a in H]
        assert len(set(A)) == p
        good = direct(A, normals(p), p)
        test_count += p*p+p+1
        assert good * 27 == 6*(p-1)**2 and coset_pencil(A, p, 3)
        # All homogeneous powers strictly below delta*p up to p-2.
        bound = min(p-2, (good*(p-1)-1)//(p*p))
        for i in range(bound+1):
            for j in range(bound-i+1):
                for k in range(bound-i-j+1):
                    assert sum(pow(x, i, p)*pow(y, j, p)*pow(z, k, p)
                               for x, y, z in A) % p == 0
                    monomials += 1
        rows.append(dict(p=p, projective_good=good, degree=bound))
    return dict(projective_forms=test_count, monomials=monomials, cases=rows)


def positive_parts(total):
    """All ordered compositions of total into positive summands."""
    if not total:
        yield ()
    for first in range(1, total+1):
        for other in positive_parts(total-first):
            yield (first,) + other


def flag_tests():
    flags = extra = prefixes = 0
    partitions = {k: [(1,) + u for u in positive_parts(k-1)] for k in range(2, 14)}
    for total in range(2, 14):
        for weights in positive_parts(total):
            k = len(weights)
            if k < 2:
                continue
            for layers in partitions[k]:
                # By convention the first vector of each layer was selected.
                pos = 0
                for m in layers:
                    if weights[pos] != max(weights[pos:]):
                        break
                    pos += m
                else:
                    flags += 1
                    mass = pos = 0
                    a = b = 1
                    for j, m in enumerate(layers, 1):
                        a *= (total - mass)**m
                        b *= total**m
                        mass += sum(weights[pos:pos+m])
                        pos += m
                        prefixes += 1
                        assert a * (j*total)**(j-1) <= (
                            b * prod(j*total-i*mass for i in range(1, j)))
                    n = len(layers)
                    if k > n:
                        extra += 1
                        # 1 - x <= exp(-x). Test the stronger rational inequality.
                        assert a * n**n * (3*n*n) <= b * factorial(n) * (3*n*n-1)
    return dict(flags=flags, with_extra=extra, prefixes=prefixes)


def rank(rows, p, k):
    pivots = {}
    for row in rows:
        for i in range(k):
            if row[i] % p:
                if i not in pivots:
                    pivots[i] = scale(pow(row[i], -1, p), row, p)
                    break
                row = sub(row, scale(row[i], pivots[i], p), p)
        if len(pivots) == k:
            return k
    return len(pivots)


def dependent_rays():
    # The first three rays are independent, the rest are not.
    # Every A_i is the subgroup of index k.
    rays = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1),
            (1, 2, 3), (2, 3, 5)]
    results = []
    tests = zero_relations = 0
    tested_sizes = set()
    for p in (13, 31, 61, 97, 181, 241, 601):
        for k in range(3, 7):
            if (p - 1) % k or (p == 601 and k != 6):
                continue
            b = (p - 1)//k
            classes = [pow(x, b, p) for x in range(p)]
            good = []
            for x, y in product(range(1, p), repeat=2):
                slopes = [dot(v, (1, x, y), p) for v in rays[:k]]
                if 0 not in slopes and len({classes[t] for t in slopes}) == k:
                    good.append(slopes)
            # All nontrivial powers of the order-k character occur.
            for l in range(b, p - 1, b):
                zero_relations += len(good)
                assert all(sum(pow(t, l, p) for t in row) % p == 0 for row in good)
            bound = (len(good)*(p-1)-1)//(p*p)
            for l in range(k - 1, bound + 1):
                tests += 1
                tested_sizes.add(k)
                rows = ([pow(t, l, p) for t in row] for row in good)
                assert rank(rows, p, k) == k
            results.append([p, k, len(good)])
    assert tested_sizes == {3, 4, 5, 6}
    return dict(good_projective_rows_by_p_and_k=results, full_ranks=tests,
                modular_relations=zero_relations)


def permutation_tests():
    # For p=5,7 verify the identity relating affine evaluation subspaces
    # to good linear forms, independently by listing all p! permutations.
    cases = []
    checks = 0
    for p in (5, 7):
        for n in range(3, p-1):
            h = p - 1 - n
            base = [(0,) * n] + [tuple(int(i == j) for j in range(n)) for i in range(n)]
            tail = [scale(a, base[-1], p) for a in range(2, h+1)]
            z = tuple(-sum(c) % p for c in zip(*(base + tail)))
            for last in (z, sub(z, base[1], p)):
                points = base + tail + [last]
                assert len(set(points)) == p
                forms = [(1,) + s for s in permutations(range(2, p), n-1)]
                G = direct(points, forms, p)
                in_space = 0
                for pi in permutations(range(p)):
                    coeffs = tuple((t - pi[0]) % p for t in pi[1:n+1])
                    in_space += all((pi[0] + dot(v, coeffs, p)) % p == value
                                    for v, value in zip(points[n+1:], pi[n+1:]))
                    checks += 1
                assert in_space == p*(p-1)*G
                if last == z:
                    assert G == factorial(n)
                cases.append([p, n, last == z, G])
    # Exact comparisons n! > Q(p,n) for the initial segment near p.
    # The benchmark is integer-powered, and its crossing is found by search.
    crossings = []
    for p in (5, 7, 11, 13, 17, 31, 61, 101, 251, 503, 1009, 2003, 5003):
        assert all(p % a for a in range(2, isqrt(p)+1))
        h = 1
        while p-1-h >= 3:
            n = p-1-h
            if n**n <= (p-1)**(n-1):
                break
            h += 1
        crossings.append([p, h-1])
    small = [q for q in range(2, 64) if all(q % a for a in range(2, isqrt(q)+1))]
    assert len(small) == 18 and 64**len(small) < 1500**3 * prod(small)
    return dict(permutations_checked=checks, cases=cases, initial_violations=crossings)


def carry_checks():
    """Compare triple energies before and after the digit map, including a shear."""
    out = []
    for p in (2, 3, 5):
        points = list(range(p**3))
        if p == 2:
            samples = (A for size in range(1, 9) for A in combinations(points, size))
        elif p == 3:
            samples = combinations(points, 3)
        else:
            samples = [tuple((a * x + b) % (p**3) for x in range(p))
                       for a in range(1, p**2) for b in range(p)]
        deltas = {sum(c[i]*p**(i+1) for i in range(3)) for c in product(range(-2, 3), repeat=3)}
        assert len(deltas) <= 5**3
        digits = [(a % p, (a//p) % p, a//(p*p)) for a in points]
        shear = [((x+y+1) % p, (y+z) % p, (z+2) % p) for x, y, z in digits]
        assert len(set(shear)) == p**3

        def energy(A, transform):
            count = Counter(tuple((x+y+z) % p for x, y, z in zip(transform[a],
                            transform[b], transform[c])) for a, b, c in product(A, repeat=3))
            return sum(v*v for v in count.values())

        checked = 0
        for A in samples:
            assert len(A) == len(set(A))
            f = Counter(a+b+c for a, b, c in product(A, repeat=3))
            group = energy(A, digits)
            assert group == energy(A, shear)
            shifted = sum(x*y for a, x in f.items() for b, y in f.items() if a-b in deltas)
            assert group <= shifted <= len(deltas) * sum(v*v for v in f.values())
            checked += 1
        out.append(dict(p=p, samples=checked, distinct_differences=len(deltas)))
    return out


def exp_bounds(x):
    """Bounds by the exponential series through index 160, for 0 <= x <= 30."""
    assert 0 <= x <= 30
    term = total = Fraction(1)
    for i in range(1, 161):
        term *= x / i
        total += term
    # The ratio from the last included term onward is at most 30/161 < 1/5.
    return total, total + term / 4


def large_prime():
    p = 10**12 + 39
    assert all(p % i for i in range(2, isqrt(p) + 1))
    # For 1 <= h <= 27, (p-1)*exp(-h) > 1, so the lower construction
    # beats the proposed bound. From h=28 the upper estimate is strict.
    e27 = exp_bounds(Fraction(27))
    left = Fraction(28) - Fraction(400001*28**2, p)
    eleft = exp_bounds(left)
    assert e27[1] < p - 1 < eleft[0]
    # h - 400001*h^2/p is increasing throughout the interval of the theorem.
    assert 2*400001 < 10**7
    # In dimension 3 a pencil of cubic residues meets the structure threshold.
    assert (p - 1) % 3 == 0
    count = 6*((p-1)//3)**3
    assert count**3 >= 10**9 * p**8
    return dict(p=p, last_violation=27, first_strict=28, last_tested_h=p//10**7,
                e27_upper_ceiling=-(-e27[1].numerator//e27[1].denominator),
                eleft_lower_floor=eleft[0].numerator//eleft[0].denominator,
                pencil_good_linear_forms=count)


if __name__ == "__main__":
    print(json.dumps(dict(normalized_frames=frame_tests(), secants=secants(),
                          pencils=pencils(), greedy=flag_tests(),
                          spectra=dependent_rays(), permutations=permutation_tests(),
                          large_prime=large_prime(), carries=carry_checks()),
                     sort_keys=True, indent=2))
