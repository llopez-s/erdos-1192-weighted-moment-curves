"""Independent finite checks for the cubic moment curve manuscript.

Standard library only. Nothing here is an asymptotic proof. The first
coordinate is fixed and *all* p^2 pairs of remaining coordinates are tested
for each weight triple selected, including critical values. In the cancelling
case the claimed rational parametrization assumes u != 0 and we also
independently account for the singular slice u = 0.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json
from math import factorial, isqrt


def require(condition, *details):
    if not condition:
        raise AssertionError(details)


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p) + 1))


def div(x, y, p):
    return x * pow(y, -1, p) % p


def label(d, p):
    return div((1 - 2 * d) ** 2, d * (1 - d), p)


def direct(p, weights, s):
    """Enumerate by the first moment alone, with no fibre reduction."""
    a, b, c = weights
    cinv = pow(c, -1, p)
    sec = [[x * x * d % p for x in range(p)] for d in weights]
    thr = [[x * x * x * d % p for x in range(p)] for d in weights]
    out = [0] * (p * p)
    for x in range(p):
        for y in range(p):
            z = (s - a*x - b*y) * cinv % p
            t = (sec[0][x] + sec[1][y] + sec[2][z]) % p
            w = (thr[0][x] + thr[1][y] + thr[2][z]) % p
            out[t*p + w] += 1
    return out


def zero_slice(p, a, b):
    # Total zero and first moment s = 1.
    inverse_a, inverse_b = pow(a, -1, p), pow(b, -1, p)
    values = Counter()
    for h in range(p):
        t = h*h*inverse_a + (1-h)**2 * inverse_b
        w = h**3 * inverse_a**2 + (1-h)**3 * inverse_b**2
        value = (4*w - 3*t*t) % p
        values[value] += 1
        if a == b:
            require(value == (1 - 12*h*h*(1-h)**2)*inverse_a**2 % p)
        if h in (0, 1, div(a, a+b, p)):
            d = b if h == 0 else a if h == 1 else a + b
            require(value == pow(d, -2, p))
    return [values[(4*w - 3*t*t) % p] for t in range(p) for w in range(p)]


def repeated_slice(p, a):
    # Total one and centred first moment zero.
    b = (1-2*a) % p
    alpha = div(b*(1-a), 2*a*a, p)
    beta = div(3*b, 2*a, p)
    require(div(4*beta**3, 27*alpha, p) == label(a, p))
    roots = Counter(x*x % p for x in range(p))
    out = [0] * (p*p)
    for u, z in product(range(p), repeat=2):
        v = (alpha*z**3 - beta*u*z) % p
        diff = div(2*a*u - b*z*z, a*a, p)
        out[u*p+v] += roots[diff]
        if not diff:
            require((v*v-label(b, p)*u**3) % p == 0)
    return out


def cancelling_slice(p, a):
    # For z=0 the inputs x=y contribute p times at u=v=0.
    out = [0] * (p*p)
    out[0] = p
    leading = div(1-pow(a, -2, p), 4, p)
    mid, last = div(3, 2, p), div(-3, 4, p)
    for z in range(1, p):
        f = last * pow(z, -1, p)
        for u in range(p):
            v = (leading*z**3 + mid*u*z + f*u*u) % p
            out[u*p+v] += 1
    return out


def determinant_mod(matrix, p):
    # Small exact Gaussian elimination for resultant checks.
    rows = [list(row) for row in matrix]
    ans = 1
    for i, row in enumerate(rows):
        if row[i] % p == 0:
            j = next((j for j in range(i+1, len(rows)) if rows[j][i] % p), None)
            if j is None:
                return 0
            rows[i], rows[j] = rows[j], row
            row = rows[i]
            ans = -ans
        ans = ans * row[i] % p
        for other in rows[i+1:]:
            m = div(other[i], row[i], p)
            for k in range(i, len(row)):
                other[k] = (other[k] - m*row[k]) % p
    return ans


def disc_quartic(coeff, p):
    # Discriminant from the 7 by 7 Sylvester determinant of f and f'.
    derivative = [x*(4-i) for i, x in enumerate(coeff[:-1])]
    rows = [[0]*i + coeff + [0]*(2-i) for i in range(3)]
    rows += [[0]*i + derivative + [0]*(3-i) for i in range(4)]
    return div(determinant_mod(rows, p), coeff[0], p)


def check_discriminants(p, a):
    # Multiply equation (cancel) by 4z. Its discriminant is
    # -27*4^4*(1-1/a^2)^2*D_a*D_{-a}.
    lead = (1-pow(a, -2, p)) % p
    require(lead)
    for u, v in product((0, 1, 2, p-1), range(p)):
        got = disc_quartic([lead, 0, 6*u, -4*v, -3*u*u], p)
        want = -27*4**4 * lead**2
        for d in (a, -a):
            want *= v*v - label(d, p)*u**3
        require(got == want % p, "disc", p, a, u, v, got, want % p)
    return 4*p


def check_signs(p):
    # Exhaust all scalar labels at this prime, independently of any samples.
    half = div(1, 2, p)
    labels = {}
    supports = {}
    eta = 1 if pow(-3, (p-1)//2, p) == 1 else -1
    exceptional = {p-1, 2, -half % p, 3*half % p}
    for d in range(2, p):
        labels.setdefault(label(d, p), set()).add(d)
    for val, group in labels.items():
        d = min(group)
        require(group == {d, (1-d) % p})
        if val == 0:
            require(group == {half})
    for a in range(2, p-1):
        support = frozenset({label(a, p), label(-a, p)} - {0})
        require(supports.setdefault(support, a*a % p) == a*a % p)
        require((len(support) == 1) == (a*a % p == half*half % p))
    rules = {label(-1, p): -1, label(-half, p): -eta}
    require(len(rules) == 2)
    for a in range(2, p):
        if a != half and eta * rules.get(label(a, p), eta) < 0:
            require(a in exceptional)
    for pair in ((p-1, 2), (-half % p, 3*half % p)):
        a, other = pair
        require(label(a, p) == label(other, p))
        private = {label(1-2*d, p) for d in pair}
        require(len(private) == 2 and not private.intersection({0, label(a, p)}))
    return {"eta": eta, "cancelling_sign_supports": len(supports),
            "nonzero_cusp_labels": len(labels)-1}


def check_permutations():
    # The normal Klein four group acts trivially on the three pair partitions.
    parts = [frozenset({frozenset({0, i}), frozenset(set(range(4)) - {0, i})})
             for i in range(1, 4)]
    fibres = Counter()
    for perm in permutations(range(4)):
        def induced(part):
            return frozenset(frozenset(perm[i] for i in b) for b in part)
        action = tuple(parts.index(induced(part)) for part in parts)
        if all(i != perm[i] for i in range(4)):
            fibres[action] += 1
    for perm in permutations(range(3)):
        fixed = [i for i in range(3) if perm[i] == i]
        expect = {0: 0, 1: 2, 3: 3}[len(fixed)]
        require(fibres[perm] == expect, perm)
        if len(fixed) == 1:
            for initial in product((0, 1), repeat=3):
                choices = [f for f in product((0, 1), repeat=3)
                           if sum(f) % 2 == 0 and f[fixed[0]] != initial[fixed[0]]]
                require(len(choices) == 2)
    s6 = Counter()
    for perm in permutations(range(6)):
        if all(i != perm[i] for i in range(6)):
            parity = sum(perm[i] > perm[j] for i in range(6) for j in range(i+1, 6)) % 2
            s6["odd" if parity else "even"] += 1
    require(s6 == {"even": 130, "odd": 135})
    return {"S4_derangements": sum(fibres.values()), "wreath_lift_checks": 24,
            "S6_derangements": s6}


def check_errors():
    # A finite rational lower bound on exp(25), with exp(50)=exp(25)^2.
    e25 = sum(Fraction(25**i, factorial(i)) for i in range(101))
    r, s, t = 6**12/e25, 6**26/e25**2, 6**6/e25**2
    require(0 < r < 1 and 0 < s < 1 and 0 < t < Fraction(1, 2))
    # For m >= 1, all three upper bounds decrease (including m*t^m).
    require(r + 5*s + 33*t < Fraction(1, 5))
    require(e25**2 > 8*6**12 and e25**2 > 12*4)
    return True


def _supported_prime(p):
    return p > 101 and prime(p)


def verify_prime(p, exhaustive):
    require(_supported_prime(p), "expected a prime greater than 101", p)
    report = {"p": p, **check_signs(p)}
    half, third = div(1, 2, p), div(1, 3, p)
    selected = {1, 2, 3, 5, p-1, third, half, -half % p, 3*half % p, div(1, 4, p)}
    choices = range(1, p) if exhaustive else sorted(selected)
    cases = Counter()
    discs = 0

    def compare(weights, s, predicted, which):
        observed = direct(p, weights, s)
        if observed != predicted:
            idx = next(i for i, x in enumerate(predicted) if x != observed[i])
            raise AssertionError((p, weights, s, divmod(idx, p),
                                  observed[idx], predicted[idx]))
        cases[which] += 1

    for a in choices:
        # All zero-total triples up to a common scalar have first weight 1.
        if a != p-1:
            compare((1, a, (-1-a) % p), 1, zero_slice(p, 1, a), "zero_total")
        if a not in {1, half}:
            compare((a, a, (1-2*a) % p), 0, repeated_slice(p, a), "repeated")
        compare((a, p-a, 1), 0, cancelling_slice(p, a), "cancelling")
        if a*a % p != 1:
            discs += check_discriminants(p, a)
    report["slice_counts"] = dict(cases)
    report["target_counts_compared"] = p*p*sum(cases.values())
    report["quartic_discriminants"] = discs

    # A numerical diagnostic for six-sheeted covers, including c_d=0.
    # This never infers a geometric monodromy group from frequency data.
    six = {}
    for a, b in ((2, 3), (half, 3), (7, 11)):
        c = (1-a-b) % p
        w = (a, b, c)
        require(len(set(w)) == 3 and not {0, 1}.intersection(w))
        counts = direct(p, w, 0)
        require(max(counts) <= 6)
        for u, v in product(range(p), repeat=2):
            if counts[u*p+v] == 5:
                require(any((v*v-label(d, p)*u**3) % p == 0 for d in w))
        if p == 109 and w == (2, 3, 105):
            require(counts.count(5) == 108 and counts[72*p+11] == 5,
                    "five-point branch fibre regression")
        if p == 113 and w == (57, 3, 54):
            require(counts[p] == 4, "double ramification fibre regression")
            # A count of four plus four distinct witnesses determines the fibre.
            witnesses = {(1, 112, 112), (112, 1, 1), (8, 44, 77), (105, 69, 36)}
            require(len(witnesses) == 4 and sum(len(set(v)) == 2 for v in witnesses) == 2)
            for vec in witnesses:
                moments = [sum(d*x**j for d, x in zip(w, vec)) % p for j in (1, 2, 3)]
                require(moments == [0, 1, 0], "double fibre witness")
        six[",".join(map(str, w))] = dict(sorted(Counter(counts).items()))
    report["six_sheet_histograms"] = six
    return report


def cli(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--primes", type=int, nargs="+", default=[103, 107, 109, 113])
    parser.add_argument("--exhaustive", action="store_true",
                        help="Use every normalized weight in the three reduced families.")
    args = parser.parse_args(argv)
    # Reject the entire request before any of the finite checks are run.
    for p in args.primes:
        if not _supported_prime(p):
            parser.error(f"--primes: expected a prime greater than 101, got {p}")
    result = {"exhaustive": args.exhaustive, "error_bounds": check_errors(),
              **check_permutations(),
              "fields": [verify_prime(p, args.exhaustive) for p in args.primes]}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    cli()
