"""Finite checks for the supplement on independently transformed cubic curves.

Only the Python standard library is required. All computations are exact.
--all-shears uses every e at all four exceptional weights on the s=0 slice.
The checks are finite calculations, not a proof of geometric monodromy,
rational-point estimates or the Erdős problem.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import factorial, isqrt


def require(condition, *details):
    if not condition:
        raise AssertionError(details)


def div(x, y, p):
    return x * pow(y, -1, p) % p


def check_equal(p, actual, expected, *context):
    if actual != expected:
        i = next(i for i, a in enumerate(actual) if expected[i] != a)
        raise AssertionError((p, context, divmod(i, p), actual[i], expected[i]))


def roots_table(p):
    table = [0] * p
    for z in range(p):
        table[z*z % p] += 1
    return table


def determinant(cols, p):
    (a, b, c), (d, e, f), (g, h, i) = cols
    return (a*(e*i-f*h) - d*(b*i-c*h) + g*(b*f-c*e)) % p


def contacts(p):
    # All n with Z=1 and split tangent equation, including double roots.
    # Since a,b,c are a basis this applies to any one of the curves.
    third = pow(3, -1, p)
    for Y, h in product(range(p), repeat=2):
        X = (Y*Y-h*h)*third % p
        r = (h-Y)*third % p
        require((3*r*r+2*Y*r+X) % p == 0)
        value = (X*r+Y*r*r+r**3) % p
        R = (2*Y**3*third**3-X*Y*third) % p
        T = 2*h**3*third**3 % p
        require(value == (R-T) % p, "contact", p, X, Y, r)
    return p*p


def exceptional(p, all_shears):
    """Direct enumeration, pair quotient and the norm of the pair difference."""
    roots = roots_table(p)
    half = pow(2, -1, p)
    weights = (p-1, 2, -half % p, 3*half % p)
    shears = range(p) if all_shears else [0, 1, 2, 7, p-1]
    norms = compared = 0
    # Compare polynomials in the *same* sign class by exact coefficients.
    private = {}
    for a in weights:
        b = (1-2*a) % p
        alpha = div(b*(1-a), 2*a*a, p)
        beta = div(3*b, 2*a, p)
        label = div((1-2*a)**2, a*(1-a), p)
        lead = div((1-2*b)**2, b*(1-b), p)
        require(lead != label and lead != 0)
        # Directly enumerate the original x,y,z (first coordinate zero).
        triples = []
        zfactor = div(-a, b, p)
        for x, y in product(range(p), repeat=2):
            z = (x+y)*zfactor % p
            t = (a*(x*x+y*y) + b*z*z) % p
            w = (a*(x**3+y**3) + b*z**3) % p
            triples.append((t, w, a*(x+y) % p))
        scale = div(-b, a*a, p)
        quotient = [(u, z*z % p, (alpha*z**3-beta*u*z) % p)
                    for u, z in product(range(p), repeat=2)]
        for e in shears:
            dy = div(2*a*e, 3, p)
            chi = [div(2*a*u-2*a*dy, b, p) for u in range(p)]
            actual = [0] * (p*p)
            for t, w, slope in triples:
                actual[((t+dy) % p)*p+(w+e*slope) % p] += 1
            by_quotient = [0] * (p*p)
            for u, square, v in quotient:
                by_quotient[u*p+v] += roots[scale*(square-chi[u]) % p]
            check_equal(p, actual, by_quotient, "exceptional", a, e)
            compared += p*p

            # Compute the norm by multiplication matrices in the cubic algebra.
            # Z^3 = B Z + C, in the basis (1,Z,Z^2).
            curve = tuple(chi[u]*(alpha*chi[u]-beta*u)**2 % p for u in range(4))
            require((curve[3]-3*curve[2]+3*curve[1]-curve[0]-6*lead) % p == 0)
            require((label, curve) not in private, "repeated private prime")
            private[label, curve] = (a, e)
            for u in sorted({0, 1, 2, dy, p-1}):
                B, h = div(beta*u, alpha, p), chi[u]
                for v in range(p):
                    C = div(v, alpha, p)
                    # Matrix for scale*(Z^2-chi).
                    matrix = ((-h*scale, 0, scale),
                              (C*scale, (B-h)*scale, 0),
                              (0, C*scale, (B-h)*scale))
                    got = determinant(matrix, p)
                    expected = div(scale**3*(v*v-h*(alpha*h-beta*u)**2),
                                   alpha**2, p)
                    require(got == expected, "norm", p, a, e, u, v)
                    norms += 1
    return {"shears_per_weight": len(shears), "private_polynomials": len(private),
            "target_counts_compared": compared, "norm_determinants": norms}


def pair_quotients(p):
    """Test degrees 1,2,3 in a common flag and degrees 4,6,9 outside it."""
    roots = roots_table(p)
    half = pow(2, -1, p)
    cases = {}
    for degree, be, ga, de, ep in (
        (1, -1, 1, 0, 8), (2, 1, -2, 2, 1), (2, -1, 1, 3, 5),
        (3, 1, 1, 0, 4), (3, 2, 3, 5, 1),
        (4, 0, 0, 0, 0), (6, 0, 0, 0, 0), (9, 0, 0, 0, 0),
    ):
        for s in (0, 1, 7):
            actual, predicted = [0]*(p*p), [0]*(p*p)
            A = (ga+(3*be+1)*half) % p
            B = (de-3*(be+1)*s*half) % p
            for z in range(p):
                if degree <= 3:
                    P, Q, W = z, be*z*z, ga*z**3+de*z*z+ep*z
                elif degree == 4:
                    P, Q, W = z, z**3, z*z
                elif degree == 6:
                    P, Q, W = z*z, z, z**3
                else:
                    P, Q, W = z**3, z*z, z
                R = (s-P) % p
                for x in range(p):
                    y = (s-P-x) % p
                    t = (x*x+y*y+Q) % p
                    w = (x**3+y**3+W) % p
                    actual[t*p+w] += 1
                for t in range(p):
                    w = (W + (3*R*(t-Q)-R**3)*half) % p
                    if degree <= 3:
                        E = (3*(s*s-t)*half+ep) % p
                        J = (3*s*t-s**3)*half % p
                        require(w == (A*z**3+B*z**2+E*z+J) % p, "ABC")
                        if degree == 2:
                            disc = (E**2+4*B*(w-J)) % p
                            require(disc == (2*B*z+E)**2 % p, "quadratic")
                    predicted[t*p+w] += roots[(2*(t-Q)-R*R) % p]
            check_equal(p, actual, predicted, "pair", degree, be, ga, de, ep, s)
            cases[str(degree)] = cases.get(str(degree), 0)+1
    return {"slices_by_quotient_degree": cases,
            "target_counts_compared": sum(cases.values())*p*p}


def ordered_two(p):
    """Check all targets including vanishing coefficients and uv=0."""
    roots = roots_table(p)
    half = pow(2, -1, p)
    compared = 0
    for e, f, g in ((0, 0, 0), (0, 0, 2), (1, 2, 1), (1, 3, 7)):
        for s in (0, 5):
            direct = [0]*(p*p)
            for x, y in product(range(p), repeat=2):
                z = (x+y-s) % p
                t = (x*x+y*y-z*z) % p
                w = (x**3+e*x+y**3+f*y-z**3-g*z) % p
                direct[t*p+w] += 1
            for t, w in product(range(p), repeat=2):
                h = (s*s-t)*half % p
                A, B = (e-g-3*h) % p, (f-g-3*h) % p
                W = (w-s**3+6*s*h-(e+f-g)*s) % p
                if h == 0:
                    n = (1 if A else p*(W == 0)) + (1 if B else p*(W == 0))
                    n -= W == 0
                elif A and B:
                    n = roots[(W*W-4*h*A*B) % p]
                elif A or B:
                    n = int(W != 0)
                else:
                    n = (p-1)*int(W == 0)
                require(n == direct[t*p+w], "ordered two", p, e, f, g, s, t, w)
                compared += 1
    return compared


def ordered_slice(p, lam, rho, sigma, tau, shift, s):
    """Count directly by fixing x,y, then using the first equation only."""
    a, b, c = lam
    inv = pow(c, -1, p)
    out = [0]*(p*p)
    for x, y in product(range(p), repeat=2):
        z = (s-a*x-b*y)*inv % p
        coords = (x, y, z)
        t = shift + sum(l*r*(r+j) for l, r, j in zip(lam, coords, sigma))
        w = sum(l*(u*r**3+v*r) for l, u, v, r in zip(lam, rho, tau, coords))
        out[(t % p)*p+(w % p)] += 1
    return out


def laurent(p, lam, rho, sigma, tau, shift, s, t, zeta, eta):
    """Compute each coefficient r^i for i=-3,...,3 from the conic."""
    L = sum(lam) % p
    st = (s+div(sum(a*h for a, h in zip(lam, sigma)), 2, p)) % p
    tt = (t-shift+div(sum(a*h*h for a, h in zip(lam, sigma)), 4, p)) % p
    pairing = sum(a*x*y for a, x, y in zip(lam, zeta, eta))
    k = div(tt-div(st*st, L, p), 2*pairing, p)
    values = Counter()
    for a, f, h, e, x, y in zip(lam, rho, sigma, tau, zeta, eta):
        coeff = {1: x, 0: div(st, L, p)-div(h, 2, p), -1: k*y}
        for i in coeff:
            values[i] += a*e*coeff[i]
        for i, j, l in product(coeff, repeat=3):
            values[i+j+l] += a*f*coeff[i]*coeff[j]*coeff[l]
    require(all(values[i] % p == 0 for i in (3, -3, -2)), "Laurent orders")
    return k, tuple(values[i] % p for i in (2, 1, 0, -1))


def cubic_disc(a, b, c, d, p):
    return (b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d) % p


def check_flips(p):
    """Two genuine pole types (2,1) under a two-sign and a three-sign flip."""
    half = pow(2, -1, p)
    examples = [
        ((1, -1, half), (1, 1, div(13, 16, p)), (0, 0, 0),
         (1, 3, 4), (1, 1, 0), 2),
        ((6, -15, -1), (9, 36, 4), tuple((2+div(5, r, p)) % p for r in (9, 36, 4)),
         (pow(3, -1, p), pow(6, -1, p), -half),
         tuple(pow(r, -1, p) for r in (9, 36, 4)), 3),
    ]
    tau = (1, 3, 7)
    compared = discriminants = 0
    for lam, rho, sigma, zeta, eta, j in examples:
        flipped = tuple(-a if i < j else a for i, a in enumerate(lam))
        shift = -div(2*sum(div(lam[i]*tau[i], rho[i], p) for i in range(j)), 3, p)
        for s in (3, 7):
            shared = {}
            for mode in (0, 1):
                weights = flipped if mode else lam
                dy = shift if mode else 0
                order = (1, 0, 2) if mode and j == 2 else (0, 1, 2)
                z = tuple(zeta[i] for i in order)
                h = tuple(eta[i] for i in order)
                for vector in (z, h):
                    for power in (1, 2):
                        require(sum(a*x**power for a, x in zip(weights, vector)) % p == 0)
                data = (p, weights, rho, sigma, tau, dy, s)
                observed = ordered_slice(*data)
                for t in range(p):
                    k, (A, E, J, B) = laurent(*data, t, z, h)
                    require(A != 0, "double pole", j, s, t)
                    if k:
                        hits = [0]*p
                        for r in range(1, p):
                            w = (A*r*r+E*r+J+div(B, r, p)) % p
                            hits[w] += 1
                        require(hits == observed[t*p:(t+1)*p], "rational slice", j, s, t)
                        compared += p
                    for w in range(p):
                        d = cubic_disc(A, E, J-w, B, p)
                        if k and B and d:
                            n = observed[t*p+w]
                            require(n in (0, 1, 3) and (n == 1) == (pow(d, (p-1)//2, p) == p-1),
                                    "discriminant sign", p, s, t, w, n, d)
                        if mode == 0:
                            shared[t, w] = (A, d)
                        else:
                            require(shared[t, w] == (A, d), "flip", p, j, s, t, w)
                            discriminants += 1
    return {"target_counts_compared": compared,
            "paired_discriminants": discriminants}


def independent_lines(p):
    """Full finite histogram for three curves with independent leading lines."""
    # The three curves are (x,x²,x³), (y³,y,y²), (z²,z³,z).
    # All p^3 inputs are used. No monodromy is inferred from this sample.
    base = [(r, r*r % p, r**3 % p) for r in range(p)]
    hits = bytearray(p**3)
    for x, xx, xxx in base:
        for y, yy, yyy in base:
            a, b, c = x+yyy, xx+y, xxx+yy
            for z, zz, zzz in base:
                hits[((a+zz) % p)*p*p + ((b+zzz) % p)*p + (c+z) % p] += 1
    hist = Counter(hits)
    require(sum(hist.values()) == p**3 and sum(hits) == p**3)
    require(max(hist) <= 27, "degree 27", p, hist)
    return dict(sorted(hist.items()))


def group_and_errors():
    parity = {}
    for d in range(5, 28):
        total = sum((-1)**i*(factorial(d)//factorial(i)) for i in range(d+1))
        worst = Fraction(total-(d-1), factorial(d))
        require(worst >= Fraction(1, 4))
        parity[d] = str(worst)
        for j in range(2, d//2+1):
            same_size = factorial(d-2) == 2**(j-1)*factorial(j)*factorial(d-2*j)
            require(same_size == ((d, j) == (6, 3)), "involutions", d, j)
    # Strict lower bound on exp(200) by exact rational arithmetic.
    e200 = sum(Fraction(10**i, factorial(i)) for i in range(61))**20
    a, b, c = 27**54/e200, 27**117/e200**2, 27**27/e200**2
    require(0 < a < 1 and 0 < b < 1 and 0 < c < Fraction(1, 2))
    require(a + 5*b + 513*c < Fraction(1, 4))
    require(e200**2 > 8*27**54 and e200**2 > 24*4)
    require(6*27+27*26//2 == 513)
    return {"worst_parity_derangement_fractions": parity, "error_bounds": True}


def _supported_prime(p):
    return p > 101 and all(p % n for n in range(2, isqrt(p)+1))


def verify_prime(p, all_shears):
    require(_supported_prime(p), "prime", p)
    result = {"p": p, "contact_identities": contacts(p),
              "exceptional": exceptional(p, all_shears),
              "pair_quotients": pair_quotients(p),
              "ordered_quadratic_counts": ordered_two(p),
              "ordered_cubics": check_flips(p),
              "independent_lines_histogram": independent_lines(p)}
    result["target_counts_compared"] = (
        result["ordered_quadratic_counts"] + sum(result[m]["target_counts_compared"]
        for m in ("exceptional", "pair_quotients", "ordered_cubics")))
    return result


def cli(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--primes", type=int, nargs="+", default=[103, 107, 109, 113])
    parser.add_argument("--all-shears", action="store_true",
                        help="Use every e in the exceptional cubic tests.")
    args = parser.parse_args(argv)
    # Keep the field requirements of verify_prime, but validate every argument first.
    for p in args.primes:
        if not _supported_prime(p):
            parser.error(f"--primes: expected a prime greater than 101, got {p}")
    print(json.dumps({"all_shears": args.all_shears, **group_and_errors(),
                      "fields": [verify_prime(p, args.all_shears) for p in args.primes]},
                     indent=2))


if __name__ == "__main__":
    cli()
