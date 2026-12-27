"""Exact finite checks for 'Selecting a factor from a product in a finite torus'.
Python 3.10+, standard library.  The bounds of the paper are asymptotic.
"""
from itertools import product, permutations, combinations
from math import factorial
from collections import Counter
import json
from random import Random


class Field:
    def __init__(self, q):
        self.q = q
        self.el = range(q)
        self.nz = range(1, q)
        self.two = q in (4, 8, 16, 32, 64)
        if self.two:
            poly = {4: 7, 8: 11, 16: 19, 32: 37, 64: 67}[q]

            def mul(x, y):
                z = 0
                while y:
                    if y & 1:
                        z ^= x
                    x <<= 1
                    if x >= q:
                        x ^= poly
                    y >>= 1
                return z

            self.add = [[i ^ j for j in self.el] for i in self.el]
            self.mul = [[mul(i, j) for j in self.el] for i in self.el]
        else:
            assert all(q % i for i in range(2, q))
            self.add = [[(i+j) % q for j in self.el] for i in self.el]
            self.mul = [[(i*j) % q for j in self.el] for i in self.el]
        self.neg = [row.index(0) for row in self.add]
        self.inv = [None] + [self.mul[i].index(1) for i in self.nz]
        self.sub = [[self.add[i][self.neg[j]] for j in self.el] for i in self.el]

    def prod(self, items):
        a = 1
        for b in items:
            a = self.mul[a][b]
        return a

    def sum(self, items):
        a = 0
        for b in items:
            a = self.add[a][b]
        return a

    def power(self, x, n):
        return self.prod([x]*n)

    def norm(self, vec):
        inv = self.inv[next(z for z in vec if z)]
        return tuple(self.mul[inv][z] for z in vec)

    def pair(self, x, y):
        return self.sum(self.mul[u][v] for u, v in zip(x, y))


def parameters(F, labels):
    return [x for x in F.el if x not in labels] + [None]


def line(F, t, labels):
    if t is None:
        return (1,)*len(labels)
    return tuple(F.sub[t][a] for a in labels)


def chart(F, a, b, h):
    n = len(a)-2
    v = [F.prod(F.sub[x][y] for y in b if y != x) for x in b]
    d = [F.inv[F.mul[h[i]][v[i]]] for i in range(n+2)]
    return v, d


def image(F, a, b, d, t, ss):
    inv = line(F, t, a)
    pos = [line(F, s, b) for s in ss]
    return F.norm([F.prod([x, F.inv[y]] + [col[i] for col in pos])
                   for i, (x, y) in enumerate(zip(d, inv))])


def invert(F, a, b, h, Y):
    W = [F.mul[y][c] for y, c in zip(Y, h)]
    A = F.sum(W)
    B = F.pair(W, a)
    if not (A or B):
        return 'base', ()
    t = None if A == 0 else F.mul[B][F.inv[A]]
    if t in a:
        return 'puncture', ()
    Z = tuple(F.mul[z][u] for z, u in zip(W, line(F, t, a)))
    assert F.sum(Z) == 0
    return t, F.norm(Z)


def cross(F, a):
    x, y, z, t = a
    return F.prod((F.sub[x][y], F.sub[z][t],
                   F.inv[F.sub[x][z]], F.inv[F.sub[y][t]]))


def vertices(F, a, b, h):
    n = len(a)-2
    d = 2*(n-1)
    I = list(range(n+2))
    w = {}
    for i, j in combinations(I, 2):
        outside = [z for z in I if z not in (i, j)]
        factor = F.prod([h[i], h[j], F.sub[a[i]][a[j]], F.sub[b[i]][b[j]]])
        vand = F.prod(F.sub[b[x]][b[y]] for x, y in combinations(outside, 2))
        w[i, j] = w[j, i] = F.prod((F.power(factor, d), vand, vand))
    checked = 0
    for i, j, k, l in permutations(I, 4):
        x = cross(F, [a[u] for u in (i, j, k, l)])
        y = cross(F, [b[u] for u in (i, j, k, l)])
        lhs = F.prod([w[i, j], w[k, l], F.inv[w[i, k]], F.inv[w[j, l]]])
        assert lhs == F.prod([F.power(x, d), F.power(y, d+2)])
        assert cross(F, [a[u] for u in (i, l, k, j)]) == F.sub[1][x]
        checked += 1
    return checked


def study(q, r, seed):
    F = Field(q)
    rng = Random(seed)
    n = r-1
    labels = lambda: rng.sample(list(F.el), r+1)
    a, b = labels(), labels()
    h = [rng.choice(F.nz) for _ in a]
    v, d = chart(F, a, b, h)
    apos = parameters(F, b)
    amin = parameters(F, a)
    # Interpolate f through the product of linear factors.  The root table
    # contains exactly the split forms, including roots at infinity.
    roots = {}
    direct = Counter()
    for ss in product(apos, repeat=n):
        factors = [line(F, s, b) for s in ss]
        Z = F.norm([F.prod([F.inv[z]] + [c[i] for c in factors]) for i, z in enumerate(v)])
        assert F.sum(Z) == 0
        key = tuple(sorted(q if x is None else x for x in ss))
        if Z in roots:
            assert roots[Z] == key
        roots[Z] = key
        for t in amin:
            Y = image(F, a, b, d, t, ss)
            direct[Y] += 1
            u, invZ = invert(F, a, b, h, Y)
            assert u == 'base' or (u == t and invZ == Z)
    base = puncture = good = multi = covered = 0
    for tail in product(F.nz, repeat=r):
        Y = (1,) + tail
        t, Z = invert(F, a, b, h, Y)
        if t == 'base':
            base += 1
            continue
        if t == 'puncture':
            assert not direct[Y]
            puncture += 1
            continue
        good += 1
        if Z not in roots:
            assert not direct[Y]
            continue
        covered += 1
        count = factorial(n)
        for z in Counter(roots[Z]).values():
            count //= factorial(z)
        assert direct[Y] == count
        if count < factorial(n):
            multi += 1
    assert len(amin) == q-r
    assert sum(direct.values()) == (q-r)**r
    assert base + puncture + good == (q-1)**r
    return dict(q=q, r=r, total=(q-1)**r, base=base, base_covered=len(direct)-covered,
                puncture=puncture, nonbase_covered=covered, repeated=multi,
                tuples=sum(direct.values()), vertices=vertices(F, a, b, h))

def loops():
    checked = 0
    for r in range(3, 10):
        for pivot in [1, r-1]:
            j = 1 if pivot == 1 else r-3
            # At pivot r-1 the left side has r-1 letters.
            word = [j, j+1]*3
            for b in [pivot, 3-pivot] if r == 3 else [pivot]:
                order = list(range(r+1))
                slots = order.copy()
                for s in word:
                    order[s], order[s+1] = order[s+1], order[s]
                    if b not in (s, s+1):
                        slots[s], slots[s+1] = slots[s+1], slots[s]
                assert order == list(range(r+1))
                a = 2 if pivot == 1 else r-3
                if b == pivot:
                    order[a], order[a+1] = order[a+1], order[a]
                assert order == slots
                checked += 1
    return checked


def face(q):
    # In characteristic two a quadratic numerator P in three variables
    # divided by L^2 is Artin--Schreier trivial on each coordinate line
    # if, after clearing square terms, the three off-diagonal coefficients
    # form a cut on each pair of labels.  Check all possible triples.
    # Normalize L=X+Y+Z by scaling, remove squares modulo AS.
    F = Field(q)
    assert F.two
    cnt = simple = 0
    for a, b, c in product(F.el, repeat=3):
        cnt += 1
        # The pole on each line has nonzero simple coefficient unless
        # sqrt(coef) is 0 or 1.  P gives a square modulo L iff a+b+c=0.
        roots = [next(x for x in F.el if F.mul[x][x] == d) for d in (a, b, c)]
        lines = all(F.add[x][y] == 0 for x, y in zip(roots, (a, b, c)))
        if lines and F.sum((a, b, c)) == 0:
            simple += 1
            assert (a, b, c) in {(u ^ v, u ^ w, v ^ w)
                                 for u, v, w in product((0, 1), repeat=3)}
    assert simple == 4
    return dict(q=q, triples=cnt, passing=simple)



def wild_vertical(q):
    F = Field(q)
    rng = Random(112233+q)
    a, b = [rng.sample(list(F.el), 4) for _ in range(2)]
    h = [rng.choice(F.nz) for _ in a]
    v, d = chart(F, a, b, h)
    square = {x: F.mul[x][x] for x in F.el}
    sqrt = {v: k for k, v in square.items()}
    old_b = [sqrt[x] for x in b]
    old_v = [sqrt[x] for x in v]
    old_h = [F.inv[F.mul[x][y]] for x, y in zip(d, old_v)]
    assert chart(F, a, old_b, old_h)[1] == d
    # Compare the reduced old discriminant with the leading new coefficient
    # on the six pairs of monomials. Compute the reduced coefficients as
    # the middle coefficient of each specialized quadratic.
    def coeff(B, H, middle):
        c = []
        for i, j in combinations(range(4), 2):
            z = F.prod([H[i], H[j], F.sub[a[i]][a[j]], F.sub[B[i]][B[j]]])
            if middle:
                k, l = [w for w in range(4) if w not in (i, j)]
                z = F.mul[z][F.sub[B[k]][B[l]]]
            c.append(z)
        return F.norm(c)
    assert coeff(old_b, old_h, True) == coeff(b, h, False)
    assert coeff(old_b, old_h, True) != coeff(b, h, True)
    tested = regular = 0
    for t, w in product(parameters(F, a), parameters(F, b)):
        u = None if w is None else sqrt[w]
        Y = image(F, a, b, d, t, (None, w))
        assert Y == image(F, a, old_b, d, t, (u, u))
        tested += 1
        if w is not None and invert(F, a, b, h, Y)[0] != 'base':
            t0, z = invert(F, a, old_b, old_h, Y)
            if t0 == 'base':
                continue
            assert t0 == t
            # At the old labels, the quadratic is proportional to X^2+w.
            assert F.norm([F.mul[x][y] for x, y in zip(z, old_v)]) == F.norm(
                [F.add[x][w] for x in b])
            regular += 1
    return dict(q=q, inputs=tested, checked_old_quadratics=regular)


def paired():
    F = Field(16)
    a = [0, 1, 6, 7]  # The subfield with four elements.
    assert sorted(x for x in F.el if F.power(x, 4) == x) == a
    h = d = [1]*4
    assert chart(F, a, a, h)[1] == d
    p = parameters(F, a)
    split = set()
    for u, w in product(p, repeat=2):
        if u != w:
            split.add(F.norm([F.mul[x][y] for x, y in
                               zip(line(F, u, a), line(F, w, a))]))

    def evaluate(Y):
        t, z = invert(F, a, a, h, Y)
        middle = F.sum(F.mul[x][y] for x, y in combinations(Y, 2))
        if t in ('base', 'puncture') or middle == 0:
            return None
        return 'yes' if z in split else 'no'
    ct = Counter()
    for y in product(F.nz, repeat=3):
        Y = (1,) + y
        back = tuple(F.inv[x] for x in Y)
        pair = evaluate(Y), evaluate(back)
        if None not in pair:
            ct['-'.join(pair)] += 1
    assert ct == {'yes-yes': 330, 'yes-no': 336, 'no-yes': 336, 'no-no': 888}
    return dict(q=16, all_targets=15**3, regular_pairs=sum(ct.values()), split=ct)


def carries():
    count = inside = 0
    for r in (2, 3, 4, 5):
        for Q in (2, 3, 4):
            powers = [Q**j for j in range(r)]
            for totals in product(range(r*(Q-1)+1), repeat=r):
                count += 1
                t = sum(c*z for c, z in zip(totals, powers))
                c = 0
                for j, z in enumerate(totals):
                    assert 0 <= c < r and 0 <= z//Q < r
                    c, a = divmod(z+c, Q)
                    assert (t//powers[j]) % Q == a
                assert c == t//Q**r
                inside += c == 0
    return dict(sums=count, in_range=inside)


def circle():
    # A reciprocal line has no linear dependence in the first three
    # coordinates, by evaluation at the omitted roots.  In norm-one groups
    # a line therefore has at most two points.  Enumerate parameters.
    out = []
    for q in (4, 8):
        F = Field(q*q)
        roots = {z for z in F.nz if F.power(z, q+1) == 1}
        assert len(roots) == q+1
        tested = peak = 0
        # All translated parameter lines with the three fixed labels
        # 0,1,infinity in the affine torus chart.
        for u, v in product(F.nz, repeat=2):
            n = sum(F.mul[u][z] in roots and F.mul[v][F.sub[z][1]] in roots
                    for z in F.el)
            tested += 1
            peak = max(peak, n)
        assert peak == 2
        out.append(dict(q=q, lines=tested, peak=peak))
    return out



def sharp_block(Q, r):
    # Complex radix-Q case. Work with integer exponents throughout.
    # Enumerate both group products and integer sums including all repeats.
    rng = Random(9999*Q+r)
    m = 1
    while (m+1)**(2*r) <= Q**(2*r-1):
        m += 1
    lo = (Q+4*r-1)//(4*r)
    hi = Q//(2*r)
    assert 0 < lo <= hi and r*(hi+1) <= Q

    def point(v):
        return (v,) + tuple(rng.randrange(Q) for _ in range(r-2)) + (rng.randint(lo, hi),)

    X0 = sorted({point(0) for _ in range(m)})
    X1 = [point(v) for v in range(1, Q)]
    X = X0+X1
    weights = [Q**j for j in range(r)]
    enc = {x: sum(u*v for u, v in zip(weights, x)) for x in X}
    sums = Counter()
    reps = Counter()
    products_at = {}
    low = set()
    for seq in product(X0, repeat=r-1):
        low.add(tuple(sum(c) % Q for c in zip(*seq)))
    selected = set()
    direct = set()
    for seq in product(X, repeat=r):
        code = tuple(sum(c) % Q for c in zip(*seq))
        n = sum(enc[x] for x in seq)
        assert 0 <= n < Q**r and n % Q == code[0]
        sums[n] += 1
        reps[code] += 1
        products_at.setdefault(n, set()).add(code)
        if seq[0][0] and all(x[0] == 0 for x in seq[1:]):
            assert n % Q == seq[0][0]
            direct.add(code)
            selected.add(n)
    energy = lambda c: sum(z*z for z in c.values())
    assert len(direct) == len(X1)*len(low)
    assert len(selected)*r**(r-1) >= len(direct)
    assert max(map(len, products_at.values())) <= r**(r-1)
    assert energy(sums) <= r**(r-1)*energy(reps)
    assert energy(reps) <= r**r*energy(sums)
    return dict(Q=Q, r=r, m=m, n0=len(X0), n1=len(X1),
                tuples=len(X)**r, integer_targets=len(selected),
                distinct_products=len(direct), integer_energy=energy(sums),
                product_energy=energy(reps))


def run():
    ns = [(7, 3), (8, 3), (11, 3), (13, 3), (16, 3), (19, 3), (23, 3),
          (32, 3), (7, 4), (8, 4), (11, 4), (13, 4), (16, 4),
          (7, 5), (8, 5), (11, 5), (8, 6)]
    data = [study(q, r, 1192 + 11*q+r) for q, r in ns]
    blocks = [sharp_block(Q, r) for Q, r in (
        (11, 2), (16, 2), (24, 2), (13, 3), (18, 3), (24, 3), (13, 4), (16, 4))]
    print(json.dumps(dict(blocks=blocks, block_tuples=sum(z['tuples'] for z in blocks),
                          tests=data, targets=sum(x['total'] for x in data),
                          tuples=sum(x['tuples'] for x in data),
                          vertices=sum(x['vertices'] for x in data), loops=loops(),
                          wild=[wild_vertical(q) for q in (8, 16, 32, 64)],
                          paired=paired(), carries=carries(), circle=circle(),
                          faces=[face(q) for q in (4, 8, 16, 32)]),
                     indent=2, sort_keys=True))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are active')
    run()
