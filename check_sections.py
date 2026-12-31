"""Finite checks for Hyperplanes missing a union of curves.

Field calculations use prime fields or quadratic extensions. The primes
are below the range of the asymptotic statements. Only the default p=5
cross-check evaluates coverage for *all* column pairs, including dependent
ones and repeated directions. At small primes the geometric counts are for
independent column pairs and three distinct directions. No probability
estimate or theorem relies on the sample results.

Run with Python 3.10+ and assertions enabled. Use --primes 5 for a short run.
"""
from fractions import Fraction
from math import comb, factorial, prod
from collections import Counter, defaultdict
from itertools import product, combinations, combinations_with_replacement
import argparse
import json


def projective(m, p):
    for j in range(m):
        for rest in product(range(p), repeat=m-1-j):
            yield (0,)*j + (1,) + rest


def canonical(a, p):
    scale = pow(next(x for x in a if x % p), -1, p)
    return tuple((v*scale) % p for v in a)


def rref(rows, p):
    data = {}
    for row in rows:
        a = list(row)
        for i in sorted(data):
            if a[i]:
                a = [(x-a[i]*y) % p for x, y in zip(a, data[i])]
        if not any(a):
            continue
        i = next(i for i, x in enumerate(a) if x)
        a = canonical(a, p)
        for j, b in data.items():
            if b[i]:
                data[j] = tuple((x-b[i]*y) % p for x, y in zip(b, a))
        data[i] = a
    return tuple(data[i] for i in sorted(data))


def line_masks(p, index):
    # The two rows run once through the reduced echelon forms.
    for i, j in combinations(range(4), 2):
        for coords in product(range(p), repeat=5-i-j):
            c = iter(coords)
            u = tuple(0 if t < i or t == j else 1 if t == i else next(c)
                      for t in range(4))
            v = tuple(0 if t < j else 1 if t == j else next(c) for t in range(4))
            yield (1 << index[v]) | sum(1 << index[tuple((x+s*y) % p
                    for x, y in zip(u, v))] for s in range(p))


def kernel(plane, p):
    pivots = [next(i for i, x in enumerate(row) if x) for row in plane]
    column, = set(range(4))-set(pivots)
    h = [0]*4
    h[column] = 1
    for i, row in zip(pivots, plane):
        h[i] = -row[column] % p
    return canonical(h, p)


def _supported_prime(p):
    return p > 3 and all(p % i for i in range(2, int(p**.5)+1))


def build(p):
    assert _supported_prime(p)
    D = next(i for i in range(2, p) if pow(i, (p-1)//2, p) != 1)
    index = {x:i for i, x in enumerate(projective(4, p))}
    lines = list(line_masks(p, index))
    assert len(set(lines)) == (p*p+1)*(p*p+p+1)
    dirs = [(1, x, y, (x*x-D*y*y)%p) for x, y in product(range(p),repeat=2)]
    norm = []
    sizes = Counter()
    seen = 0
    for h, i in index.items():
        vs = [j for j, a in enumerate(dirs) if sum(x*y for x,y in zip(a,h))%p == 0]
        sizes[len(vs)] += 1
        norm.append((1<<i, vs))
        n = len(vs)
        seen += n*(n-1)*(n-2)
    assert seen == p*p*(p*p-1)*(p*p-2)
    assert sizes == Counter({0:1, 1:p**2, p:p*(p+1), p+1:p*p*(p-1)})
    return D, index, lines, dirs, norm


def mul(a,b,D,p):
    x,y = a
    z,w = b
    return ((x*z+D*y*w)%p, (x*w+y*z)%p)


def label_table(dirs,D,p,chart):
    # For z=x+y*sqrt(D), write the inverse chart as either t=a*z or
    # t=a/(z-c). The label is (t, b*t^degree + l*t).
    a,b,degree,l,c = chart
    assert a%p and b%p
    labels = []
    for _,x,y,_ in dirs:
        if c is not None:
            x = (x-c)%p
            if (x,y) == (0,0):
                labels.append(None)
                continue
            r = pow(x*x-D*y*y, -1, p)
            x,y = (x*r)%p, (-y*r)%p
        t = (a*x%p, a*y%p)
        u = t
        for _ in range(degree-1):
            u = mul(u,t,D,p)
        labels.append(t+tuple((b*s+l*v)%p for v,s in zip(t,u)))
    assert len({z[:2] for z in labels if z is not None}) == p*p-(c is not None)
    return labels


def add3(a, b, c, p):
    return tuple((x+y+z)%p for x,y,z in zip(a,b,c))


def self_energy(p, data, labels):
    _, index, _, dirs, _ = data
    fibers = defaultdict(Counter)
    count = 0
    planes = Counter()
    active = [i for i,z in enumerate(labels) if z is not None]
    for i,j,k in combinations_with_replacement(active,3):
        z = add3(labels[i],labels[j],labels[k],p)
        span = rref([dirs[i],dirs[j],dirs[k]],p)
        d = len(span)
        assert d == len({i,j,k})
        mult = [0,1,3,6][d]
        fibers[z][span] += mult
        if d == 3:
            planes[z, index[kernel(span,p)]] += mult
        count += mult
    assert count == len(active)**3
    parts = Counter()
    for fiber in fibers.values():
        sub = list(fiber.items())
        for j,(A,n) in enumerate(sub):
            parts[len(A)] += n*n
            for B,m in sub[j+1:]:
                rank = 4 if len(A)==len(B)==3 else len(rref(A+B,p))
                parts[rank] += 2*m*n
    assert sum(parts.values()) == sum(sum(v.values())**2 for v in fibers.values())
    energy = sum(n*p**(12-2*rank) for rank,n in parts.items())
    plane_pairs = sum(n*n for n in planes.values())
    return dict(plane_pairs=plane_pairs, pair_ranks=dict(sorted(parts.items())), energy=energy,
                volume=p**12, normalized=round(energy/p**12,9))


def coverage(p, data, labels):
    _,index,lines,dirs,planes = data
    A,B,C = labels
    choices = defaultdict(int)
    for mask, part in planes:
        for i in part:
            if A[i] is None:
                continue
            x,y,z,w = A[i]
            for j in part:
                if i == j or B[j] is None:
                    continue
                t,u,v,h = B[j]
                a,b,c,d = x+t, y+u, z+v, w+h
                for k in part:
                    if k == i or k == j or C[k] is None:
                        continue
                    e,f,g,l = C[k]
                    choices[(a+e)%p,(b+f)%p,(c+g)%p,(d+l)%p] |= mask
    counts = Counter(choices.values())
    if len(choices) != p**4:
        counts[0] += p**4-len(choices)
    hist = Counter()
    for mask, n in counts.items():
        hist[mask.bit_count()] += n
    assert sum(hist.values()) == p**4
    # In dual P^3 an independent pair of columns gives a uniform line.
    by_normal = [0]*len(planes)
    for (x,y,z,w), ns in choices.items():
        bit = 1 << (((x*p+y)*p+z)*p+w)
        while ns:
            entry = ns & -ns
            by_normal[entry.bit_length()-1] |= bit
            ns ^= entry
    missed = 0
    for line in lines:
        covered = 0
        while line:
            entry = line & -line
            covered |= by_normal[entry.bit_length()-1]
            line ^= entry
        missed += p**4 - covered.bit_count()
    if p <= 7:
        assert missed == sum(n*sum(not (mask & x) for x in lines)
                             for mask,n in counts.items())
    total = p**4*len(lines)
    return dict(target_normal_pairs=sum(k*v for k,v in hist.items()),
                last_targets_with_no_plane=hist[0], min_planes=min(hist),
                max_planes=max(hist), missed=missed, total=total,
                fraction=round(missed/total,8))


def direct_cache(data,p):
    # A separate computation with actual column coordinates, no dual lines.
    _,_,_,dirs,_ = data
    columns = list(product(range(p),repeat=4))
    number = {a:i for i,a in enumerate(columns)}
    scalar = [[tuple(t*x%p for x in d) for t in range(p)] for d in dirs]
    indep = [sum(1<<j for j,b in enumerate(columns)
                 if any((a[i]*b[k]-a[k]*b[i])%p for i,k in combinations(range(4),2)))
             for a in columns]
    assert sum(m.bit_count() for m in indep) == (p**4-1)*(p**4-p)
    cache = {}
    for ids in combinations_with_replacement(range(len(dirs)),3):
        hist = Counter(number[add3(a,b,c,p)] for a,b,c in
                       product(*(scalar[i] for i in ids)))
        assert sum(hist.values()) == p**3
        assert len(set(hist.values())) == 1
        mask = sum(1<<j for j in hist)
        cache[ids] = (tuple(hist), mask, next(iter(hist.values())))
    return cache,indep


def direct(p,cache_indep,charts,geom,self_e=None):
    cache,indep = cache_indep
    valid = [[i for i,z in enumerate(A) if z is not None] for A in charts]
    sums = defaultdict(Counter)
    for i,j,k in product(*valid):
        target = add3(charts[0][i],charts[1][j],charts[2][k],p)
        sums[target][tuple(sorted((i,j,k)))] += 1
    all_hits = distinct_hits = energy = 0
    for fiber in sums.values():
        hits = [0]*p**4
        distinct = [0]*p**4
        weights = Counter()
        for ids, mult in fiber.items():
            cols,mask,multiplicity = cache[ids]
            for i in cols:
                hits[i] |= mask
            if len(set(ids)) == 3:
                for i in cols:
                    distinct[i] |= mask
            if self_e is not None:
                weights[mask] += mult*multiplicity**2
        all_hits += sum(m.bit_count() for m in hits)
        distinct_hits += sum((m&n).bit_count() for m,n in zip(distinct,indep))
        # A given mask contributes its weight on the square mask x mask.
        if self_e is not None:
            energy += sum(x*y*((a&b).bit_count()**2)
                          for a,x in weights.items() for b,y in weights.items())
    if self_e is not None:
        assert energy == self_e
    size = p**4*(p**4-1)*(p**4-p)
    scale = (p**2-1)*(p**2-p)
    assert geom["total"]*scale == size
    assert geom["missed"]*scale == size-distinct_hits
    assert all_hits-distinct_hits <= 3*p**8 + p**12-size
    return dict(missing_all=p**12-all_hits, all_targets=p**12,
                hits_distinct_independent=distinct_hits,
                checked_energy=energy if self_e is not None else None)


def circle_checks(p,data):
    D,_,_,dirs,_ = data
    # Compare power sums directly to Newton recurrences at v=0 and
    # at the actual product, computing the linear coefficient separately.
    def add(a,b):
        return ((a[0]+b[0])%p, (a[1]+b[1])%p)
    def scale(a,s):
        return (a[0]*s%p,a[1]*s%p)
    def times(a,b):
        return mul(a,b,D,p)
    one,zero = (1,0),(0,0)
    checked = 0
    for R in range(1,p):
        points = [(x,y) for _,x,y,n in dirs if n==R]
        assert len(points)==p+1
        for a,b,c in combinations_with_replacement(points,3):
            s = add3(a,b,c,p)
            t = scale((s[0],-s[1]),pow(R,-1,p))
            v = times(times(a,b),c)
            tv = add3(times(a,b),times(b,c),times(c,a),p)
            assert times(t,v)==tv
            powers = [one,s]
            P = [scale(one,3),s]
            deriv = [zero,zero]
            z = [a,b,c]
            for j in range(2,min(p,10)):
                powers.append(times(powers[-1],s))
                z = [times(x,y) for x,y in zip(z,(a,b,c))]
                P.append(add3(*z,p))
                prev = times(s,P[j-1])
                term2 = times(tv,P[j-2] if j>2 else scale(one,2))
                term3 = times(v,P[j-3]) if j>=3 else zero
                assert P[j]==add3(prev,scale(term2,-1),term3,p)
                # Independent derivative recurrence taken at v=0.
                derivative = add(times(s,deriv[-1]),
                                 scale(times(t,powers[j-2]),-2 if j==2 else -1))
                if j>=3:
                    derivative = add(derivative,scale(powers[j-3],3 if j==3 else 1))
                deriv.append(derivative)
                formula = scale(times(t,powers[j-2]),-j)
                if j>=3:
                    formula = add(formula,scale(powers[j-3],j))
                assert derivative == formula
                checked += 1
    return checked


def sieve_checks():
    # The 4h Bonferroni truncation and its simultaneous lower polynomial.
    examples = 0
    for blocks in (1,2,3,4):
        for counts in product(*(range(4*(2**j)+5) for j in range(blocks))):
            upper = []
            errors = []
            for j,n in enumerate(counts):
                K = 4*(2**j)
                upper.append(sum((-1)**i * comb(n,i) for i in range(K+1)))
                errors.append(comb(n,K+1))
            plus = prod(upper)
            minus = plus - sum(b*prod(upper[:j]+upper[j+1:])
                               for j,b in enumerate(errors))
            assert minus <= int(not any(counts)) <= plus
            examples += 1
    # Finite rational bounds for the model tail.
    H = [1,2,4,8]
    small = sum(Fraction(3**h*h**(4*h+1),factorial(4*h+1)) for h in H)
    tail = Fraction(3,4)*Fraction(2,3)**16
    assert small < Fraction(421,10000) and small+tail < Fraction(44,1000)
    assert 3*(Fraction(272,100)/4)**4 < Fraction(2,3)
    # Round up the three transfer terms at P=2, comparing integer powers.
    assert 2**17*20**3 > 1000**3
    assert 2**115 > 5000**9
    assert 2**139 > 2000000**3
    assert Fraction(20,1000)+Fraction(1,1000)+Fraction(1,1000000) < Fraction(22,1000)
    profiles = 0
    for m in range(1,1000):
        for d in (2,3,4,5,6,7,8,11,101):
            # Extremal prefix bound at equal degrees. Mixed degrees
            # follow analytically by summation by parts.
            h = 1 << (m.bit_length()-1)
            assert 4*(2*h-1)+1 <= 8*m
            assert (2*d)**(3*min(8,d)) <= d**32
            profiles += 1
    return dict(block_count_vectors=examples, degree_prefix_bounds=profiles,
                first_four=str(small), geometric_tail=str(tail))


def permutations(n):
    return n, 9*n*(n-1), 6*n*(n-1)*(n-2)


def label_pairs(p,labels,indices):
    hist = Counter()
    for i,j,k in combinations_with_replacement(indices,3):
        hist[add3(labels[i],labels[j],labels[k],p)] += (1 if i==k else
                                     3 if i==j or j==k else 6)
    assert sum(hist.values()) == len(indices)**3
    return sum(x*x for x in hist.values())


def sharp_energy(p,data,labels,quadratic=False,known=None):
    # Independent formula via the energy on each plane, without any
    # row reduction. The T and J of the article are counted directly.
    _,_,_,_,planes = data
    valid = [i for i,z in enumerate(labels) if z is not None]
    n = len(valid)
    T = label_pairs(p,labels,valid)
    P1,P2,P3 = permutations(n)
    extra = Counter()
    for _,part in planes:
        if len(part)<3:
            continue
        indices = [i for i in part if labels[i] is not None]
        count = label_pairs(p,labels,indices)
        remainder = count - sum(permutations(len(indices)))
        assert remainder >= 0
        extra[len(part)] += remainder
        if quadratic:
            assert n == p*p
            if len(part)==p:
                assert count == p**4+p**3-p**2
            else:
                assert len(part)==p+1
                # A centered circle supports sum-zero triples iff
                # the norm-one group contains the two primitive cube roots.
                z = 2*(p+1) if p%3==2 else 0
                assert remainder == z*(z-6)
    J = sum(extra.values())
    if quadratic:
        M = p*p
        assert T == M**4+M**3-M**2
    E = (p**4*T + (p**10-p**4)*P1 + (p**8-p**4)*P2 +
         (p**6-p**4)*(P3+J))
    lower = n**6 + (p**10-p**4)*P1 + (p**8-p**4)*P2 + (p**6-p**4)*P3
    assert E >= lower
    if known is not None:
        assert E == known["energy"]
        assert known["pair_ranks"] == {1:P1,2:P2,3:P3+J,4:T-P1-P2-P3-J}
    return dict(n=n, label_pairs=T, nonpermutation_plane_pairs=J,
                by_full_plane_size=dict(sorted(extra.items())),
                exact_lower_bound=lower, energy=E, normalized=round(E/p**12,9))


def orbit_counts(p):
    # For the two affine charts t -> t, compute the exact contributions
    # to J separately. A scalar of prescribed norm takes the unit circle
    # to any other nonzero radius. Within that circle, each nonzero norm
    # class of sums is an orbit under multiplication by the norm-one group.
    assert _supported_prime(p)
    D = next(i for i in range(2,p) if pow(i,(p-1)//2,p)!=1)
    reps = {}
    C = []
    for x in range(p):
        for y in range(p):
            k = (x*x-D*y*y)%p
            if k not in reps:
                reps[k] = (x,y)
            if k == 1:
                C.append((x,y))
    assert len(C)==p+1 and len(reps)==p
    sizes = [1]+[p+1]*(p-1)
    totals = [0]*p
    for x,y in C:
        for u,v in C:
            totals[((x+u)**2-D*(y+v)**2)%p] += 1
    assert all(n%k==0 for n,k in zip(totals,sizes))
    pairs = [n//k for n,k in zip(totals,sizes)]
    assert pairs[0]==p+1 and max(pairs[1:])<=2
    triples = []
    for r in range(p):
        x,y = reps[r]
        triples.append(sum(pairs[((x-u)**2-D*(y-v)**2)%p] for u,v in C))
    assert sum(k*n for k,n in zip(sizes,triples))==(p+1)**3
    if p<=13:
        explicit = Counter(add3(a,b,c,p) for a,b,c in product(C,repeat=3))
        assert all(explicit[x,y]==triples[(x*x-D*y*y)%p] for x in range(p)
                   for y in range(p))
    circle_e = sum(k*n**2 for k,n in zip(sizes,triples))
    zero_triples = 2*(p+1)*(p%3==2)
    assert triples[0] == zero_triples
    zero_extra = zero_triples*(zero_triples-6)
    W = lambda n: sum(permutations(n))
    T2 = lambda m: m**4 + m**3 - m**2
    T3 = lambda m: m**4 + 5*m**3 - 10*m**2 + 5*m
    line2 = p*(p+1)*(T2(p)-W(p))
    line3 = (p+1)*(T3(p)-W(p))
    circle2 = p**2*(p-1)*zero_extra
    circle3 = (p-1)*(circle_e-W(p+1)-zero_extra)
    result = dict(p=p,unit_circle_energy=circle_e)
    M = p*p
    a,b,c = permutations(M)
    for name,T,line,circle,limit in [
            ("quadratic",T2(M),line2,circle2,18),
            ("cubic",T3(M),line3,circle3,17)]:
        energy = (p**4*T + (p**10-p**4)*a + (p**8-p**4)*b +
                  (p**6-p**4)*(c+line+circle))
        result[name] = dict(line=line,circle=circle,T=T,energy=energy,
                            normalized=round(energy/p**12,10),
                            scaled_difference=round((energy-limit*p**12)/p**11,8))
    return result


def main(p):
    data = build(p)
    eta,index,lines,dirs,planes = data
    base = (1,1,2,0,None)
    variants = [
        (base,base), (base,(-1,-1,2,0,None)),
        ((1,2,2,0,None),(1,3,2,0,None)),
        ((1,1,2,1,None),(1,1,2,2,None)),
        ((1,1,2,0,0),(2,-1,2,0,1)),
        ((-1,2,3,2,None),(2,1,2,1,0)),
        ((1,-1,3,1,1),(-1,2,3,-1,2)),
    ]
    A = label_table(dirs,eta,p,base)
    extra = (-1,2,3,-1,2)
    E = label_table(dirs,eta,p,extra)
    basic_energy = self_energy(p,data,A)
    extra_energy = self_energy(p,data,E) if p<=7 else None
    cubic = label_table(dirs,eta,p,(1,1,3,0,None))
    sharp = dict(quadratic=sharp_energy(p,data,A,True,basic_energy),
                 cubic=sharp_energy(p,data,cubic,False,
                     self_energy(p,data,cubic) if p<=7 else None),
                 shifted_cubic=sharp_energy(p,data,E,False,extra_energy))
    exact = orbit_counts(p)
    for label in ("quadratic","cubic"):
        obs = sharp[label]
        expected = exact[label]
        assert expected["energy"] == obs["energy"]
        assert expected["T"] == obs["label_pairs"]
        assert expected["line"] == obs["by_full_plane_size"][p]
        assert expected["circle"] == obs["by_full_plane_size"][p+1]
    direct_data = direct_cache(data,p) if p==5 else None
    results = []
    for c1,c2 in variants:
        B,C = [label_table(dirs,eta,p,c) for c in (c1,c2)]
        entry = dict(charts=[base,c1,c2],**coverage(p,data,[A,B,C]))
        if direct_data:
            entry["direct"] = direct(p,direct_data,[A,B,C],entry,
                  basic_energy["energy"] if c1==c2==base else None)
        results.append(entry)
    extra_test = None
    if direct_data:
        extra_test = direct(p,direct_data,[E,E,E],coverage(p,data,[E,E,E]),
                            extra_energy["energy"])
    return dict(p=p,eta=eta,sharp=sharp,orbit=exact,planes=len(planes),lines=len(lines),
                base_energy=basic_energy, extra_chart=extra, extra_energy=extra_energy,
                extra_direct=extra_test, circle_identities=circle_checks(p,data),
                tests=results)


def cli(argv=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument('--primes',default='5,7,11,13')
    args = parser.parse_args(argv)
    try:
        fields = [int(value) for value in args.primes.split(',')]
    except ValueError:
        parser.error("--primes: expected a comma-separated list of integers")
    for p in fields:
        if not _supported_prime(p):
            parser.error(f"--primes: expected a prime greater than 3, got {p}")
    sizes = (17,19,31,61,97,101,251,257,503,601,1009,1013,2017,2027)
    print(json.dumps({"sieve": sieve_checks(),
                      "larger_orbits": [orbit_counts(p) for p in sizes],
                      "fields":[main(p) for p in fields]},
                     indent=2,sort_keys=True))


if __name__ == '__main__':
    cli()
