# Common gaps in weighted sums of the cubic moment curve

**Lidia López Sanz · December 2026 · Partial result on [Erdős problem 1192](https://www.erdosproblems.com/1192)**

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Run the finite checks](check.py) · [Expected output](checks.json)

Erdős asks whether, for every order $r \ge 2$, there exists an asymptotic additive basis whose ordered representation counts satisfy $\sum_{n\le x}f_r(n)^2=O_r(x)$. The unrestricted question remains open. The original paper and supplement concern cubic curves in order three. The following table links the nine manuscripts in the order written.

| Manuscript | Main question |
| --- | --- |
| [Weighted sums](paper.pdf) | Can scalar copies of a cubic moment curve give an efficient basis? |
| [Independent transformations](supplement.pdf) | What if each input uses its own affine map? |
| [Recovery in additive digits](recovery.pdf) | How many summands can rational formulas select? |
| [Truncated units](units.pdf) | Which small product spans force a loss of coverage? |
| [Hyperplane sections](sections.pdf) | Can a construction using two columns on each line give full coverage? |
| [Uniform projections](projections.pdf) | What energy is forced by exact equidistribution? |
| [Periods and Fourier support](cyclic.pdf) | Which translation periods can mixed cyclic sums have? |
| [Selection in a finite torus](toric.pdf) | What can a list of rules recover from exponentiated digits? |
| [Partitions and repeated summands](partitions.pdf) | What happens when adding an extra point from a class causes little expansion at many scales? |

## Partitions, repeated summands and the mean square of an additive basis

[Read the note](partitions.pdf) · [LaTeX source](partitions.tex) · [Finite checks](check_partitions.py) · [Expected output](partitions-checks.json)

Let $A$ have $n$ points in any abelian group. Write $E_r(A)$ for the number of ordered pairs of $r$-tuples with equal sum, $r\ge2$. For each $2\le N\le n$, split $A$ into at most $BN$ classes of size at most $n/N$. Given an ordered list of $r$ classes, add them and include **one extra copy of one class**. The two points from that class are chosen independently. Take the smallest possible cardinality over the choice of class to repeat and the signs of all $r+1$ terms. Let $Y_N$ be the sum of these minima over the ordered lists of classes. Then

$$
\sum_{N=2}^{n} \frac{n^r}{Y_N N\log(2N)} \ll_{r,B} \frac{E_r(A)}{n^r}.
$$

* If $Y_N=O(n^r)$ at every scale then $E_r(A)\gg n^r\log\log n$. The order is sharp even among sets of positive integers covering a whole interval of length comparable to $n^r$ by $r$-fold sums. The examples work even if each minimum is replaced by a maximum.
* The partitions at different scales can be unrelated. Equation (11) in the note controls the sum of the maxima of $n^r/Y_N$ over the separate ranges $2^{2^j}\le N<2^{2^{j+1}}$. The weighted version permits a fixed success probability at each selected scale. It allows a joint grouping of the other inputs after the class of the first input is known.
* **For problem 1192**, take $A$ to be the prefix through $x$ of a basis meeting the requested mean-square bound. Then $Y_N\le Cx$ can occur in only a bounded number of these ranges, uniformly in $x$. Even a fixed positive fraction of a prefix obeys this restriction. The note does not show that an arbitrary thin basis of order three or higher must produce enough of these ranges to rule out the requested bound.

The example adapts a [Vandermonde construction by codex176743](https://github.com/conjectures-io/conjectures-contribution/blob/f09936831f1b892a09e0c2ce3325bcbcf7100545/contributions/erdos-1192/da0f753c24cd3050928a0f61f595be5afc0a841ddcdcc5b2c66a3f57c95da24e/sources.md) which already attains a square sum of order $x\log\log x$. The new inequality detects this loss by counting sums of classes, without assuming that any group projection or lift is available.

## Selecting a factor from a product in a finite torus

[Read the note](toric.pdf) · [LaTeX source](toric.tex) · [Finite checks](check_toric.py) · [Expected output](toric-checks.json)

Suppose that $B$ has $O(Q^r)$ pairs of ordered $r$-tuples with equal product in a product of $r$ cyclic groups of order $Q$. A rule at a target tries to return a factor in **some** representation by $r$ points of $B$. The representation and the choice of rule may vary with the target.

* In $(\mathbb F_q^\times)^r$, with $Q=q-1$ and $r\ge3$, any list of $m$ rational rules with degree bounds $D_j$ misses at least $q^r\exp(-L m)$ targets if $\sum_j\log(2D_j)\le c\log q$. Here $c,L>0$ depend only on $r$ and the energy constant. In particular full coverage at bounded degree requires at least a constant times $\log q$ rules. A single degree-one rule can succeed on a positive proportion.
* With complex $Q$th roots of unity for **any radix** $Q$, or over the norm-one group of order $q+1$ in a quadratic extension of finite fields, a nonconstant bounded-degree scalar rule can match a prescribed label of the first factor on at most $O(Q^{r-(r-1)/(2r)})$ tuples for $r\ge2$. The exponent is sharp even for injective labels and distinct products. For order three the exponent is $8/3$. The note also gives a bound for growing degrees.
* The restrictions apply to integer digits encoded by powers of a generator. An integer example with linear mean square attains the stated order along the radices $Q=4^j$ using one fixed injective label function and the same degree-one rule. Making the examples bases is conditional on existence of a basis with the required mean square.

The proof classifies rational selection on nondegenerate varieties. It groups product maps by their discriminant divisors and counts points after excluding other groups, including the case of characteristic two. For roots of unity, the sharp scalar estimate combines two bounds on incidences using Fourier projection and a description of translates on which a rational function is constant. The existence of a basis without such rules remains open.

## Periods and common Fourier support of mixed cyclic sums

[Read the note](cyclic.pdf) · [LaTeX source](cyclic.tex) · [Finite checks](check_cyclic.py) · [Expected output](cyclic-checks.json)

Take nonempty subsets $A_1,\ldots,A_r$ of $\mathbb Z/N\mathbb Z$, $r\ge2$. Let $H$ count the translations preserving the mixed representation function $1_{A_1}*\cdots*1_{A_r}$, and let $K$ be the geometric mean of the individual ratios $E_r(A_i)/|A_i|^r$. For every prime power $p^h$ dividing $H$,

$$
K\ge\frac{(1-p^{-(1-1/r)})^r}{r}h p^{1-1/r}.
$$

In particular $K$ is at least a constant depending on $r$ times $(1+\log H)^{1-1/r}$. If every residue has exactly $b>0$ mixed representations, the union has energy at least $bNK$. These bounds allow unequal sizes and overlapping sets. The proof samples independent generators of a common character subgroup above a cutoff and independent characters of the cutoff subgroup otherwise.

* **One prime.** For $N=p^k$ with $p$ prime and $1\le h\le k$, the optimal order of $K$ subject to $p^h\mid H$ is $(h+1)p^{(r-1)/2}$ for $h\ge r-1$. Theorem 6 gives the other exponents for small $h$. For an exact onefold factorization and $r\mid k$, the least possible energy of the union has order $N(k+1)p^{r-1}$. If $k$ has nonzero remainder $s$ modulo $r$, add the term $Np^{2r-s-1}$ inside the order estimate.
* **Two primes.** For an odd prime $p$ and $N=p^h 2^{(r-1)\lfloor h\log_2 p\rfloor}$, the optimal order for union energy in an exact onefold factorization is $Nh p^{1-1/r}$. The construction interleaves binary places between places of radix $p$.
* **Spectrum.** If $K\le B$, all $r$ indicators have nonzero Fourier transform on the entire orbit of some order $d\mid N$ with $N/d\le(\log(3N))^{c(r,B)}$. The exponent cannot be chosen using $r$ alone. The examples in Theorem 11 have trivial stabilizer and meet an energy bound on every initial interval.

**For problem 1192**, take $r$ nonempty subsets of $A\cap[0,N)$ in a basis meeting the requested square-mean estimate, and allow separate invertible affine changes modulo $N$. If the product of their sizes is at least a fixed positive multiple of $N$, the mixed counts have a bounded number of periods and satisfy the common-order conclusion. This applies in particular if the mixed sum covers the group. Positive counts need not be constant. The existence question remains open for general order.

The note draws on the [projection estimate for prime-power chains](https://github.com/conjectures-io/conjectures-contribution/blob/f09936831f1b892a09e0c2ce3325bcbcf7100545/contributions/erdos-1192/da0f753c24cd3050928a0f61f595be5afc0a841ddcdcc5b2c66a3f57c95da24e/sources.md), the [random digit construction of OpenAI Codex and Cinna Davis](https://github.com/1337isnot1337/solved-conjectures/blob/98d50f2adf8efea92fd6b48e3e868e08827f21cc/research/erdos-1192-square-mean-bases/README.md), and the [residue estimates and examples of Ibáñez Sánchez](https://erdosproblemaday.com/submission/j9lsjo). The periodicity result is about the output of the convolution. The chain and mixed-radix arguments also specify the dependence on the prime.

## Uniform projections and additive energy

[Read the note](projections.pdf) · [LaTeX source](projections.tex) · [Finite checks](check_projections.py) · [Expected output](projections-checks.json)

For a nonempty set $S\subseteq\mathbb F_p^n$ and a uniformly random linear form, including zero, let $\delta$ be the probability that every field element occurs equally often on $S$. For every prime $p$ and all $n,r\ge3$,

$$
E_r(S)\ge 10^{-9}\delta^3 p^4 |S|^{r-3}.
$$

Here $E_r$ counts pairs of ordered $r$-tuples with equal sum. Hence at energy at most $Cp^r$ the Fourier transform of the indicator vanishes on at most a $1000(C/p)^{1/3}$ fraction of the frequencies. **For problem 1192**, this applies to every nonempty subset of the base-$p$ digit vectors of $A\cap[0,p^r)$, even with a separate invertible affine map on each subset. An exactly constant convolution of their nonempty indicators requires at least a constant times $p^{1/3}$ factors for fixed $A,r$. This is a necessary condition on one route to constructing a basis. Positivity on its own does not force that convolution to be constant.

The proof bounds the number of transverse pairs on space curves with a given direction. For $p$ points spanning affine dimension at least three, $\delta\ge1000p^{-1/3}$ forces a cover by at most $9/\delta$ lines through one point of the set.

The note also studies the growing-dimension question raised in [Chen, Theorem C and the paragraph following it](https://hexagonmath.org/2612.04926v1). For $p$ points affinely spanning $\mathbb F_p^n$, let $M(p,n)$ be the largest possible number of bijective linear forms up to scaling, and put $Q(p,n)=n!(p-1)^{n-1}/n^n$.

* For $3\le n\le\sqrt{\log p}/5$, the bound $M\le Q$ and Chen's equality characterization hold uniformly.
* For $n=p-2$ and $p\ge5$, the exact maximum is $(p-2)!$, which exceeds $Q$. The extremizers are precisely the affinely spanning sets with zero sum.
* For primes $p\ge10^{12}$ and $1\le h=p-1-n\le10^{-7}p$, one has $n!\le M\le n!\exp(400000h^2/p)$. The logarithm of $M/Q$ is $\log p-h+O(h^2/p)$. This uses the probability of a random permutation satisfying a system of linear equations. Theorem 4 specifies where the sign is determined. The intermediate range of dimensions remains open.

## Hyperplane sections and two columns in one direction

[Read the note](sections.pdf) · [LaTeX source](sections.tex) · [Finite checks](check_sections.py) · [Expected output](sections-checks.json)

Write $K=\mathbb F_q$, $L=\mathbb F_{q^2}=K(\sqrt{\eta})$ for a nonsquare $\eta$ in odd characteristic, and $d(x+y\sqrt{\eta})=(1,x,y,x^2-\eta y^2)$. In the additive group $G=K^4\oplus K^4\oplus L^2$ consider translates of

$$
A_{\phi,f}=\{(v d(\phi(t)),w d(\phi(t)),t,f(t)):t\in L,\ \phi(t)\ne\infty,\ v,w\in K\}.
$$

Here $\phi$ is a fractional linear map over $L$ and $2\le\deg f\le D$. These sets have between $q^4-q^2$ and $q^4$ points.

* **One piece.** The third additive energy is at most $32Dq^{12}$ when the characteristic exceeds $\max(3,D)$. In characteristic greater than three every second label, even an arbitrary function on $L$, gives energy at least $(17-O(q^{-2}))q^{12}$. Cubic polynomials give $17+2/q+O(q^{-3/2})$ after division by $q^{12}$. Quadratic polynomials give $18+O(q^{-2})$ when $q\equiv2\pmod 3$ and $18-4/q+O(q^{-2})$ when $q\equiv1\pmod 3$.
* **Mixed sums.** In each of $m$ tests take three pieces with independent maps, polynomials and translations. Let $D_j$ be the maximum degree in test $j$. For characteristic above all $36D_j^2$ and $\prod_j (36D_j^2)\le q^{1/64}$, at least $q^{12}/(2\cdot 3^m)$ targets escape every test.
* **Complete coverage.** For fixed $D\ge2$ in characteristic greater than $36D^2$, the optimal orders of the number of pieces, the size and the energy for a union $A$ satisfying $3A=G$ are $(\log q)^{1/3}$, $q^4(\log q)^{1/3}$ and $q^{12}(\log q)^2$. Corollary 12 gives a restriction on the first $p^{12}$ integers for every asymptotic basis of order three.

The geometric estimate in Section 2 applies independently. For distinct geometrically integral curves of degrees $d_i\ge2$ in projective space over $\mathbb F_q$, assume full product geometric monodromy of their hyperplane sections. By [Entin's Theorem 2](https://arxiv.org/abs/1805.05454) this holds in particular in characteristic greater than every $d_i$. If $\prod_i d_i\le q^{1/64}$, the proportion of rational hyperplanes missing all their rational points is within ten percent of the product of the probabilities of no fixed points in independent uniform permutations of $d_i$ letters. The relative error tends to zero if $\max_i d_i=q^{o(1)}$ within this range.

In the projective plane this gives a restriction on sets in [Erdős problem 1159](https://www.erdosproblems.com/1159) that lie on algebraic curves. The unrestricted blocking problem remains open. See [Asgarli, Ghioca and Yip](https://arxiv.org/abs/2510.15332) and the [fixed-degree bound by OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/results/asgarli-ghioca-yip-blocking-pencil/reflexive/). The quantitative argument here uses partial lists of points and groups the curves by their rank in decreasing degree.

In Sections 6–7, the coordinates $y_i=x_i^q$ on rational triples become coordinates on the conjugate factor after extension of scalars. A general line meets the image surface transversely at smooth points inside the open reached by the normal map. The plane sections use the full system of hyperplanes, which has no base points. The normal condition is applied only to representations with three distinct directions. Repeated directions were counted separately at the start of Section 7.

## Products of truncated units in all orders

[Read the note](units.pdf) · [LaTeX source](units.tex) · [Finite checks](check_units.py) · [Expected output](units-checks.json)

One possible construction would recover an inverse factor by linear equations on a product of truncated series. The note studies this approach in $G=1+T\mathbb F_q[T]/(T^{rk+1})$, with $r\ge 3$. In characteristic greater than $rk$ the truncated logarithm identifies this group with the additive vector space of dimension $rk$.

For $1\le i<r$ take $P_i=1+V_i$ with $V_i$ a $k$-dimensional space of series of zero constant term. Assume each order-$r$ multiplicative energy is below $q^{rk+1}$ and the span of $P_1\cdots P_{r-1}$ has dimension at most $(r-1)k+1$. The last condition is equivalent to having at least $k$ independent affine equations on the nonconstant output coefficients. Then for some $1\le b\le k$ and **every** $X\subseteq G$ with $|X|\le q^k$,

$$
\frac{|XP_1\cdots P_{r-1}|}{|G|}
\le \frac{M_q(r-1,b)}{q^{(r-1)b}}
\le \frac{\binom{q^b+r-2}{r-1}}{q^{(r-1)b}}
=\frac1{(r-1)!}+O_r(q^{-b}).
$$

Here $M_q(m,b)$ counts distinct products of $m$ monic degree-$b$ polynomials. An inverse result for finite sumset densities forces an initial interval of orders shared by the spaces. Up to degree $rb$, changes of variable and multiplication by units reduce the factors to the same polynomial space. The first bound is attained within $O(1/q)$ in coverage fraction with low-energy examples for $k=b$ and $k=2b$ at fixed $r,b$. Three successive equal intervals of length $rb$ would force excessive energy. The argument concerns one mixed product, leaving open unions of differently structured tests.

Sections 2–4 prove the finite inverse result. Section 5 establishes the polynomial form. Section 6 applies the [polynomial multiplication table estimate](https://arxiv.org/abs/1804.08483) and the [degree matrix method](https://arxiv.org/abs/2102.11966). Sections 7–9 treat successive equalities, sharp examples and the obstruction for three equal intervals.

In Section 3 an enlarged partial sumset contains the original partial sums through $N$. In Theorem 2, $rb$ is the first positive index attaining equality in Theorem 1 for the sum of the order sets of the spaces $\langle P_i\rangle$. In Proposition 7 both the translation statement and the fibre description are taken modulo $T^{2rb+1}$. A consequence of Corollary 8 is that if $2rb$ is an equality index and $k>2b$, then $k\ge rb+2$. Apply its bound at $3rb$ to obtain $k\ge rb+1$, then again at $3rb+1$.

## Rational recovery in all orders

[Read the independent note](recovery.pdf) · [LaTeX source](recovery.tex) · [Finite checks](check_recovery.py) · [Expected output](recovery-checks.json)

Suppose a basis meets the requested mean-square bound. For a prime $p>r$, give a rule the $r$ base-$p$ digits of a target below $p^r$. Each output coordinate is a quotient of polynomials of total degrees at most $D$, chosen in advance. Success means that the rule gives the actual digit vectors of summands in **some** representation.

* For $r\ge3$, a rule giving **two** summands of the same representation succeeds on at most $O_{A,r}(D^{1-\gamma}p^{r-\gamma})$ targets, where $\gamma=1/((r-1)(2r-1)+1)$. In order three this saves a factor $p^{1/11}$ for a fixed degree.
* For **one** summand the same bound holds below degree $r^2$. If the number of successes exceeds the uniform bound, the image of the rule must lie on an affine moment curve. For every order admitting such a basis there is a basis and a sequence of primes realizing a positive proportion at degree $r^2$.
* Sections 2–5 treat polynomial tests and linear systems with separate labels, including the distinction between recovering a label and recovering the actual digits. These tests allow any fixed number of digits.
* Section 6 classifies exact rational recovery of one summand on products of nondegenerate irreducible algebraic sets in $r$ dimensions. In characteristic zero or for the indicated small degrees in positive characteristic, the other $r-1$ sets must be translates of a common curve. A generic fibre has $(r-1)!$ ordered points. Section 7 proves the bound by partitioning the digit set and controlling the energy of the parts contained in hyperplanes.

A basis need not come with rational rules. These restrictions leave the unrestricted existence question open.

## Extension to independent transformations

[Read the supplement](supplement.pdf) · [LaTeX source](supplement.tex) · [Finite checks](check_affine.py) · [Expected output](affine-checks.json)

The supplement allows **each of the three summands** to use an independent invertible affine map. Write $C=\{(x,x^2,x^3):x\in\mathbb F_q\}$ with characteristic greater than 101. For any vectors $b_i$ and any invertible $3\times3$ matrices $M_{ij}$ over the field, if $1\le m\le(\log q)/400$, the proposed bound is

$$
\left|\mathbb F_q^3\setminus\bigcup_{i=1}^{m}
  (b_i+M_{i1}C+M_{i2}C+M_{i3}C)\right|
\ge\frac{q^3}{2\cdot4^m}.
$$

Consequently the optimal orders below hold among unions of arbitrary invertible affine images of the curve. The digit restriction also allows all these images, with a bound of $1/(96\ell^3 4^m)$ outside any $\ell$ curves when $m=9\binom{\ell+2}{3}\le(\log p)/400$.

The proof distinguishes critical surfaces by their tangent planes, then compares permutation actions even when some of the discriminants agree. Sections 2–3 give the geometric argument. Sections 4–5 treat the low-degree exceptions and simultaneous avoidance. Section 6 counts common gaps. The supplement uses the first paper for the case in which the three curves are homothetic.

## Original paper with scalar weights

Let $C$ be the set of points $(x,x^2,x^3)$ over a finite field $\mathbb F_q$ of characteristic greater than 101. For each $i$, take three arbitrary nonzero scalar weights and an invertible affine map $\Phi_i$ of the ambient three-space. If $1\le m\le (\log q)/50$, then

$$
\left|\mathbb F_q^3\setminus\bigcup_{i=1}^{m}\Phi_i(a_iC+b_iC+c_iC)\right|
\ge \frac{q^3}{2\cdot 4^m}.
$$

Within one sum the three linear parts must be proportional. Different sums can use unrelated coordinate systems. The logarithm is natural.

* Among unions $B$ of translated scalar dilates of $C$ with $B+B+B=\mathbb F_q^3$, the least possible number of curves has order $(\log q)^{1/3}$. The least size and the least third additive energy have orders $q(\log q)^{1/3}$ and $q^3(\log q)^2$.
* For **any** integer asymptotic basis of order three and any fixed number of curves, a positive proportion of the elements below $p^3$ must lie outside their union in base-$p$ digit coordinates, for all sufficiently large primes $p$. Here the curves are translates of scalar dilates of one common linear image of $C$. Corollary 3 gives an explicit bound allowing the number of curves to grow.

## Where to check the first paper

1. Section 2 computes the generic fibres for all weight triples. Cancellations, repeated weights and zero total weight change the equations.
2. Section 3 describes the possible shared discriminant divisors under changes of coordinates.
3. Section 4 bounds the proportion of permutations acting without a fixed solution in **every** test by at least $4^{-m}$. The shared cubic actions and the corrections inside the Klein four groups are the main independence issues.
4. Section 5 sums point counts over the permitted Frobenius twists. A stabilizer bound controls how often a target appears.

[OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/results/erdos-1192-quadratic-energy/signed/) obtained sharp orders for signed translates, including the additive moment curve. [DotCSV](https://erdosproblemaday.com/submission/32s2ce) treated products in finite tori. We adapt the ordered-list, twist, translation and carry arguments from this work. The proposed extension here concerns arbitrary nonzero scalar weights in order three, including overlapping branch divisors. The paper gives the references and a self-contained argument apart from standard theorems.

## Reproduce the checks

Python 3.10 or later suffices, with no third-party packages. Run in this directory.

```sh
python check.py
python check.py --exhaustive
```

The second command produces [checks.json](checks.json) as JSON on standard output. To compare it independently of whitespace and line endings, run

```sh
python -c "import json,subprocess,sys,pathlib; a=json.loads(subprocess.check_output([sys.executable,'check.py','--exhaustive'])); b=json.loads(pathlib.Path('checks.json').read_text(encoding='utf-8-sig')); sys.exit(0 if a==b else 1)"
```

The exhaustive option checks every normalized weight in the zero-total, repeated-pair and cancelling-pair reductions at the four selected primes. It compares all remaining targets on a normalized first-moment slice against direct enumeration. The choices 103 and 107 give opposite quadratic characters of $-3$.

| Prime | Target counts compared | Quartic discriminants from determinants |
| ---: | ---: | ---: |
| 103 | 3,214,527 | 41,200 |
| 107 | 3,606,435 | 44,512 |
| 109 | 3,813,801 | 46,216 |
| 113 | 4,252,077 | 49,720 |
| **Total** | **14,886,840** | **181,648** |

The program also checks exceptional labels, permutation counts and the numerical inequalities in the point estimate. It reports histograms for three six-sheet examples per prime. The examples at 109 and 113 include regression checks for one and two simultaneous simple ramifications. The histograms are samples. All four primes are below the range where the theorem allows even one test. These checks audit formulas and finite group calculations. The general proof is mathematical.

### Checks for the supplement

Run the following command to reproduce [affine-checks.json](affine-checks.json).

```sh
python check_affine.py --all-shears
```

For the four exceptional repeated weights, this command compares every $e$ and every remaining target on the $s=0$ slice with direct enumeration. It also checks quadratic and higher-degree quotients, two explicit cubic examples with poles of orders two and one, the contact identities, and discriminant and permutation formulas. For the norm determinants it uses every $v$ at $u\in\{0,1,2,2ae/3,-1\}$, counting coincident $u$ only once. The shorter default run uses five values of $e$ per exceptional weight.

| Prime | Target counts compared | Pair norm determinants | Matched cubic discriminants |
| ---: | ---: | ---: | ---: |
| 103 | 4,794,444 | 210,532 | 42,436 |
| 107 | 5,357,276 | 227,268 | 45,796 |
| 109 | 5,654,484 | 235,876 | 47,524 |
| 113 | 6,281,444 | 253,572 | 51,076 |
| **Total** | **22,087,648** | **927,248** | **186,832** |

The separate three-direction histograms enumerate all triples for a single example at each prime. They are diagnostic only. The same limitation on field sizes applies here.

### Checks for rational recovery

Run the following command to reproduce [recovery-checks.json](recovery-checks.json).

```sh
python check_recovery.py
```

The program checks 48 grids by exact finite-field elimination, 423,786 tuples in carry calculations, 152,222 ordered signed tuples, 1,744 targets in seven integer blocks, and 37,987 choices of a parameter and a multiset in the common-curve formula. It also checks two sample matrices for possible lower-degree formulas for a last coordinate. The ranges and the ranks are recorded in the JSON file. None of these counts is used as a proof of an asymptotic statement.

### Checks for truncated units

Run the following command to reproduce [units-checks.json](units-checks.json).

```sh
python check_units.py
```

The program accounts for 5,332,064 families up to permuting the inputs, with terminal counts fixed and orders from three to eleven. It prunes a branch only when its sumset already exceeds the final bound. It checks 6,277 partial sums of surviving families. A separate search allows arbitrary terminal counts in 322,100 families at four small parameter choices. The two searches overlap. The induction checks cover 42,315 parameter choices.

For polynomial examples the program compares exact convolution with counts using the degrees and multiplicities of the irreducible factors. In the two-interval model these methods agree in four small cases. Four larger examples satisfy the strict energy inequality by the factorization count. The three-interval examples violate it as predicted. Some small fields used to test formulas fall outside the strict energy hypothesis. The JSON records which examples satisfy it.

### Checks for hyperplane sections

Run the following command to reproduce [sections-checks.json](sections-checks.json).

```sh
python check_sections.py
```

The program checks 93,492 vectors in the simultaneous Bonferroni inequalities, 8,991 degree and prefix bounds, and 87,152 power sum identities. It enumerates the rational planes through triples of directions. For coverage it checks seven lists of three maps at each prime, restricting to distinct directions and linearly independent target columns. The fraction in the last column is the smallest fraction missed in those seven restricted counts.

| Prime | Energy divided by $q^{12}$ for $t^2$ | Same ratio for $t^3$ | Smallest restricted gap fraction |
| ---: | ---: | ---: | ---: |
| 5 | 16.525888 | 16.357727 | 0.454289 |
| 7 | 16.844827 | 16.780872 | 0.412730 |
| 11 | 17.687927 | 16.974506 | 0.386039 |
| 13 | 17.518879 | 17.007011 | 0.381241 |

At $q=5$ a separate method computes all column sums directly, including repetitions, for the seven tests and one further cubic case. It compares the restricted counts with those from the geometry and verifies two energy counts. At all four primes the quadratic energy computed by ranks agrees with a separate sum over planes. For $q=5,7$ this agreement is also checked with two cubic maps. For the identity chart an additional check uses the exact formulas in Section 8. The program counts sums on the unit circle, grouping them by norm because multiplication by a norm-one element preserves the circle. It compares line, circle and label counts separately to the plane enumeration, then uses the formulas alone for fourteen more primes up to 2,027. The field `scaled_difference` gives $q$ times the difference between the normalized energy and its limiting value. These primes test the single-piece energy calculations. They are below the range of the simultaneous coverage theorem.

The charts in the JSON file use five entries $[a,b,d,l,c]$. At direction parameter $z$, the label is $(t,bt^d+lt)$ with $t=az$ for null $c$ and $t=a/(z-c)$ otherwise, omitting the pole.

### Checks for projections

Run the following command to reproduce [projections-checks.json](projections-checks.json).

```sh
python check_projections.py
```

The program counts all $p$-point sets containing the standard affine frame for $p=5,7$ and $3\le n\le p-1$. There are 9,321,823 normalized sets, with possible repetition of affine equivalence classes. It checks the first two factorial moments of each histogram by independent counting. The maxima in ascending dimension are 6 and 6 for $p=5$, then 8, 24, 120 and 120 for $p=7$. The permutation identity is also tested over 30,480 permutations counted across eight examples.

The geometric checks examine 13,380 ordered pairs, of which 12,786 are transverse. There are 72 first and second moment checks, 4,761 monomial sums on pencils, 181 full-rank tests and 123,818 modular character relations. The digit and carry checks cover 3,300 samples with primes 2, 3 and 5, including all 255 nonempty subsets for $p=2$ and all 2,925 triples of distinct points up to ordering for $p=3$. The numerical flag comparison covers 90,827 prefixes of 16,488 lists with positive integer weights of total at most 13, in at least two layers.

These small examples test individual steps. A separate exact calculation uses the large-dimension theorem at $p=10^{12}+39$. Trial division verifies primality and rational bounds on the exponential series locate the crossing. In the range from $h=1$ through $100000$, the last violation is at $27$ and the first strict upper bound at $28$. The program does not enumerate sets in this field.

### Checks for periods and common Fourier support

Run the following command to reproduce [cyclic-checks.json](cyclic-checks.json).

```sh
python check_cyclic.py
```

This checks 54,020 choices of a local cutoff and ordered differences, 52,949 families of sets up to permutation, 432 further families with integer weights, 6,480 weighted local comparisons, and 216 tensor comparisons. Vanishing is checked by cyclotomic division and sums of characters. The prime-period inequality would fail for arbitrary nonnegative real weights. A concrete instance at order two with $p=65537$ uses the weights of Section 7 with $m=5$ in place of the asymptotic choice $m=16$.

The program exhausts 747,370 assignments over 67 parameter pairs to check the optimal peak exponents. It verifies the prescribed prime-power assignments for 3,720 pairs and the binary schedules for 3,300 triples. In 261 sampled digit constructions there are 40,822 targets with one mixed representation each. The 909 individual energies are obtained by cyclic convolution. The sampled assignments in the JSON file are read from the most significant place. For the interval and coset argument the checks cover 3,096 coefficients and 128 moment inequalities. These tests are separate from the asymptotic proofs.

### Checks for selection in a finite torus

```sh
python check_toric.py
```

The interpolation checks enumerate 380,223 targets and 78,533 ordered tuples in 17 tests, with 2,712 ordered cross-ratio checks. Separate calculations cover 16 loops, 37,440 triples of coefficients on coordinate planes, 4,756 evaluations in the vertical case, the two orientations on 3,375 targets in a torus over $\mathbb F_{16}$, and 4,194 translated lines in the norm-one examples. In the digit checks the program enumerates 1,254,640 vectors of digit sums and 730,967 ordered tuples in eight sampled integer blocks. These blocks test the two energy comparisons and carry bounds. The samples do not establish the asymptotic estimates.

### Checks for partitions and repeated summands

```sh
python check_partitions.py
```

The program computes Fourier moments by convolution with integer weights. It checks 175 families of weighted measures, 8,647 prediction cells and 281,280 signed sumsets from the integer tests. It verifies the modulus choice at 1,140 inputs across orders two through nine. In three cases it uses these primes and constructs representations of every target in the integer interval. The lengths are 6,316,057 for order two, 65,539 for order three and 3,145,733 for order four. Separately, in five examples with prescribed primes it compares 19 lifted energies by two methods, tests both bounds for energy after digit encoding and checks every mixed target, 615,325 in total. The class tests sample three sums at each of 114 partition scales. In four of the constructions the integer blocks cover all 39,800 intended targets. These are finite checks of the identities and estimates.

In Section 5.3, the division $z-rb=kQ+y$ is Euclidean division in the integers. The translations use integer $k$ and integer $h_j$ throughout. A simple example outside the construction illustrates why a fixed encoded integer can have several group sums. For $r=2$ and $m=3$, take the digit vectors $(0,0),(1,0),(2,0),(0,1)$, with the low digit first. The encoded sums $1+2$ and $0+3$ coincide while the corresponding group sums are $(0,0)$ and $(0,1)$.

Compile the manuscripts with Tectonic.

```sh
tectonic -X compile paper.tex
tectonic -X compile supplement.tex
tectonic -X compile recovery.tex
tectonic -X compile units.tex
tectonic -X compile sections.tex
tectonic -X compile projections.tex
tectonic -X compile cyclic.tex
tectonic -X compile toric.tex
tectonic -X compile partitions.tex
```

## Bibliographic note

Reference 4 in [Uniform projections](projections.pdf) gives a variant of the title. The archived work by C. Ibáñez Sánchez is [A simultaneous residue obstruction for square-mean additive bases](https://zenodo.org/records/25484960).

## Provenance

OpenAI Codex (GPT-6) developed the mathematical argument, prepared the manuscripts and the code, and ran the checks. Separate GPT-6 agents reviewed each argument adversarially in at least two rounds with fresh contexts. The [original submission version](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/tree/2992b1c6752fec452d409e2536590e1c87fd0e74) is preserved. The supplement and the seven further notes are later additions for external review. No human peer review, formal proof verification or certification of priority is claimed.
