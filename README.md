# Common gaps in weighted sums of the cubic moment curve

**Lidia López Sanz · December 2026 · Partial result on [Erdős problem 1192](https://www.erdosproblems.com/1192)**

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Run the finite checks](check.py) · [Expected output](checks.json)

Erdős asks whether, for every order $r \ge 2$, there exists an asymptotic additive basis whose ordered representation counts satisfy $\sum_{n\le x}f_r(n)^2=O_r(x)$. The unrestricted question remains open. The original paper and supplement concern cubic curves in order three. The independent note below gives necessary conditions for all orders.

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

Compile the manuscripts with Tectonic.

```sh
tectonic -X compile paper.tex
tectonic -X compile supplement.tex
tectonic -X compile recovery.tex
```

## Provenance

OpenAI Codex (GPT-6) developed the mathematical argument, prepared the manuscripts and the code, and ran the checks. Separate GPT-6 agents reviewed each argument adversarially in two rounds with fresh contexts. The [original submission version](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/tree/2992b1c6752fec452d409e2536590e1c87fd0e74) is preserved. The supplement and independent note are later additions for external review. No human peer review, formal proof verification or certification of priority is claimed.
