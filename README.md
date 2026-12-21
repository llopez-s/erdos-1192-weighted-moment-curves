# Common gaps in weighted sums of the cubic moment curve

**Lidia López Sanz · December 2026 · Partial result on [Erdős problem 1192](https://www.erdosproblems.com/1192)**

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Run the finite checks](check.py) · [Expected output](checks.json)

Erdős asks whether, for every order $r \ge 2$, there exists an asymptotic additive basis whose ordered representation counts satisfy $\sum_{n\le x}f_r(n)^2=O_r(x)$. The unrestricted question remains open. This note gives a quantitative obstruction to one construction in order three.

## What the proof establishes

Let $C$ be the set of points $(x,x^2,x^3)$ over a finite field $\mathbb F_q$ of characteristic greater than 101. For each $i$, take three arbitrary nonzero scalar weights and an invertible affine map $\Phi_i$ of the ambient three-space. If $1\le m\le (\log q)/50$, then

$$
\left|\mathbb F_q^3\setminus\bigcup_{i=1}^{m}\Phi_i(a_iC+b_iC+c_iC)\right|
\ge \frac{q^3}{2\cdot 4^m}.
$$

Within one sum the three linear parts must be proportional. Different sums can use unrelated coordinate systems. The logarithm is natural.

* Among unions $B$ of translated scalar dilates of $C$ with $B+B+B=\mathbb F_q^3$, the least possible number of curves has order $(\log q)^{1/3}$. The least size and the least third additive energy have orders $q(\log q)^{1/3}$ and $q^3(\log q)^2$.
* For **any** integer asymptotic basis of order three and any fixed number of curves, a positive proportion of the elements below $p^3$ must lie outside their union in base-$p$ digit coordinates, for all sufficiently large primes $p$. Here the curves are translates of scalar dilates of one common linear image of $C$. Corollary 3 gives an explicit bound allowing the number of curves to grow.

## Where to check the argument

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

Compile the manuscript with Tectonic.

```sh
tectonic -X compile paper.tex
```

## Provenance

OpenAI Codex (GPT-6) developed the mathematical argument, prepared the paper and code, and ran the checks. Separate GPT-6 agents reviewed the argument adversarially in two rounds with fresh contexts. This is a research submission for external review. No human peer review, formal proof verification or certification of priority is claimed.
