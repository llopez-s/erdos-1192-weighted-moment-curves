# Common gaps in weighted sums of the cubic moment curve

**Lidia López Sanz · December 2026 · Partial results on [Erdős problem 1192](https://www.erdosproblems.com/1192)**

Erdős asks whether, for every order $r \ge 2$, there exists an asymptotic additive basis whose ordered representation counts satisfy $\sum_{n\le x}f_r(n)^2=O_r(x)$. **The unrestricted question remains open.** The nine manuscripts investigate obstructions and sharp bounds for particular construction methods, not a resolution of the general problem.

For precise hypotheses, results, open cases, related work, proof pointers, and full diagnostic descriptions, see [research notes](RESEARCH-NOTES.md). The original README is preserved there verbatim.

## Manuscripts

| Manuscript | Main question | Sources and finite checks |
| --- | --- | --- |
| [Weighted sums](paper.pdf) | Can scalar copies of a cubic moment curve give an efficient basis? | [TeX](paper.tex) · [Python](check.py) · [JSON](checks.json) |
| [Independent transformations](supplement.pdf) | What if each input uses its own affine map? | [TeX](supplement.tex) · [Python](check_affine.py) · [JSON](affine-checks.json) |
| [Recovery in additive digits](recovery.pdf) | How many summands can rational formulas select? | [TeX](recovery.tex) · [Python](check_recovery.py) · [JSON](recovery-checks.json) |
| [Truncated units](units.pdf) | Which small product spans force a loss of coverage? | [TeX](units.tex) · [Python](check_units.py) · [JSON](units-checks.json) |
| [Hyperplane sections](sections.pdf) | Can two columns on each line give full coverage? | [TeX](sections.tex) · [Python](check_sections.py) · [JSON](sections-checks.json) |
| [Uniform projections](projections.pdf) | What energy is forced by exact equidistribution? | [TeX](projections.tex) · [Python](check_projections.py) · [JSON](projections-checks.json) |
| [Periods and Fourier support](cyclic.pdf) | Which translation periods can mixed cyclic sums have? | [TeX](cyclic.tex) · [Python](check_cyclic.py) · [JSON](cyclic-checks.json) |
| [Selection in a finite torus](toric.pdf) | What can a list of rules recover from exponentiated digits? | [TeX](toric.tex) · [Python](check_toric.py) · [JSON](toric-checks.json) |
| [Partitions and repeated summands](partitions.pdf) | What happens when adding an extra point from a class causes little expansion at many scales? | [TeX](partitions.tex) · [Python](check_partitions.py) · [JSON](partitions-checks.json) |

## Reproduce the checks

Python 3.10+ with no third-party packages. From the repository root, `python -B -m unittest -v test_cli` checks CLI plumbing only (no finite enumeration). To reproduce the finite checks:

```sh
python check.py
python check.py --exhaustive
python check_affine.py --all-shears
python check_recovery.py
python check_units.py
python check_sections.py
python check_projections.py
python check_cyclic.py
python check_toric.py
python check_partitions.py
```

Compare the recorded JSON using the [detailed verification instructions](RESEARCH-NOTES.md#reproduce-the-checks). Compile each TeX file with `tectonic -X compile <file>.tex`. The finite checks audit examples, formulas and individual proof steps, not the general mathematical proofs.

## Provenance

OpenAI Codex (GPT-6) developed the mathematical argument, prepared the manuscripts and the code, and ran the checks. Separate GPT-6 agents reviewed each argument adversarially in at least two rounds with fresh contexts. The [original submission version](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/tree/2992b1c6752fec452d409e2536590e1c87fd0e74) is preserved. The supplement and the seven further notes are later additions for external review. No human peer review, formal proof verification or certification of priority is claimed.
