# Runs and minimal dimension in one-dependent binary processes

**Zhouding Liu** · Independent researcher · 27 December 2026

[Paper](Runs_and_Dimension.pdf) · [LaTeX source](Runs_and_Dimension.tex) · [Exact checks](check_dimension.py)

AI-assisted research preprint. It has not undergone independent peer review.

## The dimension problem

[De Valk, Questions 16–19, p. 22 (1994)](https://ir.cwi.nl/pub/13206/13206D.pdf) asks for the four entries in the following dimension table, using the [Hilbert space representation of a dependent process](https://doi.org/10.1214/aop/1176989130).

| Minimal dimension N | All words positive | Shortest forbidden length N |
|---|---|---|
| Outside the two-block class | Q16, all N ≥ 3 | Q17, all N ≥ 3 |
| Two-block factor | Q18, all N ≥ 1 | Q19, all N ≥ 1 |

The four entries follow from a common construction and its independent-noise transform. In dimensions one and two the exclusion in the first row is due to de Valk.

## A quantitative distinction

For each fixed N ≥ 2 the mean of a two-block factor is at most (N−1)/(2N) plus a constant times the probability of N consecutive ones. The linear order is sharp. The construction outside the two-block class exceeds this threshold by order 1/N with no run of N ones. It joins ordered copies of a three-dimensional law from the range established by [Aaronson, Gilat, Keane and de Valk (1989)](https://doi.org/10.1214/aop/1176991499). Small independent noise preserves the strict separation and the minimal dimension.

## Verification

With TeX Live, Python 3 and SymPy run

~~~sh
pdflatex -halt-on-error Runs_and_Dimension.tex
pdflatex -halt-on-error Runs_and_Dimension.tex
python3 check_dimension.py
~~~

The script checks five cone vertices, 4,096 words of the three-dimensional law and 38 exact full-rank Hankel matrices before and after a sample noise transformation. Separation for sufficiently small noise follows analytically by continuity. The optimal coefficient in the linear estimate is not asserted.

**MSC 2020** 60G10, 60G07, 05C35, 15A03, 37A50

**Keywords** de Valk, one-dependent processes, zero-cylinder, run probability, directed walks, block factors, Hilbert space representation, minimal dimension.
