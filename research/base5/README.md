# Non-Wieferich primes to base 5

The infinitude of non-Wieferich primes to base 5 is the research goal. The notes prove intermediate results. The growth bounds that would imply infinitude remain open in these notes.

- [Large prime divisors of a reduced denominator and the coefficient 83/24](denominator.md) · [Exact checks](verify_denominator.py)
- [A positive rational number detecting the Fermat quotient in all four residue classes](positive_scalar.md) · [Exact checks](verify_positive_scalar.py)
- [Interval harmonic sums and poles with denominator five](base5_research_note.pdf)
- [A common rational matrix for all four residue classes](base5_common_matrix.pdf) · [Japanese LaTeX source](base5_common_matrix.tex)
- [Exact checks for the common matrix](verify_base5_common_matrix.py)

The Python checks run with `python verify_base5_common_matrix.py` and use the standard library. The Japanese source builds with XeLaTeX and the Noto Serif CJK JP and Noto Sans CJK JP fonts.

[The short harmonic sum and common matrix for every integer base](../general/common_matrix.md) give a sufficient determinant-height bound with coefficient equal to the base.

[The symmetric scalar for every integer base](../general/positive_scalar.md) specializes to the base-five scalar and gives an explicit prime-weight coefficient for each base.
