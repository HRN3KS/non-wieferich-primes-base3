# Revision notes — December 7, 2026

Base revision: `4dbeacc2c74089a36a59023abcb4ff0996c6d96f` (as identified in the referee report).

| Referee concern | Revision |
| --- | --- |
| Lower density bound | Strengthened 1/104 to 1/96 using the largest anchor prime and the contributions after it. The estimates are pointwise in the fixed rational parameter. The elementary eventual counting bound is strengthened to x/(100 log x). |
| Previous results on rational avoidance | Introduction and bibliography now cite Matsusaka–Seki (Theorem 8.1) and Evans (Theorem 1.2(i)). The distinction between avoidance of nonzero rationals and the zero case is explicit. |
| Parameter domains | Integers s, L, m, v, and the exponent k in the corollary are made explicit; the transport lemma specifies termwise denominator conditions. |
| Local denominator allocation | The two reflected denominator lists are displayed, and their residue classes and absolute bounds are explained. The examples with m=2, p=7 and m=3, p=19 illustrate collision and nodal-pole factors. |
| Prime-number-theorem integration | The weighted asymptotic is justified by interval indicators and step-function approximations. |
| Generalization criterion | Proposition 7.1 specifies the fixed exceptional set, quantified hypotheses, weighted deficit, and anchor conditions, and proves an explicit lower-density bound. No arbitrary-base result is claimed. |
| Verification code | Explicit exceptions replace assertions; empty test ranges are rejected. Rational parameters, CRT inputs, full correction terms, local poles, rank bounds and anchor ranks are checked. |

## Tests executed

- `python3 verify_base3.py --max-m 20`: passed.
- `python3 -O verify_base3.py --max-m 2`: passed.
- `python3 -O verify_base3.py --max-m 0`: correctly rejected with exit status 2.
- LaTeX compilation: succeeded.

The finite checks are not an independent proof of the theorem. Human expert review, formal verification and a comprehensive priority investigation remain outstanding.
