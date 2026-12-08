# Non-Wieferich primes to base 3

[Paper (PDF)](non_wieferich_base3.pdf) · [LaTeX source](non_wieferich_base3.tex)

For every fixed rational target, the manuscript gives a lower relative density of at least **17/720** for primes at which the base-three Fermat quotient differs from that target. The target zero gives the non-Wieferich primes.

Integer translates of a simple pole have the same class modulo rational finite differences. Reflection pairs the two nonintegral pole classes, leaving a single harmonic sum that detects the base-three Fermat quotient. When this quotient takes the prescribed value, a short list of function values determines all the measurements modulo that prime. At one larger prime, ordinary polynomial interpolation recovers the input residues. Counting these data and grouping the denominator factors in fours gives the density estimate. Appendix A gives an elementary proof of the prime number theorem used in the estimates.

The counting argument follows the [elementary-proof manuscript on non-Wall–Sun–Sun primes](https://github.com/HRN3KS/non-wall-sun-sun-primes/blob/5d8262fdffe93acf789507ad75077d7c5362228c/non_wall_sun_sun_elementary.tex). The [previous base-three draft](https://github.com/HRN3KS/non-wieferich-primes-base3/tree/b768f0e6f563fef6f731884606a5e455dcceabb7) gives the 1/96 bound.

## Why thirds detect the Fermat quotient

[English PDF](papers/thirds/thirds_en.pdf) · [English TeX](papers/thirds/thirds_en.tex) · [日本語 PDF](papers/thirds/thirds_ja.pdf) · [日本語 TeX](papers/thirds/thirds_ja.tex)

The bilingual paper derives the construction shared by all three proof branches. Moving a pole by one step gives a difference equation. In characteristic zero a residue on a single translation orbit prevents rational summation and forces the matrix kernel to have dimension at most one. Modulo a prime, the same equation has an explicit short primitive. The base-three Fermat quotient is the value for which that primitive fits both the integer and fractional data.

Section 1.1 gives a short proof of the original theorem. The two prime sums have the same leading area, 21. Requiring distinct columns in a determinant reduces the denominator area by at least 5/4 and gives the lower bound 5/192. Section 1.2 proves all three quantitative conclusions using the cut `L = floor(7m/4)`. The same interpolation count measures divisibility at matching primes and saves denominator factors at every target. It gives lower relative natural density greater than **12.3728%** and lower relative logarithmic density greater than **16.5069%** for the primes avoiding any fixed rational target. Every sufficiently large interval `(x, 3x]` contains at least `x/(28 log x)` such primes.

The same grid gives rational upper and lower bounds for the ordinary logarithm of 3. Both bounds reduce to the base-three Fermat quotient at each prime of their cut. For example, the bounds from cut 2 reduce to 8 modulo 13 and to 10 modulo 17. Over the reals the two endpoints give log(3) ± π/√3. At a fixed prime, Morita's reflection formula identifies them and gives every digit of logₚ(3ᵖ⁻¹)/p from sieved finite sums. At level five the two coordinates give the logarithms of 5 and the golden ratio over the reals. The second also gives a Dirichlet L-value whose p-adic first digit is the signed Fibonacci quotient.

Sharing the fractional poles in both lists gives the Bernoulli value Bₚ₋₂(1/3). It differs from any fixed rational target at primes of lower relative natural density at least **(97 − 7√141)/160**, about **8.67475%**, and lower relative logarithmic density at least **1/8**. The two pole choices also have a combinatorial interpretation. The ordinary word count on three letters is 3ⁿ. The central coefficient of (1 + X + X²)ⁿ counts words with equally many positive and negative letters. Their differences from one prime-power length to the next are governed by the Fermat quotient and the Bernoulli value, respectively.

Up to rotation, the words of least period pᵏ are counted by the same integer as the monic irreducible polynomials of degree pᵏ over the field of three elements. This count is congruent to 3qₚ(3) modulo p for every k ≥ 1. Restricting to words of weight zero gives the dimension of the weight-zero part of a free Lie algebra, whose first possible nonzero p-adic digit is determined by the Bernoulli value.

Build the two self-contained sources from the repository root with pdfLaTeX and LuaLaTeX. The Japanese version uses LuaTeX-ja. The [finite verification program](papers/thirds/verify_thirds.py) uses the repository's original entry formulas and the Python standard library.

    latexmk -cd -pdf -interaction=nonstopmode -halt-on-error papers/thirds/thirds_en.tex
    latexmk -cd -lualatex -interaction=nonstopmode -halt-on-error papers/thirds/thirds_ja.tex
    python -B -O papers/thirds/verify_thirds.py

## Reproduction

Build the manuscript with pdfLaTeX using the command below. The finite checks require Python 3.8 or later and use the standard library.

    latexmk -pdf -interaction=nonstopmode -halt-on-error non_wieferich_base3.tex
    python3 -O verify_counting.py

The [counting verifier](verify_counting.py) checks the reconstruction from samples and integer quotients, interpolation at individual nodes, the four denominator bounds at each prime power, and the arithmetic of the density estimate. It uses varying auxiliary targets to exercise the finite congruences. The theorem fixes the target before taking limits. The [output](verification_counting.log) records the run. The earlier verification scripts remain available for the shared harmonic identities and denominator calculations.

AI tools assisted in preparing and revising the manuscript. The finite checks are supplementary to the proof.
