# Non-Wieferich primes to base 3

[Paper (PDF)](non_wieferich_base3.pdf) · [LaTeX source](non_wieferich_base3.tex)

For every fixed rational target, the manuscript gives a lower relative density of at least **17/720** for primes at which the base-three Fermat quotient differs from that target. The target zero gives the non-Wieferich primes.

Integer translates of a simple pole have the same class modulo rational finite differences. Reflection pairs the two nonintegral pole classes, leaving a single harmonic sum that detects the base-three Fermat quotient. When this quotient takes the prescribed value, a short list of function values determines all the measurements modulo that prime. At one larger prime, ordinary polynomial interpolation recovers the input residues. Counting these data and grouping the denominator factors in fours gives the density estimate. Appendix A gives an elementary proof of the prime number theorem used in the estimates.

The counting argument follows the [elementary-proof manuscript on non-Wall–Sun–Sun primes](https://github.com/HRN3KS/non-wall-sun-sun-primes/blob/5d8262fdffe93acf789507ad75077d7c5362228c/non_wall_sun_sun_elementary.tex). The [previous base-three draft](https://github.com/HRN3KS/non-wieferich-primes-base3/tree/b768f0e6f563fef6f731884606a5e455dcceabb7) gives the 1/96 bound.

## Reproduction

Build the manuscript with pdfLaTeX using the command below. The finite checks require Python 3.8 or later and use the standard library.

    latexmk -pdf -interaction=nonstopmode -halt-on-error non_wieferich_base3.tex
    python3 -O verify_counting.py

The [counting verifier](verify_counting.py) checks the reconstruction from samples and integer quotients, interpolation at individual nodes, the four denominator bounds at each prime power, and the arithmetic of the density estimate. It uses varying auxiliary targets to exercise the finite congruences. The theorem fixes the target before taking limits. The [output](verification_counting.log) records the run. The earlier verification scripts remain available for the shared harmonic identities and denominator calculations.

AI tools assisted in preparing and revising the manuscript. The finite checks are supplementary to the proof.
