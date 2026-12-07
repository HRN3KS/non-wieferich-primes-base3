# Counting base-three non-Wieferich primes by finite interpolation

[Paper (PDF)](non_wieferich_base3.pdf) · [LaTeX source](non_wieferich_base3.tex)

For every fixed rational target, the manuscript gives a lower relative density of at least **1/66** for primes at which the base-three Fermat quotient differs from that target. The target zero gives the non-Wieferich primes.

The proof counts integer tuples from two pieces of information. For each prime in the counting set it records values of one odd rational function. It also records the integer quotient of each measurement by the product of those primes. Equal records force equal measurements, and rational interpolation recovers the input. The final estimate retains the location of the primes in the counting interval. The ordinary prime number theorem used for the weighted sums is proved in Appendix A.

The counting argument follows the [elementary-proof manuscript on non-Wall–Sun–Sun primes](https://github.com/HRN3KS/non-wall-sun-sun-primes/blob/5d8262fdffe93acf789507ad75077d7c5362228c/non_wall_sun_sun_elementary.tex). The [previous base-three draft](https://github.com/HRN3KS/non-wieferich-primes-base3/tree/b768f0e6f563fef6f731884606a5e455dcceabb7) gives the 1/96 bound.

## Reproduction

Build the manuscript with pdfLaTeX using the command below. The finite checks require Python 3.8 or later and use the standard library.

    latexmk -pdf -interaction=nonstopmode -halt-on-error non_wieferich_base3.tex
    python3 -O verify_counting.py

The [counting verifier](verify_counting.py) checks the reconstruction from samples and integer quotients, interpolation at individual nodes, and the weight and area used for the density bound. It uses varying auxiliary targets to exercise the finite congruences. The theorem fixes the target before taking limits. The [output](verification_counting.log) records the run. The earlier verification scripts remain available for the shared harmonic identities and denominator calculations.

This is an AI-assisted research draft for independent review. The finite checks are supplementary to the proof.
