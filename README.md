# A short proof of positive lower density for base-three non-Wieferich primes

For each fixed rational target, the manuscript gives a lower relative density of at least **1/96** for primes at which the base-three Fermat quotient avoids that target. Taking the target to be zero gives the non-Wieferich case.

[Manuscript (PDF)](non_wieferich_base3.pdf) · [LaTeX source](non_wieferich_base3.tex)

Sections 1–3 contain the proof using the ordinary prime number theorem. Appendix A supplies an elementary derivation of that estimate by Selberg's convolution identity and partial summation. The variable endpoint works at every sufficiently large prime where the Fermat quotient equals the fixed target.

## Reproducing the files

Run these commands in this directory with a standard pdfLaTeX installation and Python 3.8 or later.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error non_wieferich_base3.tex
python3 -O verify_short.py
```

The new verifier compares the reflected primitives with the earlier moment formulas, checks the lcm factors and their large-prime bounds, and verifies the modular products, ranks and moving endpoints. It uses exact arithmetic and imports the earlier verifier. The modular tests use an auxiliary CRT target for each size to exercise each test prime. The theorem fixes the target before taking a limit.

The output is in [verification_short.log](verification_short.log). The files [verify_base3.py](verify_base3.py), [verification.log](verification.log) and [REVISION_NOTES.md](REVISION_NOTES.md) document the preceding manuscript version at commit `5156dd4`. This is an AI-assisted research draft. The finite checks are supplementary. Independent expert review and formal verification remain open.
