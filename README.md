# A positive lower density of non-Wieferich primes to base three

Revised draft, December 7, 2026.

The manuscript proves a lower relative density of at least **1/96** for primes at which the base-3 Fermat quotient differs from any fixed rational value, omitting primes dividing 6 or the denominator of that value. The case of value zero concerns non-Wieferich primes. This is a research draft developed with AI assistance; it has not been machine-formalized or independently certified by a human expert, and priority is not established.

## Files

- `non_wieferich_base3.tex` — revised LaTeX manuscript.
- `non_wieferich_base3.pdf` — compiled PDF of the same source.
- `verify_base3.py` — exact finite checks (standard library only, Python 3.8+).
- `verification.log` — actual output of the revised verifier for 2 <= m <= 20.
- `REVISION_NOTES.md` — response to the mathematical reviews.

## Build and verify

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error non_wieferich_base3.tex
python3 verify_base3.py --max-m 20
```

The tests remain active under `python3 -O`. The verifier rejects `--max-m` below 2. It checks fixed rational inputs and a separately constructed CRT input for each m; the latter varies with m only to exercise the finite congruence tests. In the theorem, the rational value is fixed independently of m. The computational checks do not prove the asymptotic estimates or the theorem.
