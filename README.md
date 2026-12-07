# A positive lower density of non-Wieferich primes to base three

This draft studies the Fermat quotient to base 3. For each fixed rational value, it claims a lower relative density of at least 1/104 among primes whose Fermat quotient differs from that value modulo the prime. The value zero gives the case of non-Wieferich primes.

| File | Contents |
| --- | --- |
| [non_wieferich_base3.pdf](non_wieferich_base3.pdf) | Compiled draft |
| [non_wieferich_base3.tex](non_wieferich_base3.tex) | LaTeX source |
| [verify_base3.py](verify_base3.py) | Exact-arithmetic checks for finite cases |

## Run the checks

The script requires Python 3.8 or later and uses the standard library.

```sh
python3 verify_base3.py --max-m 20
```

The script checks the integrality of scaled rational moments, an endpoint identity, and a congruence that includes the Fermat-quotient correction. These checks cover the finite range specified by `--max-m`.

## Build the PDF

With a TeX distribution that includes `latexmk`, pdfLaTeX, and the packages declared in the source, run:

```sh
latexmk -pdf non_wieferich_base3.tex
```
