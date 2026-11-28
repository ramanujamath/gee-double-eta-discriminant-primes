# Optimal discriminant-prime bounds for five families of double eta class invariants

**Author:** Sumit Kumar Jha (Independent Researcher, Greater Noida, India), sumitkumarjha75@gmail.com

In her thesis, Gee observed that double eta quotients usually give class invariants whose
minimal polynomials have discriminants divisible only by primes below |D|. She listed five
discriminants for which her search found no such example: **D = −551, −759, −879, −899, −935**.
For the double eta class invariants

  ρ = ζ₃^y · w_{p,q}(θ_D + k),  w_{p,q}(z) = η(z/p)η(z/q) / (η(z)η(z/pq)),

with prime parameters (p, q, k), the paper determines the least possible largest prime dividing
disc M_ρ among those ρ that generate the Hilbert class field:

| D | h_D | minimum L_D | attained by (p, q, k) |
|---|---|---|---|
| −551 | 26 | 67 | (79, 19, 17376) |
| −759 | 24 | 37 | (101, 1039, 273000) |
| −879 | 22 | 293 | (293, 547, 3139056) |
| −899 | 14 | 101 | (103, 29, 20112) |
| −935 | 28 | 107 | (127, 5, 9648) |

The lower bound at −879 comes from ramification. For the other four discriminants, the infinite
family reduces to a finite list of ideal-class pairs (with cube-root twists when 3 | D): 1388
entries in total. Their minimal polynomials are computed exactly, and each lower bound is
certified by a common factor of the polynomial and its derivative modulo a prime. The paper also
gives a degree-seven description of the Hilbert class field at D = −935.

## Contents

| Path | What it is |
|---|---|
| `manuscript/gee_double_eta_discriminant_primes.tex` | LaTeX source of the revised paper |
| `manuscript/certificate_tables.tex` | Appendix B tables, generated from the JSON data |
| `manuscript/gee_double_eta_discriminant_primes.pdf` | Compiled paper (43 pages) |
| `verification/data/certificate.json` | The full certificate (forms, prime representatives, pair maps, 400 catalog polynomials, witnesses) |
| `verification/*.py` | Verification programs (Python 3 standard library only) |
| `verification/run_all_output.txt` | Output of the latest full run |
| `tools/` | Extraction of the certificate from the original PDF; LaTeX table generator |
| `AUDIT.md` | Audit notes |

## Verification

```bash
cd verification
python3 run_all.py        # about one minute
```

| Script | What it checks |
|---|---|
| `check_forms.py` | Form tables equal the reduced forms (so h_D is right); every prime representative is prime, split, in the stated class, ≡ 1 mod 24 (or mod 8 when 3 \| D); the character χ; the counts in Table 2 |
| `check_catalog.py` | Every catalog polynomial: monic, constant term ±1, squarefree mod s; every witness: ℓ prime, ℓ ≥ L_D, g divides C and C′ mod ℓ; the three excluded degree-14 entries |
| `check_orbits.py` | **Recomputes all 1388 indexed entries.** Builds each reference value and its N-system, evaluates the conjugates at 70 digits, rounds R = P·P̄ to integers, extracts M with R = M^m exactly, and checks M against the printed token. Independently finds a prime ≥ L_D dividing disc M for every generating entry, and finds exactly the three nongenerating entries at −935 |
| `check_independence.py` | Recomputes every class pair with different primes; results agree up to sign, as the root-of-unity lemma predicts. At −879, all 495 entries are generating and have 293 \| disc M, as the ramification lemma predicts |
| `check_attainment.py` | Admissibility of Table 1; direct evaluation of each attaining ρ and identification of ρ/α as an exact root of unity; the Appendix A polynomials; generation (conjugate separation); exact discriminant factorizations (1.4) |
| `check_descent.py` | Every identity in Theorem 7.1 (the degree-seven descent at −935), including a numerical check of the Galois action |

The eta values are computed in high-precision decimal arithmetic. This is not interval
arithmetic: every rounded coefficient lies within 1e-49 of an integer, which leaves a very large
margin. The paper states the rigorous error bound.

## Building the PDF

```bash
python3 tools/make_tables.py          # regenerate the appendix tables from the JSON
cd manuscript && latexmk -pdf gee_double_eta_discriminant_primes.tex
```

## References

- A. C. P. Gee, *Class fields by Shimura reciprocity*, PhD thesis, Universiteit van Amsterdam, 2001.
- A. Enge and R. Schertz, *Constructing elliptic curves over finite fields using double eta-quotients*, J. Théor. Nombres Bordeaux 16 (2004), 555–568.
- A. Enge and R. Schertz, *Singular values of multiple eta-quotients for ramified primes*, LMS J. Comput. Math. 16 (2013), 407–418.
