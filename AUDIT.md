# Audit notes

This audit compares the revised manuscript with the draft `gee_optimal_discriminants_single.pdf` (October 2026, 43 pages).

## Verdict

**I found no mathematical error, and the whole certificate reproduces.**

- **Theoretical arguments.** I checked every proof by hand: the ramification lemma, the roots-of-unity lemma, the class character χ, the covering proposition, the N-system construction, the eta error bound, and Theorem 6.1 (now 7.1).
- **Certificate.** The printed certificate was extracted programmatically into `verification/data/certificate.json`, using font sizes to read the superscript tokens. Every table was then recomputed from scratch:
  - All **1388 indexed entries** were recomputed: 325 at −551, 594 at −759, 91 at −899 and 378 at −935. Each gives exactly the catalog polynomial named by its printed token. In every case the orbit polynomial R rounds to integers with error below 1e-49.
  - All 400 catalog polynomials are squarefree modulo s. Every witness (ℓ, g) is valid, and every ℓ is prime and at least the claimed bound.
  - Independently of the printed witnesses, every generating entry has a prime ≥ L_D dividing its discriminant. Exactly three entries do not generate H; they are at −935, and they are the three pairs of distinct order-two classes, as stated.
  - All 992 class pairs were recomputed with different primes, and they agree up to sign. This is a direct test of Lemma 3.1 (now 4.1).
  - At −879, all 495 entries were enumerated. Every one of them is generating and has 293 | disc M, consistent with the ramification lemma.
  - For the five attaining values: the triples are admissible, ρ/α is exactly the root of unity stated, the polynomials match Appendix A, the conjugates are well separated, and the discriminant factorizations (4) are exact.
  - Every identity in Theorem 6.1 checks. A numerical check also confirms the Galois action u^{σ_a} = u^{σ_c} = −1/u and u^{σ_b} = u.
- **References.** The bibliographic data of the Enge–Schertz papers and of Chavan's paper are correct. I could not check the page and table pointers into Gee's thesis or Chavan's Table 2.

## Points corrected or clarified in the revision

1. **Degree of catalog polynomials.** The draft never says that 21 of the 161 polynomials at D = −759 have degree 2h = 48 rather than h. That is consistent with m = 2h/deg M in (11), but a reader could assume every catalog polynomial has degree h. This is now stated.
2. **Lemma 2.1 (ramification), last step.** The draft argues that inertia "acts nontrivially on the embeddings, hence ℓ ramifies in F". The revision gives the precise reason: the Galois closure of F is H, and a prime is unramified in a field iff it is unramified in its Galois closure.
3. **Gee's identity (6).** It is now said why the identity holds for every admissible triple, including those where p | D (the attaining triple at −879 has p = 293 | D). It follows directly from the lattice definitions and does not need p to split.
4. **Lemma 3.2.** The second half of this lemma (every allowed pair is realized) is not needed for the lower bounds. The revision says so.
5. **The function χ.** The draft says "the norm of a principal ideal prime to 3 is a square mod 3". The revision gives the one-line reason: the norm form x² + xy + ((1−D)/4)y² ≡ (x−y)² mod 3.
6. **Notation clashes.** The draft uses q both for a prime and for e^{2πiz}; ℓ both for a prime dividing D and for witness primes; s both for squarefreeness witnesses and for the N-system multiplier; P for two different polynomials; and t for both the eta translation and the descent variable. These now have separate names: **e**(z), λ, U(X), Π(X), n, and a local r in the ramification lemma.
7. **Structure.** Background on forms, the Galois action, genus theory and discriminants is now collected in Section 2 before it is used. The "how to check" appendix B is merged into the certificate appendix. The certificate tables are generated from the verified JSON data (`tools/make_tables.py`), so the printed tables match the data the checks use.
8. **Small corrections.** In the attaining-value table, the draft gives p₀, q₀ but not the representatives' b-values for −879; the revision notes that they follow from B. The 2⁻⁹⁰⁰ enclosure claim is kept, attributed to the original 1024-bit computation. The independent checks here use 70-digit floating point and are described as confirmation, not as a replacement for the error analysis.

## Not checked

- Gee's Theorem 4 and identity (18), and Enge–Schertz Theorems 3.2–3.4 and 5, are used as cited. The computations are consistent with them: every orbit polynomial is integral, and the ramified-pair behaviour matches.
- The original 1024-bit interval computation itself. The checks here use independent floating-point arithmetic.
