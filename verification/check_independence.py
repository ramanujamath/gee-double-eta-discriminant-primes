"""Two cross-checks that do not use the certificate's prime choices.

1. Lemma 3.1 in practice. For each of the four discriminants and each allowed class pair,
   choose *different* split primes in the same classes (the smallest suitable primes
   not used in the printed tables), recompute the polynomial(s), and check that the
   result agrees with the certificate up to the sign change X -> -X (and, when 3 | D,
   up to permuting the three cube-root twists). This tests the claim that the value
   depends only on the class pair, up to a root of unity in H.

2. Lemma 2.1 in practice at D = -879. Enumerate every allowed pair and twist (with
   self-chosen primes), and check that 293 divides disc M for every generating entry.
   (The proof of the lower bound 293 does not need this; it is a consistency check.)

Usage: python3 check_independence.py
"""

from decimal import Decimal

import hp
import orbit
import polytools as pt
from common import CERT, FOUR, catalog_poly, primes_between


def representatives(D, forms, avoid, count=2):
    """Smallest primes p = 1 mod 24 (or 1 mod 8 if 3 | D), split in K, per class."""
    modulus = 8 if D % 3 == 0 else 24
    reps = {i: [] for i in range(len(forms))}
    for p in primes_between(5, 200000):
        if p % modulus != 1 or D % p == 0 or p in avoid:
            continue
        if pow(D % p, (p - 1) // 2, p) != 1:
            continue
        # b with b^2 = D mod 4p, b odd
        r = next(x for x in range(p) if (x * x - D) % p == 0)
        for b0 in (r, p - r):
            b = b0 if b0 % 2 == 1 else b0 + p
            idx = orbit.class_index((p, b, (b * b - D) // (4 * p)), forms)
            if len(reps[idx]) < count and all(p != x[0] for x in reps[idx]):
                reps[idx].append((p, b))
        if all(len(v) >= count for k, v in reps.items() if k):
            return reps
    raise RuntimeError("not enough primes")


def polys_for_pair(D, forms, rep_i, rep_j):
    p, bp = rep_i[0]
    q, bq = next(r for r in rep_j if r[0] != p)
    B = orbit.choose_B(p, bp, q, bq, D)
    out = []
    for e in ([0, 1, 2] if D % 3 == 0 else [0]):
        us = orbit.conjugates(forms, p, q, B, D, e)
        R, err = orbit.integral_orbit_polynomial(us)
        assert err < Decimal("1e-30")
        for m in sorted((d for d in range(1, len(R)) if (len(R) - 1) % d == 0), reverse=True):
            M = pt.mth_root(R, m)
            if M:
                break
        out.append((M, orbit.separation(us) > Decimal("1e-20")))
    return out


def sign_class(M):
    return min(tuple(M), tuple(pt.S(M)))


def main():
    hp.set_precision(70)
    for D in FOUR:
        C = CERT[str(D)]
        forms = [tuple(f["form"]) for f in C["forms"]]
        used = {r[0] for f in C["forms"] for r in f["reps"]}
        reps = representatives(D, forms, used)
        n = 0
        for i in range(1, len(forms)):
            for j in range(i, len(forms)):
                tok = C["map"][str(i)][j - i]
                if tok is None:
                    continue
                toks = tok if D % 3 == 0 else [tok]
                mine = sorted(sign_class(M) for M, _ in polys_for_pair(D, forms, reps[i], reps[j]))
                theirs = sorted(sign_class(catalog_poly(D, r, t)) for r, t in toks)
                assert mine == theirs, (D, i, j)
                n += 1
        print(f"D = {D}: {n} class pairs recomputed with different primes; "
              f"same polynomials up to sign (and twist order).")
    D = -879
    forms = orbit.reduced_forms(D)
    reps = representatives(D, forms, set())
    chi = {i: reps[i][0][0] % 3 for i in range(1, len(forms))}
    n = gen = 0
    for i in range(1, len(forms)):
        for j in range(i, len(forms)):
            if chi[i] == 2 and chi[j] == 2:
                continue
            for M, generating in polys_for_pair(D, forms, reps[i], reps[j]):
                n += 1
                if generating:
                    gen += 1
                    assert pt.disc_mod_p(M, 293), (i, j)
    print(f"D = -879: {n} indexed entries; all {gen} generating ones have 293 | disc M "
          f"(consistent with Lemma 2.1).")


if __name__ == "__main__":
    main()
