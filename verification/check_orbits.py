"""Recompute every indexed entry of the certificate (the heavy check).

For D in {-551, -759, -899, -935} and every allowed unordered pair (i, j) of
nonprincipal classes (and every cube-root twist e when 3 | D):

  1. build the reference value and its N-system exactly as in Appendix C.2;
  2. evaluate the h conjugates with the eta-transformation rule and the pentagonal
     series at high precision, form R = P * conj(P), and round to integers;
  3. extract M with R = M^m exactly (integer polynomial root, then exact re-multiplication);
  4. compare M with the catalog token printed in the pair-to-catalog map;
  5. independently of the catalog witnesses, find a prime l >= L_D dividing disc M
     (scanning primes up to 20000 with an exact gcd(M, M') computation mod l);
  6. decide numerically whether the value generates H over K (h distinct conjugates).

The rounding is accepted only if every coefficient is within 1e-30 of an integer at
the working precision of 70 digits. This is high-precision floating point, not interval
arithmetic; the printed certificate's error analysis is what makes the paper's check rigorous.

Usage: python3 check_orbits.py [D ...]          (default: all four)
"""

import sys
import time
from decimal import Decimal

import hp
import orbit
import polytools as pt
from common import BOUND, CERT, FOUR, catalog_poly, forms_of, primes_between, reference_for_pair

TOL = Decimal("1e-30")
PRIMES = primes_between(2, 20000)


def chi(D, form_index):
    """The class character of Section 3 (3 | D): residue mod 3 of a prime representative."""
    p = CERT[str(D)]["forms"][form_index]["reps"][0][0]
    return 1 if p % 3 == 1 else -1


def least_big_prime_divisor(M, L):
    for ell in PRIMES:
        if ell >= L and pt.disc_mod_p(M, ell):
            return ell
    return None


def run(D):
    t0 = time.time()
    C = CERT[str(D)]
    h = C["h"]
    forms = forms_of(D)
    assert forms == orbit.reduced_forms(D), "form table differs from the reduced forms"
    twists = [0, 1, 2] if D % 3 == 0 else [0]
    L = BOUND[D]
    entries = 0
    nongen = []
    worst_err = Decimal(0)
    min_sep = None
    least_ell = {}
    used = set()
    for i in range(1, h):
        row = C["map"][str(i)]
        for j in range(i, h):
            tok = row[j - i]
            if D % 3 == 0:
                allowed = not (chi(D, i) == -1 and chi(D, j) == -1)
                assert (tok is not None) == allowed, (D, i, j, "dash pattern")
                if not allowed:
                    continue
            p, bp, q, bq, B = reference_for_pair(D, i, j)
            for e in twists:
                r, t = tok[e] if D % 3 == 0 else tok
                us = orbit.conjugates(forms, p, q, B, D, e)
                R, err = orbit.integral_orbit_polynomial(us)
                assert err < TOL, (D, i, j, e, err)
                worst_err = max(worst_err, err)
                M = None
                for m in sorted((d for d in range(1, 2 * h + 1) if (2 * h) % d == 0), reverse=True):
                    M = pt.mth_root(R, m)  # largest m first, so M is squarefree
                    if M:
                        break
                assert M, (D, i, j, e, "no integer root")
                expected = catalog_poly(D, r, t)
                assert M == expected, (D, i, j, e, r, t)
                used.add(r)
                entries += 1
                sep = orbit.separation(us)
                generating = sep > Decimal("1e-20")
                deg = len(M) - 1
                if not generating:
                    nongen.append((i, j, e, deg))
                    assert deg < h
                    continue
                min_sep = sep if min_sep is None or sep < min_sep else min_sep
                ell = least_big_prime_divisor(M, L)
                assert ell is not None, (D, i, j, e, "no prime >= L_D found")
                least_ell[r] = ell
    ncat = len(C["catalog"])
    assert used == set(range(1, ncat + 1)), "some catalog polynomials unused"
    print(f"D = {D}: {entries} indexed entries recomputed (h = {h}); every one matches its "
          f"catalog token; max rounding error {float(worst_err):.1e}; "
          f"{len(nongen)} nongenerating {nongen}; every generating entry has a prime >= {L} "
          f"dividing disc M (smallest such primes range over {min(least_ell.values())}.."
          f"{max(least_ell.values())}); min conjugate separation {float(min_sep):.2e}; "
          f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    hp.set_precision(70)
    Ds = [int(x) for x in sys.argv[1:]] or FOUR
    for D in Ds:
        run(D)
