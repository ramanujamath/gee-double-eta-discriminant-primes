"""Exact checks of the form tables and prime representatives (Appendix C.5.1-C.8.1).

  * the printed forms are exactly the reduced forms of discriminant D, so h_D is right;
  * every representative (p, b) is a prime, splits, satisfies b^2 = D mod 4p, and the
    form [p, b, (b^2-D)/4p] reduces to the class of its row;
  * the congruences used in Lemma 3.2: p = 1 mod 24 (3 does not divide D) or p = 1 mod 8 (3 | D);
  * for 3 | D, the character chi has exactly h/2 classes with value -1, none principal,
    and chi is a class character (constant on the two representatives of each class);
  * the pair counts of Table 2;
  * D = -879: 22 reduced forms (so the class group has an element of order 11).

Usage: python3 check_forms.py
"""

from math import gcd

import hp
import orbit
import polytools as pt
from common import CERT, FOUR


def legendre(a, p):
    return pow(a % p, (p - 1) // 2, p)


def main():
    table2 = {-551: (325, 325), -759: (198, 594), -899: (91, 91), -935: (378, 378)}
    for D in FOUR:
        C = CERT[str(D)]
        forms = [tuple(f["form"]) for f in C["forms"]]
        assert forms == orbit.reduced_forms(D)
        h = len(forms)
        assert forms[0] == (1, 1, (1 - D) // 4)
        nreps = 0
        for idx, f in enumerate(C["forms"][1:], start=1):
            reps = f["reps"]
            assert len(reps) == 2 and reps[0][0] != reps[1][0]
            for (p, b) in reps:
                assert pt.is_prime(p) and p > 3 and D % p != 0
                assert b % 2 == 1 and (b * b - D) % (4 * p) == 0
                assert legendre(D, p) == 1
                assert hp.reduce_form(p, b, (b * b - D) // (4 * p)) == forms[idx], (D, idx, p, b)
                assert p % (8 if D % 3 == 0 else 24) == 1, (D, p)
                nreps += 1
            if D % 3 == 0:
                assert reps[0][0] % 3 == reps[1][0] % 3
        pairs = h * (h - 1) // 2
        if D % 3 == 0:
            minus = [i for i in range(1, h) if C["forms"][i]["reps"][0][0] % 3 == 2]
            assert len(minus) == h // 2
            pairs -= (h // 2) * (h // 2 + 1) // 2
        entries = pairs * (3 if D % 3 == 0 else 1)
        assert (pairs, entries) == table2[D], (D, pairs, entries)
        print(f"D = {D}: h = {h}; {nreps} prime representatives check; "
              f"{pairs} allowed pairs, {entries} indexed entries (Table 2).")
    forms879 = orbit.reduced_forms(-879)
    assert len(forms879) == 22
    print("D = -879: h = 22, so the class group contains an element of order 11 (Lemma 2.1 applies).")


if __name__ == "__main__":
    main()
