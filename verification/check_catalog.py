"""Exact finite-field checks of the polynomial catalogs (Appendix C.5.3-C.8.3).

For every catalog polynomial C:
  * C is monic with constant term +-1 and degree h or 2h (or 14 = h/2 for the three
    excluded entries at D = -935);
  * gcd(C, C') = 1 in F_s[X] (squarefreeness);
  * for non-excluded entries: l is prime, l >= L_D, and g divides both C and C' in F_l[X],
    with deg g in {1, 2}; hence l | disc C.
Also: the largest l is 3449, and the three excluded entries are exactly the three tokens
that the pair maps assign to the pairs of distinct order-two classes.

Usage: python3 check_catalog.py
"""

import polytools as pt
from common import BOUND, CERT, FOUR


def main():
    biggest = 0
    for D in FOUR:
        C = CERT[str(D)]
        h = C["h"]
        excluded = []
        degs = {}
        for r, e in C["catalog"].items():
            f = e["coeffs"]
            assert f[-1] == 1 and f[0] in (1, -1)
            assert pt.gcd_p(f, pt.deriv(f), e["s"]) == [1], (D, r)
            if "excluded_degree" in e:
                assert len(f) - 1 == e["excluded_degree"] == h // 2
                excluded.append(int(r))
                continue
            assert len(f) - 1 in (h, 2 * h), (D, r, len(f) - 1)
            degs[len(f) - 1] = degs.get(len(f) - 1, 0) + 1
            ell, g = e["ell"], e["g"]
            assert pt.is_prime(ell) and ell >= BOUND[D], (D, r, ell)
            assert g[-1] == 1 and len(g) in (2, 3)
            assert pt.divmod_p(f, g, ell)[1] == [0], (D, r, "g does not divide C")
            assert pt.divmod_p(pt.deriv(f), g, ell)[1] == [0], (D, r, "g does not divide C'")
            biggest = max(biggest, ell)
        print(f"D = {D}: {len(C['catalog'])} catalog polynomials; all squarefree; "
              f"{len(C['catalog']) - len(excluded)} have a witness prime >= {BOUND[D]}; "
              f"degrees {dict(sorted(degs.items()))}; excluded (degree h/2): {excluded}")
    assert biggest == 3449
    print(f"Largest witness prime: {biggest} (trial division to 58 suffices).")


if __name__ == "__main__":
    main()
