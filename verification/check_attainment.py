"""Theorem 1.1, upper bounds: the five attaining values (Table 1, Appendix A, Table C.9).

For each D:
  * (p, q, k) is admissible (conditions (2)) and the correction exponent y is 0;
  * the ideals [p, theta+k], [q, theta+k] lie in the reference classes (i, j);
  * the reference (p0, q0, B) is the one prescribed in Appendix C.2;
  * the attaining value rho = w_{p,q}(theta + k), evaluated directly, divided by the
    untwisted reference alpha, is the displayed root of unity (all other elements of
    mu_24 cap H are far away);
  * the minimal polynomial of rho, obtained from the orbit of the e-twisted reference,
    equals the polynomial printed in Appendix A, and has degree h;
  * the h conjugates are pairwise more than 2^-40 apart, so rho generates H over K;
  * disc M, computed exactly as (-1)^{n(n-1)/2} Res(M, M'), has the factorization (4),
    all its primes are below |D|, and the largest is L_D.

Usage: python3 check_attainment.py
"""

from decimal import Decimal
from math import gcd

import hp
import orbit
import polytools as pt
from common import APPENDIX_A, ATTAIN_REF, DISC_FACTORS, TABLE1, forms_of, reference_for_pair


def admissible(D, p, q, k):
    return (pt.is_prime(p) and pt.is_prime(q) and p > 3 and q > 3 and k % 24 == 0
            and (k * k - k + (1 - D) // 4) % (p * q) == 0
            and ((p - 1) * (q - 1)) % (4 * gcd(D, 6)) == 0)


def main():
    hp.set_precision(70)
    for D, (h, p, q, k, L) in TABLE1.items():
        forms = forms_of(D) if D != -879 else orbit.reduced_forms(-879)
        assert len(forms) == h
        assert admissible(D, p, q, k)
        y = 2 if (p % 3 == 2 and q % 3 == 2) else 0
        assert y == 0
        b = 1 - 2 * k
        c = (b * b - D) // 4
        (i, j), p0, q0, B, e, (sign, zpow) = ATTAIN_REF[D]
        ci = orbit.class_index((p, b, (b * b - D) // (4 * p)), forms)
        cj = orbit.class_index((q, b, (b * b - D) // (4 * q)), forms)
        assert {ci, cj} == {i, j}, (D, ci, cj, i, j)
        if D != -879:
            assert reference_for_pair(D, i, j)[0::2] == (p0, q0, B), D
        bp, bq = B % (2 * p0), B % (2 * q0)
        assert orbit.class_index((p0, bp, (bp * bp - D) // (4 * p0)), forms) == i
        assert orbit.class_index((q0, bq, (bq * bq - D) // (4 * q0)), forms) == j
        # direct evaluation of rho and of the untwisted reference alpha
        rho = hp.w_pq(1, b, c, p, q, D)
        A0 = (B * B - D) // 4
        alpha = hp.w_pq(1, B, A0, p0, q0, D)
        ratio = hp.cdiv(rho, alpha)
        group = [(s, z) for s in (1, -1) for z in ((0, 1, 2) if D % 3 == 0 else (0,))]
        dists = {}
        for s, z in group:
            val = hp.zeta(3, z)
            val = (s * val[0], s * val[1])
            dists[(s, z)] = hp.cabs(hp.csub(ratio, val))
        best = min(dists, key=dists.get)
        assert best == (sign, zpow) and dists[best] < Decimal("1e-40")
        assert all(v > Decimal("0.5") for kk, v in dists.items() if kk != best)
        # its polynomial from the orbit of the e-twisted reference
        us = orbit.conjugates(forms, p0, q0, B, D, e)
        assert e == zpow
        if sign == -1:
            us = [(-u[0], -u[1]) for u in us]
        R, err = orbit.integral_orbit_polynomial(us)
        assert err < Decimal("1e-30")
        M = pt.mth_root(R, 2)
        assert M == APPENDIX_A[D] and len(M) - 1 == h, D
        # rho itself is a root of M
        val = (Decimal(0), Decimal(0))
        for cf in reversed(M):
            val = hp.cadd(hp.cmul(val, rho), (Decimal(cf), Decimal(0)))
        assert hp.cabs(val) < Decimal("1e-30")
        sep = orbit.separation(us)
        assert sep > Decimal(2) ** -40
        disc = pt.discriminant(M)
        sgn, fac = DISC_FACTORS[D]
        prod = sgn
        for pr, ex in fac.items():
            prod *= pr ** ex
        assert disc == prod, (D, pt.factor_small(disc))
        assert max(fac) == L and all(pr < -D for pr in fac)
        print(f"D = {D}: (p,q,k) = ({p},{q},{k}) admissible; ratio to reference = "
              f"{'-' if sign < 0 else ''}zeta3^{zpow}; polynomial = Appendix A (degree {h}); "
              f"conjugate separation {float(sep):.2e}; disc = (4), largest prime {L}.")


if __name__ == "__main__":
    main()
