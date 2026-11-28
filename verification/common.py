"""Data loading and small helpers shared by the verification scripts."""

import json
from pathlib import Path

import hp
import orbit

HERE = Path(__file__).resolve().parent
CERT = json.loads((HERE / "data" / "certificate.json").read_text())

FOUR = [-551, -759, -899, -935]
ALL5 = [-551, -759, -879, -899, -935]
BOUND = {-551: 67, -759: 37, -879: 293, -899: 101, -935: 107}

# Table 1: (h, p, q, k, L)
TABLE1 = {
    -551: (26, 79, 19, 17376, 67),
    -759: (24, 101, 1039, 273000, 37),
    -879: (22, 293, 547, 3139056, 293),
    -899: (14, 103, 29, 20112, 101),
    -935: (28, 127, 5, 9648, 107),
}

# Appendix A: minimal polynomials of the attaining values (ascending coefficients)
APPENDIX_A = {
    -551: [-1, -8, -28, -46, -61, 110, 154, 55, 231, -77, -319, 34, -291, -29, 291, 34, 319,
           -77, -231, 55, -154, 110, 61, -46, 28, -8, 1],
    -759: [1, -7, 17, -13, 8, -27, 82, -21, -70, -110, 152, 28, -181, -28, 152, 110, -70, 21,
           82, 27, 8, 13, 17, 7, 1],
    -879: [1, 5, 30, -122, 59, -417, 601, 863, 3519, 3076, 4061, 1929, 4061, 3076, 3519, 863,
           601, -417, 59, -122, 30, 5, 1],
    -899: [1, 28, 371, 210, 120, -794, 1028, 56, 1028, -794, 120, 210, 371, 28, 1],
    -935: [1, 3, 9, -33, 191, -340, 614, -943, 2021, -2417, 1419, 760, -809, -762, -1851, 762,
           -809, -760, 1419, 2417, 2021, 943, 614, 340, 191, 33, 9, -3, 1],
}

# Equation (4): factorizations of disc M_D
DISC_FACTORS = {
    -551: (1, {11: 12, 13: 4, 19: 32, 29: 35, 67: 4}),
    -759: (1, {3: 96, 11: 20, 13: 4, 23: 10, 37: 2}),
    -879: (-1, {3: 75, 7: 8, 13: 12, 17: 10, 53: 6, 59: 4, 71: 4, 293: 10}),
    -899: (-1, {2: 94, 13: 4, 19: 4, 29: 6, 31: 7, 41: 4, 101: 4}),
    -935: (1, {5: 74, 7: 20, 11: 22, 17: 16, 19: 4, 31: 4, 53: 6, 73: 4, 101: 4, 107: 4}),
}

# Table C.9: reference pair, primes, B, twist e, and the ratio (attaining value)/(untwisted reference)
# ratio is (sign, power of zeta_3)
ATTAIN_REF = {
    -551: ((1, 24), 97, 337, 18997, 0, (-1, 0)),
    -759: ((2, 3), 761, 2281, 2776055, 2, (-1, 2)),
    -879: ((3, 4), 401, 73, 30093, 1, (1, 1)),
    -899: ((7, 12), 1657, 73, 186821, 0, (1, 0)),
    -935: ((1, 7), 937, 1153, 1643579, 0, (-1, 0)),
}


def forms_of(D):
    return [tuple(f["form"]) for f in CERT[str(D)]["forms"]] if str(D) in CERT else orbit.reduced_forms(D)


def catalog_poly(D, r, t):
    from polytools import transform
    return transform(CERT[str(D)]["catalog"][str(r)]["coeffs"], t)


def reference_for_pair(D, i, j):
    """Primes and B for the class pair i <= j, chosen as in Appendix C.2."""
    F = CERT[str(D)]["forms"]
    p, bp = F[i]["reps"][0]
    q, bq = next(r for r in F[j]["reps"] if r[0] != p)
    return p, bp, q, bq, orbit.choose_B(p, bp, q, bq, D)


def primes_between(lo, hi):
    sieve = bytearray([1]) * (hi + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(hi ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(lo, hi + 1) if sieve[i]]
