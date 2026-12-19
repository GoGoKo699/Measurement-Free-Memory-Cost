"""Exact fidelity ceilings for a fixed five-qubit encoder and two damping waits.

The comparator may use any CPTP decoder on the five data qubits. In one
comparator the memory idles, in the other it copies the four syndrome bits
halfway and then loses access to all four. No change of encoder, extra
internal processing or alternative error model is covered by these ceilings.

Let R be the normalized state on Bell reference and final data. The effect
M = (id x decoder^*)(|Phi><Phi|) is positive and Tr_ref M = I_32/2.
Thus I_2 x Y >= R implies F_e = Tr(R M) <= Tr(Y)/2. The two real symmetric
witnesses below are verified using only integer arithmetic.
"""
from fractions import Fraction

import numpy as np

GENERATORS = ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")


def signed_action(word):
    """Return permutation and signs for a product of X, Z and I."""
    flip = int("".join("1" if c == "X" else "0" for c in word), 2)
    phase = int("".join("1" if c == "Z" else "0" for c in word), 2)
    indices = np.arange(64)
    signs = np.array([(-1)**((i & phase).bit_count()) for i in range(64)],
                     dtype=object)
    return indices ^ flip, signs


def encoded_bell():
    """Return the unnormalized real vector sqrt(32) |Phi_encoded>."""
    v = np.zeros(64, dtype=object)
    v[0] = 1
    for g in GENERATORS:
        perm, signs = signed_action(g)
        v += v[perm] * signs
    v += v[np.arange(64) ^ 63]   # X on reference and logical X on data
    if v @ v != 32:
        raise ArithmeticError("wrong Bell normalization")
    return v


def damping(rho):
    """One five-site native damping wait multiplied by 1024**5."""
    out = rho.copy()
    for bit in (1, 2, 4, 8, 16):
        zero = np.array([i for i in range(64) if not i & bit])
        one = zero ^ bit
        d = out[np.ix_(one, one)]
        out[np.ix_(zero, zero)] = 1024*out[np.ix_(zero, zero)] + 63*d
        out[np.ix_(one, one)] = 961*d
        out[np.ix_(zero, one)] *= 992
        out[np.ix_(one, zero)] *= 992
    return out


def final_state(discarded_write):
    """Return exact numerator matrix and common denominator of R."""
    v = encoded_bell()
    rho = damping(np.outer(v, v))
    denominator = 32 * 1024**10
    if discarded_write:
        # Trace out the copied syndrome. For each bit this gives
        # A -> (A + g A g)/2. Subsequent local record noise is trace preserving.
        for g in GENERATORS:
            perm, signs = signed_action(g)
            rho += rho[np.ix_(perm, perm)] * np.outer(signs, signs)
            denominator *= 2
    rho = damping(rho)
    if np.trace(rho) != denominator or not np.array_equal(rho, rho.T):
        raise ArithmeticError("invalid normalized Choi state")
    return rho, denominator


def orbit(i, j):
    """Least ordered pair under dihedral site symmetry and matrix transpose."""
    def images(x):
        w = f"{x:05b}"
        return [int((s+s)[k:k+5], 2) for s in (w, w[::-1]) for k in range(5)]
    return min((min(a, b), max(a, b)) for a, b in zip(images(i), images(j)))


# The numbers below specify the witnesses completely. Opposite-parity
# matrix elements are zero. Site symmetries compress the table, with no
# symmetry restriction on the recovery or on the positivity test.
# The candidates came from numerical iteration on M = K K^T, starting at
# K = I_64/2. Replace K by (I_2 x [2 Tr_ref(R M R)]^(-1/2)) R K, then
# estimate Y by Tr_ref(R M + M R), average over symmetries, round to a
# grid and add 18 grid units to the diagonal. Only the integers matter.
SCALE = 10**14
WITNESSES = {
    # (row, col)       no write          discarded write
    ( 0,  0): (  9799489383782,   7857326969200),
    ( 0,  3): ( -4885223316919,  -4589692278365),
    ( 0,  5): (  4885223316919,   4589692278364),
    ( 0, 15): ( -5347374330526,  -5113726122333),
    ( 1,  1): (  8197557711517,   7098851314737),
    ( 1,  2): (  4862551668716,   4585532136227),
    ( 1,  4): (  4862551668716,   4585532136227),
    ( 1,  7): (  4821145682453,   4582904455196),
    ( 1, 11): ( -4821145682453,  -4582904455196),
    ( 1, 13): ( -3771196791362,  -3996847644832),
    ( 1, 14): (  5378351343460,   5121755867065),
    ( 1, 19): (  3771196791362,   3996847644832),
    ( 1, 22): ( -5378351343460,  -5121755867065),
    ( 1, 31): ( -4268062203523,  -4538699029838),
    ( 3,  3): (  6734228140677,   6386407495999),
    ( 3,  5): ( -4819468529914,  -4581405344756),
    ( 3,  6): (  3726280461426,   3988973016418),
    ( 3,  9): ( -4819468529914,  -4581405344756),
    ( 3, 12): (  5390028501066,   5125680086501),
    ( 3, 15): (  3754514711995,   4009168061798),
    ( 3, 20): ( -5376491414214,  -5122204512174),
    ( 3, 23): (  4783718196522,   4570711251543),
    ( 3, 29): (  4278304843449,   4542548602971),
    ( 5,  5): (  6734228140677,   6386407495999),
    ( 5,  9): (  3726280461426,   3988973016418),
    ( 5, 10): (  5390028501066,   5125680086501),
    ( 5, 15): ( -3754514711995,  -4009168061798),
    ( 5, 27): ( -4278304843449,  -4542548602971),
    ( 5, 29): ( -4783718196522,  -4570711251543),
    ( 7,  7): (  5400982633910,   5723044512856),
    ( 7, 11): ( -3725773549129,  -4004014867345),
    ( 7, 13): ( -3725773549129,  -4004014867345),
    ( 7, 14): (  4799678207952,   4571648992413),
    ( 7, 25): (  4285008834051,   4547724061758),
    ( 7, 26): ( -4305936753948,  -4536518361855),
    ( 7, 31): ( -3761694122916,  -4012092445642),
    (11, 11): (  5400982633910,   5723044512856),
    (11, 13): (  4799678207952,   4571648992413),
    (11, 21): (  4285008834051,   4547724061758),
    (11, 31): (  3761694122916,   4012092445642),
    (15, 15): (  4235487735612,   5111110727582),
    (15, 23): (  3765758892272,   4009595914782),
    (15, 27): (  3765758892272,   4009595914782),
    (31, 31): (  3312817665291,   4553204989016),
}


def witness(discarded_write):
    def entry(i, j):
        if (i ^ j).bit_count() % 2:
            return 0
        return WITNESSES[orbit(i, j)][int(discarded_write)]
    return np.array([[entry(i, j) for j in range(32)] for i in range(32)],
                    dtype=object)


def check_positive(matrix):
    """Bareiss elimination. Each pivot is a leading principal minor."""
    if not np.array_equal(matrix, matrix.T):
        raise ArithmeticError("symmetry failed")
    previous = 1
    while len(matrix):
        pivot = matrix[0, 0]
        if pivot <= 0:
            raise ArithmeticError("nonpositive leading principal minor")
        if len(matrix) == 1:
            break
        # Python arbitrary-precision integers throughout (dtype=object).
        numerators = (pivot * matrix[1:, 1:]
                      - np.outer(matrix[1:, 0], matrix[0, 1:]))
        if np.any(numerators % previous):
            raise ArithmeticError("inexact division")
        matrix = numerators // previous
        previous = pivot


def certify(discarded_write):
    rho, den = final_state(discarded_write)
    y = witness(discarded_write)
    slack = den * np.kron(np.eye(2, dtype=object), y) - SCALE * rho
    # Check both parity blocks, including that all cross terms vanish.
    even = [i for i in range(64) if i.bit_count() % 2 == 0]
    odd = [i for i in range(64) if i.bit_count() % 2 == 1]
    if not np.array_equal(slack, slack.T) or np.any(slack[np.ix_(even, odd)]):
        raise ArithmeticError("bad parity decomposition")
    for indices in (even, odd):
        check_positive(slack[np.ix_(indices, indices)])
    return Fraction(np.trace(y), 2*SCALE)


def run():
    for discarded, expected in [(False, "0.98314821015294"),
                                (True, "0.972774311291805")]:
        bound = certify(discarded)
        if bound != Fraction(expected):
            raise ArithmeticError("unexpected fidelity bound")
        name = "discarded write" if discarded else "no write"
        print(f"{name}: Bell fidelity < {expected} = {bound}")


if __name__ == "__main__":
    run()
