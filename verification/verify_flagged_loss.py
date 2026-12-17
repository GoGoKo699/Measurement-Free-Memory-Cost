#!/usr/bin/env python3
"""Exact checks for restored carriers, imperfect reports and syndrome histories."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import lcm, log2, prod


def detector(p, sensitivity, false_positive):
    """Use the joint report/Pauli distribution to test conditional entropy."""
    joint, probabilities = [], []
    coefficient = -p
    for lost, live in ((sensitivity, false_positive),
                       (1 - sensitivity, 1 - false_positive)):
        mass = p * lost + (1 - p) * live
        if mass:
            r = p * lost / mass
            coefficient += mass * (1 - r)**2
            for q in (1 - 3*r/4, r/4, r/4, r/4):
                if q:
                    joint.append(mass*q)
                    probabilities.append(q)
    assert sum(joint) == 1
    # With denominator M, 2^(M H) is rational. Threshold comparisons are exact.
    m = lcm(*(w.denominator for w in joint))
    power = prod(q**(-int(m*w)) for w, q in zip(joint, probabilities))
    entropy = -sum(float(w)*log2(q) for w, q in zip(joint, probabilities))
    return m, power, entropy, coefficient


def detector_checks():
    p = F(2, 5)
    m, a, h, c = detector(p, F(19, 20), F(1, 100))
    assert m == 1000 and 2**897 < a < 2**898
    assert c == F(9, 500*193) + F(297**2, 500*307) - p > 0
    n, b, _, c0 = detector(p, F(1, 2), F(1, 2))
    assert b > 2**n and c0 == -F(1, 25)
    k, d, _, c1 = detector(p, F(1), F(0))
    assert (2*p*k).denominator == 1 and d == 2**int(2*p*k)
    assert c1 == 1 - 2*p
    return {
        "loss": str(p),
        "informative_entropy_bits": h,
        "strict_entropy_bounds": ["897/1000", "898/1000"],
        "informative_coherent_information_coefficient": str(c),
        "uninformative_coherent_information_coefficient": str(c0),
    }


def broadcast_checks():
    """Trace both outputs of the symmetric dilation on all four matrix units."""
    tests = 0
    for t in (F(0), F(1, 4), F(1, 2), F(3, 5)):
        # Each environment sector has one common squared prefactor. Its
        # remaining amplitudes are rational. A row is (input, B, B', amplitude).
        sectors = (
            (F(1), [(0, 0, 0, 1), (1, 1, 0, t), (1, 0, 1, t)]),
            (t - t*t, [(1, 1, 1, 1)]),
            (1 - t - t*t, [(1, 0, 0, 1)]),
        )
        assert all(weight >= 0 for weight, _ in sectors)
        for keep, i, j in product(range(2), repeat=3):
            marginal = defaultdict(F)
            for weight, rows in sectors:
                for (x, a, b, u), (y, c, d, v) in product(rows, repeat=2):
                    if x == i and y == j and (a, b)[1-keep] == (c, d)[1-keep]:
                        marginal[(a, b)[keep], (c, d)[keep]] += weight*u*v
            for r, s in product(range(2), repeat=2):
                target = t*((r, s) == (i, j)) + (1-t)*(i == j and r == s == 0)
                assert marginal[r, s] == target
            tests += 1
    return tests


# The low five bits are the physical data, bit 5 is the untouched reference.
# X^x Z^z is a real signed permutation. The four checks have no Y factors.
CHECKS = ((9, 6), (18, 12), (5, 24), (10, 17))  # cyclic shifts of XZZXI


def pauli(state, x, z):
    result = [0]*64
    for i, amplitude in enumerate(state):
        result[i ^ x] = -amplitude if (i & z).bit_count() % 2 else amplitude
    return result


def syndrome(x, z):
    bits = 0
    for i, (a, b) in enumerate(CHECKS):
        parity = ((x & b).bit_count() + (z & a).bit_count()) % 2
        bits |= parity << i
    return bits


def project(state):
    """Return 16 times every syndrome projection using integer amplitudes."""
    branches = [state]
    for x, z in CHECKS:
        images = [pauli(branch, x, z) for branch in branches]
        branches = [[a + sign*b for a, b in zip(branch, image)]
                    for sign in (1, -1) for branch, image in zip(branches, images)]
    return branches


def native_reset_checks():
    # Project |00000> and apply logical X to generate the other Bell component.
    zero = project([1] + [0]*63)[0]
    bell = zero[:32] + pauli(zero, 31, 0)[:32]
    assert sum(a*a for a in bell) == 32
    assert all(pauli(bell, x, z) == bell for x, z in (*CHECKS, (63, 0), (0, 63)))
    representatives = {syndrome(x, z): (x, z) for x, z in product(range(32), repeat=2)
                       if (x | z).bit_count() <= 1}
    assert len(representatives) == 16
    tests = outcomes = 0
    for mask in range(32):
        if mask.bit_count() > 2:
            continue
        labels = [i for i in range(32) if i & mask == i]
        errors = {syndrome(x, z): (x, z) for x, z in product(labels, repeat=2)}
        assert len(errors) == 4**mask.bit_count()
        for previous, incoming in representatives.items():
            state = pauli(bell, *incoming)
            weights = defaultdict(int)
            for j in labels:
                # Native Kraus map |0...0><j| on the lost subregister.
                reset = [0 if i & mask else state[i | j] for i in range(64)]
                for current, vector in enumerate(project(reset)):
                    tests += 1
                    if not any(vector):
                        continue
                    delta = previous ^ current
                    x, z = errors[delta]
                    image = pauli(state, x, z)
                    factor = 16 // len(labels)
                    assert any(vector == [sign*factor*a for a in image] for sign in (1, -1))
                    weights[delta] += sum(a*a for a in vector)
            # Divide by the incoming squared norm and the projection scale.
            assert set(weights) == set(errors)
            assert all(w * len(errors) == 32*16**2 for w in weights.values())
            outcomes += len(weights)
    return {"kraus_projections": tests, "uniform_syndrome_increments": outcomes}


def word_checks():
    """Protect four syndrome and five detector bits in a systematic [36,9,6] code."""
    # Three disjoint triples each use a length-12 punctured double simplex code.
    # Their nine identity columns come first. All parities are computed by XOR.
    columns = [1 << i for i in range(9)]
    for shift in (0, 3, 6):
        columns.extend(a << shift for a in (3, 5, 6, 7, 1, 2, 3, 4, 5))
    words = [sum(((v & c).bit_count() % 2) << i for i, c in enumerate(columns))
             for v in range(512)]
    assert min(w.bit_count() for w in words[1:]) == 6
    assert all(w & 511 == v for v, w in enumerate(words))
    errors = [sum(1 << i for i in positions) for j in range(3)
              for positions in combinations(range(36), j)]
    corrections = {e ^ words[e & 511]: e for e in errors}
    assert len(corrections) == len(errors)
    for w, e in product(words, errors):
        observed = w ^ e
        assert observed ^ corrections[observed ^ words[observed & 511]] == w
    return {"birth_words": len(words), "decoding_trials": len(words)*len(errors)}


if __name__ == "__main__":
    print(json.dumps({
        "detector": detector_checks(),
        "broadcast_matrix_units": broadcast_checks(),
        "native_reset": native_reset_checks(),
        "word_archive": word_checks(),
    }, indent=2))
