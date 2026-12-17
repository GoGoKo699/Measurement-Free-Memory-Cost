#!/usr/bin/env python3
"""Exact checks for restored carriers, imperfect reports and syndrome histories."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import lcm, log2, prod


def report_masses(p, sensitivity, false_positive):
    """Joint (survival, loss) weights in report order 0, 1."""
    return (((1-p)*(1-false_positive), p*(1-sensitivity)),
            ((1-p)*false_positive, p*sensitivity))


def coefficient(masses):
    return sum(live**2 / (live+lost) - lost for live, lost in masses if live+lost)


def detector(p, sensitivity, false_positive):
    """Use the joint report/Pauli distribution to test conditional entropy."""
    joint, probabilities = [], []
    masses = report_masses(p, sensitivity, false_positive)
    for live, lost in reversed(masses):
        mass = live + lost
        if mass:
            r = lost / mass
            for q in (1 - 3*r/4, r/4, r/4, r/4):
                if q:
                    joint.append(mass*q)
                    probabilities.append(q)
    assert sum(joint) == 1
    # With denominator M, 2^(M H) is rational. Threshold comparisons are exact.
    m = lcm(*(w.denominator for w in joint))
    power = prod(q**(-int(m*w)) for w, q in zip(joint, probabilities))
    entropy = -sum(float(w)*log2(q) for w, q in zip(joint, probabilities))
    return m, power, entropy, coefficient(masses)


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


def check_marginals(sectors, masses):
    """Trace either receiver and verify every report sector on each matrix unit."""
    # Each Kraus operator has classical reports, a common squared prefactor
    # and real rational rows (input, first output, second output, amplitude).
    assert sum(live+lost for live, lost in masses) == 1
    assert all(weight >= 0 for reports, weight, rows in sectors)
    tests = 0
    for keep, i, j in product(range(2), repeat=3):
        marginal = defaultdict(F)
        for reports, weight, rows in sectors:
            for (x, a, b, u), (y, c, d, v) in product(rows, repeat=2):
                if x == i and y == j and (a, b)[1-keep] == (c, d)[1-keep]:
                    marginal[reports[keep], (a, b)[keep], (c, d)[keep]] += weight*u*v
        for report, (live, lost) in enumerate(masses):
            for r, s in product(range(2), repeat=2):
                target = live*((r, s) == (i, j)) + lost*(i == j and r == s == 0)
                assert marginal[report, r, s] == target
            tests += 1
    return tests


def broadcast_checks():
    """Use one constant report for the uninformative detector."""
    tests = 0
    for t in (F(0), F(1, 4), F(1, 2), F(3, 5)):
        sectors = (
            ((0, 0), F(1), [(0, 0, 0, 1), (1, 1, 0, t), (1, 0, 1, t)]),
            ((0, 0), t - t*t, [(1, 1, 1, 1)]),
            ((0, 0), 1 - t - t*t, [(1, 0, 0, 1)]),
        )
        tests += check_marginals(sectors, ((t, 1-t),))
    return tests


def threshold_checks():
    """Check the common extension and both one-parameter detector families."""
    p0, s0, f0 = F(2, 5), F(3, 4), F(1, 3)
    boundary = report_masses(p0, s0, f0)
    assert coefficient(boundary) == 0
    t = (F(4, 5), F(2, 5))
    sectors = []
    for y, z in product(range(2), repeat=2):
        weight = F(1 if y == z else 11, 24)
        sectors.append(((y, z), weight, [(0, 0, 0, 1), (1, 1, 0, t[y]), (1, 0, 1, t[z])]))
    for y in range(2):
        sectors.append(((y, y), t[y]*(1-t[y])/2, [(1, 1, 1, 1)]))
    tests = check_marginals(sectors, boundary)

    grid = [F(i, 100) for i in range(101)]
    for s in grid:
        balanced = report_masses(p0, s, (5-4*s)/6)
        assert all(live+lost == F(1, 2) for live, lost in balanced)
        assert coefficient(balanced) == (16*(s-F(1, 2))**2-1)/25
        if F(1, 4) <= s <= s0:
            # Randomize the report, then invert the labels below sensitivity 1/2.
            keep = 4*abs(s-F(1, 2))
            mixed = tuple((keep*live+(1-keep)*(1-p0)/2, keep*lost+(1-keep)*p0/2)
                          for live, lost in boundary)
            assert balanced == (mixed if s >= F(1, 2) else mixed[::-1])
    for p in grid:
        fixed = report_masses(p, s0, f0)
        g = coefficient(fixed)
        assert (g > 0) == (p < p0) and (g == 0) == (p == p0)
        if p >= p0:
            reset = (p-p0)/(1-p0)
            assert fixed == tuple(((1-reset)*live, (1-reset)*lost+reset*report)
                                  for (live, lost), report in zip(boundary, (1-s0, s0)))

    m, power, _, _ = detector(p0, F(99, 100), F(13, 75))
    assert m == 1000 and 2**989 < power < 2**990
    return {
        "boundary_report_matrix_units": tests,
        "grid_points_per_family": len(grid),
        "balanced_entropy_bounds": ["989/1000", "990/1000"],
    }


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
        "imperfect_thresholds": threshold_checks(),
        "native_reset": native_reset_checks(),
        "word_archive": word_checks(),
    }, indent=2))
