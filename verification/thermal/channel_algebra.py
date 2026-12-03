"""Finite independent algebra checks for the zero-temperature archive theorem."""

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, prod, sqrt

import numpy as np


def amplitude_frame_checks():
    counts = Counter()
    for loss in (1/64, 1/8, 1/2, 7/8, 63/64):
        no_jump = np.diag([1, sqrt(1 - loss)])
        jump = np.array([[0, sqrt(loss)], [0, 0]])
        for n in (1, 2):
            kraus = [no_jump, jump] if n == 1 else [
                np.kron(a, b) for a, b in itertools.product([no_jump, jump], repeat=2)
            ]
            rows = np.stack([(a.T @ b).ravel() for a, b in itertools.product(kraus, repeat=2)])
            eigenvalues = np.linalg.eigvalsh(rows.T @ rows)
            assert eigenvalues[0] + 1e-14 >= (loss**2 / 2)**n
            counts[n] += 1
    return dict(counts)


def linear_images(columns):
    image = [0]
    for column in columns:
        image += [x ^ column for x in image]
    return image


def check_gl_hazards():
    counts = {}
    tests = 0
    for s in (1, 2, 3):
        size = 2**s
        targets = [Counter() for _ in range(size)]
        count = 0
        for columns in itertools.product(range(1, size), repeat=s):
            image = linear_images(columns)
            if len(set(image)) < size:
                continue
            count += 1
            for x, y in enumerate(image):
                targets[x][y] += 1
        counts[s] = count
        assert count == prod(size - 2**j for j in range(s))
        for b in (F(1, 16), F(1, 4), F(1, 2), F(3, 4), F(15, 16)):
            theory = ((2 - b)**s - 1) / (size - 1)
            assert theory <= (1 - b/2)**s
            for x, hits in enumerate(targets):
                actual = sum((1-b)**y.bit_count() * n / count for y, n in hits.items())
                assert actual == (1 if x == 0 else theory)
                tests += 1
    return dict(gl_sizes=counts, exact_input_rate_trials=tests)


def thermal_factorization():
    signs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    counts = Counter()
    for root_b in (F(1, 4), F(1, 2), F(3, 4), F(7, 8)):
        b = root_b**2
        for a in (F(0), b/2, b, (b+root_b)/2, root_b):
            for u in (F(0), F(1, 8), F(3, 8), F(1, 2), F(3, 4), F(1)):
                c = (1-b)*(1-2*u)
                reset = min(1-b, 1+b-2*a)
                unbiased = reset-abs(c)
                if unbiased < 0:
                    counts["outside"] += 1
                    continue
                counts["positive" if unbiased else "boundary"] += 1
                weights = [(1-reset+2*a+b)/4, (1-reset-b)/4,
                           (1-reset-b)/4, (1-reset-2*a+b)/4]
                assert min(weights) >= 0
                assert sum(weights) + unbiased + abs(c) == 1
                for j, target in enumerate((a, a, b)):
                    assert sum(w * signs[i][j] for i, w in enumerate(weights)) == target
                assert unbiased*(F(0)) + (abs(c) if c >= 0 else -abs(c)) == c
    return dict(counts)


STABILIZERS = ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")
LOGICAL = ("ZZZZZ", "XXXXX")


def anticommutes(a, b):
    return sum(x != y and x != "I" and y != "I" for x, y in zip(a, b)) % 2


def commutator_label(error, operators):
    return sum(anticommutes(error, op) << i for i, op in enumerate(operators))


def five_qubit_two_round_check():
    # Parameter choice describes pure amplitude damping, T2=2*T1.
    a = F(31, 32)
    b = a*a
    g = 1 - (2*a+b)/3
    assert g < F(1, 16)
    hist = Counter()
    corrections = {}
    for error in itertools.product("IXYZ", repeat=5):
        weight = sum(ch != "I" for ch in error)
        syndrome = commutator_label(error, STABILIZERS)
        logical = commutator_label(error, LOGICAL)
        hist[syndrome, logical, weight] += 1
        if weight <= 1:
            assert syndrome not in corrections
            corrections[syndrome] = logical
    assert len(corrections) == 16
    dist = defaultdict(F)
    for (syn, logical, weight), count in hist.items():
        dist[syn, logical] += count*(g/4)**weight*(1-3*g/4)**(5-weight)
    assert sum(dist.values()) == 1
    raw_error = 3*g/4
    uncorrectable_weight = sum(comb(5, j)*raw_error**j*(1-raw_error)**(5-j)
                               for j in range(2, 6))
    s = 3
    lost = ((2-b)**s-1)/(2**s-1)
    success = F(0)
    normalization = F(0)
    seen = 0
    for first in range(16):
        read_dist = {}
        for read in range(16):
            if read & ~first:
                continue
            read_dist[read] = lost**((first ^ read).bit_count())*(1-lost)**read.bit_count()
        assert sum(read_dist.values()) == 1
        for second, log_first, log_second in itertools.product(range(16), range(4), range(4)):
            mass = dist[first,log_first]*dist[second,log_second]
            final_syndrome = first ^ second
            residual = log_first ^ log_second
            for read, probability in read_dist.items():
                seen += 1
                branch = mass * probability
                normalization += branch
                if residual == corrections[read] ^ corrections[read ^ final_syndrome]:
                    success += branch
    assert normalization == 1
    proved_bound = 2*uncorrectable_weight + 4*lost
    assert 1-success <= proved_bound
    return dict(data_sites=5, rounds=2, k=1, archive_bits=4, sites_per_bit=s,
                data_labels_per_round=4**5, quotient_archive_configurations=seen,
                single_excitation_survival=str(b), twirled_strength=str(g),
                one_bit_loss=str(lost), exact_infidelity=str(1-success),
                infidelity=float(1-success), union_bound=float(proved_bound))


def classical_affine_and():
    table = list(itertools.product([0, 1], repeat=2))
    scores = [sum((alpha*x ^ beta*y ^ const) == (x & y) for x, y in table)
              for alpha, beta, const in itertools.product([0, 1], repeat=3)]
    assert max(scores) == 3
    four_bits = list(itertools.product([0, 1], repeat=4))
    spectrum = Counter()
    for w in four_bits:
        coeff = 0
        for syndrome in four_bits:
            a, b, c, d = syndrome
            f_x = a ^ d ^ (a & c) ^ (b & c) ^ (b & d)
            character = sum(u*v for u, v in zip(w, syndrome)) % 2
            coeff += (-1)**(f_x ^ character)
        spectrum[str(F(coeff, 16))] += 1
    assert spectrum == {"1/4": 10, "-1/4": 6}
    return dict(affine_truth_tables=len(scores), max_uniform_AND_agreement="3/4",
                single_node_X_correction_Walsh_histogram=dict(spectrum))


if __name__ == "__main__":
    print(json.dumps(dict(choi_frame=amplitude_frame_checks(), archive_GL=check_gl_hazards(),
                          exact_channel_factorization=thermal_factorization(),
                          five_qubit_archive=five_qubit_two_round_check(),
                          basis_output_obstruction=classical_affine_and()), indent=2))
