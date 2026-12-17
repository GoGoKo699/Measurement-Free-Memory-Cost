#!/usr/bin/env python3
"""Exact small instances for biased Pauli envelopes and coded syndrome records."""
from __future__ import annotations

from fractions import Fraction as F
from itertools import product
import json
from math import comb, prod

from verify_archive import mul, pauli, symp


# Each site uses a two-bit label in the order I, X, Y, Z. The last
# channel tests contraction outside the weak-noise construction range.
CHANNELS = (
    (F(1, 32), F(0), F(0)),
    (F(1, 64), F(1, 64), F(0)),
    (F(1, 512), F(2, 512), F(13, 512)),
    (F(1, 8), F(1, 6), F(1, 5)),
)
MOMENTS = (F(5, 4), F(2), F(3))


def subspaces(n):
    spaces = {frozenset({0})}
    for v in range(1, 4**n):
        for space in tuple(spaces):
            if v not in space:
                spaces.add(space | {x ^ v for x in space})
    return spaces


def dimension(space):
    r = len(space).bit_length() - 1
    assert len(space) == 1 << r
    return r


def conflicts(word, other, n):
    """Bit mask of sites where two Pauli labels anticommute locally."""
    mask = 0
    for i in range(n):
        a, b = (word >> (2*i)) & 3, (other >> (2*i)) & 3
        if a and b and a != b:
            mask |= 1 << i
    return mask


def contraction(space, n, q):
    r = dimension(space)
    p = sum(q)
    beta = min(p, 2 * (p - max(q)))
    weights = (1 - 2*p,) + tuple(2*x for x in q)
    distribution = [F(0)] * (r + 1)
    for flags in product(range(4), repeat=n):
        mass = prod(weights[a] for a in flags)
        word = sum(a << (2*i) for i, a in enumerate(flags))
        kept = {v for v in space if not conflicts(v, word, n)}
        distribution[dimension(kept)] += mass
    assert sum(distribution) == 1
    mean = sum(i * w for i, w in enumerate(distribution))
    assert mean <= (1 - beta) * r
    for z in MOMENTS:
        moment = sum(z**i * w for i, w in enumerate(distribution))
        assert moment <= (beta + (1-beta)*z)**r
    return r > 0 and mean == (1-beta)*r


def pivot_checks(space, n, axis, theta):
    """Test every pivot choice, including an empty choice for diagonal spaces."""
    r = dimension(space)
    radical = {a for a in space
               if all(conflicts(a, b, n).bit_count() % 2 == 0 for b in space)}
    symplectic_rank = r - dimension(radical)
    repeated_axis = sum(axis << (2*i) for i in range(n))
    forms = {v: conflicts(v, repeated_axis, n) for v in space}
    j = dimension(set(forms.values()))
    assert symplectic_rank % 2 == 0 and symplectic_rank // 2 <= j
    for k in range(1, n + 1):
        baseline = F(1, 2**k)
        overlap = min(1, baseline * 2**(symplectic_rank // 2))
        assert overlap <= baseline + (1 - baseline)*j/k

    count = 0
    for pivots in range(2**n):
        if pivots.bit_count() != j or len({x & pivots for x in forms.values()}) != 2**j:
            continue
        hazard = expected_loss = F(0)
        for mask in range(2**n):
            mass = theta**mask.bit_count() * (1-theta)**(n-mask.bit_count())
            surviving = {v for v, x in forms.items() if not x & mask}
            loss = r - dimension(surviving)
            assert loss >= (mask & pivots).bit_count()
            expected_loss += mass * loss
            if mask & pivots == pivots:
                # Every remaining observable is diagonal in the product basis.
                assert all(forms[v] == 0 for v in surviving)
                hazard += mass
        assert hazard == theta**j and expected_loss >= theta*j
        count += 1
    assert count
    return count


def check_envelopes():
    instances = tight = pivots = 0
    for n, expected in ((1, 5), (2, 67)):
        spaces = subspaces(n)
        assert len(spaces) == expected
        for space, q in product(spaces, CHANNELS):
            tight += contraction(space, n, q)
            instances += 1
            for axis, rate in enumerate(q, 1):
                if rate == max(q):
                    pivots += pivot_checks(space, n, axis, 2*rate)
    assert instances == 288 and tight >= len(CHANNELS)
    return {
        "subspace_channel_pairs": instances,
        "positive_argument_moments": len(MOMENTS) * instances,
        "nonzero_mean_equalities": tight,
        "dominant_axis_pivot_sets": pivots,
    }


def check_archive():
    """Enumerate every binary 5-by-2 generator, including rank-deficient maps."""
    length = 5
    size = 2**length
    total_bad = [0] * (length + 1)
    total_rivals = [0] * (length + 1)
    for a, b in product(range(size), repeat=2):
        words = (0, a, b, a ^ b)
        for error in range(size):
            weight = error.bit_count()
            # Include likelihood ties as failures. Check all sent messages.
            rivals = []
            for sent, codeword in enumerate(words):
                received = codeword ^ error
                rivals.append(sum((received ^ word).bit_count() <= weight
                                  for i, word in enumerate(words) if i != sent))
            assert len(set(rivals)) == 1
            total_bad[weight] += int(rivals[0] > 0)
            total_rivals[weight] += rivals[0]

    cases = 0
    for q, age in product(CHANNELS[:3], (1, 2, 4)):
        basis = q.index(max(q)) + 1
        weights = (1 - sum(q),) + q
        x = sum(prod(weights[a] for a in path)
                for path in product(range(4), repeat=age)
                if sum(a not in (0, basis) for a in path) % 2)
        v = sum(q) - max(q)
        assert x == (1 - (1-2*v)**age) / 2
        by_weight = [x**w * (1-x)**(length-w) for w in range(length+1)]
        failure = sum(a*b for a, b in zip(total_bad, by_weight)) / size**2
        rivals = sum(a*b for a, b in zip(total_rivals, by_weight)) / size**2
        # Independently average the exact pairwise tail by codeword distance.
        pair = F(0)
        for d in range(length + 1):
            tail = sum(comb(d, j) * x**j * (1-x)**(d-j)
                       for j in range((d+1)//2, d+1))
            assert tail**2 <= (4*x*(1-x))**d
            pair += F(comb(length, d), size) * tail
        assert failure <= rivals == 3 * pair
        cases += 1
    return {
        "binary_generators": size**2,
        "generator_message_error_triples": 4 * size**3,
        "channel_age_pairs": cases,
        "bad_masks_by_weight_for_zero_message_over_all_generators": total_bad,
    }


def single_error_code(n, checks):
    """Inverse Clifford action on errors, using the (X mask, Z mask) convention."""
    lx, lz = pauli("X"*n), pauli("Z"*n)
    assert symp(lx, lz) and len(checks) == n - 1
    span = {(0, 0)}
    for g in checks:
        assert g not in span and not symp(g, lx) and not symp(g, lz)
        assert all(not symp(g, h) for h in span)
        span |= {mul(g, h) for h in span}

    def unpack(error):
        syndrome = sum(symp(error, g) << j for j, g in enumerate(checks))
        return syndrome, (symp(error, lz), symp(error, lx))

    errors = [(0, 0)] + [(x << i, z << i) for i in range(n)
                         for x, z in ((1, 0), (1, 1), (0, 1))]
    table = dict(map(unpack, errors))
    assert len(table) == 1 + 3*n
    return unpack, errors, table


def check_code_change():
    """Defer correction across a five-qubit wait and a seven-qubit Steane wait."""
    first, errors1, table1 = single_error_code(
        5, list(map(pauli, ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"))))
    rows = (0b1010101, 0b1100110, 0b1111000)
    full = 0b1111111
    second, errors2, table2 = single_error_code(
        7, [(r, 0) for r in rows] + [(0, r) for r in rows])

    # CNOT-encode the four first-wait syndrome bits in a [7,4,3] Hamming word.
    # An X or Y flips the affected symbol. I and Z leave it unchanged.
    words = [0]
    for row in (*rows, full):
        words += [word ^ row for word in words]
    flips = [0] + [1 << j for j in range(7)]
    read = {word ^ flip: s for s, word in enumerate(words) for flip in flips}
    assert len(read) == 16 * 8  # disjoint radius-one balls

    tested = missing_record = 0
    for e1, e2 in product(errors1, errors2):
        s1, (x, z) = first(e1)
        # Carry the uncorrected logical Pauli through the next encoder.
        s2, actual = second(mul((full*x, full*z), e2))
        assert s2 == second(e2)[0]
        for flip in flips:
            archived = read[words[s1] ^ flip]
            assert archived == s1
            assert mul(actual, mul(table1[archived], table2[s2])) == (0, 0)
            missing_record += actual != table2[s2]
            tested += 1
    assert tested == 16 * 22 * 8 and missing_record == 15 * 22 * 8
    return {
        "data_block_lengths": [5, 7],
        "two_wait_histories_with_record_noise": tested,
        "failures_without_first_record": missing_record,
        "deferred_correction_failures": 0,
    }


if __name__ == "__main__":
    print(json.dumps({
        "status": "PASS",
        "envelopes": check_envelopes(),
        "archive": check_archive(),
        "code_change": check_code_change(),
    }, indent=2))
