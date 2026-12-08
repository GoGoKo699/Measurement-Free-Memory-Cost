#!/usr/bin/env python3
"""Check the fixed-excitation damping benchmark. By default, print JSON only."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
from functools import reduce
from math import comb, isqrt, sqrt
from operator import xor
from pathlib import Path
from random import Random

ROUNDS = 10**6
SCALE = 1 << 160


@dataclass(frozen=True)
class Interval:
    """Closed interval on a fixed dyadic grid with outward-rounded operations."""

    lo: int
    hi: int

    @classmethod
    def of(cls, value):
        value = Fraction(value) * SCALE
        return cls(value.numerator // value.denominator,
                   -(-value.numerator // value.denominator))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        products = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    def root(self):
        assert self.lo >= 0
        high_square = self.hi * SCALE
        high = isqrt(high_square)
        return Interval(isqrt(self.lo * SCALE), high + (high * high < high_square))

    def power(self, n):
        result, base = Interval.of(1), self
        while n:
            if n & 1:
                result = result * base
            base = base * base
            n >>= 1
        return result

    def upper_below(self, decimal):
        assert Fraction(self.hi, SCALE) < Fraction(decimal), decimal

    def decimal(self):
        assert self.hi - self.lo < SCALE // 10**28
        return float(f"{(self.hi + self.lo) / (2 * SCALE):.15g}")


def sum_xor(values):
    return reduce(xor, values, 0)


def survivor_law(r):
    return [Fraction(comb(r, j) * 7**j, 8**r) for j in range(r + 1)]


def fidelity_ceiling(r):
    probabilities = survivor_law(r)
    factor = Interval.of(probabilities[r // 2] / 2 if r % 2 == 0 else 0)
    for j in range((r + 1) // 2):
        u, v = probabilities[j], probabilities[r - j]
        factor += Interval.of(u*u - u*v + v*v).root()
    return (Interval.of(1) + factor.power(ROUNDS)) * Interval.of(Fraction(1, 2))


def finite_errors():
    one, two, three = map(Interval.of, range(1, 4))
    half, quarter, three_quarters = map(Interval.of, (Fraction(1, 2), Fraction(1, 4),
                                                       Fraction(3, 4)))
    law31 = survivor_law(31)
    deficit = Fraction(0)
    for j in (14, 15):
        a, b = law31[j], law31[31-j]
        z = 3*a*b / (a+b)**2
        deficit += (a+b) * (z/2 + z*z/8)
    assert deficit == Fraction(186922688885298595869769801035,
                               806296770178766680198387053998637056)
    assert ROUNDS * deficit > Fraction(23, 100)
    assert 1 + Fraction(23, 100) + Fraction(23, 100)**2/2 > Fraction(5, 4)
    ceiling31, ceiling32 = (fidelity_ceiling(r) for r in (31, 32))
    ceiling31.upper_below("0.9")
    law = survivor_law(32)
    tie = Interval.of(law[16])
    minority = Interval.of(sum(law[:16]))
    sticky = one - (one - minority).power(ROUNDS)
    transverse = (one - minority - tie*(one - half.root())).power(ROUNDS)
    longitudinal = (one - minority - tie*half).power(ROUNDS)
    combined = transverse + longitudinal
    compact_ideal = (three - transverse - (combined*combined + sticky*sticky).root()) * quarter
    record = Interval.of(Fraction(4*ROUNDS, 8**16))
    compact = compact_ideal + record
    compact.upper_below("0.090901246")

    visibility = (one - minority - tie*Interval.of(Fraction(1, 3))).power(ROUNDS)
    plain_error = three_quarters * (one - visibility)
    twice = two * visibility
    improved = (visibility + (twice*twice + sticky*sticky).root()) * Interval.of(Fraction(1, 3))
    universal = three_quarters * (one - improved) + record
    universal.upper_below("0.086334345")
    odd = three_quarters * (one - (one - Interval.of(sum(survivor_law(33)[:17]))).power(ROUNDS))
    odd.upper_below("0.050648012443")
    tie_score = (three + two*two.root()) * Interval.of(Fraction(1, 8))
    assert abs(tie_score.decimal() - (1+sqrt(0.5))**2/4) < 1e-15
    return {
        "r31_exact_two_pair_deficit_lower": str(deficit),
        "r31_bell_fidelity_ceiling": ceiling31.decimal(),
        "r32_half_diamond_lower": (one-ceiling32).decimal(),
        "tie_probability": tie.decimal(), "minority_probability": minority.decimal(),
        "economical_tie_fidelity": tie_score.decimal(),
        "compact_ideal_error": compact_ideal.decimal(),
        "compact_protected_error_upper": compact.decimal(),
        "universal_error_without_estimate": plain_error.decimal(),
        "universal_protected_error_upper": universal.decimal(),
        "odd_threshold_error": odd.decimal(),
    }


class BinaryField:
    def __init__(self, modulus, subfield):
        self.degree = modulus.bit_length() - 1
        self.size = 1 << self.degree
        self.subfield = subfield

        def product(a, b):
            result = 0
            while b:
                if b & 1:
                    result ^= a
                b >>= 1
                a <<= 1
                if a & self.size:
                    a ^= modulus
            return result

        self.rows = [[product(a, b) for b in range(self.size)] for a in range(self.size)]
        self.inverse = [0] + [row.index(1) for row in self.rows[1:]]
        relative_degree = self.degree // (subfield.bit_length() - 1)
        self.trace = []
        for value in range(self.size):
            term = value
            result = 0
            for _ in range(relative_degree):
                result ^= term
                for _ in range(subfield.bit_length() - 1):
                    term = self.rows[term][term]
            assert term == value
            self.trace.append(result)

    def mul(self, a, b):
        return self.rows[a][b]

    def weights(self, points):
        result = []
        for x in points:
            denominator = 1
            for y in points:
                if y != x:
                    denominator = self.mul(denominator, x ^ y)
            result.append(self.inverse[denominator])
        return result


def compact_product(a, b):
    """Compute a GF(64) product with exactly eighteen binary ANDs."""
    def triple(u, v):
        bits_u = [(u >> i) & 1 for i in range(3)]
        bits_v = [(v >> i) & 1 for i in range(3)]
        diagonals = [x & y for x, y in zip(bits_u, bits_v)]
        result = sum(bit << (2*i) for i, bit in enumerate(diagonals))
        for i in range(3):
            for j in range(i+1, 3):
                product = (bits_u[i] ^ bits_u[j]) & (bits_v[i] ^ bits_v[j])
                result ^= (product ^ diagonals[i] ^ diagonals[j]) << (i+j)
        return result

    low, high = triple(a & 7, b & 7), triple(a >> 3, b >> 3)
    mixed = triple((a & 7) ^ (a >> 3), (b & 7) ^ (b >> 3))
    value = low ^ ((mixed ^ low ^ high) << 3) ^ (high << 6)
    for shift in reversed(range(5)):
        if value & (1 << (6 + shift)):
            value ^= 0b1000011 << shift
    return value


def check_split(modulus, subfield):
    field = BinaryField(modulus, subfield)
    trace = field.trace
    ordinary = [a for a in range(field.size) if trace[a] == 0][:31]
    distinguished = trace.index(1)
    points = ordinary + [distinguished]
    assert len(set(points)) == 32
    if field.size == 64:
        assert points == list(range(31)) + [32]
        assert all(trace[a] == a >> 5 for a in range(64))
        assert all(compact_product(a, b) == field.mul(a, b)
                   for a in range(64) for b in range(64))
    multipliers = field.weights(points)
    powers = [[1] for _ in points]
    for row, x in zip(powers, points):
        for _ in range(32):
            row.append(field.mul(row[-1], x))
    total = sum_xor(points)
    # Monomial moments check the full shift/phase pairing for every input by bilinearity.
    for degree in range(33):
        target = 1 if degree == 31 else total if degree == 32 else 0
        assert sum_xor(field.mul(w, row[degree]) for w, row in zip(multipliers, powers)) == target
    scalars = [1 << j for j in range(field.degree)]
    top_scalars = sorted(set(trace))
    assert len(top_scalars) == subfield
    assert all(trace[field.mul(x, alpha)] == field.mul(x, trace[alpha])
               for x in top_scalars for alpha in range(field.size))

    rng = Random(62107)
    tested_masks = 0
    for _ in range(8):
        sampled = set(rng.sample(range(31), 16))
        for keep in (sampled, set(range(32)) - sampled):
            indices = sorted(keep)
            extra = next(i for i in range(32) if i not in keep)
            enlarged = indices + [extra]
            tie_points = [points[i] for i in indices]
            big_points = [points[i] for i in enlarged]
            tie_weights, full_weights = field.weights(tie_points), field.weights(big_points)
            x_tie, x_full = sum_xor(tie_points), sum_xor(big_points)
            assert trace[x_tie] == int(31 in keep)
            # Audit the economical circuit's seventeenth-site correction, including its own row.
            for j, i in enumerate(enlarged):
                x = points[i]
                weight = 1
                for y in tie_points:
                    if y != x:
                        weight = field.mul(weight, field.inverse[x ^ y])
                correction = 1 if i == extra else field.inverse[x ^ points[extra]]
                assert field.mul(weight, correction) == full_weights[j]

            # Test all basis inputs. Lower coefficients are free over F, the top one lies in K.
            for degree in range(17):
                for scalar in (top_scalars if degree == 16 else scalars):
                    def word(i):
                        return field.mul(scalar, powers[i][degree])
                    tie_value = sum_xor(field.mul(w, word(i)) for w, i in zip(tie_weights, indices))
                    terms = [field.mul(w, word(i)) for w, i in zip(full_weights, enlarged)]
                    top = sum_xor(terms)
                    next_top = field.mul(x_full, top) ^ sum_xor(
                        field.mul(points[i], value) for i, value in zip(enlarged, terms))
                    assert top == (scalar if degree == 16 else 0)
                    assert next_top == (scalar if degree == 15 else 0)
                    assert trace[tie_value] == trace[next_top] ^ (top if 31 in keep else 0)
            tested_masks += 1
    return {"field": field.size, "logical_alphabet": subfield, "degree_pairing_moments": 33,
            "tie_masks_with_complement_and_majority_test": tested_masks}


def check_cloners():
    economical = [[1, 0, 0, 0], [0, sqrt(0.5), sqrt(0.5), 0]]
    # Both economical outputs must give damping with survival 1/2 on all matrix units.
    for shift in (0, 1):
        for i in range(2):
            for j in range(2):
                output = [[0.0, 0.0], [0.0, 0.0]]
                for x in range(4):
                    for y in range(4):
                        if ((x ^ y) & ~(1 << shift)) == 0:
                            output[(x >> shift) & 1][(y >> shift) & 1] += (
                                economical[i][x] * economical[j][y])
                expected = [[0.0, 0.0], [0.0, 0.0]]
                expected[i][j] = sqrt(0.5)**(i+j)
                if i == j == 1:
                    expected[0][0] = 0.5
                assert all(abs(output[a][b] - expected[a][b]) < 1e-12
                           for a in range(2) for b in range(2))

    # Unnormalized integer amplitudes for the universal isometry in A,B,machine order.
    coefficients = [[0]*8 for _ in range(2)]
    for i in range(2):
        for bit in range(2):
            coefficients[i][4*i + 2*bit + bit] += 1
            coefficients[i][4*bit + 2*i + bit] += 1
    assert [sum(x*x for x in row) for row in coefficients] == [6, 6]
    for shift in (1, 2):
        for i in range(2):
            for j in range(2):
                output = [[0, 0], [0, 0]]
                for x in range(8):
                    for y in range(8):
                        if ((x ^ y) & ~(1 << shift)) == 0:
                            output[(x >> shift) & 1][(y >> shift) & 1] += (
                                coefficients[i][x] * coefficients[j][y])
                # Output times six equals four |i><j| plus the trace times I.
                for a in range(2):
                    for b in range(2):
                        assert output[a][b] == 4*(a == i and b == j) + (i == j and a == b)
    # The flag-only readout of the counted controlled-Pauli implementation must yield that isometry.
    for i in range(2):
        # Both constructions below use the same unnormalized denominator sqrt(24).
        flags = [0]*8
        for x in range(2):
            for z in range(2):
                for z_out in range(2):
                    weight = 3 if x == z == 0 else 1
                    sign = (-1)**((z*i) ^ (z*z_out))
                    flags[4*(i ^ x) + 2*z_out + (x ^ z_out)] += sign * weight
        assert flags == [2*amplitude for amplitude in coefficients[i]]
    return {"economical_matrix_units_per_output": 4, "universal_matrix_units_per_output": 4,
            "flag_basis_inputs": 2}


def check_clean_and():
    phase = complex(1, 1) / sqrt(2)
    for a in (0, 1):
        for b in (0, 1):
            for target in (0, 1):
                state = [complex(target == 0), complex(target == 1)]
                def hadamard(v):
                    return [(v[0]+v[1])/sqrt(2), (v[0]-v[1])/sqrt(2)]
                state = hadamard(state)
                for exponent, flip in ((1, b), (-1, a), (1, b), (-1, 0)):
                    state[1] *= phase**exponent
                    if flip:
                        state.reverse()
                state = hadamard(state)
                state[1] *= -1j
                correct = target ^ (a & b)
                assert abs(state[1-correct]) < 1e-12
                assert abs(abs(state[correct]) - 1) < 1e-12
                if target == 0:
                    assert abs(state[correct] - 1) < 1e-12


def resources():
    compact = 4*(32*63 + 652 + 32*31*6 + 32*(18+12+12+4) + 5 + 61) + 32
    universal = 4*(2*(8192-32) + 428 + 8192 + 4096 + 128 + 200 + 61) + 4*7
    odd = 4*(33*63 + 33*32*6 + 33*(2*6**2+6) + 34*6) + 7
    assert compact == 40664 and universal < 119000 and odd == 44779
    assert 2048 + 4*32*6 + 256 + 1024 == 4096
    assert 8192 + 4*32*8 + 128 + 500 + 64 < 10000
    check_clean_and()
    return {"compact_rails": 32*64, "compact_width_cap": 4096,
            "compact_T_per_gap": compact, "compact_T_total": compact*(ROUNDS-1),
            "universal_rails": 32*256, "universal_width_cap": 10000,
            "universal_T_per_gap_cap": 119000, "odd_rails": 33*64, "odd_T_per_gap": odd,
            "GF64_product_inputs_checked": 64**2, "four_T_AND_basis_inputs_checked": 8}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate assertions execute.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="optionally write the same JSON to this file")
    args = parser.parse_args()
    result = {"status": "PASS", "loss": "1/8", "layers": ROUNDS, "finite": finite_errors(),
              "split_codes": [check_split(0b1000011, 2), check_split(0x11b, 4)],
              "cloners": check_cloners(), "resources": resources()}
    rendered = json.dumps(result, indent=2, sort_keys=True)
    if args.output:
        args.output.write_text(rendered + "\n")
    print(rendered)


if __name__ == "__main__":
    main()
