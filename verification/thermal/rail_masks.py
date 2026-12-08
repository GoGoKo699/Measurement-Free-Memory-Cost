"""Exhaust finite erasure masks for the fast/global decoder and the locality bound."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import prod
from random import Random


def gf4_multiply(a, b):
    """Polynomial basis with modulus x²+x+1."""
    shifted = a << 1
    if a & 2:
        shifted ^= 7
    return (a if b & 1 else 0) ^ (shifted if b & 2 else 0)


def trace(a):
    return a ^ gf4_multiply(a, a)


def outer_normalizer():
    """Three GF(4) shares; the constant shift is restricted to {0,1}."""
    words = {}
    for shift, slope, phase, dual_slope in product(range(2), range(4), range(4), range(4)):
        labels = []
        for x in (1, 2, 3):
            f = shift ^ gf4_multiply(slope, x)
            g = phase ^ gf4_multiply(dual_slope, x)
            dual = trace(g) | (trace(gf4_multiply(2, g)) << 1)
            labels.append(f | (dual << 2))
        words[tuple(labels)] = bool(shift or trace(phase))
    assert len(words) == 128
    for size in range(4):
        for subset in combinations(range(3), size):
            vanishing = sum(all(word[i] == 0 for i in subset) for word in words)
            assert vanishing == (2 * 4 ** (3 - 2 * size) if size <= 1 else 1)
    return [word for word, harmful in words.items() if harmful]


def pauli_support(label, stabilizer, circuit):
    """Two data bits and two zero ancillas form the [[4,2]] input."""
    x = label & 3
    z = (label >> 2) ^ (stabilizer << 2)
    for a, b, gate in circuit:
        if gate == 0:  # Hadamard on a
            swap = ((x ^ z) >> a) & 1
            x ^= swap << a
            z ^= swap << a
        elif gate == 1:  # Phase on a
            z ^= ((x >> a) & 1) << a
        else:  # CNOT from a to b
            x ^= ((x >> a) & 1) << b
            z ^= ((z >> b) & 1) << a
    return x | z


def inner_masks(rng):
    circuit = [(*rng.sample(range(4), 2), rng.randrange(3)) for _ in range(60)]
    supports = [[pauli_support(label, stabilizer, circuit) for stabilizer in range(4)]
                for label in range(16)]
    return [[any(support & ~mask == 0 for support in coset) for coset in supports]
            for mask in range(16)]


def decoder_comparison():
    harmful = outer_normalizer()
    rng = Random(221008)
    blocks = [inner_masks(rng) for _ in range(3)]
    classes = Counter()
    for masks in product(range(16), repeat=3):
        available = [block[mask] for block, mask in zip(blocks, masks)]
        complete = sum(not any(row[1:]) for row in available)
        globally_bad = any(all(row[label] for row, label in zip(available, word))
                           for word in harmful)
        if complete >= 2:
            assert not globally_bad
            classes["whole_block_decoder"] += 1
        elif globally_bad:
            classes["globally_uncorrectable"] += 1
        else:
            classes["additional_global_recoveries"] += 1
    # Compare the exact ensemble mean of harmful representatives with the
    # product bound, independently of the three illustrative circuits above.
    profiles = 0
    for counts in product(range(5), repeat=3):
        hit = [Fraction(4**e - 1, 4**4 - 1) for e in counts]
        logical = [4 * p for p in hit]
        identity = [1 + 3 * p for p in hit]
        mean = sum(prod(logical[i] if label else identity[i] for i, label in enumerate(word))
                   for word in harmful)
        bound = 2 * prod(Fraction(17, 16) * Fraction(2)**(2*e-4) + Fraction(1, 4)
                         for e in counts)
        assert mean <= bound
        profiles += 1
    return {**classes, "erasure_count_profiles": profiles, "harmful_outer_words": len(harmful)}


def locality_overlap():
    """0/1 mark lost/surviving groups. None hides the pivot from both receivers."""
    neighbors = {0: (3, 4), 1: (3, 4, 5), 2: (4, 5, 6)}
    p = Fraction(1, 8)
    b = 1 - p
    coarse_mass = Counter()
    raw_overlap = Fraction()
    fair_sum = Fraction()
    for mask in product(range(2), repeat=7):
        hidden = {i for i, ns in neighbors.items() if len({mask[j] for j in ns}) == 1}
        row = tuple(None if i in hidden else bit for i, bit in enumerate(mask))
        kept = sum(mask)
        probability = b**kept * p**(7-kept)
        raw_overlap += min(probability, b**(7-kept) * p**kept)
        coarse_mass[row] += probability
        visible = [bit for bit in row if bit is not None]
        smaller = min(sum(visible), len(visible)-sum(visible))
        fair_sum += b**smaller * p**(len(visible)-smaller) / 2**len(hidden)
    overlap = Fraction()
    for row, mass in coarse_mass.items():
        complement = tuple(None if bit is None else 1-bit for bit in row)
        overlap += min(mass, coarse_mass[complement])
    assert sum(coarse_mass.values()) == 1
    assert raw_overlap < overlap == fair_sum
    return {"coarse_masks": len(coarse_mass), "raw_overlap": str(raw_overlap),
            "coarse_overlap": str(overlap)}


if __name__ == "__main__":
    print(json.dumps({"concatenated_code": decoder_comparison(), "locality": locality_overlap()},
                     indent=2, sort_keys=True))
