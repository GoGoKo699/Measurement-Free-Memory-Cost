"""Check the complementary-channel probes and flagged qubit maps used in the converse."""
from itertools import product
import json
from math import prod

import numpy as np


IDENTITY = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
PAULIS = (IDENTITY, X, Y, Z)
LOWER = np.array([[0, 1], [0, 0]])
B = 7 / 8
P = 1 - B


def tensor(factors):
    result = np.eye(1)
    for factor in factors:
        result = np.kron(result, factor)
    return result


def damping(matrix, survival, sites):
    operators = (np.diag([1, np.sqrt(survival)]), np.sqrt(1 - survival) * LOWER)
    kraus = (tensor(word) for word in product(operators, repeat=sites))
    return sum(op @ matrix @ op.conj().T for op in kraus)


def check_probes(generator):
    pauli_tests = occupation_tests = 0
    for sites in (1, 2, 3):
        size = 2**sites
        weights = np.array([word.bit_count() for word in range(size)])
        lowering = [(sum(mask), tensor(LOWER if bit else IDENTITY for bit in mask))
                    for mask in product((0, 1), repeat=sites)]
        for _ in range(4):
            vectors = generator.normal(size=(size, 2)) + 1j * generator.normal(size=(size, 2))
            plane, _ = np.linalg.qr(vectors)
            difference = plane @ Z @ plane.conj().T
            receiver = damping(difference, B, sites)
            bath = damping(difference, P, sites)
            bath_distance = np.linalg.norm(bath, ord="nuc") / 2
            for word in product(range(4), repeat=sites):
                transverse = sum(label in (1, 2) for label in word)

                def probe(z):
                    return tensor(np.diag([1, z]) if label == 3 else PAULIS[label]
                                  for label in word)

                receiver_value = np.trace(probe(-1) @ receiver)
                expected = B**(transverse / 2) * np.trace(probe(1 - 2 * B) @ difference)
                np.testing.assert_allclose(receiver_value, expected, atol=1e-12, rtol=0)
                assert abs(receiver_value) / 2 <= bath_distance**(1 / 49) + 1e-12
                for z in (-1, 1j, 0.25 + 0.5j):
                    expected = P**(transverse / 2) * np.trace(probe(B + P * z) @ difference)
                    np.testing.assert_allclose(np.trace(probe(z) @ bath), expected, atol=1e-12, rtol=0)
                pauli_tests += 1

            def lowered(z, matrix):
                return sum(z**weight * op @ matrix @ op.T for weight, op in lowering)

            g = P / 2
            z = 0.3 + 0.2j
            filt = np.diag(g**(weights / 2))
            bath_filt = np.diag((g / P)**(weights / 2))
            np.testing.assert_allclose(filt @ lowered(B + P * z, difference) @ filt,
                                       bath_filt @ lowered(z, bath) @ bath_filt, atol=1e-12, rtol=0)
            mean = np.sum(weights[:, None] * abs(plane)**2) / 2
            assert np.linalg.norm(filt @ difference @ filt, ord="nuc") + 1e-12 >= 2 * g**mean
            occupation_tests += 1
    return pauli_tests, occupation_tests


def transfer(branch):
    return np.array([[sum(np.trace(a @ op @ b @ op.conj().T).real / 2 for op in branch)
                      for b in PAULIS] for a in PAULIS])


def check_instruments(generator):
    # Two classical words, each with two Kraus operators. Include a rank-one branch.
    instruments = [[(np.diag([1, np.sqrt(B)]),), (np.sqrt(P) * LOWER,)]]
    for _ in range(24):
        matrix = generator.normal(size=(8, 2)) + 1j * generator.normal(size=(8, 2))
        isometry, _ = np.linalg.qr(matrix)
        instruments.append(isometry.reshape(2, 2, 2, 2))

    overlaps = []
    for branches in instruments:
        cross = np.zeros((2, 2), dtype=complex)
        mass = 0
        for branch in branches:
            partners = []
            for op in branch:
                det = np.linalg.det(op)
                phase = det / abs(det) if det else 1
                partner = phase * Y @ op.conj() @ Y
                partners.append(partner)
                cross += op.conj().T @ (op + partner) / 2
                mass += abs(det)
            original = transfer(branch)
            centered = (original + transfer(partners)) / 2
            expected = original.copy()
            expected[0, 1:] = expected[1:, 0] = 0
            np.testing.assert_allclose(centered, expected, atol=1e-12, rtol=0)
        np.testing.assert_allclose(cross, (1 + mass) * IDENTITY / 2, atol=1e-12, rtol=0)
        overlaps.append(((1 + mass) / 2, mass))
    assert prod(g for g, _ in overlaps)**2 >= prod(c for _, c in overlaps)
    return len(instruments)


def check_five_qubit_reset_masks():
    """Verify native reset, syndrome projection and exact recovery on every good mask."""
    from fixed_memory import PROJECTORS, V, word
    from compact_dual_rail import pauli, syndrome

    # All matrices below have small, exactly representable dyadic entries.
    assert np.isin(4 * V, (-1, 0, 1)).all()
    assert np.isin(16 * np.stack(PROJECTORS), (-1, 0, 1)).all()
    preps = (np.array([[1, 0], [0, 0]]), LOWER)  # |0><0| and |0><1|
    masks = nonzero_syndromes = projected_kraus = 0
    for mask in range(32):
        erased = [site for site in range(5) if mask >> site & 1]
        if len(erased) > 2:
            continue
        masks += 1
        corrections = {}
        for letters in product("IXYZ", repeat=len(erased)):
            label = list("IIIII")
            for site, letter in zip(erased, letters):
                label[site] = letter
            label = "".join(label)
            corrections[syndrome(pauli(label))] = word(label) @ V
        assert len(corrections) == 4**len(erased)

        probabilities = np.zeros(16)
        for bits in product((0, 1), repeat=len(erased)):
            factors = [IDENTITY] * 5
            for site, bit in zip(erased, bits):
                factors[site] = preps[bit]
            damaged = tensor(factors) @ V
            for s, projector in enumerate(PROJECTORS):
                branch = projector @ damaged
                projected_kraus += 1
                if s not in corrections:
                    assert not np.any(branch)
                    continue
                # Each map is a scalar times the same syndrome Pauli on both
                # code columns. Its inverse therefore restores arbitrary entanglement.
                corrected_basis = corrections[s]
                amplitude = np.vdot(corrected_basis, branch) / 2
                np.testing.assert_array_equal(branch, amplitude * corrected_basis)
                probabilities[s] += abs(amplitude)**2
        expected = [1 / len(corrections) if s in corrections else 0 for s in range(16)]
        np.testing.assert_array_equal(probabilities, expected)
        nonzero_syndromes += len(corrections)
    assert (masks, nonzero_syndromes, projected_kraus) == (16, 181, 816)
    return {"good_masks": masks, "nonzero_syndrome_branches": nonzero_syndromes,
            "projected_reset_kraus": projected_kraus}


if __name__ == "__main__":
    generator = np.random.default_rng(1209)
    probes, filters = check_probes(generator)
    print(json.dumps({"pauli_probes": probes, "occupation_filters": filters,
                      "flagged_instruments": check_instruments(generator),
                      "five_qubit_native_erasure": check_five_qubit_reset_masks()}, indent=2))
