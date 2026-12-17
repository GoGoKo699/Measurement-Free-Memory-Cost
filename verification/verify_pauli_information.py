#!/usr/bin/env python3
"""Finite checks of the additive Pauli transcript and information bounds."""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
import json
from math import log2

import numpy as np


# Two-bit labels I, X, Z, Y. Each triple is (q_X, q_Z, q_Y).
CHANNELS = (
    (F(0), F(1, 32), F(0)),
    (F(1, 64), F(1, 64), F(0)),
    (F(1, 512), F(13, 512), F(2, 512)),
    (F(3, 256), F(4, 256), F(1, 256)),
    (F(1, 96), F(1, 96), F(1, 96)),
)
I, X, Z = np.eye(2), np.array([[0, 1], [1, 0]]), np.diag([1, -1])
PAULIS = (I, X, Z, 1j*X@Z)
TOL = 1e-12


def transcript(a, b, c):
    """Forward labels, with the first wire stored in the low two bits."""
    def cx(p):
        return p ^ ((p & 1) << 2) ^ ((p & 8) >> 2)

    def hadamard(p):
        return (p & 12) | ((p & 1) << 1) | ((p & 2) >> 1)

    signs = a & 1                         # T on wire 1
    frame = cx(a)
    signs |= (frame & 4) >> 1            # T dagger on wire 2
    frame = (hadamard(frame) ^ b) & 3    # reset wire 2
    signs |= (frame & 1) << 2            # T dagger on wire 1
    frame = hadamard(cx(frame))
    signs |= (frame & 1) << 3            # T on wire 1
    return (signs << 4) | (frame ^ c)


def check_transcript():
    # Compare the complete superoperators, including off-diagonal inputs.
    def channel(k):
        return np.kron(k, k.conj())

    hadamard = (X+Z)/np.sqrt(2)
    h = channel(np.kron(hadamard, I))
    cx = channel(np.eye(4)[[0, 1, 3, 2]])
    magic = np.array([1, np.exp(1j*np.pi/4)]) / np.sqrt(2)
    reset = sum(channel(np.kron(I, np.outer(magic, e))) for e in I)
    errors = [channel(np.kron(PAULIS[p & 3], PAULIS[p >> 2])) for p in range(16)]
    signed = []
    for mask in range(16):
        t = [np.diag([1, np.exp(1j*np.pi/4 * sign * (-1)**((mask >> j) & 1))])
             for j, sign in enumerate((1, -1, -1, 1))]
        left = h @ channel(np.kron(I, t[1])) @ cx @ channel(np.kron(t[0], I))
        post = channel(np.kron(t[3], I)) @ h @ cx @ channel(np.kron(t[2], I))
        right = post @ reset
        signed.append(right @ left)
        if mask == 0:
            native_left, native_right = left, right
            # Encode with wire 2 in |+>, so the first clean CNOT acts trivially.
            # Undo the gates after the reset, discard wire 2 and undo H T.
            encode = channel(np.kron(I, np.ones((2, 1))/np.sqrt(2)))
            discard = sum(channel(np.kron(I, e)) for e in I)
            decode = channel((hadamard @ t[0]).conj().T) @ discard @ post.conj().T
    seen = set()
    scores = np.empty((16, 16, 16))
    for a, b, c in product(range(16), repeat=3):
        label = transcript(a, b, c)
        assert label == transcript(a, 0, 0) ^ transcript(0, b, 0) ^ transcript(0, 0, c)
        native = errors[c] @ native_right @ errors[b] @ native_left @ errors[a]
        replay = errors[label & 15] @ signed[label >> 4]
        assert np.max(np.abs(native - replay)) < TOL
        # Bell fidelity for a qubit is the logical superoperator trace / 4.
        scores[a, b, c] = np.trace(decode @ replay @ encode).real / 4
        seen.add(label)
    assert abs(scores[0, 0, 0] - 1) < TOL
    assert scores.min() >= -TOL and scores.max() <= 1 + TOL
    assert len(seen) == 256
    assert any(np.max(np.abs(m - signed[0])) > 0.1 for m in signed)
    return {"noise_histories": 16**3, "distinct_transcripts": len(seen)}, scores


def check_likelihoods(scores):
    """Change one wait at a time as in Section 3 of the information proof."""
    epsilon_0 = 1/4
    d = 1/2 - epsilon_0
    delta = d/8
    changes = conditionals = pairs = 0
    for q in CHANNELS:
        site = np.array((1-sum(q),) + q, dtype=float)
        law = np.outer(site, site).ravel()
        support = np.flatnonzero(law)
        p = law[support]
        joint = p[:, None, None] * p[None, :, None] * p[None, None, :]
        g = scores[np.ix_(support, support, support)]
        epsilon = 1 - np.sum(joint * g)
        assert 0 < epsilon <= epsilon_0

        # Freeze the X/Y sites and their labels (R), leaving I/Z sites free.
        groups = {}
        for i, label in enumerate(support):
            frozen = tuple(x if x & 1 else 0 for x in (label & 3, label >> 2))
            groups.setdefault(frozen, []).append(i)
        b = 2*site[2]/(site[0] + site[2])
        centered = []
        f = g
        for _ in range(3):
            # Earlier waits have been averaged out. Rows index this wait
            # and each column fixes all later noises.
            rows = f.reshape(len(p), -1)
            fair = np.empty_like(rows)
            ratio = np.empty_like(rows)
            for group in groups.values():
                conditional = p[group] / p[group].sum()
                # Uniform free bits give the uniform coset law even with a kernel.
                fair[group] = rows[group].mean(axis=0)
                hit = rows[group] <= fair[group] + delta
                prob = conditional @ hit
                # No exceptional starts here: lambda^b <= delta since h_j >= 0.
                assert np.all(prob**b >= delta)
                ratio[group] = hit / prob
                assert np.max(np.abs(conditional @ ratio[group] - 1)) < TOL
                conditionals += len(prob)
            likelihood = ratio.reshape(f.shape)
            assert np.sum(joint * fair.reshape(f.shape)) <= 1/2 + TOL
            assert np.sum(joint * likelihood * g) <= 1/2 + delta + TOL
            centered.append(likelihood - 1)
            changes += 1
            f = np.tensordot(p, f, axes=1)

        for a, c in combinations(centered, 2):
            assert abs(np.sum(joint * a * c)) < TOL
            pairs += 1
        average = sum(centered) / len(centered)
        drop = np.sum(joint * average * (1-g))
        assert drop >= d - 2*delta
        assert drop**2 <= epsilon * np.sum(joint * average**2) + TOL
    return {"changed_waits": changes, "conditional_means": conditionals,
            "orthogonal_pairs": pairs}


def span(columns):
    space = {0}
    for x in columns:
        space |= {y ^ x for y in space}
    return space


def rank(columns):
    return len(span(columns)).bit_length() - 1


def quotients(sites, q):
    """Recompute the local image after each random quotient, in site order."""
    p, v = sum(q), sum(q) - max(q)
    initial = rank([x for site in sites for x in site])
    paths = [(F(1), [], 0)]
    for site in sites:
        new = []
        for mass, removed, processed in paths:
            kernel = span(removed)
            # Equal cosets get the same representative, with 0 for the kernel.
            labels = [min(x ^ y for y in kernel) for x in site[1:]]
            d = rank(removed + list(site)) - rank(removed)
            assert len(set(labels) | {0}) == 2**d
            if d == 0:
                new.append((mass, removed, processed))
                continue
            if d == 1:
                t = sum(w for w, x in zip(q, labels) if x)
                assert v <= t <= p
                choices = [(F(1), max(labels))]
            else:
                t = p
                choices = [(w/p, x) for w, x in zip(q, labels)]
            drop = 4*t*(1-t)
            new.append((mass*(1-drop), removed, processed+d))
            for weight, x in choices:
                if weight*drop:
                    new.append((mass*drop*weight, removed+[x], processed+d))
        paths = new
    assert sum(m for m, _, _ in paths) == 1
    for mass, removed, processed in paths:
        assert processed >= initial and rank(removed) == len(removed)
        yield mass, removed


def check_rank():
    # One representative map per row space, including the zero map.
    spaces = {frozenset({0}): ()}
    for x in range(1, 16):
        for space, rows in tuple(spaces.items()):
            if x not in space:
                spaces.setdefault(space | {x ^ y for y in space}, rows + (x,))
    assert len(spaces) == 67
    cases = 0
    for q in CHANNELS:
        p, v = sum(q), sum(q) - max(q)
        for rows in spaces.values():
            images = [sum(((a & row).bit_count() % 2) << i for i, row in enumerate(rows))
                      for a in range(16)]
            sites = [images[:4], images[::4]]
            loss = sum(w * rank(removed) for w, removed in quotients(sites, q))
            assert loss >= min(4*v*(1-v), 2*p*(1-p))*len(rows)
            cases += 1
    return cases


def entropy(p):
    return -sum(x*log2(x) for x in p if x > 0)


def check_binary():
    # All nonempty supports of a uniform law on (message, two-bit observation).
    def mutual(p):
        return entropy(p.sum(axis=0)) + entropy(p.sum(axis=1)) - entropy(p.flat)

    cases = 0
    for bits in range(1, 256):
        law = np.array([(bits >> i) & 1 for i in range(8)]).reshape(2, 4) / bits.bit_count()
        initial = mutual(law)
        for h in (1, 2, 3):
            shifted = law[:, np.arange(4) ^ h]
            quotient = mutual((law + shifted)/2)
            for t in (1/512, 1/32, 1/16, 1/2):
                mixed = mutual((1-t)*law + t*shifted)
                assert mixed <= quotient + (1-2*t)**2 * (initial-quotient) + TOL
                cases += 1
    return cases


def check_cube():
    """Reverse hypercontractivity for all ordered pairs of nonempty subsets."""
    cases = 0
    for n in (1, 2):
        size = 2**n
        subsets = [[x for x in range(size) if mask >> x & 1] for mask in range(1, 2**size)]
        for t in (F(1, 4), F(1, 8), F(1, 32)):
            exponent = 1 / (2*t)
            assert exponent.denominator == 1
            mass = [t**d * (1-t)**(n-d) / size for d in range(n+1)]
            for a, b in product(subsets, repeat=2):
                joint = sum(mass[(x ^ y).bit_count()] for x in a for y in b)
                assert joint >= F(len(a)*len(b), size**2)**exponent.numerator
                cases += 1
    return cases


def check_suffixes():
    # Transcript labels from each physical site in each of the three layers.
    sites = [[tuple(transcript(*(a << (2*i) if j == layer else 0 for j in range(3)))
                    for a in range(4)) for i in range(2)] for layer in range(3)]

    def add(law, labels, probs):
        return sum(float(p)*law[np.arange(256) ^ x] for x, p in zip(labels, probs))

    def gain(law, columns):
        group = sorted(span(columns))
        return entropy(add(law, group, [1/len(group)]*len(group))) - entropy(law)

    cases = 0
    for q in CHANNELS:
        u, v = q[1], q[0] + q[2]
        # Independent check of the entanglement-breaking comparison by PPT.
        bell = np.eye(2).ravel() / np.sqrt(2)
        weights = ((1-v)/2, q[0], (1-v)/2, q[2])
        vectors = [np.kron(I, a) @ bell for a in PAULIS]
        choi = sum(float(w)*np.outer(z, z.conj()) for w, z in zip(weights, vectors))
        pt = choi.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
        assert np.linalg.eigvalsh(pt).min() >= -TOL

        suffix = np.zeros(256)
        suffix[0] = 1
        later = []
        for layer in reversed(sites):
            axes = [site[2] for site in layer]
            full = axes + [site[1] for site in layer]
            expected = F(0)
            for mass, quotient in quotients(later, q):
                expected += mass * (rank(full + quotient) - rank(quotient))
            assert gain(suffix, full) <= float(expected) + TOL
            noisy = suffix
            for site in layer:
                noisy = add(noisy, site, (1-sum(q),) + q)
            assert abs(noisy.sum() - 1) < TOL
            assert entropy(noisy) - entropy(suffix) + TOL >= float(2*u)*gain(suffix, axes)
            suffix = noisy
            later.extend(layer)
            cases += 1
    return cases


if __name__ == "__main__":
    circuit, scores = check_transcript()
    print(json.dumps({
        "status": "PASS",
        "circuit": circuit,
        "likelihood_ratios": check_likelihoods(scores),
        "exact_rank_contractions": check_rank(),
        "binary_information_inequalities": check_binary(),
        "reverse_hypercontractive_set_pairs": check_cube(),
        "suffix_quotient_and_prefix_entropy_cases": check_suffixes(),
        "qubit_partial_transposes": len(CHANNELS),
    }, indent=2))
