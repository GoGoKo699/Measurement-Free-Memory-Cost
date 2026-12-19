"""Planning sensitivity of the nine-wire experiment to independent CNOT faults."""
from fractions import Fraction as F
from functools import lru_cache
import re

import numpy as np

from record_circuit import circuit, score, STATES


def output_mask(x, z, gates):
    """Propagate one Pauli through a Clifford suffix. Terminal Z readout sees x."""
    for gate, sites in gates:
        if gate == 'cx':
            u, v = sites
            x ^= ((x >> u) & 1) << v
            z ^= ((z >> v) & 1) << u
        elif gate == 'h':
            swap = (x ^ z) & (1 << sites[0])
            x ^= swap
            z ^= swap
        elif gate in ('s', 'sdg'):
            z ^= x & (1 << sites[0])
        else:
            assert gate in ('barrier', 'x', 'z')
    return x


@lru_cache(maxsize=54)
def readouts(arm, state, g):
    """Convolve faults once per circuit. All decoders see the same distribution."""
    lines = circuit(arm, state, ['0'*9]*4).splitlines()
    gates = [(s.split()[0], list(map(int, re.findall(r'\d+', s)))) for s in lines[4:-1]]
    index = np.arange(512)
    dist = np.zeros(512, dtype=object)
    dist[0] = denominator = 1
    inside = False
    for i, (gate, sites) in enumerate(gates):
        rest = gates[i+1:]
        if gate == 'barrier':
            inside = not inside
            if inside:
                for q in range(9):
                    flip = output_mask(0, 1 << q, rest)
                    dist = 15*dist + dist[index ^ flip]
                    denominator *= 16
        elif gate == 'cx':
            u, v = sites
            updated = 15*(g.denominator-g.numerator)*dist
            for code in range(1, 16):
                x = ((code & 1) << u) | (((code >> 2) & 1) << v)
                z = (((code >> 1) & 1) << u) | (((code >> 3) & 1) << v)
                flip = output_mask(x, z, rest)
                updated += g.numerator*dist[index ^ flip]
            dist = updated
            denominator *= 15*g.denominator
    assert sum(dist) == denominator
    # Perfect raw readout is the input sign on wire zero and eight zeros.
    raw = index ^ int(state[0] == '-')
    return tuple((w, f'{j:09b}'[::-1]) for w, j in zip(dist, raw)), denominator


def success(arm, state, g, *, pairs=None):
    outcomes, denominator = readouts(arm, state, g)
    hits = sum(w*score(arm, state, 4, F(1, 16), bits, pairs=pairs)
               for w, bits in outcomes)
    return F(hits, denominator)


def sensitivity(g, *, pairs=None):
    """Fix K only on the two restart circuits. Hold always reads its sole pair."""
    return {arm: sum(success(arm, state, g, pairs=None if arm == 'hold' else pairs)
                     for state in STATES)/6 for arm in ('Z', 'hold', 'X')}
