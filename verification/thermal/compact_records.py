"""Exact Choi matrices and Pauli decisions for short damping archives."""
from fractions import Fraction as F
from itertools import product
import json
import numpy as np

from data_only_dual import GENERATORS, certify, damping, encoded_bell, final_state

I = np.eye(2, dtype=object)
X = I[::-1]
Z = np.diag([1, -1]).astype(object)
# XZ differs from Y only by a scalar phase, irrelevant to conjugation.
PAULI = dict(I=I, X=X, Y=X @ Z, Z=Z)
ROWS = (1, 4, 9, 11)


def word(letters):
    matrix = np.array([[1]], dtype=object)
    for letter in letters:
        matrix = np.kron(matrix, PAULI[letter])
    return matrix


def sectors():
    """The 16 signed code embeddings 4 E_f V, indexed by syndrome."""
    generators = [word(w) for w in GENERATORS]
    v = encoded_bell().reshape(2, 32).T
    bases = {0: v}
    for i, letter in product(range(5), 'XYZ'):
        op = word('I'*i + letter + 'I'*(4-i))
        f = sum(int(np.array_equal(op @ g, -g @ op)) << j
                for j, g in enumerate(generators))
        assert f not in bases
        bases[f] = op @ v
    stacked = np.hstack([bases[f] for f in range(16)])
    assert np.array_equal(stacked.T @ stacked, 16*np.eye(32, dtype=object))
    for f, base in bases.items():
        for j, g in enumerate(generators):
            assert np.array_equal(g @ base, (-1)**((f >> j) & 1) * base)
    return [np.kron(I, bases[f]) for f in range(16)]


def blocks():
    """Unnormalized conditional Choi numerators after E_f decoding."""
    bases = sectors()
    v = encoded_bell()
    first = damping(np.outer(v, v))
    result = np.empty((16, 16, 4, 4), dtype=object)
    total = np.zeros((64, 64), dtype=object)
    for s, base in enumerate(bases):
        projector = base @ base.T  # scaled by 16
        second = damping(projector @ first @ projector)
        total += second
        for f, end in enumerate(bases):
            result[s, f] = end.T @ second @ end
    den = 32 * 1024**10 * 16**2
    rho, norm = final_state(True)
    assert np.array_equal(total*norm, rho*den)
    return result, den*16


def encode(s, masks):
    return sum(((s & m).bit_count() % 2) << j for j, m in enumerate(masks))


def recover(block, denominator, masks):
    """Score every received word, including invalid or impossible ones."""
    length = len(masks)
    words = [encode(s, masks) for s in range(16)]
    assert len(set(words)) == 16
    weights = np.zeros((1 << length, 16), dtype=object)
    for r, row in enumerate(weights):
        for s, w in enumerate(words):
            if not r & ~w:
                row[s] = (961**r.bit_count() * 63**(w ^ r).bit_count()
                          * 1024**(length - w.bit_count()))
    assert all(x == 1024**length for x in weights.sum(axis=0))
    den = denominator * 1024**length
    branches = (weights @ block.reshape(16, -1)).reshape(-1, 16, 4, 4)
    c = np.zeros((4, 4), dtype=object)
    table = []
    ops = {k: np.kron(I, p) for k, p in PAULI.items()}
    for row in branches:
        decisions = ''
        for branch in row:
            choices = {label: u @ branch @ u.T for label, u in ops.items()}
            # Twice the unnormalized Bell overlap. First maximum breaks ties.
            best = max(choices, key=lambda k: choices[k][::3, ::3].sum())
            decisions += best
            c += choices[best]
        table.append(decisions)
    assert np.array_equal(c, c.T)
    assert np.array_equal(c.reshape(2, 2, 2, 2).trace(axis1=1, axis2=3)*2, den*I)
    assert all(c[i, j] == 0 for i, j in product(range(4), repeat=2)
               if i != j and i+j != 3)
    err = 1-F(c[::3, ::3].sum(), 2*den)
    shift = F(c[0, 0]-c[1, 1]+c[2, 2]-c[3, 3], den)
    bound = err + abs(shift)/2
    return dict(masks=masks, pauli_by_read_then_final=table,
                normalized_choi=[[str(F(z, den)) for z in row] for row in c],
                bell_error=str(err), z_shift=str(shift), half_diamond_upper=str(bound),
                error_decimal=float(err), upper_decimal=float(bound))


def run():
    data = blocks()
    nine = recover(*data, ROWS)
    ten = recover(*data, ROWS + (7,))
    assert all(encode(s, ROWS + (7,)).bit_count() % 2 == 0 for s in range(16))
    idle, lost = (1-certify(discarded) for discarded in (False, True))
    assert F(ten['half_diamond_upper']) < F('0.016590') < F('0.01685178') < idle
    assert F(nine['half_diamond_upper']) < F('0.017116') < F('0.02722568') < lost
    return dict(no_write_strict_lower=str(idle), discarded_strict_lower=str(lost),
                nine=nine, ten=ten)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
