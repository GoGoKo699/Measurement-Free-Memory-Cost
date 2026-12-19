"""Execute the two-wait OpenQASM gate sequences on all 1,024 full masks."""
from fractions import Fraction
from itertools import product
import json

import numpy as np

from record_circuit import circuit, score


def gates():
    """Dense matrices in increasing wire order, with the hub most significant."""
    one = dict(h=np.array([[1, 1], [1, -1]]) / np.sqrt(2), x=[[0, 1], [1, 0]],
               z=np.diag([1, -1]), s=np.diag([1, 1j]), sdg=np.diag([1, -1j]))
    result = {}
    for k in range(5):
        for name, matrix in one.items():
            result[f'{name} q[{k}];'] = np.kron(
                np.eye(2**k), np.kron(matrix, np.eye(2**(4-k))))
        if k:
            rows = [n ^ (1 << (4-k) if n >= 16 else 0) for n in range(32)]
            result[f'cx q[0],q[{k}];'] = np.eye(32)[rows]
    return result


def predicted(arm, state, a, b):
    hub = int(state[0] == '-') ^ ((a[0] ^ b[0]) if state[1] != 'X' else 0)
    if arm == 'hold':
        old = [a[0] ^ b[0] ^ a[k] ^ b[k] for k in (1, 2)]
        last = [0, 0]
    else:
        old = [a[0] ^ a[k] ^ (b[k] if arm == 'X' else 0) for k in (1, 2)]
        last = [b[0] ^ b[k] for k in (3, 4)]
    return ''.join(map(str, [hub, *old, *last]))


def audit():
    matrices = gates()
    initial = np.eye(32)[:, 0]
    losses = {'Z': 1820000, 'hold': 2360000, 'X': 2480825}  # denominator 5**10
    count = 0
    for arm, sign, axis in product(losses, '+-', 'XYZ'):
        state = sign + axis
        errors = 0
        for n in range(1024):
            masks = [format(n >> 5, '05b'), format(n & 31, '05b')]
            lines = circuit(arm, state, masks).splitlines()
            assert lines[:4] == ['OPENQASM 2.0;', 'include "qelib1.inc";',
                                 'qreg q[5];', 'creg c[5];']
            assert lines[-1] == 'measure q -> c;' and lines.count('barrier q;') == 4
            assert sum(g.startswith('cx ') for g in lines) == (4 if arm == 'hold' else 8)
            vector = initial
            for g in lines[4:-1]:
                if g != 'barrier q;':
                    vector = matrices[g] @ vector
            a, b = (list(map(int, word)) for word in masks)
            bits = predicted(arm, state, a, b)
            assert abs(abs(vector[int(bits, 2)]) - 1) < 1e-12
            # At p=1/5 both observed 11s contribute. At p=1/4 the oldest
            # X record is ignored even when it reads 11.
            for p in (Fraction(1, 5), Fraction(1, 4)):
                flip = bits[3:] == '11'
                if arm != 'X' or p == Fraction(1, 5):
                    flip ^= bits[1:3] == '11'
                failed = axis != 'X' and (a[0] ^ b[0] ^ flip)
                assert score(arm, state, 2, p, bits) == 1 - failed
                if p == Fraction(1, 5):
                    errors += failed * 4**(10-n.bit_count())
            count += 1
        assert errors == (0 if axis == 'X' else losses[arm])
    return {'trajectories': count, 'decoder_rates': ['1/5', '1/4']}


if __name__ == '__main__':
    print(json.dumps(audit()))
