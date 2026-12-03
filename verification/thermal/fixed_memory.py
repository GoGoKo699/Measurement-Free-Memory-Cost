"""Exact-channel (floating point) fixed five-qubit two-round memory.

The four cumulative syndrome bits are explicitly dephased and stored in
repetition words. No intermediate syndrome-dependent operation is used.
Noise is applied to the original data channel, without Pauli/Clifford averaging.
"""
from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import numpy as np

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
PAULI = dict(I=I, X=X, Y=Y, Z=Z)


def tensor(*xs):
    out = np.ones((1, 1), dtype=complex)
    for x in xs:
        out = np.kron(out, x)
    return out


def word(s):
    return tensor(*(PAULI[c] for c in s))


GENERATORS = [word(s) for s in ('XZZXI', 'IXZZX', 'XIXZZ', 'ZXIXZ')]
LOGICAL_X, LOGICAL_Z = word('XXXXX'), word('ZZZZZ')


def syndrome(operator):
    return sum((int(np.linalg.norm(operator @ g + g @ operator) < 1e-10) << j)
               for j, g in enumerate(GENERATORS))


CORRECTIONS = {0: np.eye(32, dtype=complex)}
for site, letter in product(range(5), 'XYZ'):
    chars = list('IIIII')
    chars[site] = letter
    op = word(chars)
    s = syndrome(op)
    assert s not in CORRECTIONS
    CORRECTIONS[s] = op
assert len(CORRECTIONS) == 16

PROJECTORS = []
for s in range(16):
    proj = np.eye(32, dtype=complex)
    for j, g in enumerate(GENERATORS):
        proj = proj @ (np.eye(32) + (-1)**(s >> j & 1) * g) / 2
    PROJECTORS.append(proj)
e0 = np.eye(32)[:, 0]
logical0 = PROJECTORS[0] @ e0
logical0 /= np.linalg.norm(logical0)
V = np.stack([logical0, LOGICAL_X @ logical0], axis=1)
assert np.allclose(V.conj().T @ V, I)
assert np.allclose(LOGICAL_Z @ V, V @ Z)
W = np.concatenate([CORRECTIONS[s] @ V for s in range(16)], axis=1)
assert np.allclose(W.conj().T @ W, np.eye(32))
UW = np.kron(I, W.conj().T)
BELL = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
ENCODED_BELL = np.kron(I, V) @ BELL
RHO0 = np.outer(ENCODED_BELL, ENCODED_BELL.conj())

RESIDUAL = {}
for read, final in product(range(16), repeat=2):
    logical = V.conj().T @ CORRECTIONS[read ^ final] @ CORRECTIONS[read] @ CORRECTIONS[final] @ V
    assert np.allclose(logical.conj().T @ logical, I)
    RESIDUAL[read, final] = np.kron(I, logical)


def noise(rho, a, b, tau=0., frame=0):
    """Act independently on five data qubits; preserve reference and batch axes."""
    out = rho.copy()
    p = 1 - b
    for site in range(5):
        bit = 1 << (4 - site)
        zero = np.array([i for i in range(64) if not i & bit])
        one = zero | bit
        t = 1 - tau if frame >> site & 1 else tau
        A = out[..., zero[:, None], zero[None, :]].copy()
        B = out[..., zero[:, None], one[None, :]].copy()
        C = out[..., one[:, None], zero[None, :]].copy()
        D = out[..., one[:, None], one[None, :]].copy()
        out[..., zero[:, None], zero[None, :]] = (1-t*p)*A + (1-t)*p*D
        out[..., one[:, None], one[None, :]] = t*p*A + (1-(1-t)*p)*D
        out[..., zero[:, None], one[None, :]] = a*B
        out[..., one[:, None], zero[None, :]] = a*C
    return out


def record_probabilities(b, tau, width):
    p = 1-b
    false_one = 1 - (1-tau*p)**width
    false_zero = ((1-tau)*p)**width
    single = np.array([[1-false_one, false_one], [false_zero, 1-false_zero]])
    out = np.ones((16, 16))
    for true, read in product(range(16), repeat=2):
        for j in range(4):
            out[true, read] *= single[true >> j & 1, read >> j & 1]
    assert np.allclose(out.sum(axis=1), 1)
    return out


def first_round(a, b, tau, frame):
    rho = noise(RHO0, a, b, tau, frame)
    branches = np.stack([np.kron(I, p) @ rho @ np.kron(I, p) for p in PROJECTORS])
    assert abs(np.trace(branches, axis1=-2, axis2=-1).sum()-1) < 1e-10
    return branches


def recovered_choi(a, b, tau=0., record_width=3, frames=(0, 0)):
    rho = noise(first_round(a,b,tau,frames[0]), a,b,tau,frames[1])
    decoded = UW @ rho @ UW.conj().T
    probabilities = record_probabilities(b,tau,record_width)
    choi = np.zeros((4,4), dtype=complex)
    for s, final in product(range(16), repeat=2):
        idx = [2*final, 2*final+1, 32+2*final, 32+2*final+1]
        block = decoded[s][np.ix_(idx,idx)]
        for read in range(16):
            w = probabilities[s,read]
            if w:
                L = RESIDUAL[read,final]
                choi += w * (L @ block @ L.conj().T)
    assert np.allclose(choi, choi.conj().T)
    assert abs(np.trace(choi)-1) < 1e-10
    assert np.linalg.eigvalsh(choi).min() > -1e-10
    assert np.allclose(np.trace(choi.reshape(2,2,2,2), axis1=1, axis2=3), I/2)
    return choi


def metrics(choi):
    ideal = np.outer(BELL,BELL.conj())
    delta = choi - ideal
    lam, u = np.linalg.eigh(delta)
    absolute = (u * abs(lam)) @ u.conj().T
    partial = np.trace(absolute.reshape(2,2,2,2), axis1=1, axis2=3)
    # The SDP dual bound uses |J_unnormalized|; after normalization and the
    # half-diamond convention it is precisely ||Tr_output |delta|||_infinity.
    lower = float(abs(lam).sum()/2)
    upper = float(np.linalg.eigvalsh(partial).max())
    ptm = np.array([[2*np.trace(np.kron(P.T,Q)@choi).real/2
                      for P in (I,X,Y,Z)] for Q in (I,X,Y,Z)])
    return dict(bell_infidelity=float(1-np.vdot(BELL,choi@BELL).real),
                half_diamond_lower=lower, half_diamond_upper=upper,
                pauli_transfer=ptm.tolist())


def run():
    a = 31/32
    b = a*a
    cases = []
    for width in (1,2,3,4):
        c = recovered_choi(a,b,record_width=width)
        cases.append(dict(record_width=width,physical_width=5+4*width,
                          frames=[0,0],**metrics(c)))
    thermal = []
    for tau in (0,1e-5,1e-4,1e-3,.01):
        c = recovered_choi(a,b,tau=tau)
        thermal.append(dict(tau=tau,**metrics(c)))
    no_noise = recovered_choi(1,1)
    assert metrics(no_noise)['bell_infidelity'] < 1e-12
    bare = np.zeros((4,4),complex)
    bare[0,0]=.5;bare[2,2]=(1-b*b)/2;bare[3,3]=b*b/2
    bare[0,3]=bare[3,0]=a*a/2
    result=dict(a=a,b=b,rounds=2,internal_T_count=0,
                fixed_circuit=cases,finite_temperature=thermal,
                bare_two_rounds=metrics(bare))
    path=Path(__file__).with_name('output')/'fixed_memory_results.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    run()
