"""Deterministic conditional-expectation stabilizer compiler, small certificate.

Uses Walsh transforms to count commuting low-weight labels for all candidate
new stabilizers simultaneously. Complexity O(m^2 4^m) arithmetic operations,
memory O(4^m) integer words. This finite verifier uses 32-bit labels and
32-bit Walsh sums; the guards below reject parameters outside those types.
"""
import itertools
import json
from fractions import Fraction

import numpy as np


def parity(x):
    x = np.array(x, dtype=np.uint32, copy=True)
    x ^= x >> np.uint32(16)
    x ^= x >> np.uint32(8)
    x ^= x >> np.uint32(4)
    x &= np.uint32(15)
    return (np.uint32(0x6996) >> x) & np.uint32(1)


def symp_dual(g, m):
    return ((g & ((1 << m)-1)) << m) | (g >> m)


def fwht(a):
    width = 1
    while width < a.size:
        blocks = a.reshape(-1, 2*width)
        left = blocks[:, :width].copy()
        right = blocks[:, width:].copy()
        blocks[:, :width] = left + right
        blocks[:, width:] = left - right
        width *= 2
    return a


def error_labels(m, radius):
    labels=[]
    for weight in range(1, radius+1):
        for sites in itertools.combinations(range(m), weight):
            for paulis in itertools.product((1, 2, 3), repeat=weight):
                label=0
                for site, pauli in zip(sites, paulis):
                    if pauli & 1:
                        label |= 1 << site
                    if pauli & 2:
                        label |= 1 << (m+site)
                labels.append(label)
    return np.array(sorted(labels),dtype=np.uint32)


def pauli_string(g,m):
    return ''.join('IXZY'[((g>>i)&1) | (((g>>(m+i))&1)<<1)] for i in range(m))


def label_weight(g,m):
    return ((g & ((1<<m)-1)) | (g>>m)).bit_count()


def compile_code(m,k,w):
    if not (1 <= k <= m <= 16 and 0 <= w <= m):
        raise ValueError("Require 1<=k<=m<=16 and 0<=w<=m for 32-bit labels")
    size=1<<(2*m)
    indices=np.arange(size,dtype=np.uint32)
    swapped=((indices & ((1<<m)-1))<<m) | (indices>>m)
    errors=error_labels(m,min(2*w,m))
    if len(errors) > (1<<31)-2:
        raise ValueError("Too many error labels for exact int32 Walsh sums")
    live_errors=errors.copy()
    initial=Fraction(len(errors)*((1<<(m+k))-1),size-1)
    if initial>=1:
        raise ValueError('Initial conditional expectation is not less than one')
    orthogonal=np.ones(size,dtype=bool)
    span=np.zeros(size,dtype=bool)
    span[0]=True
    span_labels=[0]
    forbidden=np.zeros(size,dtype=bool)
    forbidden[errors]=True  # E+S_j, initially S_0={0}
    basis=[]
    steps=[]
    potential=initial
    for j in range(m-k):
        spectrum=np.zeros(size,dtype=np.int32)
        spectrum[live_errors]=1
        fwht(spectrum)
        commute_counts=(len(live_errors)+spectrum[swapped])//2
        eligible=orthogonal & ~span & ~forbidden
        masked=np.where(eligible, commute_counts, len(live_errors)+1)
        g=int(np.argmin(masked))
        if not eligible[g]:
            raise AssertionError('No valid extension')
        keep=parity(live_errors & symp_dual(g,m))==0
        next_errors=live_errors[keep]
        assert len(next_errors)==int(commute_counts[g])
        q=Fraction((1<<(m+k-j-1))-1,(1<<(2*(m-j-1)))-1)
        next_potential=q*len(next_errors)
        assert next_potential<=potential
        old_span=span_labels.copy()
        span_labels += [s^g for s in old_span]
        assert len(set(span_labels))==len(span_labels)
        span[span_labels]=True
        forbidden |= forbidden[indices ^ np.uint32(g)]
        orthogonal &= parity(indices & symp_dual(g,m))==0
        basis.append(g)
        steps.append(dict(j=j+1,g=g,pauli=pauli_string(g,m),
                          commuting_bad_labels=len(next_errors),
                          potential=str(next_potential)))
        potential=next_potential
        live_errors=next_errors
    assert len(live_errors)==0
    assert all((g & symp_dual(h,m)).bit_count()%2==0 for g in basis for h in basis)
    assert len(span_labels)==1<<(m-k)
    assert all(any((e & symp_dual(g,m)).bit_count()%2 for g in basis) for e in map(int,errors))
    normalizer=[int(g) for g in np.flatnonzero(orthogonal) if g]
    min_normalizer_weight=min(label_weight(g,m) for g in normalizer)
    return dict(m=m,k=k,correctable_weight=w,bad_labels=len(errors),
                initial_potential=str(initial),initial_potential_float=float(initial),
                basis=basis,pauli_generators=[pauli_string(g,m) for g in basis],
                rank=len(basis),minimum_nonzero_normalizer_weight=min_normalizer_weight,
                all_bad_labels_detected=True,steps=steps)


if __name__=='__main__':
    result=compile_code(10,1,1)
    print(json.dumps(result,indent=2))
