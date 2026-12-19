"""Exact integer certificate for the 17-qubit native-noise example.

Every channel coefficient and every syndrome projector is dyadic rational.
The common denominator is tracked explicitly; no rounded quantum trajectory
or twirled noise model enters this certificate.
"""
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import fixed_memory as fm


def integer_real(a, scale):
    assert np.max(abs(a.imag)) < 1e-10
    out = np.rint(a.real * scale).astype(np.int64)
    assert np.allclose(out / scale, a)
    return out.astype(object)


def native_integer_noise(rho):
    out = rho.copy()
    for site in range(5):
        bit = 1 << (4-site)
        zero = np.array([i for i in range(64) if not i & bit])
        one = zero | bit
        A=out[np.ix_(zero,zero)].copy()
        B=out[np.ix_(zero,one)].copy()
        C=out[np.ix_(one,zero)].copy()
        D=out[np.ix_(one,one)].copy()
        out[np.ix_(zero,zero)] = 1024*A+63*D
        out[np.ix_(one,one)] = 961*D
        out[np.ix_(zero,one)] = 992*B
        out[np.ix_(one,zero)] = 992*C
    return out


def run():
    initial = integer_real(fm.RHO0,32)
    first = native_integer_noise(initial)
    # Each syndrome sector may carry a common phase from a Y correction.
    # It cancels in the diagonal syndrome block; choose a real representative.
    clean_W=fm.UW.copy()
    for s in range(16):
        z=next(x for x in clean_W[2*s] if abs(x)>0.1)
        phase=z/abs(z)
        clean_W[[2*s,2*s+1,32+2*s,32+2*s+1]]/=phase
    W=integer_real(clean_W,4)
    choi=np.zeros((4,4),dtype=object)
    record_den=1024**3
    record_loss=63**3
    for s in range(16):
        P=integer_real(np.kron(fm.I,fm.PROJECTORS[s]),16)
        branch=native_integer_noise(P@first@P.T)
        branch=W@branch@W.T
        for final in range(16):
            idx=[2*final,2*final+1,32+2*final,32+2*final+1]
            block=branch[np.ix_(idx,idx)]
            for read in range(16):
                if read & ~s:
                    continue
                probability_numerator=(record_loss**(s^read).bit_count()
                    *(record_den-record_loss)**read.bit_count()
                    *record_den**(4-s.bit_count()))
                L=fm.RESIDUAL[read,final]
                phase=next(x for x in L.ravel() if abs(x)>0.5)
                L=integer_real(L/phase,1)
                choi+=probability_numerator*(L@block@L.T)
        print('verified first syndrome',s,flush=True)
    denominator=32*1024**10*16**2*4**2*record_den**4
    assert sum(choi[j,j] for j in range(4))==denominator
    for i in range(2):
        for j in range(2):
            assert sum(choi[2*i+t,2*j+t] for t in range(2))== (denominator//2 if i==j else 0)
    infidelity=1-F(choi[0,0]+choi[0,3]+choi[3,0]+choi[3,3],2*denominator)
    # The exact Choi matrix is real and has only diagonal and anti-diagonal
    # entries, so its Bloch linear part is diagonal, with a Z translation.
    assert all(choi[i,j]==0 for i in range(4) for j in range(4)
               if i!=j and i+j!=3)
    assert all(choi[i,j]==choi[j,i] for i in range(4) for j in range(4))
    translation=F(choi[0,0]-choi[1,1]+choi[2,2]-choi[3,3],denominator)
    # Pauli twirling removes only this translation, preserves F_e, and has
    # half-diamond error exactly 1-F_e. The translation map itself has
    # diamond norm |translation|, yielding a fully rational upper bound.
    diamond_upper=infidelity+abs(translation)/2
    assert diamond_upper < F("0.017868497552325876") < F(178685,10**7)
    # Bare qubit through two waits, with coherence retention a per wait.
    assert 1-(1+F(31,32)**2)**2/4 == F("0.0605771541595458984375")
    numeric=np.array(choi,dtype=float)/float(denominator)
    direct=fm.recovered_choi(31/32,961/1024)
    assert np.allclose(numeric,direct,atol=1e-13)
    result=dict(physical_qubits=17,rounds=2,internal_T_count=0,
                native_a='31/32',native_b='961/1024',record_loss='250047/1073741824',
                normalized_choi=[[str(F(choi[i,j],denominator)) for j in range(4)] for i in range(4)],
                bell_infidelity=str(infidelity),bell_infidelity_decimal=float(infidelity),
                z_translation=str(translation),
                certified_half_diamond_upper=str(diamond_upper),
                certified_half_diamond_upper_decimal=float(diamond_upper),
                certified_half_diamond_upper_less_than='0.0178685',
                numeric_metrics=fm.metrics(numeric))
    output=Path(__file__).with_name('output')
    output.mkdir(exist_ok=True)
    (output/'exact_fixed_memory_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    run()
