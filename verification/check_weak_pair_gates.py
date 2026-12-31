"""Check a projected Pauli algebra on one old qubit and one reset pair."""
import itertools as it
from math import log2
import numpy as np

def span(*gens):
    w = {0}
    for g in gens:
        w |= {v ^ g for v in w}
    return frozenset(w)

I, X, Y, Z = (np.array(v,dtype=complex) for v in
              ([[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]))
paulis = np.array([np.kron(a,np.kron(b,c)) for a,b,c in it.product([I,X,Y,Z],repeat=3)])
def deficit(r):
    return sum(x*log2(x*len(r)) for x in np.linalg.eigvalsh(r) if x>1e-14)
def twirl(r,V):
    return sum(np.trace(r@paulis[i])*paulis[i] for i in V)/8
def verify():
    spaces = {span(i,j) for i in range(64) for j in range(64)}
    assert len(spaces)==715
    for B in [4,256]:
        omega = (np.eye(4)+sum(np.kron(p,p) for p in [X,Y,Z])*B**(-.25)/3)/4
        a = deficit(omega)
        assert a <= log2(1+1/(3*B**.5))+1e-12
        for state in [I/2,(I+.6*X+.8*Z)/2]:
            r = np.kron(state,omega)
            for V in spaces:
                W = {v & 48 for v in V}
                marked = len(V)>len(W)
                out = twirl(r,V)
                old = twirl(np.kron(state,np.eye(4)/4),W)
                assert deficit(out) <= deficit(old)+a*marked+1e-11
                if not marked:
                    assert np.allclose(twirl(np.kron(I/2,omega),V),np.eye(8)/8)
    print("715 spaces of rank at most two, two polarizations and two inputs verified.")
if __name__ == '__main__':
    verify()
