"""Independent all-integer audit of the native 17-qubit example.

Construct literal signed Pauli matrices and the direct physical endpoint Kraus
operators; do not import the author's W decoder, logical residuals, or floats.
"""
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np

I=np.eye(2,dtype=object)
X=np.array([[0,1],[1,0]],dtype=object)
Z=np.diag([1,-1]).astype(object)
# This is -iY, a harmless common phase for each correction's conjugation.
Y=np.array([[0,-1],[1,0]],dtype=object)
P=dict(I=I,X=X,Y=Y,Z=Z)

def tensor(*xs):
    out=np.ones((1,1),dtype=object)
    for x in xs:out=np.kron(out,x)
    return out

def word(w):return tensor(*(P[x] for x in w))

G=[word(w) for w in ('XZZXI','IXZZX','XIXZZ','ZXIXZ')]
Id=np.eye(32,dtype=object)
corrections={0:Id}
for site,letter in product(range(5),'XYZ'):
    w=list('IIIII');w[site]=letter;op=word(w)
    s=sum(int(np.array_equal(op@g,-g@op))<<j for j,g in enumerate(G))
    assert s not in corrections
    corrections[s]=op
projectors=[]
for s in range(16):
    M=Id.copy()
    for j,g in enumerate(G):M=M@(Id+(-1)**((s>>j)&1)*g)
    assert np.array_equal(M@M,16*M)
    projectors.append(M)
v0=projectors[0][:,0]
v1=word('XXXXX')@v0
V=np.stack([v0,v1],axis=1)
assert np.array_equal(V.T@V,16*I)
u=np.concatenate([v0,v1])
initial=np.outer(u,u)
assert sum(initial[j,j] for j in range(64))==32

def noise(rho):
    out=rho.copy()
    for site in range(5):
        bit=1<<(4-site)
        z=np.array([i for i in range(64) if not i&bit]);o=z|bit
        A=out[np.ix_(z,z)].copy();B=out[np.ix_(z,o)].copy()
        C=out[np.ix_(o,z)].copy();D=out[np.ix_(o,o)].copy()
        out[np.ix_(z,z)]=1024*A+63*D
        out[np.ix_(o,o)]=961*D
        out[np.ix_(z,o)]=992*B
        out[np.ix_(o,z)]=992*C
    return out

first=noise(initial)
choi=np.zeros((4,4),dtype=object)
rd=1024**3;rl=63**3
# K=V^T E_{read xor f} E_read/4 annihilates every sector but f.
K={(read,f):tensor(I,V.T@corrections[read^f]@corrections[read])
   for read,f in product(range(16),repeat=2)}
for s in range(16):
    proj=tensor(I,projectors[s])
    branch=noise(proj@first@proj.T)
    for read in range(16):
        if read&~s:continue
        weight=rl**((s^read).bit_count())*(rd-rl)**read.bit_count()*rd**(4-s.bit_count())
        for f in range(16):
            mat=K[read,f]
            choi+=weight*(mat@branch@mat.T)
    print('independent integer syndrome',s,flush=True)
den=32*1024**10*16**2*4**2*rd**4
source=Path(__file__).with_name('expected') / 'exact_fixed_memory_results.json'
expected=json.loads(source.read_text())['normalized_choi']
for i,j in product(range(4),repeat=2):
    assert F(choi[i,j],den)==F(expected[i][j])
print('All 16 normalized Choi entries match exactly; no floating-point construction used.')
