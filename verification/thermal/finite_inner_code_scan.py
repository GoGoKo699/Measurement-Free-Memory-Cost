"""Finite flagged-Pauli inner-code scan; a negative result is not a converse.

Each physical dual-rail symbol has six possible labelled outcomes:
unflagged I/Z, or flagged I/X/Y/Z. XOR convolution sums their full distribution
over erasure flags, stabilizer syndromes, and logical Pauli labels.
"""
import json
from pathlib import Path
import numpy as np

def pauli(w):
    return sum((c in 'XY')<<i for i,c in enumerate(w)),sum((c in 'ZY')<<i for i,c in enumerate(w))

def sp(u,v):return ((u[0]&v[1]).bit_count()+(u[1]&v[0]).bit_count())%2

def gf2rank(rows):
    basis={}
    for row in rows:
        while row:
            b=row.bit_length()-1
            if b in basis:row^=basis[b]
            else:basis[b]=row;break
    return len(basis)

def validate(code):
    n=code['n'];G=code['G'];LX=code['LX'];LZ=code['LZ'];k=len(LX)
    assert len(G)==n-k and len(LZ)==k
    assert gf2rank([x|(z<<n) for x,z in G])==n-k
    for g in G:
        assert all(sp(g,h)==0 for h in G+LX+LZ)
    for i in range(k):
        for j in range(k):
            assert sp(LX[i],LX[j])==sp(LZ[i],LZ[j])==0
            assert sp(LX[i],LZ[j])==int(i==j)

def from_words(name,G,LX,LZ):
    code=dict(name=name,n=len(LX[0]),G=list(map(pauli,G)),LX=list(map(pauli,LX)),LZ=list(map(pauli,LZ)))
    validate(code);return code

def shor(r,s,dual=False):
    n=r*s;G=[]
    for block in range(s):
        for j in range(1,r):G.append((0,(1<<(block*r))|(1<<(block*r+j))))
    for block in range(1,s):G.append((((1<<r)-1)|(((1<<r)-1)<<(block*r)),0))
    LX=[(0,sum(1<<(block*r) for block in range(s)))];LZ=[((1<<r)-1,0)]
    if dual:G=[(z,x) for x,z in G];LX=[(z,x) for x,z in LX];LZ=[(z,x) for x,z in LZ]
    code=dict(name=f'Shor_innerZ{r}_outerX{s}'+('_dual' if dual else ''),n=n,G=G,LX=LX,LZ=LZ)
    validate(code);return code

def score(code,b,a2):
    n=code['n'];k=len(code['LX']);side_bits=2*n-k;size=1<<(2*n+k)
    index=np.arange(size,dtype=np.int64)
    dist=np.zeros(size);dist[0]=1
    operators=code['G']+code['LZ']+code['LX']
    for site in range(n):
        labels=[]
        for p in [(0,0),(0,1),(1,0),(1,1)]:
            error=(p[0]<<site,p[1]<<site)
            label=sum(sp(error,g)<<(n+j) for j,g in enumerate(operators))
            labels.append(label)
        # Labels order I,Z,X,Y; the erasure flag is separately recorded.
        out=((b+a2)/2)*dist+((b-a2)/2)*dist[index^labels[1]]
        for lab in labels:out+=(1-b)/4*dist[index^lab^(1<<site)]
        dist=out
    joint=dist.reshape(1<<(2*k),1<<side_bits)
    sides=joint.sum(axis=0)
    assert abs(dist.sum()-1)<1e-11 and dist.min()>=0
    mask=joint>0
    denominator=np.broadcast_to(sides,joint.shape)
    conditional=-np.sum(joint[mask]*np.log2(joint[mask]/denominator[mask]))
    return float(k-conditional)

def random_code(n,seed):
    rng=np.random.default_rng(seed)
    G=[(0,1<<j) for j in range(1,n)]
    rows=G+[(1,0),(0,1)]
    for _ in range(8*n):
        choice=int(rng.integers(4));q=int(rng.integers(n));new=[]
        if choice>=2:
            r=int(rng.integers(n-1));r+=r>=q
        for x,z in rows:
            if choice==0:
                diff=((x>>q)^(z>>q))&1;x^=diff<<q;z^=diff<<q
            elif choice==1:z^=((x>>q)&1)<<q
            else:x^=((x>>q)&1)<<r;z^=((z>>r)&1)<<q
            new.append((x,z))
        rows=new
    code=dict(name=f'random_{n}_{seed}',n=n,G=rows[:n-1],LX=[rows[-2]],LZ=[rows[-1]])
    validate(code);return code

if __name__=='__main__':
    codes=[from_words('five_qubit_513',['XZZXI','IXZZX','XIXZZ','ZXIXZ'],['XXXXX'],['ZZZZZ']),
           from_words('steane_713',['XXXXIII','XXIIXXI','XIXIXIX','ZZZZIII','ZZIIZZI','ZIZIZIZ'],['XXXXXXX'],['ZZZZZZZ']),
           from_words('css_422',['XXXX','ZZZZ'],['XXII','XIXI'],['ZIZI','ZZII'])]
    for r,s in [(1,2),(1,3),(1,4),(1,5),(2,2),(2,3),(3,2),(3,3)]:
        for dual in (False,True):codes.append(shor(r,s,dual))
    points=[.29,.299,.3,.301,.31,.32]
    result=[]
    for code in codes:
        values={str(a2):score(code,.9,a2) for a2 in points}
        result.append(dict(name=code['name'],n=code['n'],k=len(code['LX']),scores=values))
        print(code['name'],values,flush=True)
    random_best={str(a2):dict(score=-100) for a2 in (.299,.32)}
    for seed in range(32):
        code=random_code(5,seed)
        for a2 in (.299,.32):
            value=score(code,.9,a2)
            if value>random_best[str(a2)]['score']:
                random_best[str(a2)]=dict(score=value,name=code['name'],code=code)
    report=dict(b=.9,points=points,structured_codes=result,random_five_qubit_count=32,random_best=random_best,
                interpretation='Finite numerical scan only; no negative result is a converse. Scores are logical bits per inner block.')
    output=Path(__file__).with_name('output')
    output.mkdir(exist_ok=True)
    (output/'finite_inner_code_scan_results.json').write_text(json.dumps(report,indent=2)+'\n')
    print('random_best',random_best)
