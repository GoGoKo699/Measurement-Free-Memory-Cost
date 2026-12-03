"""High-precision and exact finite checks for the archived repetition extension."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import mpmath as mp

mp.mp.dps = 80

def entropy(values):
    return -sum(x*mp.log(x,2) for x in values if x)

def h2(x):
    return entropy([x,1-x])

def score(r,b,a2):
    t=a2/b
    return b**r*(1-h2((1-t**r)/2))-(1-b)**r

def exact_conditional_distributions(r):
    """Check erased-label entropies structurally, independent of float logs."""
    tested = 0
    for erased_tuple in product([0,1],repeat=r):
        erased=[j for j,e in enumerate(erased_tuple) if e]
        survivors=[j for j,e in enumerate(erased_tuple) if not e]
        if not erased:
            continue
        # Every fixed phase pattern on survivors gives the same uniformity result.
        for phase_tuple in product([0,1],repeat=len(survivors)):
            hits=defaultdict(lambda:defaultdict(int))
            for erasure_labels in product(range(4),repeat=len(erased)):
                u=[0]*r;v=[0]*r
                for j,x in zip(survivors,phase_tuple):v[j]=x
                for j,label in zip(erased,erasure_labels):u[j]=label&1;v[j]=label>>1
                syndrome=tuple(u[j]^u[0] for j in range(1,r))
                logical=(u[0],sum(v)%2)
                hits[syndrome][logical]+=1
            for syndrome,dist in hits.items():
                if survivors:
                    j=survivors[0]
                    expected_x=0 if j==0 else syndrome[j-1]
                    assert set(dist)=={(expected_x,0),(expected_x,1)}
                    assert len(set(dist.values()))==1
                else:
                    assert len(dist)==4 and len(set(dist.values()))==1
                tested+=1
    return tested

if __name__=='__main__':
    b=mp.mpf(9)/10;a2=mp.mpf(8)/25;a=mp.sqrt(a2)
    paulis=[(1+2*a+b)/4,(1-b)/4,(1-b)/4,(1-2*a+b)/4]
    print('Native Pauli-hashing score:',mp.nstr(1-entropy(paulis),65))
    for r in range(1,9):
        value=score(r,b,a2)
        lower=(a2*a2/b)**r/(2*mp.log(2))-(1-b)**r
        print('r=',r,'score=',mp.nstr(value,65),'lower=',mp.nstr(lower,65))
    assert score(1,b,a2)<0 and score(2,b,a2)<0 and score(3,b,a2)>0
    ratio=F(256,225)
    assert ratio**3>F(7,5)
    assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
    # ln 2 > 2(1/3 + 1/81) > .69 via its arctanh series.
    assert 2*(F(1,3)+F(1,81))>F(69,100)
    for r in (1,2):
        x=F(16,45)**r
        entropy_deficit_upper=(x*x/2+x**4/(12*(1-x*x)))/F(69,100)
        score_upper=F(9,10)**r*entropy_deficit_upper-F(1,10)**r
        assert score_upper<0
    print('Exact rational r=1,2 negativity and r=3 positivity certificates passed.')
    print('Exact conditional-distribution cases:',sum(exact_conditional_distributions(r) for r in range(1,5)))
