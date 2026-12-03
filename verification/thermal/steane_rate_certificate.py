"""Exact probability / rational logarithm enclosure for a Steane inner-code gain.

At b=9/10,a^2=8/25, local six-symbol probabilities have integer numerators
122,58,5,5,5,5 over 200. All q<=7 probability convolutions fit signed int64.
Logarithms are enclosed using an atanh series with a rational remainder bound.
The final result is a rigorous rational interval, not a floating-point log test.
"""
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from finite_inner_code_scan import from_words,shor,sp

GRID=10**15

def ln_bounds(x,terms=16):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    lower=2*sum(z**(2*j+1)/F(2*j+1) for j in range(terms))
    remainder=2*z**(2*terms+1)/(F(2*terms+1)*(1-z*z))
    return lower,lower+remainder

LN2_LOW,LN2_HIGH=ln_bounds(F(2))

def log2_bounds(num,den):
    assert num>=den>0
    e=num.bit_length()-den.bit_length()
    if num<den*(1<<e):e-=1
    x=F(num,den*(1<<e))
    lo,hi=ln_bounds(x)
    return e+lo/LN2_HIGH,e+hi/LN2_LOW

def floor(x):return x.numerator//x.denominator
def ceil(x):return -((-x.numerator)//x.denominator)

def certificate(code):
    n=code['n'];k=len(code['LX']);bits=2*n+k
    assert 200**n<2**63
    ix=np.arange(1<<bits,dtype=np.int64)
    dist=np.zeros(1<<bits,dtype=np.int64);dist[0]=1
    ops=code['G']+code['LZ']+code['LX']
    for site in range(n):
        labels=[]
        for x,z in [(0,0),(0,1),(1,0),(1,1)]:
            labels.append(sum(sp((x<<site,z<<site),g)<<(n+j) for j,g in enumerate(ops)))
        out=122*dist+58*dist[ix^labels[1]]
        for lab in labels:out+=5*dist[ix^lab^(1<<site)]
        dist=out
    total=200**n
    assert int(dist.sum())==total and dist.min()>=0
    joint=dist.reshape(1<<(2*k),1<<(2*n-k));sides=joint.sum(axis=0)
    groups=Counter()
    for logical in range(1<<(2*k)):
        for side,c in enumerate(joint[logical]):
            if c:groups[int(c),int(sides[side])]+=1
    lower=upper=0
    for (c,s),multiplicity in groups.items():
        lo,hi=log2_bounds(s,c)
        mass=F(c*multiplicity,total)
        lower+=floor(GRID*mass*lo)
        upper+=ceil(GRID*mass*hi)
    # H lies in [lower/GRID,upper/GRID].
    score_lo=k*GRID-upper;score_hi=k*GRID-lower
    return dict(name=code['name'],n=n,k=k,probability_denominator=total,
                distinct_entropy_terms=len(groups),score_lower=str(F(score_lo,GRID)),
                score_upper=str(F(score_hi,GRID)),score_lower_decimal=score_lo/GRID,
                score_upper_decimal=score_hi/GRID,
                rate_per_dualrail_lower=str(F(score_lo,GRID*n)),
                rate_per_dualrail_upper=str(F(score_hi,GRID*n)))

if __name__=='__main__':
    steane=from_words('Steane_713',['XXXXIII','XXIIXXI','XIXIXIX','ZZZZIII','ZZIIZZI','ZIZIZIZ'],['XXXXXXX'],['ZZZZZZZ'])
    repetition=shor(1,3,dual=True)
    rep=certificate(repetition);st=certificate(steane)
    assert F(st['score_lower'])>0
    assert F(st['rate_per_dualrail_lower'])>F(rep['rate_per_dualrail_upper'])
    gain_lower=F(st['rate_per_dualrail_lower'])/F(rep['rate_per_dualrail_upper'])-1
    gain_upper=F(st['rate_per_dualrail_upper'])/F(rep['rate_per_dualrail_lower'])-1
    result=dict(native_b='9/10',native_a_squared='8/25',certificates=[rep,st],
                relative_rate_gain_lower=str(gain_lower),relative_rate_gain_upper=str(gain_upper),
                relative_rate_gain_decimal=[float(gain_lower),float(gain_upper)],
                method='All probabilities are exact integers; logarithms use rational atanh-series enclosures.')
    output=Path(__file__).with_name('output')
    output.mkdir(exist_ok=True)
    (output/'steane_rate_certificate_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
