"""Exact audit of a stationary Clifford/reset cold classical record.

A is multiplication by alpha in GF(2**r); [I; A] is a binary linear code.
After encoding v -> (v, A v), independent 1->0 damping, XOR folding,
and an optional inverse-(I+A) normalization, a nonzero word has extinction
probability p**wt(v xor Av) * (p*p + b*b)**wt(v and Av).
"""
from fractions import Fraction as F
import json


def gf_mul(x, y, r, polynomial):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x >> r:
            x ^= polynomial
    return z


def gf_inv(x, r, polynomial):
    for y in range(1, 1 << r):
        if gf_mul(x, y, r, polynomial) == 1:
            return y
    raise ValueError("not a field or zero input")


def characterize(r, polynomial, b=F(31, 32)):
    p = 1-b
    s = p*p+b*b
    options=[]
    for alpha in range(2,1<<r):
        images=[gf_mul(alpha,v,r,polynomial) for v in range(1<<r)]
        assert len(set(images)) == 1<<r
        distance=min(v.bit_count()+images[v].bit_count() for v in range(1,1<<r))
        weights={((v^images[v]).bit_count(), (v&images[v]).bit_count()) for v in range(1,1<<r)}
        worst=max((p**t * s**u,t,u) for t,u in weights)
        options.append((worst[0],-distance,alpha,worst[1:]))
    loss,minus_distance,alpha,extinct_pattern=min(options)
    distance=-minus_distance
    cols=[gf_mul(alpha,1<<j,r,polynomial) for j in range(r)]
    inv=gf_inv(1^alpha,r,polynomial)
    inv_cols=[gf_mul(inv,1<<j,r,polynomial) for j in range(r)]
    # Cross-multiply to verify the general distance bound, avoiding square roots.
    assert loss*loss <= s**distance
    # The normalized noiseless refresh is exactly the identity.
    for v in range(1<<r):
        assert gf_mul(inv,v^gf_mul(alpha,v,r,polynomial),r,polynomial)==v
    return dict(r=r, physical_wires=2*r, polynomial=polynomial, alpha=alpha,
                code_distance=distance, columns=cols, normalizer=inv,
                normalizer_columns=inv_cols, b=str(b), p=str(p),
                worst_extinction=str(loss), worst_extinction_float=float(loss),
                worst_difference_overlap_weights=extinct_pattern,
                alpha_candidates=(1<<r)-2)


def brute_force_one_round(r, polynomial, alpha, b):
    """Enumerate all physical thinning outcomes for every entering word."""
    p=1-b
    checked=0
    worst=F(0)
    for v in range(1<<r):
        av=gf_mul(alpha,v,r,polynomial)
        z=v | (av<<r)
        extinction=F(0)
        sub=z
        while True:
            probability=b**sub.bit_count()*p**(z.bit_count()-sub.bit_count())
            first=sub & ((1<<r)-1)
            second=sub >> r
            if first==second:
                extinction+=probability
            checked+=1
            if sub==0:
                break
            sub=(sub-1)&z
        formula=p**(v^av).bit_count()*(p*p+b*b)**(v&av).bit_count()
        assert extinction==formula
        if v:
            worst=max(worst,extinction)
    return dict(round_paths=checked, worst=str(worst))


if __name__=='__main__':
    results=[characterize(r,poly) for r,poly in ((4,0x13),(6,0x43),(8,0x11b))]
    for item in results[:1]:
        item['exact_transition_check']=brute_force_one_round(item['r'], item['polynomial'], item['alpha'], F(31,32))
    report_example=characterize(8,0x11b,F(3,4))
    assert report_example['alpha']==67
    assert report_example['code_distance']==4
    assert report_example['worst_extinction']=='5/128'
    results.append(report_example)
    print(json.dumps(results,indent=2))
