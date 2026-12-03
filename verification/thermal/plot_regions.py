"""Scientific plot of the proved cold-channel sufficient regions."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq


def entropy(prob):
    return -sum(p*np.log2(p) for p in prob if p>0)


def h2(p):
    return entropy([p,1-p])


def native_score(b,y):
    a=np.sqrt(y)
    return 1-entropy([(1+2*a+b)/4,(1-b)/4,(1-b)/4,(1-2*a+b)/4])


def dual_score(b,y):
    return b*(1-h2((1-y/b)/2))-(1-b)


def boundary(fn,b):
    if fn(b,b)<=0:
        return b
    return brentq(lambda y:fn(b,y),0,b,xtol=1e-13)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="Compare curves with committed data; write only output/.")
    parser.add_argument("--write-expected",action="store_true",help="Explicitly regenerate committed figure artifacts.")
    args=parser.parse_args()
    if args.check and args.write_expected:
        parser.error("--check cannot overwrite expected figures")
    here=Path(__file__).resolve().parent
    target=here/"figures" if args.write_expected else here/"output"/"figures"
    target.mkdir(parents=True,exist_ok=True)
    bs=np.linspace(.50001,.99999,1100)
    native=np.array([boundary(native_score,b) for b in bs])
    dual=np.array([boundary(dual_score,b) for b in bs])
    old=np.minimum(native,dual)
    repetition=np.sqrt(bs*(1-bs))
    combined=np.minimum(old,repetition)
    feasible=1-bs
    fig,ax=plt.subplots(figsize=(9.5,6),layout='constrained')
    ax.set_facecolor('#f3f4f5')
    ax.fill_between(bs,0,feasible,color='#eadadd',label='Arbitrarily high accuracy impossible')
    ax.fill_between(bs,feasible,combined,color='#fff0cc',label='Feasible with gates; zero-T status unresolved here')
    ax.fill_between(bs,combined,old,color='#42b9a1',label='Additional region proved in this research')
    ax.fill_between(bs,old,bs,color='#c9d9ed',label='Earlier zero-T sufficient region')
    ax.plot(bs,feasible,color='#343c45',lw=1.5,label=r'Cold feasibility boundary: $a^2=1-b$')
    ax.plot(bs,repetition,color='#087d69',lw=1.8,ls='--',label=r'Repetition boundary: $a^2=\sqrt{b(1-b)}$')
    ax.plot(bs,old,color='#426c9f',lw=1.4)
    ax.plot(bs,bs,color='#8a9096',lw=1)
    ax.scatter([.9],[.32],c='#004f43',s=48,zorder=5)
    ax.annotate(r'$b=0.9,\ a^2=0.32$'+'\nThree-qubit repetition suffices',
                xy=(.9,.32),xytext=(.72,.61),
                arrowprops=dict(arrowstyle='->',color='#004f43',lw=1.2),
                fontsize=10,color='#004f43')
    ax.text(.565,.875,r'Outside the physical region $a^2\leq b$',color='#777',fontsize=10)
    ax.set(xlim=(.5,1),ylim=(0,1),xlabel=r'Excitation retention $b$',
           ylabel=r'Squared coherence retention $a^2$',
           title='A larger region for measurement-free memory with zero internal T gates')
    ax.legend(loc='lower left',fontsize=8.1,framealpha=.94)
    ax.spines[['top','right']].set_visible(False)
    fig.savefig(target/'cold_memory_regions.png',dpi=190)
    fig.savefig(target/'cold_memory_regions.svg')
    svg_path=target/'cold_memory_regions.svg'
    svg_path.write_text('\n'.join(line.rstrip() for line in svg_path.read_text().splitlines())+'\n')
    (target/'cold_memory_regions.json').write_text(json.dumps(dict(
        b=bs.tolist(),old_boundary=old.tolist(),repetition_boundary=repetition.tolist(),
        combined_boundary=combined.tolist(),unrestricted_boundary=feasible.tolist()),separators=(',',':'))+'\n')
    # The illustrative point is strictly outside both old elementary tests.
    assert native_score(.9,.32)<0 and dual_score(.9,.32)<0
    assert .32**2 > .9*.1
    assert np.all(combined>=feasible-1e-12)
    if args.check:
        expected=json.loads((here/"figures"/"cold_memory_regions.json").read_text())
        actual=json.loads((target/"cold_memory_regions.json").read_text())
        assert set(actual)==set(expected)
        for key in expected:
            assert np.allclose(actual[key],expected[key],rtol=1e-12,atol=1e-12), key
        print("Thermal sufficient-region curves match committed data; geometric checks passed.")
    else:
        print("Saved cold_memory_regions.png, .svg, and boundary data to "+str(target))


if __name__=='__main__':
    main()
