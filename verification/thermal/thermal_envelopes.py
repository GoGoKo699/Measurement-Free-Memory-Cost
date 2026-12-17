"""Exact finite checks for thermal dephasing probes and reset masks."""
import json
from fractions import Fraction as F
from itertools import product
from math import prod


def check_probe_disk():
    """Test the T7 contraction at |z| = 1/a, including b < a < sqrt(b)."""
    tests = 0
    for a, b in ((F(7, 8), F(7, 8)), (F(9, 10), F(7, 8)),
                 (F(7, 8), F(49, 64)), (F(3, 4), F(1))):
        assert 0 < a*a <= b <= 1
        for tau in (F(0), F(1, 4), F(1, 2), F(1)):
            # Reconstruct the I and Z coefficients from the two basis inputs.
            z0, z1 = [1 - 2*(b*x + (1-b)*tau) for x in (0, 1)]
            images = {"I": (1,), "X": (a,), "Y": (a,),
                      "Z": ((z0+z1)/2, (z0-z1)/2)}
            for word in product("IXYZ", repeat=3):
                coefficients = product(*(images[q] for q in word))
                mass = sum(abs(prod(row)) for row in coefficients)
                # A single probe acts on the entire string, even for XXX.
                radius = 1/a if any(q in "XY" for q in word) else 1
                assert radius*mass <= 1
                if word == ("X", "I", "I"):
                    assert radius*mass == 1
                tests += 1
    return tests


def rank_basis(b, width):
    rows = [r for r in b if r]
    count = 0
    for i in range(width):
        pivot = next((j for j in range(count, len(rows)) if rows[j] >> i & 1), None)
        if pivot is not None:
            rows[pivot], rows[count] = rows[count], rows[pivot]
            for j in range(len(rows)):
                if j != count and rows[j] >> i & 1:
                    rows[j] ^= rows[count]
            count += 1
    return tuple(rows[:count])


def expand(bs):
    states = [0]
    for b in bs:
        states += [v ^ b for v in states]
    return states


def all_subspaces(width):
    spaces = {()}
    queue = [()]
    for sp in queue:
        for v in range(1, 1 << width):
            nb = rank_basis((*sp, v), width)
            if nb not in spaces:
                spaces.add(nb)
                queue.append(nb)
    return queue


def sp_dot(v, w, n):
    return ((v & (w >> n)).bit_count() + (w & (v >> n)).bit_count()) % 2


p = F(1, 7)
total_cuts = 0
for n in range(1, 4):
    for vbase in all_subspaces(2*n):
        v = expand(vbase)
        xbase = rank_basis([row & (2**n-1) for row in vbase], n)
        dx, r = len(xbase), len(vbase)
        sym = tuple(sum(sp_dot(w, t, n) << j for j, t in enumerate(vbase)) for w in vbase)
        s = len(rank_basis(sym, r))//2
        assert s <= dx
        loss = F(0)
        risk = F(0)
        for mask in range(1 << n):
            prob = p**mask.bit_count()*(1-p)**(n-mask.bit_count())
            cleared = (mask << n) | mask
            survivors = {a & ~cleared for a in v if not a & mask}
            rr = len(survivors).bit_length()-1
            loss += prob*(r-rr)
            if all(sp_dot(u,w,n)==0 for u in survivors for w in survivors):
                risk += prob
            total_cuts += 1
        assert loss >= p*dx
        assert risk >= p**dx

record_cases = 0
for r in range(1, 12):
    for q in map(F, ('1/4','1/2','3/4')):
        raw = sum(q**x.bit_count() for x in range(1, 2**r))/(2**r-1)
        assert raw == ((1+q)**r-1)/(2**r-1)
        assert raw <= ((1+q)/2)**r
        record_cases += 1
print(json.dumps(dict(exact_subspace_mask_pairs=total_cuts, exact_record_tests=record_cases,
                      thermal_probe_strings=check_probe_disk()), indent=2))
