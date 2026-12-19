"""Exact risk, decoder and polynomial checks for the record-basis experiment."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
import json

from audit_record_circuit import audit
from record_circuit import STATES, score
from record_gate_noise import sensitivity


def risk(p, d):
    """Independent binary-observation enumeration, including expired pairs."""
    s = 1-2*p

    def h(j):
        return (3-s**(2*j))/2

    def b(j):
        return (1+2*s**(j-1)-s**(2*j))/2

    risks = {}
    for arm in ('Z', 'hold', 'X'):
        bias = F(1)
        if arm != 'hold':
            fixed_bias = s**d
            normalized = F(1)
        for j in ([d] if arm == 'hold' else range(1, d+1)):
            hub = (1-s**d)/2 if arm == 'hold' else p
            # Explicitly draw an odd number of subsequent archive flips.
            age = j-1 if arm == 'X' else 0
            flip = sum(comb(age, k)*p**k*(1-p)**(age-k) for k in range(1, age+1, 2))
            mass = [[F(0), F(0)] for _ in range(4)]
            for event in product((0, 1), repeat=5):
                a, x, y, u, v = event
                weight = prod(t if z else 1-t for z, t in
                              zip(event, (hub, hub, hub, flip, flip)))
                mass[2*(a ^ x ^ u)+(a ^ y ^ v)][a] += weight
            assert sum(map(sum, mass)) == 1
            for obs, (zero, one) in enumerate(mass):
                bits = ['0']*(2*d+1)
                offset = 1 if arm == 'hold' else 1+2*(d-j)
                bits[offset:offset+2] = f'{obs:02b}'
                decision = 1-score(arm, '+Z', d, p, ''.join(bits))
                assert (zero, one)[decision] == max(zero, one)
            if arm != 'hold':
                # Force a switch on 11 for the latest j pairs. Older pairs
                # still contribute their prior bias s.
                forced_error = sum(one for _, one in mass[:3]) + mass[3][0]
                fixed_bias *= (1-2*forced_error)/s
                normalized *= h(1) if arm == 'Z' else b(j)
                assert fixed_bias == s**d * normalized
            bias *= sum(abs(zero-one) for zero, one in mass)
        target = {'hold': h(d), 'Z': h(1)**d,
                  'X': prod(max(1, b(j)) for j in range(1, d+1))}[arm]
        assert bias == s**d * target
        if arm == 'Z':
            assert fixed_bias == bias
        elif arm == 'X':
            assert 0 < fixed_bias <= bias
        risks[arm] = (1-bias)/2
    if d >= 4:
        assert risks['Z'] < risks['hold'] < risks['X']
    return risks


def polynomial(d, k):
    """Coefficients of 2^d (1+t)^(d(d+1)) (h_d - b_1 ... b_k)."""
    # Start in s, using a dictionary of power -> coefficient.
    a = {0: 1}
    for j in range(1, k+1):
        nxt = {}
        for degree, value in a.items():
            for shift, scale in ((0, 1), (j-1, 2), (2*j, -1)):
                i = degree + shift
                nxt[i] = nxt.get(i, 0) + scale*value
        a = nxt
    diff = {i: -v*2**(d-k) for i, v in a.items()}
    diff[0] += 3*2**(d-1)
    diff[2*d] = diff.get(2*d, 0) - 2**(d-1)
    n = d*(d+1)
    return [sum(v*comb(n-i, r) for i, v in diff.items()) for r in range(n+1)]


def crossovers():
    bounds = {2: (8479257, 8479258), 3: (1578567, 1578568)}
    signs = {}
    for d in (2, 3, 4):
        for k in range(1, d+1):
            c = polynomial(d, k)
            if k == d and d < 4:
                assert c[:3] == [0, 0, -2**(d-1)] and min(c[3:]) > 0
                for i, numerator in enumerate(bounds[d]):
                    p = F(numerator, 10**8)
                    t = 2*p/(1-2*p)
                    value = sum(a*t**r for r, a in enumerate(c))
                    assert (-1 if i == 0 else 1)*value > 0
                    risks = risk(p, d)
                    assert (risks['hold'] > risks['X']) == (i == 0)
            else:
                assert min(c) >= 0 and max(c) > 0
            signs[f'{d},{k}'] = ''.join('+' if a>0 else '-' if a<0 else '0' for a in c)
    return signs


def fixed_scores(k):
    """Closed form for the nine-wire control using the latest k pairs."""
    s = F(7, 8)

    def h(j):
        return (3-s**(2*j))/2

    def b(j):
        return (1+2*s**(j-1)-s**(2*j))/2

    normalized = {'Z': h(1)**k, 'hold': h(4),
                  'X': prod(b(j) for j in range(1, k+1))}
    return {arm: (2+s**4*v)/3 for arm, v in normalized.items()}


def check_pair_order():
    """Exhaust the raw words independently of their probabilities."""
    for state, word in product(STATES, range(512)):
        bits = f'{word:09b}'
        assert score('hold', state, 4, F(1, 16), bits, pairs=1) == score(
            'hold', state, 4, F(1, 16), bits)
        for k in range(1, 5):
            # Read pairs from the right, youngest first. Hub is bit 8.
            parity = sum(((word >> (2*j)) & 3) == 3 for j in range(k)) % 2
            expected = (word >> 8) ^ (parity if state[1] != 'X' else 0)
            hit = int(expected == (state[0] == '-'))
            for arm in ('Z', 'X'):
                assert score(arm, state, 4, F(1, 16), bits, pairs=k) == hit
                assert score(arm, state, 4, F(0), bits, pairs=k) == hit
                if k == (4 if arm == 'Z' else 3):
                    assert score(arm, state, 4, F(1, 16), bits) == hit


def run():
    points = {}
    for p, d in [(F(1, 5), 2), (F(1, 16), 4), (F(1, 32), 8)]:
        values = risk(p, d)
        points[f'p={p},D={d}'] = {
            arm: dict(logical_error=str(e), six_state_mean=float(1-2*e/3))
            for arm, e in values.items()}
    for k in range(1, 32):
        for d in range(1, 10):
            risk(F(k, 64), d)
    check_pair_order()
    stress, controls = {}, {}
    for g in (F(0), F(1, 200), F(1, 100)):
        scores = sensitivity(g)
        if not g:
            assert scores == {a: 1-2*e/3 for a, e in risk(F(1, 16), 4).items()}
        assert (scores['Z'] > scores['hold']) == (g < F(1, 100))
        stress[str(g)] = {a: float(v) for a, v in scores.items()}
        controls[str(g)] = {}
        for k in (4, 3, 1):
            fixed = sensitivity(g, pairs=k)
            assert fixed['hold'] == scores['hold']
            if k in (4, 3):
                arm = 'Z' if k == 4 else 'X'
                assert fixed[arm] == scores[arm]
            if k == 1:
                assert fixed['Z'] == fixed['X']
            if not g:
                assert fixed == fixed_scores(k)
                if k == 1:
                    assert fixed['Z'] < fixed['hold']
                else:
                    assert fixed['Z'] > fixed['hold'] > fixed['X']
            controls[str(g)][str(k)] = {a: str(v) for a, v in fixed.items()}
    return dict(predictions=points, coefficient_signs=crossovers(), circuit=audit(),
                nine_wire_cnot_sensitivity=stress, fixed_pairs_by_fault_rate=controls)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
