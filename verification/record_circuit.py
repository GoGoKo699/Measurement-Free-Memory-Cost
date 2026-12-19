"""OpenQASM 2 reference for the phase-flip test. Uses only the standard library.

    python3 record_circuit.py X +Y 2 1/5 --seed 42
    python3 record_circuit.py X +Y 2 1/5 --bits 11100
    python3 record_circuit.py X +Z 4 1/16 --bits 011000000 --pairs 4

Mask strings and raw readouts are ordered from wire 0 (hub) to wire 2D.
Reverse strings from backends that print c[0] last. Each barrier-delimited
noise block specifies injected Z gates only. The lab must schedule physical
waits, timing padding and routing. Draw fresh masks for independent trials.
"""
import argparse
from fractions import Fraction
from random import Random

ARMS = ('Z', 'X', 'hold')
STATES = ('+X', '-X', '+Y', '-Y', '+Z', '-Z')


def check(arm, state, waits, words):
    if arm not in ARMS or state not in STATES or waits < 1:
        raise ValueError('expected Z, X or hold, a signed Pauli state and D >= 1')
    if any(len(w) != 2*waits+1 or set(w) - set('01') for w in words):
        raise ValueError('expected 2D+1 binary digits in increasing wire order')


def rate(p):
    p = Fraction(p)
    if not 0 <= p <= Fraction(1, 2):
        raise ValueError('expected 0 <= p <= 1/2')
    return p


def sample_masks(waits, p, seed=None):
    """Sample D independent masks on the full register, including idle wires."""
    rng, p = Random(seed), rate(p)
    return [''.join('1' if rng.randrange(p.denominator) < p.numerator else '0'
                    for _ in range(2*waits+1)) for _ in range(waits)]


def circuit(arm, state, masks):
    """Compile one injected trajectory. The score function never receives masks."""
    waits = len(masks)
    check(arm, state, waits, masks)
    n = 2*waits+1
    lines = ['OPENQASM 2.0;', 'include "qelib1.inc";', f'qreg q[{n}];', f'creg c[{n}];']

    def gates(name, wires):
        lines.extend(f'{name} q[{k}];' for k in wires)

    def cxs(pair):
        lines.extend(f'cx q[0],q[{k}];' for k in pair)

    if state[0] == '-':
        gates('x', [0])
    if state[1] != 'Z':
        gates('h', [0])
    if state[1] == 'Y':
        gates('s', [0])

    for i, mask in enumerate(masks):
        pair = (1, 2) if arm == 'hold' else (2*i+1, 2*i+2)
        if arm != 'hold' or i == 0:
            cxs(pair)
            gates('h', (0, *pair))
        lines.append('barrier q;')
        gates('z', [k for k, digit in enumerate(mask) if digit == '1'])
        lines.append('barrier q;')
        if arm != 'hold' or i == waits-1:
            gates('h', (0, *pair))
            cxs(pair)
            if arm == 'X' and i < waits-1:
                gates('h', pair)

    if arm == 'X':
        gates('h', range(1, n-2))
    if state[1] == 'Y':
        gates('sdg', [0])
    if state[1] != 'Z':
        gates('h', [0])
    lines.append('measure q -> c;')
    return '\n'.join(lines) + '\n'


def score(arm, state, waits, p, bits, *, pairs=None):
    """Score a complete binary readout. Pairs are stored oldest first.

    The default uses the ideal decoder for each arm. An explicit count
    uses the latest K pairs regardless of storage basis. Hold has one pair.
    """
    check(arm, state, waits, [bits])
    p = rate(p)
    flip = False
    count = 1 if arm == 'hold' else waits
    if pairs is not None and (type(pairs) is not int or not 1 <= pairs <= count):
        raise ValueError(f'expected an integer from 1 to {count} for this arm')
    for i in range(0 if pairs is None else count-pairs, count):
        if pairs is None and arm == 'X':
            t = (1 - (1-2*p)**(waits-i)) / 2
            if (1-p)*t**2 >= p*(1-t)**2:
                continue
        flip ^= bits[2*i+1:2*i+3] == '11'
    observed = int(bits[0]) ^ (flip and state[1] != 'X')
    return int(observed == (state[0] == '-'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arm', choices=ARMS)
    parser.add_argument('state', choices=STATES, help='for a negative state use -- before arm')
    parser.add_argument('waits', type=int)
    parser.add_argument('p', type=Fraction)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--seed', type=int)
    mode.add_argument('--bits', help='score raw c[0] ... c[2D] instead of emitting gates')
    parser.add_argument('--pairs', type=int, metavar='K',
                        help='with --bits, use exactly the latest K pairs (hold has one)')
    args = parser.parse_args()
    if args.pairs is not None:
        if args.bits is None:
            parser.error('--pairs changes scoring only and requires --bits')
        if not 1 <= args.pairs <= (1 if args.arm == 'hold' else args.waits):
            parser.error('--pairs must select at least one and at most all active pairs')
    if args.bits is None:
        print(circuit(args.arm, args.state, sample_masks(args.waits, args.p, args.seed)), end='')
    else:
        print(score(args.arm, args.state, args.waits, args.p, args.bits, pairs=args.pairs))
