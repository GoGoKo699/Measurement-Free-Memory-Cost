"""Certify asymmetric and balanced five-qubit erasure memories at loss 1/8."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb, prod

from rail_benchmark import check_clean_and


SITES = range(5)
PAIRS = tuple(combinations(SITES, 2))
MASK_BITS = tuple(f"e{i}" for i in SITES)
SYNDROME_BITS = tuple(f"s{i}" for i in range(4))
WORK = {
    "parity", "pair", "left_xor", "right_xor", "first_sum", "last_sum",
    "first_carry", "second_carry", "parent_flag", "syndrome_dephaser",
}


def parity(word):
    return word.bit_count() % 2


def pauli(letters):
    """Low five bits are X coordinates; the next five are Z coordinates."""
    x = sum(1 << i for i, letter in enumerate(letters) if letter in "XY")
    z = sum(1 << i for i, letter in enumerate(letters) if letter in "ZY")
    return x | (z << 5)


def symplectic(left, right):
    return parity((left & (right >> 5)) ^ ((left >> 5) & right))


def support(word):
    return (word | (word >> 5)) & 31


GENERATORS = tuple(map(pauli, ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")))
LOGICAL_X = pauli("XXXXX")
LOGICAL_Z = pauli("ZZZZZ")


def syndrome(word):
    return sum(symplectic(word, generator) << i
               for i, generator in enumerate(GENERATORS))


def logical_action(word):
    return symplectic(word, LOGICAL_Z), symplectic(word, LOGICAL_X)


def pair_decoders():
    stabilizers = {0}
    for generator in GENERATORS:
        stabilizers |= {word ^ generator for word in stabilizers}
    normalizer = {word for word in range(4**5) if syndrome(word) == 0}
    assert len(stabilizers) == 16 and len(normalizer) == 64
    assert stabilizers <= normalizer
    assert min(support(word).bit_count() for word in stabilizers - {0}) == 4
    assert min(support(word).bit_count() for word in normalizer - stabilizers) == 3
    assert {word for word in normalizer if logical_action(word) == (0, 0)} == stabilizers
    assert LOGICAL_X in normalizer and LOGICAL_Z in normalizer
    assert symplectic(LOGICAL_X, LOGICAL_Z) == 1

    forms = {}
    for i, j in PAIRS:
        mask = (1 << i) | (1 << j)
        table = {syndrome(word): logical_action(word) for word in range(4**5)
                 if not support(word) & ~mask}
        assert set(table) == set(range(16))
        rows = tuple(sum(table[1 << bit][axis] << bit for bit in range(4))
                     for axis in range(2))
        assert all(tuple(parity(row & s) for row in rows) == table[s] for s in table)
        forms[i, j] = rows
    return stabilizers, forms


def compile_node(forms):
    """Compute two classical exponents, apply their Paulis, then reuse the slots."""
    gates = []

    def set_xor(target, sources):
        gates.append(("reset", target))
        for source in sources:
            gates.append(("cx", source, target))

    def correction(row, control, axis):
        set_xor("parity", [wire for bit, wire in enumerate(SYNDROME_BITS) if row >> bit & 1])
        gates.append(("ccx", control, "parity", ("first_sum", "last_sum")[axis]))

    set_xor("first_sum", ())
    set_xor("last_sum", ())
    singleton = [forms[next(pair for pair in PAIRS if i in pair)] for i in SITES]
    for i in SITES:
        for axis in range(2):
            correction(singleton[i][axis], MASK_BITS[i], axis)
    for i, j in PAIRS:
        gates.append(("reset", "pair"))
        gates.append(("ccx", MASK_BITS[i], MASK_BITS[j], "pair"))
        for axis in range(2):
            row = forms[i, j][axis] ^ singleton[i][axis] ^ singleton[j][axis]
            correction(row, "pair", axis)

    # The only corrections on the unknown data are Clifford gates. The
    # preceding CCX inputs, including their targets, were all classical.
    gates.append(("cx", "first_sum", "data_x"))
    gates.append(("cz", "last_sum", "data_z"))

    def majority(a, b, c, target):
        set_xor("left_xor", (a, b))
        set_xor("right_xor", (a, c))
        set_xor(target, (a,))
        gates.append(("ccx", "left_xor", "right_xor", target))

    a, b, c, d, e = MASK_BITS
    set_xor("first_sum", (a, b, c))
    majority(a, b, c, "first_carry")
    set_xor("last_sum", ("first_sum", d, e))
    majority("first_sum", d, e, "second_carry")
    majority("first_carry", "second_carry", "last_sum", "parent_flag")
    return gates


def simulate(gates, mask, s):
    state = {name: (mask >> i) & 1 for i, name in enumerate(MASK_BITS)}
    state.update({name: (s >> i) & 1 for i, name in enumerate(SYNDROME_BITS)})
    state.update(data_x=0, data_z=0)
    for op, *wires in gates:
        target = wires[-1]
        if op == "reset":
            state[target] = 0
        elif op in ("cx", "cz"):
            # CZ on data toggles its Pauli Z exponent in this simulation.
            state[target] ^= state[wires[0]]
        else:
            assert op == "ccx" and target not in ("data_x", "data_z")
            state[target] ^= state[wires[0]] & state[wires[1]]
    return (state["data_x"], state["data_z"]), state["parent_flag"]


def check_node(stabilizers, forms, gates):
    singleton = [forms[next(pair for pair in PAIRS if i in pair)] for i in SITES]
    direct = modulo_stabilizer = 0
    for mask in range(32):
        bad = mask.bit_count() >= 3
        active = [i for i in SITES if mask >> i & 1]
        outputs = {}
        for s in range(16):
            output, flag = simulate(gates, mask, s)
            assert bool(flag) == bad
            for axis in range(2):
                form = 0
                for i in active:
                    form ^= singleton[i][axis]
                for i, j in combinations(active, 2):
                    form ^= forms[i, j][axis] ^ singleton[i][axis] ^ singleton[j][axis]
                assert output[axis] == parity(form & s)
            outputs[s] = output
        if not bad:
            supported = {word for word in range(4**5) if not support(word) & ~mask}
            equivalent = {word ^ stab for word in supported for stab in stabilizers}
            for word in range(4**5):
                if word in equivalent:
                    assert outputs[syndrome(word)] == logical_action(word)
                    modulo_stabilizer += 1
            direct += len(supported)
    assert direct == 181 and modulo_stabilizer == 16 * direct
    return {
        "pair_syndrome_entries": len(forms) * 16,
        "pauli_words_in_full_enumeration": 4**5,
        "mask_syndrome_inputs_simulated": 32 * 16,
        "good_mask_supported_paulis": direct,
        "good_mask_paulis_up_to_stabilizer": modulo_stabilizer,
        "pair_forms_X_Z_hex_by_lexicographic_pair": [
            [format(row, "x") for row in forms[pair]] for pair in PAIRS
        ],
    }


def check_unpack(loss):
    """Check all four dual-rail matrix units, including the two coherences."""
    def unpack(bits):
        first, second = bits
        return first, 1 ^ first ^ second

    for x in range(2):
        for y in range(2):
            ket, bra = (x, 1 ^ x), (y, 1 ^ y)
            actual = {(unpack(ket), unpack(bra)): 1 - loss}
            for rail in range(2):
                if ket[rail] and bra[rail]:
                    vacuum = unpack((0, 0))
                    actual[vacuum, vacuum] = loss
            expected = {((x, 0), (y, 0)): 1 - loss}
            if x == y:
                expected[((0, 1), (0, 1))] = loss
            assert actual == expected
    return 4


def failure_probability(children):
    """The disjoint child flags are independent even for an entangled payload."""
    assert len(children) == 5
    masses = [Fraction(1)]
    for p in children:
        updated = [Fraction(0)] * (len(masses) + 1)
        for k, mass in enumerate(masses):
            updated[k] += mass * (1 - p)
            updated[k + 1] += mass * p
        masses = updated
    assert sum(masses) == 1
    tail = sum(masses[3:])
    by_mask = sum(prod(p if flag else 1 - p for p, flag in zip(children, mask))
                  for mask in product(range(2), repeat=5) if sum(mask) >= 3)
    assert tail == by_mask
    if len(set(children)) == 1:
        p = children[0]
        assert tail == sum(comb(5, k) * p**k * (1 - p)**(5 - k) for k in range(3, 6))
        assert tail == 10 * p**3 - 15 * p**4 + 6 * p**5
    return tail


def node_resources(gates):
    counts = Counter(gate[0] for gate in gates)
    data = {"data_x", "data_z"}
    seen = {wire for gate in gates for wire in gate[1:]}
    work = seen - set(MASK_BITS) - set(SYNDROME_BITS) - data
    assert work | {"syndrome_dephaser"} == WORK
    # Both data targets address the same qubit. The five input data/flag
    # pairs already provide all syndrome wires and a recycled parent slot.
    assert counts["ccx"] == 43
    for op, *wires in gates:
        if op == "ccx":
            assert not data.intersection(wires)
    # Reuse the finite 8-input certificate for the four-T relative-phase CCX.
    # Its phases have no effect on a jointly classical register even if that
    # register is correlated with the reference and the unknown data qubit.
    check_clean_and()
    return {"classical_CCX_per_node": counts["ccx"], "four_T_CCX_basis_inputs": 8,
            "reused_scratch_slots": len(WORK)}


def summarize_tree(tree, loss):
    if tree is None:
        return 1, 0, loss
    children = [summarize_tree(child, loss) for child in tree]
    return (sum(leaves for leaves, _, _ in children),
            1 + sum(nodes for _, nodes, _ in children),
            failure_probability(tuple(p for _, _, p in children)))


def tree_certificate(tree, node, target):
    leaves, nodes, probability = summarize_tree(tree, Fraction(1, 8))
    assert leaves == 4 * nodes + 1
    waits = 10**6
    union = waits * probability
    assert union < Fraction(target) < Fraction(1, 10)
    gates = nodes * node["classical_CCX_per_node"]
    width = 2 * leaves + node["reused_scratch_slots"]
    return {
        "quantum_excitations": leaves, "five_qubit_nodes": nodes, "rail_sites": 2 * leaves,
        "peak_live_qubits_upper": width, "T_or_T_dagger_per_internal_gap_upper": 4 * gates,
        "seven_T_CCX_fallback_per_internal_gap": 7 * gates, "waits": waits,
        "root_failure_exact": str(probability), "union_bound_exact": str(union),
        "union_bound_less_than": target,
    }


def check_trees(node):
    leaf = None
    group_a = (leaf,) * 5
    group_b = (leaf, leaf, group_a, group_a, group_a)
    group_25 = (group_a,) * 5
    asymmetric = tree_certificate((group_a,) + (group_b,) * 4, node, "0.082790")
    balanced = tree_certificate((group_25,) * 5, node, "6.581e-7")
    for family, expected in ((asymmetric, (73, 18, 156, 3096)),
                             (balanced, (125, 31, 260, 5332))):
        assert tuple(family[key] for key in ("quantum_excitations", "five_qubit_nodes",
                     "peak_live_qubits_upper", "T_or_T_dagger_per_internal_gap_upper")) == expected
    asymmetric_bound = Fraction(asymmetric["union_bound_exact"])
    balanced_bound = Fraction(balanced["union_bound_exact"])
    assert Fraction("0.0827890752033") < asymmetric_bound < Fraction("0.0827890752034")
    assert Fraction("6.58032281074e-7") < balanced_bound < Fraction("6.58032281075e-7")
    flags = {name: str(summarize_tree(tree, Fraction(1, 8))[2])
             for name, tree in (("A_5_leaves", group_a), ("B_17_leaves", group_b),
                                ("balanced_25_leaves", group_25))}
    return {"intermediate_flag_probabilities": flags, "asymmetric_73_leaves": asymmetric,
            "balanced_125_leaves": balanced}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate assertions execute.")
    stabilizers, forms = pair_decoders()
    gates = compile_node(forms)
    node = node_resources(gates)
    result = {"dual_rail_matrix_units": check_unpack(Fraction(1, 8)),
              "five_qubit_node": check_node(stabilizers, forms, gates),
              "node_resources": node, "trees": check_trees(node)}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
