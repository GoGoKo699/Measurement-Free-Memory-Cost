"""Verify physical CSS shortenings for a full flag lift and deferred frame addition."""
import json
from random import Random


def basis(words):
    """Independent rows of a binary matrix represented as bit masks."""
    pivots = {}
    for word in words:
        while word:
            col = word.bit_length() - 1
            if col not in pivots:
                pivots[col] = word
                break
            word ^= pivots[col]
    return list(pivots.values())


def short_dim(rows, outside):
    return len(rows) - len(basis(row & outside for row in rows))


def gf4_product(x, y):
    value = 0
    for _ in range(2):
        if y & 1:
            value ^= x
        y >>= 1
        x <<= 1
        if x & 4:
            x ^= 7
    return value


def eval_bit(position, degree, bit):
    value = 1 << bit
    for _ in range(degree):
        value = gf4_product(position, value)
    return value


def test_flag():
    d, blocks, bits = 3, 3, 2
    # Non-systematic middle flag: 0 <= <110> <= <110,011> <= F2^3.
    flag = [[], [0b110], [0b110, 0b011], [1, 2, 4]]
    n = blocks * d
    axes = d * 3 * bits
    all_phys = (1 << (n * axes)) - 1

    def local_word(j, port, degree, bit, outer_mask):
        physical = 0
        for block in range(blocks):
            if not ((outer_mask >> block) & 1):
                continue
            for site in range(d):
                pos = (block * d + site) * axes + (j * 3 + port) * bits
                physical |= eval_bit(site, degree, bit) << pos
        return physical

    low, high = [], []
    for j in range(d):
        for port in range(3):
            # The quotient alternates uniform lower RS coefficients and a top symbol.
            for degree in range(j):
                for bit in range(bits):
                    for block in range(blocks):
                        w = local_word(j, port, degree, bit, 1 << block)
                        low.append(w)
                        high.append(w)
            for bit in range(bits):
                low.extend(local_word(j, port, j, bit, row) for row in flag[port])
                high.extend(local_word(j, port, j, bit, row) for row in flag[port+1])
    low, high = basis(low), basis(high)
    assert len(basis(high + low)) == len(high)
    assert len(high) - len(low) == bits * n
    checked = 0
    for erasures in range(1 << n):
        group_mask = (1 << axes) - 1
        subset = sum(group_mask << (i * axes) for i in range(n) if (erasures >> i) & 1)
        kept = all_phys ^ subset
        logical_x = short_dim(high, kept) - short_dim(low, kept)
        # Orthogonal complement shortcut: dim(C^perp[E]) = |E|-rank(C restricted E).
        restricted_high = len(basis(row & subset for row in high))
        restricted_low = len(basis(row & subset for row in low))
        logical_z = restricted_high - restricted_low
        target = bits * erasures.bit_count()
        assert (logical_x, logical_z) == (target, target)
        checked += 1
    return {
        "erasure_masks_checked": checked,
        "lower_css_dimension": len(low),
        "upper_css_dimension": len(high),
        "logical_bits": len(high) - len(low),
        "one_excitation_groups": n,
        "binary_coordinates": n * axes,
        "unknown_bits_per_erased_group_per_axis": bits,
    }


def test_accumulator():
    # This tests additive frames with controlled nonzero residuals. The classical
    # toy update uses length-five repetition, not a quantum Tanner implementation.
    seed = 20261208
    histories, rounds = 80, 120
    rng = Random(seed)
    ordinary = rare = carried = 0
    for _ in range(histories):
        arrays = [[0] * 5 for _ in range(2)]
        total = [0, 0]
        rare_frame = [0, 0]
        for _ in range(rounds):
            record = [rng.randrange(2), rng.randrange(2)]
            total = [a ^ b for a, b in zip(total, record)]
            exceptional = rng.randrange(7) == 0
            if exceptional:
                rare += 1
                rare_frame = [a ^ b for a, b in zip(rare_frame, record)]
            else:
                ordinary += 1
            for j in range(2):
                if not exceptional:
                    arrays[j] = [x ^ record[j] for x in arrays[j]]
                # At most one fresh fault, hence at most two before the update.
                if rng.randrange(4):
                    arrays[j][rng.randrange(5)] ^= 1
                expected = total[j] ^ rare_frame[j]
                assert sum(x != expected for x in arrays[j]) <= 2
                # Repair one error if there are two. A single error may persist
                # until a later round, allowing the test to exercise a residual.
                v = int(sum(arrays[j]) >= 3)
                wrong = [k for k, x in enumerate(arrays[j]) if x != v]
                if len(wrong) == 2 or (len(wrong) == 1 and rng.randrange(2)):
                    arrays[j][wrong[0]] = v
                assert sum(x != expected for x in arrays[j]) <= 1
                carried += int(any(x != expected for x in arrays[j]))
        final = [int(sum(a) >= 3) ^ f for a, f in zip(arrays, rare_frame)]
        assert final == total
    assert ordinary + rare == histories * rounds
    assert carried > 0 and ordinary > 0 and rare > 0
    return {
        "histories_checked": histories,
        "rounds_per_history": rounds,
        "seed": seed,
        "ordinary_updates": ordinary,
        "exceptional_updates": rare,
        "axis_updates_retaining_a_nonzero_residual": carried,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate assertions execute.")
    result = {"full_flag": test_flag(), "repetition_frame_accumulator": test_accumulator()}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
