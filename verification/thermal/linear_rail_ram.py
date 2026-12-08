"""Verify a finite erasure-only product memory, its read/write operations and sampling."""

from collections import Counter
from functools import lru_cache
from itertools import product
import json
from math import comb


SIDE = 3
ROWS = tuple(tuple(SIDE * row + col for col in range(SIDE)) for row in range(SIDE))
COLS = tuple(zip(*ROWS))
INFO = (0, 1, 3, 4)
UNKNOWN, ZERO, ONE = 0, 1, 2


def encode(message):
    """Systematic [3,2] even-parity code in each row and column."""
    a, b, c, d = message
    bits = (a, b, a ^ b, c, d, c ^ d, a ^ c, b ^ d, a ^ b ^ c ^ d)
    return tuple(1 << value for value in bits)


def peel_line(cells, line):
    missing = [pos for pos in line if cells[pos] == UNKNOWN]
    if len(missing) == 1:
        parity = sum(cells[pos] == ONE for pos in line) % 2
        cells[missing[0]] = 1 << parity


def maintain_once(record):
    cells = list(record)
    for line in ROWS + COLS:
        peel_line(cells, line)
    return tuple(cells)


def stabilize(record):
    while True:
        after = maintain_once(record)
        if after == record:
            return after
        record = after


def swap_rails(cell):
    return ((cell & 1) << 1) | ((cell & 2) >> 1)


def test_native_flags():
    cases = 0
    for sent in (UNKNOWN, ZERO, ONE):
        for survival in product((0, 1), repeat=3):
            seen = [sent if alive else UNKNOWN for alive in survival]
            certificate = seen[0] | seen[1] | seen[2]
            assert certificate == (sent if any(survival) else UNKNOWN)
            assert swap_rails(certificate) == (
                swap_rails(sent) if any(survival) else UNKNOWN
            )
            cases += 1
    return cases


def test_records():
    messages = tuple(product((0, 1), repeat=4))
    words = {msg: encode(msg) for msg in messages}
    certified_reads = total_reads = guaranteed_reads = writes = states = 0
    solved_by_weight = Counter()
    for mask in range(1 << 9):
        def restrict(word):
            return tuple(UNKNOWN if mask >> i & 1 else value
                         for i, value in enumerate(word))

        for msg, word in words.items():
            state = restrict(word)
            fixed = stabilize(state)
            compatible = [candidate for candidate in words.values()
                          if restrict(candidate) == state]
            # Independent oracle by exhaustive completion, with no peeling.
            forced = tuple(next(iter(vals)) if len(vals) == 1 else UNKNOWN
                           for vals in map(set, zip(*compatible)))
            assert fixed == forced
            if msg == messages[0] and UNKNOWN not in fixed:
                solved_by_weight[mask.bit_count()] += 1
            for bit, pos in enumerate(INFO):
                toggled = tuple(value ^ (i == bit) for i, value in enumerate(msg))
                gen = encode(tuple(int(i == bit) for i in range(4)))
                got = tuple(swap_rails(value) if flag == ONE else value
                            for value, flag in zip(state, gen))
                assert got == restrict(words[toggled])
                assert got[pos] == (UNKNOWN if state[pos] == UNKNOWN
                                    else swap_rails(state[pos]))
                writes += 1
            states += 1

            # A row-sampling trial with no buffer loss is determined by the
            # distinct sampled rows. Exhaust those subsets, including empty.
            for sampled in range(1 << SIDE):
                partial = [UNKNOWN] * 9
                for row, line in enumerate(ROWS):
                    if sampled >> row & 1:
                        for idx in line:
                            partial[idx] = state[idx]
                        peel_line(partial, line)
                for col in COLS:
                    known_enough = sum(partial[idx] == UNKNOWN for idx in col) <= 1
                    peel_line(partial, col)
                    for idx in col:
                        answer = partial[idx]
                        assert answer == UNKNOWN or answer == forced[idx]
                        if known_enough:
                            assert answer != UNKNOWN
                            guaranteed_reads += 1
                        certified_reads += answer != UNKNOWN
                        total_reads += 1
    # With <=3 erased cells every word is determined. The 4-erasure
    # stopping sets are exactly the nine 2-by-2 rectangles.
    for weight in range(4):
        assert solved_by_weight[weight] == comb(9, weight)
    assert comb(9, 4) - solved_by_weight[4] == 9
    return states, writes, total_reads, certified_reads, guaranteed_reads, solved_by_weight


def test_stopped_sampling(ticks=6):
    """Worst adaptive row adversary with at most one unusable row per tick."""
    @lru_cache(None)
    def failing_paths(known, left):
        if known.bit_count() >= 2:
            return 0
        if left == 0:
            return 1
        # Choice of the bad row precedes the independent uniform row draw.
        return max(sum(failing_paths(known if row == bad else known | (1 << row),
                                     left - 1) for row in range(3))
                   for bad in range(-1, 3))

    paths = failing_paths(0, ticks)
    total = 3 ** ticks
    # While active, a new row arrives with probability >= 1/3. Compare
    # failure to the integer numerator for fewer than two binomial hits.
    upper = 2 ** ticks + ticks * 2 ** (ticks - 1)
    assert paths == 2 ** (ticks + 1) - 1
    assert paths <= upper
    return paths, total, upper


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate assertions execute.")
    states, writes, reads, certified, guaranteed, by_weight = test_records()
    ticks = 6
    paths, total, upper = test_stopped_sampling(ticks)
    result = {
        "native_replicated_rail_cases": test_native_flags(),
        "product_memory": {
            "side": SIDE,
            "word_mask_pairs": states,
            "systematic_toggles_checked": writes,
            "fully_recovered_masks_by_erasure_weight": [by_weight[j] for j in range(10)],
            "sampled_cell_reads": reads,
            "certified_cell_reads": certified,
            "cell_reads_with_column_guarantee": guaranteed,
        },
        "adaptive_row_sampling": {
            "ticks": ticks,
            "equally_likely_paths": total,
            "worst_case_failed_paths": paths,
            "binomial_upper_bound_on_failed_paths": upper,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
