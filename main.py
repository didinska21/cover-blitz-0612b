"""Blitz cover solver: exact minimum subset count, least CPU.

Approach: bitmask instances, dominance pruning, elements renumbered
rarest-first, packing lower bound, two greedy upper bounds, then an
iterative-deepening decision search whose last levels (2 and 3 subsets)
are specialised loops with their own packing prune.
"""
import os
import sys

sys.setrecursionlimit(10000)


def minimum_cover(universe_size, raw_masks):
    if universe_size == 0:
        return 0
    full = (1 << universe_size) - 1
    seen = set()
    masks = []
    for mask in raw_masks:
        mask &= full
        if mask and mask not in seen:
            seen.add(mask)
            masks.append(mask)
    covered = 0
    for mask in masks:
        covered |= mask
    if covered != full:
        return -1

    masks.sort(key=int.bit_count, reverse=True)
    widest = masks[0].bit_count()
    if masks[-1].bit_count() != widest:
        kept = []
        for mask in masks:
            for other in kept:
                if mask & ~other == 0:
                    break
            else:
                kept.append(mask)
        masks = kept

    # Renumber so the rarest element is bit 0: branching always picks
    # the lowest uncovered bit, which then has the fewest candidates.
    degree0 = [0] * universe_size
    for mask in masks:
        rest = mask
        while rest:
            bit = rest & -rest
            degree0[bit.bit_length() - 1] += 1
            rest ^= bit
    order = sorted(range(universe_size), key=lambda e: degree0[e])
    inverse = [0] * universe_size
    for new_index, old_index in enumerate(order):
        inverse[old_index] = new_index
    renumbered = []
    for mask in masks:
        new_mask = 0
        rest = mask
        while rest:
            bit = rest & -rest
            new_mask |= 1 << inverse[bit.bit_length() - 1]
            rest ^= bit
        renumbered.append(new_mask)
    masks = renumbered
    degree = [degree0[order[i]] for i in range(universe_size)]

    by_element = [[] for _ in range(universe_size)]
    for mask in masks:
        rest = mask
        while rest:
            bit = rest & -rest
            by_element[bit.bit_length() - 1].append(mask)
            rest ^= bit
    conflict = [0] * universe_size
    for element in range(universe_size):
        union = 0
        for mask in by_element[element]:
            union |= mask
        conflict[element] = union
    pack_order = [
        (1 << e, conflict[e])
        for e in sorted(range(universe_size), key=lambda e: conflict[e].bit_count())
    ]

    def packing_bound(uncovered, room):
        blocked = 0
        count = 0
        for bit, conf in pack_order:
            if uncovered & bit and not blocked & bit:
                count += 1
                if count > room:
                    return count
                blocked |= conf
        return count

    def packing_index(uncovered, room):
        count = 0
        rest = uncovered
        while rest:
            element = (rest & -rest).bit_length() - 1
            count += 1
            if count > room:
                return count
            rest &= ~conflict[element]
        return count

    lower = -(-universe_size // widest)
    pack_root = packing_bound(full, 10 ** 9)
    use_packing = pack_root > lower
    if pack_root > lower:
        lower = pack_root

    def greedy(branch_on_rarest):
        uncovered = full
        count = 0
        while uncovered:
            if branch_on_rarest:
                candidates = by_element[(uncovered & -uncovered).bit_length() - 1]
            else:
                candidates = masks
            best_mask = 0
            best_gain = -1
            for mask in candidates:
                gain = (mask & uncovered).bit_count()
                if gain > best_gain:
                    best_gain = gain
                    best_mask = mask
            uncovered &= ~best_mask
            count += 1
        return count

    upper = greedy(False)
    alternate = greedy(True)
    if alternate < upper:
        upper = alternate
    if lower >= upper:
        return upper

    def fits_in_two(uncovered):
        size = uncovered.bit_count()
        if size > 2 * widest:
            return False
        if use_packing and packing_index(uncovered, 2) > 2:
            return False
        element = (uncovered & -uncovered).bit_length() - 1
        min_gain = size - widest
        kept = []
        for mask in by_element[element]:
            if uncovered & ~mask == 0:
                return True
            gain = mask & uncovered
            if gain.bit_count() < min_gain:
                continue
            for other in kept:
                if gain & ~other == 0:
                    break
            else:
                kept.append(gain)
                rest = uncovered & ~gain
                second = (rest & -rest).bit_length() - 1
                for mask2 in by_element[second]:
                    if rest & ~mask2 == 0:
                        return True
        return False

    def fits_in_three(uncovered):
        size = uncovered.bit_count()
        if size > 3 * widest:
            return False
        if use_packing and packing_index(uncovered, 3) > 3:
            return False
        element = (uncovered & -uncovered).bit_length() - 1
        min_gain = size - 2 * widest
        kept = []
        for mask in by_element[element]:
            gain = mask & uncovered
            if gain.bit_count() < min_gain:
                continue
            for other in kept:
                if gain & ~other == 0:
                    break
            else:
                kept.append(gain)
                rest = uncovered & ~gain
                if not rest or fits_in_two(rest):
                    return True
        return False

    def search(uncovered, room):
        size = uncovered.bit_count()
        if size > room * widest:
            return False
        element = (uncovered & -uncovered).bit_length() - 1
        if degree[element] == 1:
            rest = uncovered & ~by_element[element][0]
            return fits_in_three(rest) if room == 4 else search(rest, room - 1)
        if use_packing and packing_bound(uncovered, room) > room:
            return False
        min_gain = size - (room - 1) * widest
        gains = [mask & uncovered for mask in by_element[element]]
        gains.sort(key=int.bit_count, reverse=True)
        kept = []
        for gain in gains:
            if gain.bit_count() < min_gain:
                break
            for other in kept:
                if gain & ~other == 0:
                    break
            else:
                kept.append(gain)
        if room == 4:
            for gain in kept:
                if fits_in_three(uncovered & ~gain):
                    return True
        else:
            for gain in kept:
                if search(uncovered & ~gain, room - 1):
                    return True
        return False

    target = lower
    while target < upper:
        if target == 1:
            element = (full & -full).bit_length() - 1
            feasible = any(full & ~mask == 0 for mask in by_element[element])
        elif target == 2:
            feasible = fits_in_two(full)
        elif target == 3:
            feasible = fits_in_three(full)
        else:
            feasible = search(full, target)
        if feasible:
            return target
        target += 1
    return upper


def solve_batch(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    total = numbers[0]
    index = 1
    answers = []
    for _ in range(total):
        universe_size = numbers[index]
        subset_count = numbers[index + 1]
        index += 2
        masks = []
        for _ in range(subset_count):
            size = numbers[index]
            index += 1
            mask = 0
            for position in range(index, index + size):
                mask |= 1 << numbers[position]
            index += size
            masks.append(mask)
        answers.append(str(minimum_cover(universe_size, masks)))
    return ("\n".join(answers) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(input_dir, name), "rb") as handle:
            data = handle.read()
        result = solve_batch(data)
        try:
            os.makedirs(output_dir, exist_ok=True)
        except OSError:
            pass
        with open(os.path.join(output_dir, name[:-3] + ".out"), "wb") as handle:
            handle.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
