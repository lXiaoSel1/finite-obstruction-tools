"""Integer replay of the two-table prefix obstruction in result.md."""

from collections import Counter
from itertools import combinations, product


OLD = (1, 2)
POOLS = ({2, 3}, {3, 4})
MODULI = (2, 2)
WEIGHT = {2: 1, 3: 2, 4: 2, 5: 1}
QUOTA = {9: 2, 12: 3}


def positive_lags(marks):
    return tuple(b - a for a, b in combinations(sorted(marks), 2))


def is_sidon(marks):
    lags = positive_lags(marks)
    return len(set(marks)) == len(marks) and len(set(lags)) == len(lags)


def use_counts(old, new):
    return Counter(positive_lags(new) + tuple(x - b for x in new for b in old))


def residue(differences, pools, moduli):
    counts = Counter(differences)
    return tuple(sum(counts[d] for d in pool) % modulus for pool, modulus in zip(pools, moduli))


def add_signature(first, second, moduli):
    return tuple((a + b) % m for a, b, m in zip(first, second, moduli))


def label_maxima(available, pools, moduli, weight):
    table = {(0,) * len(pools): 0}
    for d in sorted(available):
        following = dict(table)
        contribution = residue((d,), pools, moduli)
        for phase, price in table.items():
            key = add_signature(phase, contribution, moduli)
            candidate = price + weight.get(d, 0)
            following[key] = max(candidate, following.get(key, candidate))
        table = following
    return table


def prefix_minima(old, cutoff, end, horizon, quotas, pools, moduli, weight):
    if quotas.get(cutoff, 0) > 0:
        return {}, 0
    old_lags = set(positive_lags(old))
    mask_limit = (1 << horizon) - 1
    mask = sum(1 << (cutoff - a) for a in old if cutoff - a < horizon)
    states = {(mask, 0, (0,) * len(pools)): 0}
    # Trimming to the maximum quota is valid for testing Sidon existence.
    target = max(quotas.values(), default=0)
    for x in range(cutoff + 1, end + 1):
        following = {}
        new_possible = all(x - b not in old_lags for b in old)
        for (mask, count, phase), price in states.items():
            visible = tuple(d for d in range(1, horizon + 1) if mask >> (d - 1) & 1)
            for take in (0, 1):
                if take and (not new_possible or count == target or old_lags.intersection(visible)):
                    continue
                if count + take < quotas.get(x, 0):
                    continue
                new_phase = add_signature(phase, residue(visible, pools, moduli), moduli) if take else phase
                key = (((mask << 1) | take) & mask_limit, count + take, new_phase)
                new_price = price + (sum(weight.get(d, 0) for d in visible) if take else 0)
                following[key] = min(new_price, following.get(key, new_price))
        states = following
    minima = {}
    for (_, count, phase), price in states.items():
        if count == target:
            minima[phase] = min(price, minima.get(phase, price))
    return minima, len(states)


def check_profile():
    shaped = [s for s in combinations(range(4, 13), 3) if s[1] <= 9]
    assert len(shaped) == 65 and not any(is_sidon(OLD + s) for s in shaped)
    guarded = {s: use_counts(OLD, s) for s in shaped if use_counts(OLD, s)[1] == 0}
    assert len(guarded) == 30
    branches = tuple(product(range(2), repeat=2))
    bin_counts, first_prices = Counter(), {}
    for counts in guarded.values():
        phase = residue(counts.elements(), POOLS, MODULI)
        price = sum(WEIGHT.get(d, 0) * count for d, count in counts.items())
        bin_counts[phase] += 1
        first_prices[phase] = min(price, first_prices.get(phase, price))
    assert tuple(bin_counts[phase] for phase in branches) == (7, 9, 7, 7)
    assert tuple(first_prices[phase] for phase in branches) == (7, 5, 6, 5)

    binary_budgets = {}
    for size in range(5):
        for labels in combinations(WEIGHT, size):
            phase = residue(labels, POOLS, MODULI)
            price = sum(WEIGHT[d] for d in labels)
            binary_budgets[phase] = max(price, binary_budgets.get(phase, price))
    assert tuple(binary_budgets[phase] for phase in branches) == (6, 4, 5, 4)
    positional, states = prefix_minima(OLD, 2, 12, 5, QUOTA, POOLS, MODULI, WEIGHT)
    assert positional == first_prices
    assert label_maxima(WEIGHT, POOLS, MODULI, WEIGHT) == binary_budgets
    assert all(positional[phase] > binary_budgets[phase] for phase in branches)
    print("joint branches (residue, number of paths, min cost, max budget):",
          [(p, bin_counts[p], positional[p], binary_budgets[p]) for p in branches])
    print(f"{len(shaped)} shaped paths, {len(guarded)} after short old-lag guard, "
          f"{states} terminal scan states")

    average_mask = Counter((2, 3, 4, 5, 6, 7, 8, 10, 11))
    for pool, first, second in (
        (POOLS[0], (4, 8, 12), (7, 9, 12)),
        (POOLS[1], (4, 9, 12), (6, 8, 12)),
    ):
        assert guarded[first] + guarded[second] == Counter({d: 2 for d in average_mask})
        assert all(residue(v.elements(), (pool,), (2,)) == (0,)
                   for v in (guarded[first], guarded[second], average_mask))
    xor_pool = ({2, 4},)
    xor_minima, _ = prefix_minima(OLD, 2, 12, 5, QUOTA, xor_pool, (2,), WEIGHT)
    xor_budgets = label_maxima(WEIGHT, xor_pool, (2,), WEIGHT)
    assert xor_minima == {(0,): 5, (1,): 5}
    assert xor_budgets == {(0,): 6, (1,): 5}
    print(f"one-pool mixtures verified on all lags; XOR-only min {xor_minima} / budget {xor_budgets}")


def check_boundaries():
    assert is_sidon(OLD + (4, 9)) and is_sidon(OLD + (5, 10, 12))
    shorter = (6, 8)
    assert is_sidon(OLD + shorter)
    short_uses = use_counts(OLD, shorter)
    assert residue(short_uses.elements(), POOLS, MODULI) == (1, 1)
    assert sum(WEIGHT.get(d, 0) * v for d, v in short_uses.items()) == 4
    false_overlap_budget = sum(WEIGHT.values()) - sum(min(WEIGHT[d] for d in pool) for pool in POOLS)
    assert false_overlap_budget == 3 < 4
    relaxed, _ = prefix_minima(OLD, 2, 12, 5, {9: 2, 12: 2}, POOLS, MODULI, WEIGHT)
    assert relaxed[(1, 1)] <= 4
    witness = use_counts(OLD, (5, 7, 12))
    assert tuple(witness[d] for d in range(1, 6)) == (0, 1, 1, 1, 2)
    short_caps = label_maxima({2, 3, 4}, POOLS, MODULI, WEIGHT)
    below, _ = prefix_minima(OLD, 2, 12, 4, QUOTA, POOLS, MODULI, WEIGHT)
    assert below[(0, 0)] <= short_caps[(0, 0)]
    print("actual Sidon short witness (6,8) has branch (1,1) and cost 4; "
          "independent deductions would give 3")
    print(f"horizon-four (0,0) minimum {below[(0, 0)]} / budget {short_caps[(0, 0)]}")

    empty_label_branch = label_maxima({2}, ({2},), (3,), {2: 1})
    assert empty_label_branch == {(0,): 0, (1,): 1}
    example = use_counts(OLD, (4, 6, 9))
    assert example[1] == 0 and residue(example.elements(), ({2},), (3,)) == (2,)
    assert prefix_minima(OLD, 2, 2, 0, {}, (), (), {}) == ({(): 0}, 1)
    assert prefix_minima(OLD, 2, 2, 0, {2: 1}, (), (), {}) == ({}, 0)
    assert label_maxima(set(), (set(),), (2,), {}) == {(0,): 0}
    print("unrealizable label residue, empty pool, empty horizon and root quota verified")


if __name__ == "__main__":
    check_profile()
    check_boundaries()
