"""Replay the small Sidon-window and dyadic-phase instances without dependencies."""

from fractions import Fraction
from itertools import combinations

from intersection import Table


CAP = Fraction(68, 25)
CUTOFF = 127
OLD = ((32, 64, 3, 4), (64, 128, 5, 8))
FUTURE = {9: (13, 16), 10: (23, 32), 11: (31, 32)}
PACKING = (
    (0, 2), (1, 1),
    (2, 8), (2, 11), (2, 12), (2, 13), (2, 14), (2, 17), (2, 20),
    (2, 24), (2, 25), (2, 26), (2, 27), (2, 28), (2, 29), (2, 31),
    (3, 0), (4, 0), (5, 0), (6, 0), (7, 1), (8, 1), (9, 0), (10, 1), (11, 0),
)


def scalar_certificate(table, result, accepts):
    assert result.support == 0 and result.witness is None
    labels = tuple(row.label for row in result.core)
    for assignment in table.assignments:
        assert not all(accepts(assignment, label) for label in labels)
    for i, witness in enumerate(result.deletion_witnesses):
        assert witness in table.assignments
        assert not accepts(witness, labels[i])
        assert all(accepts(witness, label) for k, label in enumerate(labels) if k != i)


def positive_differences(points):
    return tuple(b - a for a, b in combinations(sorted(points), 2))


def sidon(points):
    diffs = positive_differences(points)
    return len(points) == len(set(points)) and len(diffs) == len(set(diffs))


def c_fixture(label, old, centers, edge_count, feasible_count, right_profile):
    colors = (-1, 0, 1)
    width, modulus = 1, 5
    assert sidon(old) and sidon(centers)
    assert len({x % modulus for x in old}) == len({x % modulus for x in centers}) == 1
    assert modulus > 4 * width
    separation = centers[0] - width - max(old)
    assert separation > max(max(old) - min(old), max(centers) - min(centers) + 2 * width)

    old_lags = set(positive_differences(old))
    edges = tuple(
        ("edge", i, j)
        for i, j in combinations(range(len(centers)), 2)
        if centers[j] - centers[i] in old_lags
    )
    assert len(edges) == edge_count
    table = Table([(None, *colors)] * len(centers))

    def new_points(assignment):
        return tuple(c + a for c, a in zip(centers, assignment) if a is not None)

    def accepts(assignment, row):
        kind, i, j = row
        if kind == "edge":
            return assignment[i] is None or assignment[j] is None or assignment[i] != assignment[j]
        assert kind == "cut"
        return sum(x <= i for x in new_points(assignment)) >= j

    def encode(row):
        return table.restrict(row, lambda assignment: accepts(assignment, row))

    geometry = tuple(map(encode, edges))
    good_bits = table.intersect(geometry)
    assert good_bits.bit_count() == feasible_count
    good = []
    for k, assignment in enumerate(table.assignments):
        points = new_points(assignment)
        valid = bool(good_bits & (1 << k))
        assert valid == sidon(old + points), (assignment, points)
        if valid:
            good.append(points)

    def quotas(cutoffs):
        return tuple(("cut", y, max(sum(x <= y for x in points) for points in good))
                     for y in cutoffs)

    rights = quotas(tuple(c + width for c in centers))
    assert tuple(row[2] for row in rights) == right_profile
    right = table.solve(geometry + tuple(map(encode, rights)))
    assert right.witness is not None
    assert sidon(old + new_points(right.witness))
    assert all(accepts(right.witness, row) for row in rights)

    actual = quotas((old[-1],) + tuple(c + color for c in centers for color in colors))
    actual_rows = geometry + tuple(map(encode, actual))
    blocked = table.solve(actual_rows)
    scalar_certificate(table, blocked, accepts)
    assert all(table.intersect(pair) for pair in combinations(actual_rows, 2))
    assert len(blocked.core) == 3
    expected_core = (("edge", 0, 1), ("cut", centers[0] - 1, 1), ("cut", centers[1] - 1, 2))
    assert tuple(row.label for row in blocked.core) == expected_core
    print(f"C {label}: {len(table.assignments)} assignments, {feasible_count} Sidon, {edge_count} edges")
    print(f"  all right-edge maxima {right_profile} attained by {right.witness}")
    print("  actual-cutoff conflict and witnesses when its indicated row is dropped:")
    for row, witness in zip(blocked.core, blocked.deletion_witnesses):
        print(f"    {row.label} -> {witness}")


def replay_c():
    old = (1, 6, 21, 51)
    c_fixture("whole copy", old, tuple(a + 200 for a in old),
              6, 73, (1, 2, 3, 3))

    p, q, stretch, modulus = 7, 4, 2, 5
    old_stop = 2 * stretch * modulus * p**2 + modulus * p

    def template(stretch_factor):
        return tuple(
            2 * p * (stretch_factor * q * (i // q) + i % q) + i * i % p
            for i in range(p)
        )

    old_marks = tuple(1 + modulus * a for a in template(stretch))
    centers = tuple(4 * old_stop + modulus * a for a in template(stretch + 1))
    c_fixture("partial reuse", old_marks, centers, 10, 2209, (1, 2, 3, 3, 4, 5, 6))


def period_mask(prime, width):
    return frozenset(
        x + prime * b + width * (x * x % prime)
        for x in range(1, prime)
        for b in range(width // prime)
    )


def old_points(assignment):
    points = []
    for (lo, hi, p, w), phase in zip(OLD, assignment):
        mask = period_mask(p, w)
        points.extend(a for a in range(lo, hi) if (a - phase) % (p * w) in mask)
    return tuple(points)


def peak_numerator(points, modulus, mask):
    """Test every distinct prefix through CUTOFF, including the empty prefix."""
    counts = {}
    peak, most_hits = 0, 0
    for seen, a in enumerate(points, 1):
        assert a <= CUTOFF
        for residue in mask:
            z = (a + residue) % modulus
            counts[z] = counts.get(z, 0) + 1
            most_hits = max(most_hits, counts[z])
        least_hits = 0 if len(counts) < modulus else min(counts.values())
        center = seen * len(mask)
        peak = max(peak, modulus * most_hits - center, center - modulus * least_hits)
    return peak


def signed_a_row(points, modulus, mask, cutoff, z, sign):
    truncated = tuple(a for a in points if a <= cutoff)
    hits = sum((z - a) % modulus in mask for a in truncated)
    return sign * (modulus * hits - len(truncated) * len(mask))


def exceeds(numerator, denominator, cap=CAP):
    return numerator * cap.denominator > denominator * cap.numerator


def positive_row_masks(table, supports, masks):
    """Return all violated atomic rows in this A66 fixture at its fixed cap."""
    rows = {}
    for i, assignment in enumerate(table.assignments):
        points = supports[assignment]
        for stage, (modulus, mask) in masks.items():
            counts, large_hits = {}, set()
            for seen, a in enumerate(points, 1):
                upper = points[seen] if seen < len(points) else CUTOFF + 1
                base = seen * len(mask)
                # A negative score cannot exceed CAP in these particular fixtures.
                assert not exceeds(base, modulus)
                for residue in mask:
                    z = (a + residue) % modulus
                    counts[z] = counts.get(z, 0) + 1
                    if counts[z] >= 3:
                        large_hits.add(z)
                for z in sorted(large_hits):
                    if exceeds(modulus * counts[z] - base, modulus):
                        for h in range(a, upper):
                            row = ("row", stage, h, z, 1)
                            rows[row] = rows.get(row, 0) | (1 << i)
    return rows


def check_packing_dense(supports, masks):
    """Recheck the lower certificate without the sparse row generator or bitsets."""
    seen = {}
    checked = 0
    assert len(PACKING) == len(set(PACKING))
    for assignment in PACKING:
        points = set(supports[assignment])
        for j, (modulus, mask) in masks.items():
            counts = [0] * modulus
            center = 0
            threshold = modulus * CAP.numerator
            for h in range(CUTOFF + 1):
                if h in points:
                    center += len(mask)
                    counts = [count + ((z - h) % modulus in mask)
                              for z, count in enumerate(counts)]
                for z, count in enumerate(counts):
                    a = modulus * count - center
                    if CAP.denominator * abs(a) > threshold:
                        key = (j, h, z, 1 if a > 0 else -1)
                        assert key not in seen, (key, assignment, seen.get(key))
                        seen[key] = assignment
                checked += modulus
    return checked


def choose_cover(full, bad_rows):
    """Greedy selection. Exact coverage is subsequently rechecked on the full table."""
    remaining, selected = full, []
    while remaining:
        row = max(bad_rows, key=lambda label: (bad_rows[label] & remaining).bit_count())
        assert bad_rows[row] & remaining
        selected.append(row)
        remaining &= ~bad_rows[row]
    return selected


def replay_a():
    table = Table([range(p * w) for _, _, p, w in OLD])
    supports = {pair: old_points(pair) for pair in table.assignments}
    masks = {j: (p * w, period_mask(p, w)) for j, (p, w) in FUTURE.items()}
    for j, (modulus, mask) in masks.items():
        assert CUTOFF <= 2**j - modulus and mask
    scores = {
        pair: {
            j: Fraction(peak_numerator(points, modulus, mask), modulus)
            for j, (modulus, mask) in masks.items()
        }
        for pair, points in supports.items()
    }

    def accepts(assignment, label):
        if label[0] == "stage":
            return scores[assignment][label[1]] <= CAP
        _, j, h, z, sign = label
        modulus, mask = masks[j]
        return not exceeds(signed_a_row(supports[assignment], modulus, mask, h, z, sign), modulus)

    def encode(label):
        return table.restrict(label, lambda a: accepts(a, label))

    stages = tuple(masks)
    stage_rows = tuple(encode(("stage", j)) for j in stages)
    blocked = table.solve(stage_rows)
    scalar_certificate(table, blocked, accepts)
    assert len(blocked.core) == 3

    print(f"A66: {len(table.assignments)} histories, common cap {CAP}")
    for count in (1, 2, 3):
        for group in combinations(stages, count):
            value, arg = min(
                (max(scores[a][j] for j in group), a) for a in table.assignments
            )
            print(f"  stages {group}: optimum {value}, an attaining history {arg}")
            assert (value <= CAP) == (count < 3)
    assert value == Fraction(1005, 368) and arg == (2, 12)
    for row, witness in zip(blocked.core, blocked.deletion_witnesses):
        print(f"  dropping {row.label} permits {witness}")

    early = tuple(("row", 9, h, (h + 154) % 208, 1) for h in range(45, 56))
    exactly = table.solve(tuple(map(encode, early))).support
    assert exactly == table.restrict("t5=2", lambda a: a[0] == 2).allowed
    small = Table([(2,), range(40)])
    bad_rows = positive_row_masks(small, supports, masks)
    picked = choose_cover(small.full, bad_rows)
    for row in picked:
        assert small.restrict(row, lambda a: not accepts(a, row)).allowed == bad_rows[row]
    atoms = table.solve(tuple(map(encode, (*early, *picked))))
    scalar_certificate(table, atoms, accepts)
    print(f"  {len(bad_rows)} distinct row labels among survivors, {len(picked)} greedy rows")
    print(f"  atomic core with {len(atoms.core)} signed rows and deletion witnesses:")
    for row, witness in zip(atoms.core, atoms.deletion_witnesses):
        print(f"    {row.label[1:]} -> {witness}")

    all_bad = positive_row_masks(table, supports, masks)
    packing_bits = table.restrict("packing", set(PACKING).__contains__).allowed
    assert packing_bits.bit_count() == len(PACKING) == len(atoms.core) == 25
    assert len(all_bad) == 9908
    assert all((mask & packing_bits).bit_count() <= 1 for mask in all_bad.values())
    print(f"  exactly {len(atoms.core)} atomic rows required; {len(all_bad)} active row labels")
    print(f"  packing of old histories: {PACKING}")
    print(f"  dense validation: {check_packing_dense(supports, masks)} history/cutoff/residue triples")


def verify_engine_boundaries():
    unit = Table([])
    assert unit.solve([]).witness == ()
    empty = Table([[]])
    assert empty.solve([]).witness is None and not empty.solve([]).core
    binary = Table([[0, 1]])
    restriction = binary.restrict("zero", lambda a: a[0] == 0)
    assert binary.solve((restriction, restriction)).witness == (0,)
    assert not exceeds(68, 25) and exceeds(69, 25)


if __name__ == "__main__":
    verify_engine_boundaries()
    replay_c()
    replay_a()
