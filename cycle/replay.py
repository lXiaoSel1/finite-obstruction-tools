"""Replay the additive instances and a bounded exact scan."""

from collections import Counter
from functools import cache
from itertools import combinations

from cycle_tool import detect, incidence, peel, points_and_triples, verify_certificate


def private_pages(points, bases):
    points = set(points)
    assert set(bases) <= points
    separation = 4 * max(map(abs, points)) + 1
    pages = []
    for i, base in enumerate(bases):
        offset = separation * 5 ** i
        pages.append((base - offset, base, base + offset))
    extended = points | set().union(*map(set, pages))
    assert len(extended) == len(points) + 2 * len(pages)
    _, old = points_and_triples({"relation": "ap", "points": points})
    _, actual = points_and_triples({"relation": "ap", "points": extended}, independent=True)
    assert set(actual) == set(old) | set(pages)
    return sorted(extended), pages


def replay_instances():
    ap = {"relation": "ap", "points": [0, 1, 2, 3, 6]}
    document = detect(ap)
    assert document["certificate"]["payment"] == [2, 6]
    _, triples = points_and_triples(ap)
    assert triples == ((0, 1, 2), (0, 3, 6), (1, 2, 3))
    assert len(set(triples[0]) & set(triples[2])) == 2
    explicit = {"relation": "explicit", "points": ap["points"], "triples": triples}
    assert detect(explicit)["certificate"] == document["certificate"]
    points, pages = private_pages(ap["points"], [2, 2, 6])
    decorated = detect({"relation": "ap", "points": points})
    assert decorated["certificate"]["payment"] == [2, 6]
    print(f"repeated-label AP ring: points={ap['points']} pay=[2, 6]; {len(pages)} real pages retained")
    modified, _ = private_pages(ap["points"], [1])
    stale = {"instance": {"relation": "ap", "points": modified},
             "certificate": document["certificate"]}
    try:
        verify_certificate(stale)
    except ValueError as failure:
        assert "not exclusive" in str(failure)
    else:
        raise AssertionError("A nonprivate cyclic link was accepted.")
    restored = detect(stale["instance"])["certificate"]
    assert restored and 2 in restored["links"] and 1 not in restored["links"]
    print("degree-change replay: stale certificate rejected, alternate cyclic link verified")

    length = 5
    links = [2 * 10 ** i for i in range(length)]
    labels = [10 ** i + 10 ** ((i + 1) % length) for i in range(length)]
    base = {"relation": "ap", "points": links + labels}
    plain = detect(base)
    _, ring = points_and_triples(base, independent=True)
    assert len(ring) == length and len(plain["certificate"]["packing"]) == 2
    assert len(plain["certificate"]["payment"]) == 4
    attached, pages = private_pages(base["points"], base["points"])
    assert detect({"relation": "ap", "points": attached})["certificate"] is None
    for size in range(1, len(ring) + 1):
        for choice in combinations(ring, size):
            points = set().union(*choice)
            if len(points) != 3 * size:
                continue
            demand = [page for original, page in zip(base["points"], pages, strict=True)
                      if original in points]
            assert len(demand) == 3 * size and len(set().union(*demand)) == 3 * size * 3
    print("odd AP ring length 5; one attached page per point prevents every ring-supported certificate")

    integer_zero = {"relation": "integer-zero-sum", "points": [-110, -101, -11, 1, 10, 100]}
    certificate = detect(integer_zero)["certificate"]
    assert certificate and len(certificate["packing"]) == 1 and len(certificate["payment"]) == 2
    print(f"integer zero-sum ring: triples={certificate['ring']} pay={certificate['payment']}")

    fano = {"relation": "xor-zero-sum", "points": list(range(1, 8))}
    _, triples = points_and_triples(fano)
    support = set(fano["points"])
    assert len(triples) == 7 and all(len(rows) == 3 for rows in incidence(triples).values())
    assert detect(fano)["certificate"] is None
    assert all(set(a) & set(b) for a, b in combinations(triples, 2))
    assert all(any(set(pair).isdisjoint(t) for t in triples) for pair in combinations(support, 2))
    assert all(set(triples[0]) & set(t) for t in triples)
    print("binary zero-sum Fano instance: no D2 cycle, packing=1, transversal=3")


def exact_ap_table(span):
    def bits(mask):
        while mask:
            low = mask & -mask
            yield low.bit_length() - 1
            mask ^= low

    all_progressions = [sum(1 << x for x in (a, b, c))
                        for a, b, c in combinations(range(span + 1), 3) if a + c == 2 * b]

    @cache
    def progresses(mask):
        return tuple(t for t in all_progressions if t & mask == t)

    @cache
    def packing(mask):
        rows = progresses(mask)
        if not rows:
            return 0
        point = rows[0] & -rows[0]
        return max([packing(mask ^ point)] + [1 + packing(mask ^ t) for t in rows if t & point])

    @cache
    def cover(mask):
        rows = progresses(mask)
        if not rows:
            return 0
        return 1 + min(cover(mask ^ (1 << a)) for a in bits(rows[0]))

    counts = Counter()
    smallest_ring = None
    smallest_core = None
    largest_excess = None
    for mask in range(1 << (span + 1)):
        points = list(bits(mask))
        instance = {"relation": "ap", "points": points}
        _, triples = points_and_triples(instance, independent=True)
        assert {sum(1 << x for x in t) for t in triples} == set(progresses(mask))
        document = detect(instance)
        verify_certificate(document)
        certificate = document["certificate"]
        counts["instances"] += 1
        if not triples:
            continue
        counts["nonempty"] += 1
        key = (len(points), points[-1] - points[0], points)
        k, t = packing(mask), cover(mask)
        excess = t - 2 * k
        largest_excess = excess if largest_excess is None else max(largest_excess, excess)
        counts["over_factor_two"] += excess > 0
        if certificate:
            counts["cycle"] += 1
            smallest_ring = key if smallest_ring is None else min(smallest_ring, key)
            residual_mask = mask ^ sum(1 << v for v in certificate["payment"])
            assert k >= packing(residual_mask) + len(certificate["packing"])
            assert t <= cover(residual_mask) + len(certificate["payment"])
            assert excess <= cover(residual_mask) - 2 * packing(residual_mask)
        uses = incidence(triples)
        if not certificate and min(map(len, uses.values())) >= 2:
            counts["terminal"] += 1
            smallest_core = key if smallest_core is None else min(smallest_core, key)
        packed, payment, remaining = peel(triples)
        if max(map(len, uses.values())) <= 2:
            counts["maximum_degree_two"] += 1
            assert not remaining and payment and len(payment) <= 2 * len(packed)
        if not remaining:
            counts["fully_peeled"] += 1
        residual_mask = mask ^ sum(1 << v for v in payment)
        assert k >= packing(residual_mask) + len(packed)
        assert t <= cover(residual_mask) + len(payment)
    assert smallest_ring == (5, 4, [0, 1, 2, 3, 4])
    assert smallest_core == (5, 6, [0, 2, 3, 4, 6])
    print(f"AP subsets [0,{span}]: {dict(counts)}")
    print(f"minimum ring by order then span={smallest_ring}; minimum core={smallest_core}")
    core_mask = sum(1 << p for p in smallest_core[2])
    core = [tuple(bits(t)) for t in progresses(core_mask)]
    assert cover(core_mask) == 2 and packing(core_mask) == 1
    high = [a for a, rows in incidence(core).items() if len(rows) >= 3]
    assert len(high) + packing(core_mask ^ sum(1 << p for p in high)) == 3
    assert 1 + packing(core_mask ^ (1 << high[0])) == 2
    print(f"minimum core triples={core} packing=1 cover=2 high={high}; max tested excess={largest_excess}")


if __name__ == "__main__":
    replay_instances()
    exact_ap_table(11)
