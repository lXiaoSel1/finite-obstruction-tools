"""Detect and verify exact-degree-two reductions in finite triple families."""

import argparse
import json
from itertools import combinations
from pathlib import Path


RELATIONS = ("ap", "integer-zero-sum", "xor-zero-sum", "explicit")


def points_and_triples(instance, *, independent=False):
    points = tuple(sorted(instance["points"]))
    if any(type(point) is not int for point in points) or len(set(points)) != len(points):
        raise ValueError("The ground set must contain distinct integers.")
    relation = instance["relation"]
    support = set(points)
    if relation == "explicit":
        triples = tuple(sorted(tuple(sorted(triple)) for triple in instance["triples"]))
        if any(len(t) != 3 or len(set(t)) != 3 or not set(t) <= support
               or any(type(point) is not int for point in t) for t in triples):
            raise ValueError("Each family member must be a three-element subset of the ground set.")
        if len(triples) != len(set(triples)):
            raise ValueError("Do not repeat family members.")
        return points, triples
    if relation == "ap":
        if independent:
            triples = (t for t in combinations(points, 3) if t[0] + t[2] == 2 * t[1])
        else:
            triples = ((a, (a + c) // 2, c) for a, c in combinations(points, 2)
                       if (a + c) % 2 == 0 and (a + c) // 2 in support)
    elif relation == "integer-zero-sum":
        triples = (t for t in combinations(points, 3) if sum(t) == 0)
    elif relation == "xor-zero-sum":
        if any(point < 0 for point in points):
            raise ValueError("Binary vectors must be encoded as nonnegative integers.")
        triples = (t for t in combinations(points, 3) if (t[0] ^ t[1] ^ t[2]) == 0)
    else:
        raise ValueError(f"Unknown relation: {relation}")
    return points, tuple(sorted(triples))


def incidence(triples):
    uses = {}
    for row, triple in enumerate(triples):
        for point in triple:
            uses.setdefault(point, []).append(row)
    return uses


def two_link_adjacency(triples):
    adjacency = [{} for _ in triples]
    for point, rows in sorted(incidence(triples).items()):
        if len(rows) == 2:
            a, b = rows
            adjacency[a].setdefault(b, point)
            adjacency[b].setdefault(a, point)
    return adjacency


def find_cycle(adjacency):
    seen = set()
    for root in range(len(adjacency)):
        if root in seen:
            continue
        seen.add(root)
        path = [root]
        active = {root: 0}
        stack = [iter(sorted(adjacency[root]))]
        while stack:
            here = path[-1]
            there = next(stack[-1], None)
            if there is None:
                stack.pop()
                path.pop()
                del active[here]
                continue
            if len(path) >= 2 and there == path[-2]:
                continue
            if there in active:
                return path[active[there]:]
            if there not in seen:
                seen.add(there)
                active[there] = len(path)
                path.append(there)
                stack.append(iter(sorted(adjacency[there])))
    return []


def reduction_for_cycle(triples):
    adjacency = two_link_adjacency(triples)
    cycle = find_cycle(adjacency)
    if not cycle:
        return None
    length = len(cycle)
    links = [adjacency[cycle[i - 1]][row] for i, row in enumerate(cycle)]
    ring = [triples[row] for row in cycle]
    labels = [next(iter(set(t) - {links[i], links[(i + 1) % length]}))
              for i, t in enumerate(ring)]

    representatives = {}
    for i, label in enumerate(labels):
        representatives.setdefault(label, i)
    if length % 2 and len(representatives) == length:
        chosen = list(range(0, length - 1, 2))
        paid = {labels[i] for i in chosen}
        paid.add(links[-1])
        paid.update(links[i] for i in range(1, length - 2, 2))
    else:
        positions = set(representatives.values())
        # In an odd ring start just after an omitted position and color a path.
        start = 0 if length % 2 == 0 else (min(set(range(length)) - positions) + 1) % length
        classes = [[i for i in sorted(positions) if ((i - start) % length) % 2 == parity]
                   for parity in range(2)]
        chosen = max(classes, key=len)
        paid = set(representatives)

    return {"ring": [list(t) for t in ring], "links": links,
            "packing": [list(ring[i]) for i in chosen], "payment": sorted(paid)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_local_pair(triples, packing, payment):
    family = set(triples)
    require(packing and set(packing) <= family, "Packing must use present triples.")
    require(payment and len(payment) <= 2 * len(packing), "Payment violates the local budget.")
    packed_points = set().union(*packing)
    require(len(packed_points) == 3 * len(packing), "Packed triples are not pairwise disjoint.")
    require(all(packed_points.isdisjoint(t) or not payment.isdisjoint(t) for t in triples),
            "A triple touching the packing is unpaid.")


def d2_is_forest(triples):
    uses = incidence(triples)
    pairs = {tuple(rows) for rows in uses.values() if len(rows) == 2}
    parent = list(range(len(triples)))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for a, b in sorted(pairs):
        a, b = root(a), root(b)
        if a == b:
            return False
        parent[a] = b
    return True


def verify_certificate(document):
    _, triples = points_and_triples(document["instance"], independent=True)
    data = document["certificate"]
    if data is None:
        require(d2_is_forest(triples), "The reported absence of a cycle is false.")
        return
    ring = tuple(tuple(t) for t in data["ring"])
    links = tuple(data["links"])
    packing = tuple(tuple(t) for t in data["packing"])
    payment = set(data["payment"])
    require(len(ring) >= 3 and len(set(ring)) == len(ring) and set(ring) <= set(triples),
            "The ring does not consist of distinct present triples.")
    require(len(links) == len(ring) and len(set(links)) == len(links), "Invalid cyclic links.")
    for i, link in enumerate(links):
        require({t for t in triples if link in t} == {ring[i - 1], ring[i]},
                "A cyclic link is not exclusive to its two incident triples.")
    require(set(packing) <= set(ring), "Packing leaves the ring.")
    require(len(data["payment"]) == len(payment) and payment <= set().union(*ring),
            "Payment has a duplicate or leaves the ring.")
    require(all(not payment.isdisjoint(t) for t in ring), "A ring triple is unpaid.")
    check_local_pair(triples, packing, payment)


def detect(instance):
    _, triples = points_and_triples(instance)
    document = {"instance": instance, "certificate": reduction_for_cycle(triples)}
    verify_certificate(document)
    return document


def peel(triples):
    """Iterate cycle and private-point reductions on an arbitrary triple family."""
    packing, payment, remaining = [], set(), triples
    while remaining:
        cycle = reduction_for_cycle(remaining)
        if cycle is not None:
            packed_now = [tuple(t) for t in cycle["packing"]]
            paid_now = set(cycle["payment"])
        else:
            private = next(((point, rows[0]) for point, rows in incidence(remaining).items()
                            if len(rows) == 1), None)
            if private is None:
                break
            point, row = private
            packed_now = [remaining[row]]
            paid_now = set(remaining[row]) - {point}
        check_local_pair(remaining, packed_now, paid_now)
        packing.extend(packed_now)
        payment.update(paid_now)
        remaining = tuple(t for t in remaining if paid_now.isdisjoint(t))
    if packing:
        check_local_pair(triples, packing, payment)
    return packing, payment, remaining


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    detection = subparsers.add_parser("detect", help="Read an instance and emit a JSON certificate.")
    source = detection.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path)
    source.add_argument("--points", type=int, nargs="*")
    detection.add_argument("--relation", choices=RELATIONS[:-1], default="ap")
    verify = subparsers.add_parser("verify", help="Check a JSON certificate against its full family.")
    verify.add_argument("path", type=Path)
    args = parser.parse_args()
    if args.command == "detect":
        if args.input is not None:
            instance = json.loads(args.input.read_text(encoding="utf-8-sig"))
        else:
            instance = {"relation": args.relation, "points": args.points}
        print(json.dumps(detect(instance), indent=2))
    else:
        verify_certificate(json.loads(args.path.read_text(encoding="utf-8-sig")))
        print("Certificate verified.")


if __name__ == "__main__":
    main()
