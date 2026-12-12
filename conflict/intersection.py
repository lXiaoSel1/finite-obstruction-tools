"""Exact intersection and deletion certificates for finite enumerated domains."""

from dataclasses import dataclass
from itertools import product


@dataclass(frozen=True)
class Restriction:
    label: object
    allowed: int


@dataclass(frozen=True)
class Check:
    support: int
    witness: tuple | None
    core: tuple[Restriction, ...] = ()
    deletion_witnesses: tuple[tuple, ...] = ()


class Table:
    """A bit at index i denotes the entire Cartesian assignment at index i."""

    def __init__(self, domains):
        domains = tuple(tuple(domain) for domain in domains)
        if any(len(domain) != len(set(domain)) for domain in domains):
            raise ValueError("domains must have distinct hashable values")
        self.assignments = tuple(product(*domains))
        self.full = (1 << len(self.assignments)) - 1

    def restrict(self, label, accepts):
        packed = bytearray((len(self.assignments) + 7) // 8)
        for i, assignment in enumerate(self.assignments):
            if accepts(assignment):
                byte, bit = divmod(i, 8)
                packed[byte] |= 1 << bit
        return Restriction(label, int.from_bytes(packed, "little"))

    def intersect(self, restrictions):
        live = self.full
        for row in restrictions:
            if row.allowed < 0 or row.allowed & ~self.full:
                raise ValueError("restriction contains a bit outside the table")
            live &= row.allowed
        return live

    def first(self, support):
        if support <= 0 or support & ~self.full:
            raise ValueError("expected a nonempty support within this table")
        return self.assignments[(support & -support).bit_length() - 1]

    def solve(self, restrictions):
        rows = list(restrictions)
        live = self.intersect(rows)
        if live:
            return Check(support=live, witness=self.first(live))

        # Discard a row if its absence still leaves an empty intersection.
        for i in reversed(range(len(rows))):
            trial = rows[:i] + rows[i + 1:]
            if not self.intersect(trial):
                rows = trial
        core = tuple(rows)
        deletion = tuple(
            self.first(self.intersect(core[:i] + core[i + 1:]))
            for i in range(len(core))
        )
        return Check(support=0, witness=None, core=core, deletion_witnesses=deletion)
