"""Greedy shortest-common-superstring heuristic based on suffix-prefix overlaps."""
from __future__ import annotations

import heapq
from dataclasses import dataclass
from itertools import count


@dataclass(frozen=True)
class AssemblyStep:
    left: str
    right: str
    overlap: int
    merged: str


def suffix_prefix_overlap(left: str, right: str, max_overlap: int | None = None) -> int:
    """Length of the longest suffix of left equal to a prefix of right.

    The optional limit is useful in read assembly: contig joins are restricted
    to at most the longest original read length, keeping overlap checks bounded
    by the dataset's read-size parameter.
    """
    limit = min(len(left), len(right))
    if max_overlap is not None:
        if max_overlap < 0:
            raise ValueError("max_overlap cannot be negative")
        limit = min(limit, max_overlap)
    for size in range(limit, 0, -1):
        if left[-size:] == right[:size]:
            return size
    return 0


def greedy_assemble(reads: list[str]) -> tuple[str, list[AssemblyStep]]:
    """Greedily merge the active pair with the maximum directed overlap.

    Pair overlaps are held in a max-heap. After a merge only overlaps touching
    the new contig are calculated. With k reads and maximum read length L, this
    performs O(k^2 * L + k^2 log k) work and uses O(k^2) heap entries. Overlaps
    are capped at the maximum original read length, the standard read-assembly
    setting used here.
    """
    if not reads:
        raise ValueError("At least one read is required")
    fragments = [read.upper() for read in reads if read]
    if not fragments:
        raise ValueError("Reads cannot all be empty")
    if any(set(fragment) - set("ACGT") for fragment in fragments):
        raise ValueError("Reads must contain only A, C, G and T")

    # Remove duplicates and reads already contained in another read.
    fragments = list(dict.fromkeys(fragments))
    fragments = [read for read in fragments if not any(read != other and read in other for other in fragments)]
    if len(fragments) == 1:
        return fragments[0], []

    overlap_limit = max(map(len, fragments))
    sequences: dict[int, str] = {}
    active: set[int] = set()
    ids = count()
    heap: list[tuple[int, int, int]] = []  # (-overlap, left_id, right_id)

    for fragment in fragments:
        identifier = next(ids)
        sequences[identifier] = fragment
        active.add(identifier)

    def push_pair(left_id: int, right_id: int) -> None:
        overlap = suffix_prefix_overlap(sequences[left_id], sequences[right_id], overlap_limit)
        heapq.heappush(heap, (-overlap, left_id, right_id))

    initial_ids = sorted(active)
    for left_id in initial_ids:
        for right_id in initial_ids:
            if left_id != right_id:
                push_pair(left_id, right_id)

    steps: list[AssemblyStep] = []
    while len(active) > 1:
        while heap:
            negative_overlap, left_id, right_id = heapq.heappop(heap)
            if left_id in active and right_id in active:
                break
        else:
            raise RuntimeError("Overlap heap exhausted before all reads were assembled")

        overlap = -negative_overlap
        left, right = sequences[left_id], sequences[right_id]
        merged = left + right[overlap:]
        steps.append(AssemblyStep(left, right, overlap, merged))
        active.remove(left_id)
        active.remove(right_id)
        new_id = next(ids)
        sequences[new_id] = merged
        active.add(new_id)

        for other_id in sorted(active):
            if other_id != new_id:
                push_pair(new_id, other_id)
                push_pair(other_id, new_id)

    final_id = next(iter(active))
    return sequences[final_id], steps
