"""Hirschberg exact global alignment using linear-size DP rows."""
from __future__ import annotations

try:
    import numpy as np
except ImportError:  # Pure-Python fallback keeps the toolkit usable without NumPy.
    np = None

from .alignment import AlignmentResult, Scoring, needleman_wunsch


def nw_last_row(
    a: str,
    a_start: int,
    a_end: int,
    b: str,
    b_start: int,
    b_end: int,
    scoring: Scoring = Scoring(),
    reverse_a: bool = False,
    reverse_b: bool = False,
) -> list[int]:
    """Needleman-Wunsch scores for the final row, using O(len(B)) memory."""
    width = b_end - b_start
    gap, match, mismatch = scoring.gap, scoring.match, scoring.mismatch
    previous = [j * gap for j in range(width + 1)]
    for i in range(a_end - a_start):
        char_a = a[a_end - 1 - i] if reverse_a else a[a_start + i]
        diagonal_previous = previous[0]
        previous[0] = (i + 1) * gap
        for j in range(1, width + 1):
            above = previous[j]
            char_b = b[b_end - j] if reverse_b else b[b_start + j - 1]
            diagonal = diagonal_previous + (match if char_a == char_b else mismatch)
            up = above + gap
            left = previous[j - 1] + gap
            best = diagonal if diagonal >= up else up
            if left > best:
                best = left
            previous[j] = best
            diagonal_previous = above
    return previous



def _nw_last_row_encoded(
    a_codes: bytes,
    a_start: int,
    a_end: int,
    b_codes: bytes,
    b_start: int,
    b_end: int,
    scoring: Scoring,
    reverse_a: bool = False,
    reverse_b: bool = False,
) -> list[int]:
    """Vectorized row recurrence; the DP state remains a single 1D row."""
    a_view = a_codes[a_start:a_end]
    b_view = b_codes[b_start:b_end]
    if reverse_a:
        a_view = a_view[::-1]
    if reverse_b:
        b_view = b_view[::-1]
    width = len(b_view)
    if np is None:
        gap, match, mismatch = scoring.gap, scoring.match, scoring.mismatch
        previous = [j * gap for j in range(width + 1)]
        for i, char_a in enumerate(a_view):
            diagonal_previous = previous[0]
            previous[0] = (i + 1) * gap
            for j, char_b in enumerate(b_view, start=1):
                above = previous[j]
                diagonal = diagonal_previous + (match if char_a == char_b else mismatch)
                up, left = above + gap, previous[j - 1] + gap
                best = diagonal if diagonal >= up else up
                previous[j] = left if left > best else best
                diagonal_previous = above
        return previous

    b_array = np.frombuffer(b_view, dtype=np.uint8)
    positions = np.arange(1, width + 1, dtype=np.int64)
    gap, match, mismatch = scoring.gap, scoring.match, scoring.mismatch
    previous = np.arange(width + 1, dtype=np.int64) * gap
    for i, char_a in enumerate(a_view):
        substitutions = np.where(b_array == char_a, match, mismatch)
        base = np.maximum(previous[:-1] + substitutions, previous[1:] + gap)
        current = np.empty(width + 1, dtype=np.int64)
        current[0] = (i + 1) * gap
        current[1:] = np.maximum.accumulate(base - gap * positions) + gap * positions
        previous = current
    return previous.tolist()


def _hirschberg(a: str, a_codes: bytes, a0: int, a1: int, b: str, b_codes: bytes, b0: int, b1: int, scoring: Scoring) -> tuple[str, str]:
    n, m = a1 - a0, b1 - b0
    if n == 0:
        return "-" * m, b[b0:b1]
    if m == 0:
        return a[a0:a1], "-" * n
    if n == 1 or m == 1:
        small = needleman_wunsch(a[a0:a1], b[b0:b1], scoring)
        return small.aligned_a, small.aligned_b

    amid = a0 + n // 2
    left_scores = _nw_last_row_encoded(a_codes, a0, amid, b_codes, b0, b1, scoring)
    right_scores = _nw_last_row_encoded(a_codes, amid, a1, b_codes, b0, b1, scoring, reverse_a=True, reverse_b=True)
    split_offset = max(range(m + 1), key=lambda j: left_scores[j] + right_scores[m - j])
    bmid = b0 + split_offset

    left_a, left_b = _hirschberg(a, a_codes, a0, amid, b, b_codes, b0, bmid, scoring)
    right_a, right_b = _hirschberg(a, a_codes, amid, a1, b, b_codes, bmid, b1, scoring)
    return left_a + right_a, left_b + right_b


def hirschberg_alignment(a: str, b: str, scoring: Scoring = Scoring()) -> AlignmentResult:
    """Compute an exact Needleman-Wunsch-optimal alignment in linear DP space.

    The shorter input is kept on the DP-row axis, making auxiliary row storage
    O(min(n, m)); output strings require O(n + m) storage.
    """
    swapped = len(b) > len(a)
    first, second = (b, a) if swapped else (a, b)
    first_codes, second_codes = first.encode("ascii"), second.encode("ascii")
    aligned_first, aligned_second = _hirschberg(
        first, first_codes, 0, len(first), second, second_codes, 0, len(second), scoring
    )
    aligned_a, aligned_b = (aligned_second, aligned_first) if swapped else (aligned_first, aligned_second)

    score = 0
    matches = mismatches = gaps = 0
    for x, y in zip(aligned_a, aligned_b):
        if x == "-" or y == "-":
            score += scoring.gap
            gaps += 1
        elif x == y:
            score += scoring.match
            matches += 1
        else:
            score += scoring.mismatch
            mismatches += 1
    distance = 0.0 if not aligned_a else (mismatches + gaps) / len(aligned_a)
    return AlignmentResult(score, aligned_a, aligned_b, matches, mismatches, gaps, distance)
