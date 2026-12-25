"""Dynamic-programming algorithms: LCS and Needleman-Wunsch global alignment."""
from __future__ import annotations

from array import array
from dataclasses import dataclass


@dataclass(frozen=True)
class Scoring:
    match: int = 2
    mismatch: int = -1
    gap: int = -2

    def substitution(self, a: str, b: str) -> int:
        return self.match if a == b else self.mismatch


@dataclass(frozen=True)
class AlignmentResult:
    score: int
    aligned_a: str
    aligned_b: str
    matches: int
    mismatches: int
    gaps: int
    distance: float


def _new_score_matrix(n: int, m: int) -> list[array]:
    """Allocate a compact signed-32-bit matrix instead of Python integer objects."""
    return [array("i", [0]) * (m + 1) for _ in range(n + 1)]


def needleman_wunsch(a: str, b: str, scoring: Scoring = Scoring()) -> AlignmentResult:
    """Exact global alignment with full 2D DP and traceback.

    Time: O(n*m). Auxiliary score-table memory: O(n*m).
    """
    n, m = len(a), len(b)
    dp = _new_score_matrix(n, m)
    for i in range(1, n + 1):
        dp[i][0] = i * scoring.gap
    for j in range(1, m + 1):
        dp[0][j] = j * scoring.gap

    gap, match, mismatch = scoring.gap, scoring.match, scoring.mismatch
    for i in range(1, n + 1):
        row, previous = dp[i], dp[i - 1]
        char_a = a[i - 1]
        for j in range(1, m + 1):
            diagonal = previous[j - 1] + (match if char_a == b[j - 1] else mismatch)
            up = previous[j] + gap
            left = row[j - 1] + gap
            best = diagonal if diagonal >= up else up
            if left > best:
                best = left
            row[j] = best

    i, j = n, m
    aligned_a: list[str] = []
    aligned_b: list[str] = []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i][j] == dp[i - 1][j - 1] + scoring.substitution(a[i - 1], b[j - 1]):
            aligned_a.append(a[i - 1])
            aligned_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and dp[i][j] == dp[i - 1][j] + scoring.gap:
            aligned_a.append(a[i - 1])
            aligned_b.append("-")
            i -= 1
        else:
            aligned_a.append("-")
            aligned_b.append(b[j - 1])
            j -= 1

    result_a = "".join(reversed(aligned_a))
    result_b = "".join(reversed(aligned_b))
    matches = sum(x == y and x != "-" for x, y in zip(result_a, result_b))
    gaps = sum(x == "-" or y == "-" for x, y in zip(result_a, result_b))
    mismatches = len(result_a) - matches - gaps
    distance = 0.0 if not result_a else (mismatches + gaps) / len(result_a)
    return AlignmentResult(int(dp[n][m]), result_a, result_b, matches, mismatches, gaps, distance)


def lcs(a: str, b: str) -> tuple[int, str]:
    """Return the LCS length and one reconstructed longest common subsequence."""
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if a[i - 1] == b[j - 1]:
                dp[i][j] = dp[i - 1][j - 1] + 1
            else:
                dp[i][j] = max(dp[i - 1][j], dp[i][j - 1])
    i, j = n, m
    chars: list[str] = []
    while i and j:
        if a[i - 1] == b[j - 1]:
            chars.append(a[i - 1])
            i -= 1
            j -= 1
        elif dp[i - 1][j] >= dp[i][j - 1]:
            i -= 1
        else:
            j -= 1
    subsequence = "".join(reversed(chars))
    return dp[n][m], subsequence


def alignment_blocks(alignment: AlignmentResult, width: int = 60) -> str:
    if width <= 0:
        raise ValueError("Alignment display width must be positive")
    lines: list[str] = []
    for start in range(0, len(alignment.aligned_a), width):
        left = alignment.aligned_a[start : start + width]
        right = alignment.aligned_b[start : start + width]
        marker = "".join("|" if x == y and x != "-" else ("-" if "-" in (x, y) else ".") for x, y in zip(left, right))
        lines.extend((f"A  {left}", f"   {marker}", f"B  {right}", ""))
    return "\n".join(lines).rstrip()
