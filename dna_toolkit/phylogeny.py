"""Pairwise genetic distance graph and Kruskal minimum spanning tree."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from .alignment import Scoring, needleman_wunsch
from .fasta import DNARecord


class DisjointSet:
    def __init__(self, size: int) -> None:
        self.parent = list(range(size))
        self.rank = [0] * size

    def find(self, item: int) -> int:
        if self.parent[item] != item:
            self.parent[item] = self.find(self.parent[item])
        return self.parent[item]

    def union(self, first: int, second: int) -> bool:
        root_a, root_b = self.find(first), self.find(second)
        if root_a == root_b:
            return False
        if self.rank[root_a] < self.rank[root_b]:
            root_a, root_b = root_b, root_a
        self.parent[root_b] = root_a
        if self.rank[root_a] == self.rank[root_b]:
            self.rank[root_a] += 1
        return True


@dataclass(frozen=True)
class PhylogenyResult:
    names: list[str]
    distance_matrix: list[list[float]]
    edges: list[tuple[int, int, float]]
    total_weight: float


def pairwise_distance_matrix(records: list[DNARecord], scoring: Scoring = Scoring()) -> list[list[float]]:
    count = len(records)
    matrix = [[0.0] * count for _ in range(count)]
    for i in range(count):
        for j in range(i + 1, count):
            aligned = needleman_wunsch(records[i].sequence, records[j].sequence, scoring)
            matrix[i][j] = matrix[j][i] = aligned.distance
    return matrix


def kruskal_mst(names: list[str], matrix: list[list[float]]) -> list[tuple[int, int, float]]:
    n = len(names)
    if len(matrix) != n or any(len(row) != n for row in matrix):
        raise ValueError("Distance matrix must be square and match the number of names")
    edges = sorted((matrix[i][j], i, j) for i in range(n) for j in range(i + 1, n))
    dsu = DisjointSet(n)
    selected: list[tuple[int, int, float]] = []
    for distance, u, v in edges:
        if dsu.union(u, v):
            selected.append((u, v, distance))
            if len(selected) == n - 1:
                break
    if n > 0 and len(selected) != n - 1:
        raise ValueError("The distance graph is disconnected; an MST does not exist")
    return selected


def build_phylogeny(records: list[DNARecord], scoring: Scoring = Scoring()) -> PhylogenyResult:
    if not records:
        raise ValueError("At least one DNA record is required")
    names = [record.name for record in records]
    matrix = pairwise_distance_matrix(records, scoring)
    edges = kruskal_mst(names, matrix)
    return PhylogenyResult(names, matrix, edges, sum(weight for _, _, weight in edges))


def adjacency_list(result: PhylogenyResult) -> dict[str, list[tuple[str, float]]]:
    adjacency = {name: [] for name in result.names}
    for u, v, weight in result.edges:
        adjacency[result.names[u]].append((result.names[v], weight))
        adjacency[result.names[v]].append((result.names[u], weight))
    return adjacency


def export_dot(result: PhylogenyResult, path: str | Path) -> None:
    def quote(value: str) -> str:
        return '"' + value.replace('\\', '\\\\').replace('"', '\\"') + '"'
    lines = ["graph phylogeny {", "  graph [overlap=false];", "  node [shape=ellipse];"]
    for name in result.names:
        lines.append(f"  {quote(name)};")
    for u, v, weight in result.edges:
        lines.append(f"  {quote(result.names[u])} -- {quote(result.names[v])} [label=\"{weight:.4f}\"];")
    lines.append("}")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_adjacency(result: PhylogenyResult, path: str | Path) -> None:
    lines: list[str] = []
    for name, neighbors in adjacency_list(result).items():
        formatted = ", ".join(f"{other} ({weight:.4f})" for other, weight in neighbors)
        lines.append(f"{name}: {formatted}")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
