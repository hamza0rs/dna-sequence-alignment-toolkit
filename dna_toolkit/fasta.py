"""FASTA parsing and validation for DNA sequences."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

DNA_ALPHABET = frozenset("ACGT")


@dataclass(frozen=True)
class DNARecord:
    name: str
    sequence: str


def parse_fasta_text(content: str) -> list[DNARecord]:
    """Parse a multi-record FASTA string and validate the A/C/G/T alphabet."""
    records: list[DNARecord] = []
    current_name: str | None = None
    chunks: list[str] = []

    def finish_record() -> None:
        nonlocal current_name, chunks
        if current_name is None:
            return
        sequence = "".join(chunks).upper()
        if not sequence:
            raise ValueError(f"FASTA record '{current_name}' has an empty sequence")
        invalid = sorted(set(sequence) - DNA_ALPHABET)
        if invalid:
            raise ValueError(
                f"FASTA record '{current_name}' contains invalid DNA symbols: {''.join(invalid)}"
            )
        records.append(DNARecord(current_name, sequence))
        current_name, chunks = None, []

    for line_number, raw_line in enumerate(content.splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            finish_record()
            current_name = line[1:].strip()
            if not current_name:
                raise ValueError(f"Missing FASTA header at line {line_number}")
        else:
            if current_name is None:
                raise ValueError(f"Sequence data before the first FASTA header (line {line_number})")
            chunks.append("".join(line.split()))
    finish_record()
    if not records:
        raise ValueError("The FASTA input contains no sequence records")
    return records


def read_fasta(path: str | Path) -> list[DNARecord]:
    path = Path(path)
    return parse_fasta_text(path.read_text(encoding="utf-8"))


def write_fasta(records: Iterable[DNARecord], path: str | Path, width: int = 60) -> None:
    if width <= 0:
        raise ValueError("FASTA line width must be positive")
    lines: list[str] = []
    for record in records:
        sequence = record.sequence.upper()
        invalid = sorted(set(sequence) - DNA_ALPHABET)
        if not sequence or invalid:
            raise ValueError(f"Invalid sequence for record '{record.name}'")
        lines.append(f">{record.name}")
        lines.extend(sequence[i : i + width] for i in range(0, len(sequence), width))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
