"""Synthetic sequence evolution through substitutions, insertions and deletions."""
from __future__ import annotations

import random
from collections import Counter
from .fasta import DNARecord, DNA_ALPHABET


def random_dna(length: int, rng: random.Random | None = None) -> str:
    if length < 0:
        raise ValueError("Sequence length cannot be negative")
    rng = rng or random.Random()
    alphabet = "ACGT"
    return "".join(rng.choice(alphabet) for _ in range(length))


def mutate_sequence(sequence: str, rate: float, rng: random.Random | None = None) -> tuple[str, dict[str, int]]:
    """Apply one mutation opportunity per ancestral base, at the requested rate.

    Each selected site is equally likely to undergo a substitution, insertion,
    or deletion. Insertions are emitted immediately after the current base.
    """
    if not 0.0 <= rate <= 1.0:
        raise ValueError("Mutation rate must be between 0 and 1")
    invalid = sorted(set(sequence.upper()) - DNA_ALPHABET)
    if invalid:
        raise ValueError(f"Invalid DNA symbols: {''.join(invalid)}")
    rng = rng or random.Random()
    output: list[str] = []
    counts = Counter(substitutions=0, insertions=0, deletions=0)
    alphabet = "ACGT"
    for base in sequence.upper():
        if rng.random() >= rate:
            output.append(base)
            continue
        operation = rng.choice(("substitution", "insertion", "deletion"))
        counts[operation] += 1
        if operation == "deletion":
            continue
        if operation == "substitution":
            output.append(rng.choice([candidate for candidate in alphabet if candidate != base]))
        else:
            output.append(base)
            output.append(rng.choice(alphabet))
    return "".join(output), dict(counts)


def simulate_species(
    length: int = 500,
    species_count: int = 10,
    rates: tuple[float, ...] = (0.02, 0.05, 0.15),
    seed: int = 42,
) -> tuple[str, list[DNARecord], dict[str, dict[str, int]]]:
    if length <= 0 or species_count <= 0:
        raise ValueError("Length and species_count must be positive")
    if not rates or any(not 0 <= rate <= 1 for rate in rates):
        raise ValueError("Rates must be a non-empty sequence between 0 and 1")
    rng = random.Random(seed)
    ancestor = random_dna(length, rng)
    records: list[DNARecord] = []
    metadata: dict[str, dict[str, int]] = {}
    for index in range(species_count):
        rate = rates[index % len(rates)]
        sequence, counts = mutate_sequence(ancestor, rate, rng)
        name = f"Species_{index + 1:02d}_rate_{int(rate * 100):02d}pct"
        records.append(DNARecord(name, sequence))
        metadata[name] = counts
    return ancestor, records, metadata
