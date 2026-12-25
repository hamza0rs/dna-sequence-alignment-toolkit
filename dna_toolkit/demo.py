"""Integrated demonstration of all project modules."""
from __future__ import annotations

import json
from pathlib import Path
from .alignment import Scoring, alignment_blocks, lcs, needleman_wunsch
from .assembly import greedy_assemble
from .compression import compress_fasta, decompress_fasta
from .fasta import read_fasta
from .hirschberg import hirschberg_alignment
from .phylogeny import build_phylogeny, export_dot, write_adjacency


def run_demo(data_dir: str | Path, output_dir: str | Path) -> dict[str, object]:
    data_dir, output_dir = Path(data_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    records = read_fasta(data_dir / "sample_species.fasta")
    reads_records = read_fasta(data_dir / "reads.fasta")

    first, second = records[0], records[1]
    nw = needleman_wunsch(first.sequence, second.sequence, Scoring())
    hirschberg = hirschberg_alignment(first.sequence, second.sequence, Scoring())
    if nw.score != hirschberg.score:
        raise AssertionError("Hirschberg score differs from Needleman-Wunsch")
    (output_dir / "pairwise_alignment.txt").write_text(
        f"{first.name} vs {second.name}\n"
        f"Score: {nw.score}\nNormalized p-distance: {nw.distance:.6f}\n\n"
        f"Needleman-Wunsch alignment\n{alignment_blocks(nw)}\n\n"
        f"Hirschberg score: {hirschberg.score}\n",
        encoding="utf-8",
    )
    lcs_length, lcs_sequence = lcs(first.sequence, second.sequence)

    phylogeny = build_phylogeny(records, Scoring())
    export_dot(phylogeny, output_dir / "phylogeny_tree.dot")
    write_adjacency(phylogeny, output_dir / "phylogeny_adjacency.txt")

    assembled, assembly_steps = greedy_assemble([record.sequence for record in reads_records])
    (output_dir / "assembled_sequence.fasta").write_text(
        f">greedy_assembly\n" + "\n".join(assembled[i : i + 60] for i in range(0, len(assembled), 60)) + "\n",
        encoding="utf-8",
    )
    (output_dir / "assembly_steps.txt").write_text(
        "\n".join(f"Step {i}: overlap={step.overlap}; merged_length={len(step.merged)}" for i, step in enumerate(assembly_steps, 1)) + "\n",
        encoding="utf-8",
    )

    compression_stats = compress_fasta(data_dir / "sample_species.fasta", output_dir / "sample_species.dnahuf")
    decompress_fasta(output_dir / "sample_species.dnahuf", output_dir / "sample_species_restored.fasta")
    restored = read_fasta(output_dir / "sample_species_restored.fasta")
    if records != restored:
        raise AssertionError("Huffman decompression did not restore the original FASTA records")

    summary = {
        "species_count": len(records),
        "sequence_lengths": {record.name: len(record.sequence) for record in records},
        "pairwise_alignment": {
            "pair": [first.name, second.name],
            "needleman_wunsch_score": nw.score,
            "hirschberg_score": hirschberg.score,
            "normalized_distance": nw.distance,
            "lcs_length": lcs_length,
            "lcs_preview": lcs_sequence[:80],
        },
        "phylogeny": {
            "mst_edges": len(phylogeny.edges),
            "total_distance": phylogeny.total_weight,
            "edges": [
                {"from": phylogeny.names[u], "to": phylogeny.names[v], "distance": weight}
                for u, v, weight in phylogeny.edges
            ],
        },
        "assembly": {
            "input_reads": len(reads_records),
            "merge_steps": len(assembly_steps),
            "assembled_length": len(assembled),
        },
        "huffman": compression_stats,
        "roundtrip_verified": True,
    }
    (output_dir / "demo_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
