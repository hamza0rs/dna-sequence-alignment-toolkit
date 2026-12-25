"""Command-line interface for the DNA analysis toolkit."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from .alignment import Scoring, alignment_blocks, lcs, needleman_wunsch
from .benchmarking import run_benchmarks
from .compression import compress_fasta, decompress_fasta
from .demo import run_demo
from .fasta import DNARecord, read_fasta, write_fasta
from .hirschberg import hirschberg_alignment
from .mutations import simulate_species
from .phylogeny import build_phylogeny, export_dot, write_adjacency
from .assembly import greedy_assemble


def _scoring(args: argparse.Namespace) -> Scoring:
    return Scoring(args.match, args.mismatch, args.gap)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="dna-toolkit",
        description="DNA sequence alignment, phylogeny, greedy assembly and Huffman compression",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    demo = sub.add_parser("demo", help="Run all modules on the included datasets")
    demo.add_argument("--data", default="data")
    demo.add_argument("--out", default="results/demo")

    align = sub.add_parser("align", help="Globally align two named FASTA records")
    align.add_argument("fasta")
    align.add_argument("--a", required=True, help="First FASTA record name")
    align.add_argument("--b", required=True, help="Second FASTA record name")
    align.add_argument("--algorithm", choices=("nw", "hirschberg"), default="nw")
    align.add_argument("--match", type=int, default=2)
    align.add_argument("--mismatch", type=int, default=-1)
    align.add_argument("--gap", type=int, default=-2)

    phy = sub.add_parser("phylogeny", help="Build a Kruskal MST from pairwise FASTA distances")
    phy.add_argument("fasta")
    phy.add_argument("--out", default="results/phylogeny")
    phy.add_argument("--match", type=int, default=2)
    phy.add_argument("--mismatch", type=int, default=-1)
    phy.add_argument("--gap", type=int, default=-2)

    assembly = sub.add_parser("assemble", help="Greedy assembly of overlapping reads in FASTA")
    assembly.add_argument("fasta")
    assembly.add_argument("--out", default="results/assembly.fasta")

    comp = sub.add_parser("compress", help="Huffman-compress a FASTA file")
    comp.add_argument("fasta")
    comp.add_argument("--out", default="results/archive.dnahuf")

    decomp = sub.add_parser("decompress", help="Restore a FASTA file from a .dnahuf archive")
    decomp.add_argument("archive")
    decomp.add_argument("--out", default="results/restored.fasta")

    sim = sub.add_parser("simulate", help="Generate an ancestor and mutated descendant species")
    sim.add_argument("--length", type=int, default=500)
    sim.add_argument("--species", type=int, default=10)
    sim.add_argument("--seed", type=int, default=42)
    sim.add_argument("--out", default="results/simulated_species.fasta")

    bench = sub.add_parser("benchmark", help="Benchmark Needleman-Wunsch against Hirschberg")
    bench.add_argument("--lengths", type=int, nargs="+", default=[500, 1000, 2000, 5000, 10000])
    bench.add_argument("--out", default="results/benchmarks")
    bench.add_argument("--seed", type=int, default=123)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "demo":
        summary = run_demo(args.data, args.out)
        print(json.dumps(summary, indent=2))
    elif args.command == "align":
        records = {record.name: record for record in read_fasta(args.fasta)}
        if args.a not in records or args.b not in records:
            raise SystemExit(f"Both names must exist in the FASTA file. Found: {', '.join(records)}")
        scoring = _scoring(args)
        function = needleman_wunsch if args.algorithm == "nw" else hirschberg_alignment
        result = function(records[args.a].sequence, records[args.b].sequence, scoring)
        print(f"Algorithm: {args.algorithm}\nScore: {result.score}\nNormalized p-distance: {result.distance:.6f}")
        print(alignment_blocks(result))
        lcs_length, _ = lcs(records[args.a].sequence, records[args.b].sequence)
        print(f"LCS length: {lcs_length}")
    elif args.command == "phylogeny":
        result = build_phylogeny(read_fasta(args.fasta), _scoring(args))
        out = Path(args.out)
        export_dot(result, out.with_suffix(".dot"))
        write_adjacency(result, out.with_name(out.name + "_adjacency.txt"))
        print(f"Species: {len(result.names)}\nMST edges: {len(result.edges)}\nTotal p-distance: {result.total_weight:.6f}")
        print(f"DOT: {out.with_suffix('.dot')}\nAdjacency: {out.with_name(out.name + '_adjacency.txt')}")
    elif args.command == "assemble":
        records = read_fasta(args.fasta)
        assembled, steps = greedy_assemble([record.sequence for record in records])
        write_fasta([DNARecord("greedy_assembly", assembled)], args.out)
        print(f"Assembled length: {len(assembled)}\nGreedy merges: {len(steps)}\nOutput: {args.out}")
    elif args.command == "compress":
        print(json.dumps(compress_fasta(args.fasta, args.out), indent=2))
        print(f"Archive: {args.out}")
    elif args.command == "decompress":
        decompress_fasta(args.archive, args.out)
        print(f"Restored FASTA: {args.out}")
    elif args.command == "simulate":
        ancestor, records, mutation_counts = simulate_species(args.length, args.species, seed=args.seed)
        write_fasta(records, args.out)
        output_path = Path(args.out)
        ancestor_path = output_path.with_name(output_path.stem + "_ancestor.fasta")
        metadata_path = output_path.with_name(output_path.stem + "_mutations.json")
        write_fasta([DNARecord("synthetic_ancestor", ancestor)], ancestor_path)
        metadata_path.write_text(json.dumps(mutation_counts, indent=2), encoding="utf-8")
        print(f"Ancestor length: {len(ancestor)}\nDescendant species: {len(records)}\nOutput: {args.out}")
        print(f"Ancestor: {ancestor_path}\nMutation log: {metadata_path}")
    elif args.command == "benchmark":
        run_benchmarks(args.lengths, args.out, args.seed)
        print(f"Benchmark files written to: {args.out}")
    return 0
