"""Lossless four-symbol Huffman archiver for multi-record FASTA files."""
from __future__ import annotations

import heapq
import json
import struct
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from .fasta import DNARecord, read_fasta, write_fasta

MAGIC = b"DNAHUF1"


@dataclass
class _Node:
    frequency: int
    symbol: str | None = None
    left: "_Node | None" = None
    right: "_Node | None" = None


def build_huffman_codes(text: str) -> tuple[dict[str, str], dict[str, int]]:
    if not text:
        return {}, {}
    frequencies = dict(Counter(text))
    heap: list[tuple[int, int, _Node]] = []
    serial = 0
    for symbol, frequency in sorted(frequencies.items()):
        heapq.heappush(heap, (frequency, serial, _Node(frequency, symbol=symbol)))
        serial += 1
    while len(heap) > 1:
        f1, _, left = heapq.heappop(heap)
        f2, _, right = heapq.heappop(heap)
        parent = _Node(f1 + f2, left=left, right=right)
        heapq.heappush(heap, (parent.frequency, serial, parent))
        serial += 1
    root = heap[0][2]
    codes: dict[str, str] = {}

    def visit(node: _Node, prefix: str) -> None:
        if node.symbol is not None:
            codes[node.symbol] = prefix or "0"
            return
        if node.left is not None:
            visit(node.left, prefix + "0")
        if node.right is not None:
            visit(node.right, prefix + "1")

    visit(root, "")
    return codes, frequencies


def _pack_bits(bits: str) -> bytes:
    if not bits:
        return b""
    padded = bits + "0" * ((8 - len(bits) % 8) % 8)
    return bytes(int(padded[i : i + 8], 2) for i in range(0, len(padded), 8))


def _unpack_bits(data: bytes, bit_count: int) -> str:
    return "".join(f"{byte:08b}" for byte in data)[:bit_count]


def encode_records(records: list[DNARecord]) -> tuple[bytes, dict[str, Any]]:
    if not records:
        raise ValueError("At least one FASTA record is required")
    sequences = [record.sequence.upper() for record in records]
    if any(not seq or set(seq) - set("ACGT") for seq in sequences):
        raise ValueError("Huffman DNA archiver accepts non-empty A/C/G/T sequences only")
    combined = "".join(sequences)
    codes, frequencies = build_huffman_codes(combined)
    bits = "".join(codes[base] for base in combined)
    metadata: dict[str, Any] = {
        "headers": [record.name for record in records],
        "lengths": [len(seq) for seq in sequences],
        "codes": codes,
        "frequencies": frequencies,
        "bit_count": len(bits),
        "total_bases": len(combined),
    }
    json_bytes = json.dumps(metadata, separators=(",", ":"), sort_keys=True).encode("utf-8")
    archive = MAGIC + struct.pack(">I", len(json_bytes)) + json_bytes + _pack_bits(bits)
    return archive, metadata


def decode_archive(archive: bytes) -> list[DNARecord]:
    if not archive.startswith(MAGIC) or len(archive) < len(MAGIC) + 4:
        raise ValueError("Not a valid DNA Huffman archive")
    meta_size = struct.unpack(">I", archive[len(MAGIC) : len(MAGIC) + 4])[0]
    meta_start = len(MAGIC) + 4
    meta_end = meta_start + meta_size
    metadata = json.loads(archive[meta_start:meta_end].decode("utf-8"))
    payload = archive[meta_end:]
    bits = _unpack_bits(payload, int(metadata["bit_count"]))
    reverse = {code: symbol for symbol, code in metadata["codes"].items()}
    decoded: list[str] = []
    buffer = ""
    for bit in bits:
        buffer += bit
        symbol = reverse.get(buffer)
        if symbol is not None:
            decoded.append(symbol)
            buffer = ""
    if buffer:
        raise ValueError("Corrupt archive: incomplete Huffman code at end of payload")
    combined = "".join(decoded)
    if len(combined) != int(metadata["total_bases"]):
        raise ValueError("Corrupt archive: decoded base count does not match metadata")
    records: list[DNARecord] = []
    cursor = 0
    for name, length in zip(metadata["headers"], metadata["lengths"]):
        records.append(DNARecord(name, combined[cursor : cursor + int(length)]))
        cursor += int(length)
    if cursor != len(combined):
        raise ValueError("Corrupt archive: sequence lengths do not cover decoded payload")
    return records


def compress_fasta(input_path: str | Path, archive_path: str | Path) -> dict[str, float | int]:
    records = read_fasta(input_path)
    archive, metadata = encode_records(records)
    Path(archive_path).parent.mkdir(parents=True, exist_ok=True)
    Path(archive_path).write_bytes(archive)
    bases = int(metadata["total_bases"])
    bits = int(metadata["bit_count"])
    return {
        "total_bases": bases,
        "encoded_bits": bits,
        "bits_per_base": bits / bases if bases else 0.0,
        "two_bit_baseline": bases * 2,
        "payload_saving_percent": (1 - bits / (bases * 2)) * 100 if bases else 0.0,
        "archive_bytes": len(archive),
    }


def decompress_fasta(archive_path: str | Path, output_path: str | Path) -> None:
    records = decode_archive(Path(archive_path).read_bytes())
    write_fasta(records, output_path)
