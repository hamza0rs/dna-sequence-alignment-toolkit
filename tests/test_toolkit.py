import random
import tempfile
import unittest
from pathlib import Path

from dna_toolkit.alignment import Scoring, lcs, needleman_wunsch
from dna_toolkit.assembly import greedy_assemble, suffix_prefix_overlap
from dna_toolkit.compression import encode_records, decode_archive
from dna_toolkit.fasta import DNARecord, parse_fasta_text, write_fasta, read_fasta
from dna_toolkit.hirschberg import hirschberg_alignment
from dna_toolkit.mutations import mutate_sequence, random_dna, simulate_species
from dna_toolkit.phylogeny import build_phylogeny


class FastaTests(unittest.TestCase):
    def test_multiline_fasta(self):
        records = parse_fasta_text(">alpha\nAC GT\nAC\n>beta\nTTAA\n")
        self.assertEqual([(r.name, r.sequence) for r in records], [("alpha", "ACGTAC"), ("beta", "TTAA")])

    def test_invalid_alphabet(self):
        with self.assertRaises(ValueError):
            parse_fasta_text(">bad\nACGN\n")

    def test_write_and_read(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.fasta"
            original = [DNARecord("one", "ACGT" * 20)]
            write_fasta(original, path)
            self.assertEqual(read_fasta(path), original)


class AlignmentTests(unittest.TestCase):
    def test_lcs(self):
        length, sequence = lcs("GATTACA", "GCATGCU")
        self.assertEqual(length, len(sequence))
        self.assertEqual(length, 4)

    def test_known_alignment_score(self):
        result = needleman_wunsch("GATTACA", "GCATGCU".replace("U", "T"), Scoring())
        self.assertEqual(len(result.aligned_a), len(result.aligned_b))

    def test_hirschberg_matches_full_dp_random(self):
        rng = random.Random(7)
        scoring = Scoring(2, -1, -2)
        for _ in range(40):
            a = random_dna(rng.randint(1, 30), rng)
            b = random_dna(rng.randint(1, 30), rng)
            full = needleman_wunsch(a, b, scoring)
            linear = hirschberg_alignment(a, b, scoring)
            self.assertEqual(full.score, linear.score, (a, b))
            self.assertEqual(len(linear.aligned_a), len(linear.aligned_b))
            self.assertEqual(linear.aligned_a.replace("-", ""), a)
            self.assertEqual(linear.aligned_b.replace("-", ""), b)

    def test_empty_sequence(self):
        result = hirschberg_alignment("ACGT", "")
        self.assertEqual(result.aligned_a, "ACGT")
        self.assertEqual(result.aligned_b, "----")
        self.assertEqual(result.score, -8)


class OtherAlgorithmsTests(unittest.TestCase):
    def test_mutation_determinism(self):
        first, _ = mutate_sequence("ACGT" * 30, 0.15, random.Random(10))
        second, _ = mutate_sequence("ACGT" * 30, 0.15, random.Random(10))
        self.assertEqual(first, second)

    def test_simulator_species_count(self):
        _, records, _ = simulate_species(100, 10, seed=4)
        self.assertEqual(len(records), 10)

    def test_greedy_assembly_overlap(self):
        self.assertEqual(suffix_prefix_overlap("AACCGG", "GGTTAA"), 2)
        assembled, steps = greedy_assemble(["AAAC", "ACGG", "GGTT"])
        self.assertEqual(assembled, "AAACGGTT")
        self.assertEqual(len(steps), 2)

    def test_huffman_roundtrip(self):
        records = [DNARecord("one", "AAAACCCGTT"), DNARecord("two", "GGGGAAA")]
        archive, meta = encode_records(records)
        restored = decode_archive(archive)
        self.assertEqual(restored, records)
        self.assertEqual(meta["total_bases"], sum(len(r.sequence) for r in records))

    def test_mst_has_s_minus_one_edges(self):
        records = [DNARecord("A", "AAAA"), DNARecord("B", "AAAT"), DNARecord("C", "TTTT")]
        result = build_phylogeny(records)
        self.assertEqual(len(result.edges), 2)
        self.assertGreaterEqual(result.total_weight, 0)


if __name__ == "__main__":
    unittest.main()
