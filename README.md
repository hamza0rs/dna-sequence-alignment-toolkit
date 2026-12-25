## 🎥 Project Execution Demo

Watch our YouTube video to see the **DNA Sequence Alignment & Phylogenetic Analysis Toolkit** in action.

▶️ **[Watch the Full Project Demonstration on YouTube](https://youtu.be/mr_QSKjjYQw)**

The video demonstrates the installation, project execution, implemented algorithms, and generated results.

**Developed by:**
- HAMZA RASMI
- MOUHSSINE EL IDRISSI
- YOUSSEF DKHYSSY


# DNA Sequence Alignment & Phylogenetic Analysis Toolkit

**Algorithmic Engineering Project 5 — Python implementation**  
**Group:** HAMZA RASMI · MOUHSSINE EL IDRISSI · YOUSSEF DKHYSSY  
**Course:** Algorithms & Complexity — Pr. Khalid BOUKHDIR

A modular bioinformatics toolkit implementing the algorithms required by the Project 5 specification:

- FASTA parsing and DNA alphabet validation (`A`, `C`, `G`, `T` only).
- Synthetic evolution from one ancestral sequence using substitutions, insertions and deletions at configurable mutation rates (2%, 5%, 15%).
- Longest Common Subsequence (LCS) with reconstruction.
- Needleman–Wunsch global alignment with configurable match/mismatch/gap scores (defaults: `+2`, `-1`, `-2`).
- Hirschberg exact global alignment using linear-size dynamic-programming rows.
- Pairwise normalized p-distance matrix and Kruskal minimum spanning tree (MST) for an approximate phylogeny.
- Greedy DNA read assembly using a maximum-overlap priority queue.
- Lossless four-symbol Huffman FASTA archiver (`.dnahuf`) with decompression verification.
- Runtime and memory benchmarks at sequence lengths 500, 1,000, 2,000, 5,000 and 10,000.

## 1. Requirements

- Python 3.10 or newer.
- Packages listed in `requirements.txt` (`numpy`, `matplotlib`, `psutil`). The core FASTA, alignment, graph, assembly and Huffman functionality is written in Python; NumPy accelerates Hirschberg's one-row recurrence and Matplotlib/psutil are used for benchmarking and figures.

## 2. Installation (Windows PowerShell)

```powershell
cd DNA_Sequence_Alignment_Toolkit
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

If PowerShell blocks environment activation, run this once in the same terminal:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\.venv\Scripts\Activate.ps1
```

**Linux/macOS:**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## 3. Run the complete demonstration

From the project root:

```bash
python run.py demo --data data --out results/demo
```

The command performs an alignment, checks that Needleman–Wunsch and Hirschberg return the same optimal score, builds the phylogenetic MST, runs greedy assembly and compresses/decompresses the sample FASTA. Outputs are written to `results/demo/`.

## 4. Run individual modules

```bash
# Global alignment between two named records
python run.py align data/sample_species.fasta --a Species_01_rate_02pct --b Species_02_rate_05pct --algorithm nw
python run.py align data/sample_species.fasta --a Species_01_rate_02pct --b Species_02_rate_05pct --algorithm hirschberg

# Pairwise distances + Kruskal MST; creates .dot and adjacency-list files
python run.py phylogeny data/sample_species.fasta --out results/phylogeny

# Assemble overlapping reads
python run.py assemble data/reads.fasta --out results/assembled.fasta

# Huffman archive and restore
python run.py compress data/sample_species.fasta --out results/species.dnahuf
python run.py decompress results/species.dnahuf --out results/species_restored.fasta

# Generate a new ancestor, descendants and mutation metadata
python run.py simulate --length 500 --species 10 --seed 42 --out results/simulated_species.fasta

# Benchmark both alignment methods at all required sizes
python run.py benchmark --lengths 500 1000 2000 5000 10000 --out results/benchmarks
```

Scoring parameters can be changed with `--match`, `--mismatch` and `--gap` on the `align` and `phylogeny` commands.

## 5. Tests and syntax verification

```bash
python -m unittest discover -s tests -v
python -m py_compile run.py dna_toolkit/*.py
```

The included test suite covers FASTA validation, LCS reconstruction, Needleman–Wunsch/Hirschberg score equivalence, empty sequences, simulation determinism, greedy assembly, Huffman round-trip, and MST edge count.

## 6. Project structure

```text
DNA_Sequence_Alignment_Toolkit/
├── dna_toolkit/
│   ├── alignment.py       # LCS and full 2D Needleman–Wunsch
│   ├── assembly.py        # Greedy overlap assembly
│   ├── benchmarking.py   # Runtime/RSS measurements and charts
│   ├── cli.py             # Command-line interface
│   ├── compression.py    # Huffman encoder/decoder and FASTA archive
│   ├── demo.py            # End-to-end execution
│   ├── fasta.py           # FASTA parser/writer and validation
│   ├── hirschberg.py      # Linear-space exact alignment
│   ├── mutations.py       # Synthetic sequence evolution
│   └── phylogeny.py       # Pairwise distances, Union-Find, Kruskal MST
├── data/
│   ├── sample_species.fasta
│   ├── reads.fasta
│   └── ancestor_reference.fasta
├── tests/test_toolkit.py
├── report/report.tex
├── results/               # Reproducible outputs, data and figures
├── requirements.txt
└── run.py
```

## 7. Complexity summary

Let `n` and `m` be the two sequence lengths, `S` the number of species, `k` the number of reads, and `L` the longest original read length.

| Module | Time complexity | Auxiliary space |
|---|---:|---:|
| FASTA parsing | `O(N)` | `O(N)` for parsed records |
| LCS | `O(nm)` | `O(nm)` |
| Needleman–Wunsch | `O(nm)` | `O(nm)` |
| Hirschberg | `O(nm)` | `O(min(n,m))` DP rows, excluding output |
| Pairwise species distances | `O(S^2 nm)` for equal-length sequences | `O(S^2)` matrix |
| Kruskal on complete distance graph | `O(S^2 log S)` | `O(S^2)` edge list |
| Greedy overlap assembly | `O(k^2 L + k^2 log k)` under the read-length overlap cap | `O(k^2)` heap entries |
| Huffman DNA payload | `O(N + σ log σ)`, with `σ ≤ 4` | `O(N)` output/archive |

## 8. Benchmark note

The benchmark records incremental process RSS sampled during each algorithm call. The full 10,000-base Needleman–Wunsch score table uses a compact 32-bit integer matrix. Hirschberg computes one-dimensional rows and returns an alignment in linear DP workspace. Both methods have theoretical `O(nm)` time; the measured timing also reflects implementation details. In this project, Hirschberg's row recurrence has a NumPy-vectorized fast path, so observed timing is not a pure comparison of theoretical constants.

