"""Runtime and peak Python-memory benchmarks for NW and Hirschberg."""
from __future__ import annotations

import csv
import random
import time
import threading
import gc
from pathlib import Path
from typing import Callable
from .alignment import Scoring, needleman_wunsch
from .hirschberg import hirschberg_alignment
from .mutations import random_dna, mutate_sequence


def _measure(function: Callable[[], object]) -> tuple[float, float, object]:
    """Measure wall time and sampled peak resident-memory increase.

    Sampling RSS avoids the large runtime overhead that tracemalloc can add to
    a quadratic inner loop. psutil is used when available; tracemalloc is a
    portable fallback for environments without psutil.
    """
    gc.collect()
    try:
        import psutil
        process = psutil.Process()
        baseline = process.memory_info().rss
        peak = [baseline]
        stop = threading.Event()

        def sample_memory() -> None:
            while not stop.wait(0.01):
                try:
                    peak[0] = max(peak[0], process.memory_info().rss)
                except psutil.Error:
                    return

        monitor = threading.Thread(target=sample_memory, daemon=True)
        monitor.start()
        start = time.perf_counter()
        result = function()
        elapsed = time.perf_counter() - start
        peak[0] = max(peak[0], process.memory_info().rss)
        stop.set()
        monitor.join()
        return elapsed, max(0.0, (peak[0] - baseline) / (1024 * 1024)), result
    except ImportError:
        import tracemalloc
        tracemalloc.start()
        start = time.perf_counter()
        result = function()
        elapsed = time.perf_counter() - start
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return elapsed, peak / (1024 * 1024), result


def run_benchmarks(
    lengths: list[int] | tuple[int, ...] = (500, 1000, 2000, 5000, 10000),
    output_dir: str | Path = "results/benchmarks",
    seed: int = 123,
) -> list[dict[str, float | int | str]]:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    rows: list[dict[str, float | int | str]] = []
    for length in lengths:
        if length <= 0:
            raise ValueError("Benchmark lengths must be positive")
        reference = random_dna(length, rng)
        comparison, _ = mutate_sequence(reference, 0.05, rng)
        for algorithm, function in (
            ("Needleman-Wunsch 2D", lambda: needleman_wunsch(reference, comparison, Scoring())),
            ("Hirschberg linear-space", lambda: hirschberg_alignment(reference, comparison, Scoring())),
        ):
            elapsed, peak_mb, result = _measure(function)
            rows.append({
                "length": length,
                "algorithm": algorithm,
                "time_seconds": elapsed,
                "peak_python_mb": peak_mb,
                "score": result.score,
                "alignment_length": len(result.aligned_a),
            })
            print(f"{algorithm:26s} L={length:5d}  time={elapsed:8.3f}s  peak={peak_mb:8.2f} MB  score={result.score}", flush=True)

    csv_path = output / "benchmark_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # Plotting is optional for core use; the CSV remains available without matplotlib.
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for metric, ylabel, filename in (
            ("time_seconds", "Execution time (seconds)", "runtime_comparison.png"),
            ("peak_python_mb", "Peak traced Python memory (MB)", "memory_comparison.png"),
        ):
            fig, ax = plt.subplots(figsize=(8.0, 4.6))
            for algorithm, marker, style in (("Needleman-Wunsch 2D", "o", "-"), ("Hirschberg linear-space", "s", "--")):
                subset = [row for row in rows if row["algorithm"] == algorithm]
                ax.plot([r["length"] for r in subset], [r[metric] for r in subset], marker=marker, linestyle=style, linewidth=1.8, label=algorithm)
            ax.set_xlabel("Sequence length (bases)")
            ax.set_ylabel(ylabel)
            ax.set_title("DNA alignment benchmark")
            ax.grid(True, linestyle=":", linewidth=0.6)
            ax.legend(frameon=False)
            fig.tight_layout()
            fig.savefig(output / filename, dpi=220, bbox_inches="tight")
            plt.close(fig)
    except ImportError:
        pass
    return rows
