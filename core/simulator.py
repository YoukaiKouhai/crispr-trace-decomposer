"""Fixed, seeded numerical fixtures for exercising the legacy trace solver."""
from dataclasses import dataclass

import numpy as np

from AustinWong_TIDE import BASES, Read, TideAnalyzer


@dataclass
class SyntheticPair:
    """Two scan-level reads, a known boundary and a shift distribution in percent."""

    control: Read
    mixed: Read
    cut: int
    truth: dict[int, float]


def simulate_fixture(seed: int = 42) -> SyntheticPair:
    """Draw an artificial four-channel signal, mix its shifts and sample noisy scans.

    Channel labels are random. The 320 positions, eight scans per position,
    1.55-scan Gaussian width and noise scale of 14 intensity units are fixed
    fixture settings. This is an in-memory signal simulation, not an ABIF writer.
    """
    rng = np.random.default_rng(seed)
    n, spacing, cut = 320, 8, 140
    heights = np.zeros((n, 4))
    heights[np.arange(n), rng.integers(0, 4, n)] = rng.uniform(700, 1200, n)
    truth = {-4: 10., -1: 35., 0: 40., 1: 15.}
    rows = np.arange(cut, n)
    mixed = heights.copy()
    mixed[rows] = sum(p / 100 * heights[np.clip(rows - shift, 0, n - 1)]
                      for shift, p in truth.items())
    locations = np.arange(n) * spacing + spacing
    kernel = np.exp(-0.5 * (np.arange(-8, 9) / 1.55) ** 2)

    def read(amplitudes: np.ndarray) -> Read:
        sticks = np.zeros((locations[-1] + spacing + 1, 4))
        sticks[locations] = amplitudes
        signal = np.stack([np.convolve(channel, kernel, mode="same")
                           for channel in sticks.T], axis=1)
        baseline = 22 + 9 * np.sin(np.arange(len(signal))[:, None] / 115 + np.arange(4))
        scans = np.maximum(0, signal + baseline + rng.normal(0, 14, signal.shape))
        peaks = scans[locations]
        calls = "".join(BASES[i] for i in peaks.argmax(axis=1))
        return Read(calls, peaks, scans, locations.copy())

    return SyntheticPair(read(heights), read(mixed), cut, truth)


def benchmark_fixture(seed: int = 42) -> tuple[dict, dict]:
    """Fit the fixture and summarize errors over every modeled shift in percentage points."""
    pair = simulate_fixture(seed)
    result = TideAnalyzer(pair.control, pair.mixed, "").decompose_traces(
        max_indel=5, cut_after=pair.cut, include_fit=True)
    errors = np.array([row["percent"] - pair.truth.get(row["size"], 0.)
                       for row in result["spectrum"]])
    scores = dict(seed=seed, truth=pair.truth, mae=float(np.abs(errors).mean()),
                  rmse=float(np.sqrt(np.mean(errors ** 2))), maximum=float(np.abs(errors).max()))
    return result, scores


if __name__ == "__main__":
    result, scores = benchmark_fixture()
    print("shift_bp  truth_%  recovered_%  abs_error_pp")
    for row in result["spectrum"]:
        truth = scores["truth"].get(row["size"], 0.)
        print(f"{row['size']:8d} {truth:8.3f} {row['percent']:12.3f} {abs(row['percent']-truth):13.3f}")
    print(f"MAE {scores['mae']:.3f} pp   RMSE {scores['rmse']:.3f} pp   Max {scores['maximum']:.3f} pp")
