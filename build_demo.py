"""Rebuild the two fixed reports for the offline and GitHub Pages portfolio."""
import json
from pathlib import Path

from AustinWong_TIDE import EXAMPLE, TideAnalyzer, spectrum_csv
from core.simulator import benchmark_fixture


def main() -> None:
    """Write project-relative assets using the same NNLS fit as the desktop UI."""
    out = Path(__file__).resolve().parent / "site"
    real = TideAnalyzer(*EXAMPLE).decompose_traces(include_fit=True)
    synthetic, benchmark = benchmark_fixture()
    payload = dict(real=real, synthetic=synthetic, benchmark=benchmark)
    for name, result in (("real", real), ("synthetic", synthetic)):
        (out / f"{name}-spectrum.csv").write_text(spectrum_csv(result), encoding="utf-8")
    # A classic script also works under file://, where fetch() is often blocked.
    data = json.dumps(payload, allow_nan=False, separators=(",", ":"))
    (out / "report-data.js").write_text("const REPORTS = " + data + ";\n", encoding="utf-8")
    print(f"Maximum synthetic error: {benchmark['maximum']:.3f} percentage points")


if __name__ == "__main__":
    main()
