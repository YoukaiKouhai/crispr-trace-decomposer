# TIDE trace decomposition

Analyze a pair of Sanger chromatograms on your computer. The desktop app and the local browser app use the same Python analyzer. Both open with the bundled example and show the signed indel spectrum, aberrant signal along the read, measured chromatograms around the cut, and a conditional +1 insertion composition estimate. Both can export the spectrum as CSV.

## GitHub Pages trace explorer

Open `site/index.html` in a browser. Select **Bundled AB1 pair** for the measured data or **Synthetic benchmark** for a sample with known frequencies. The linked chromatograms support zooming, the reconstruction view can overlay the NNLS fit for each dye, and the spectrum is available as a CSV. Plotly is bundled locally. The Pages explorer displays fits calculated at build time. Use the local app below for fresh AB1 uploads and custom fit windows.

![Trace explorer switching from the measured spectrum to paired chromatograms and synthetic recovery](docs/trace-explorer.gif)

To rebuild the report data and CSVs, run `py build_demo.py` after installing the Python requirements. To publish, choose **Settings → Pages → Source → GitHub Actions** on GitHub and run **Publish TIDE portfolio** from the Actions tab after the workflow is on the default branch. It also runs when the site files change on `main`. The deployment artifact contains only `site/`. [GitHub Pages workflow documentation](https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages)

## Synthetic recovery benchmark

`core/simulator.py` generates a fixed artificial mixture from random four-channel peaks. It renders Gaussian-shaped scans, adds slowly varying baseline intensity and independent seeded Gaussian noise to each read, and samples peak locations. The mixed read then goes through the same alignment and SciPy NNLS code as the bundled files. The simulator supplies in-memory reads and a known boundary. File decoding is exercised separately by the bundled AB1 tests.

| Shift class | Ground truth | Recovered, seed 42 | Absolute error (percentage points) |
| --- | ---: | ---: | ---: |
| −4 bp | 10.00% | 9.848% | 0.152 |
| −1 bp | 35.00% | 34.622% | 0.378 |
| Zero shift | 40.00% | 39.686% | 0.314 |
| +1 bp | 15.00% | 14.787% | 0.213 |

The explorer table includes the seven additional fitted classes with zero ground truth. Across all eleven classes (−5 through +5), seed 42 gives **MAE 0.155**, **RMSE 0.201**, and **maximum absolute error 0.378 percentage points**. The regression test checks the worst individual class against a 1.5-percentage-point threshold for seeds 42, 43 and 44. This measures recovery under this simulator's assumptions. Accuracy on the bundled experimental sample would require independent ground truth.

```powershell
py -m core.simulator
py -m unittest -v test_tide test_simulator
```

## Implementation audit and module interfaces

The example control has 13,586 scans and the edited read has 14,156. Both contain 325 calls and use `FWO_1 = GATC`. The parser selects the matching `PBAS2/PLOC2` pair when available, otherwise version 1. Its output contains a scan-by-four matrix in A/C/G/T order, a 325-by-four matrix sampled at the peak locations, the location vector, and the base-call string. The NNLS input uses raw nonnegative heights. Adding normalization here would change existing results. Both example files carry `PCON1` and `PCON2`; the current parser does not expose them.

The saved-guide example aligns bases 100–195 inclusive at offset 0, with edited index `i + offset` corresponding to control index `i`. The fit uses bases 220–310 inclusive. A design column holds the flattened four-channel peaks for one signed shift. The solver already computes centered R² and approximate regression p-values. The latter use an unconstrained standard-error approximation; their calibration at the NNLS boundary has not been established for these traces.

The following interfaces describe the staged refactor. Existing front ends continue to call `TideAnalyzer`.

| Module | Interface | Status |
| --- | --- | --- |
| `core/parser.py` | `read_ab1(source: Path \| BinaryIO) -> Read`. Extend the existing `Read` dataclass with optional `phred: ndarray \| None`, matched to the base-call tag version. Preserve raw peaks for fitting. | Proposed |
| `core/decomposition.py` | `fit_pair(control: Read, mixed: Read, config: FitConfig) -> FitResult`. A frozen `FitConfig` records the guide or manual boundary, maximum shift, upstream start and fit bounds. A `FitResult` TypedDict retains the existing result keys and optional reconstruction arrays. | Proposed extraction of the current model |
| `core/simulator.py` | `simulate_fixture(seed: int = 42) -> SyntheticPair` and `benchmark_fixture(seed: int = 42) -> tuple[dict, dict]`. The pair holds control, mixed, cut and truth. The benchmark returns the solver result and error summary. | Implemented |
| `core/batch.py` | `export_reports(results: Iterable[tuple[str, FitResult]], out_dir: Path) -> Path`. Write sample IDs, QC and fit metrics from completed analyses. | Proposed |
| `app.py` | `render_result(result: FitResult) -> None` for a local Streamlit view. The static explorer already reads a snapshot of the same numerical results. | Proposed |

## Run on Windows

From the project directory, install the dependencies once:

```powershell
cd "$env:USERPROFILE\Documents\crispr-trace-decomposer"
py -m pip install -r requirements.txt
```

Start either interface:

| Interface | PowerShell command | Where to look |
| --- | --- | --- |
| Python desktop | `py tide_gui.py` | A Tk window opens with the example results. |
| HTML/CSS/JavaScript | `py AustinWong_TIDE_DASH.py` | Open [the local app](http://127.0.0.1:8765/) in your browser. Keep the terminal open while using it. |

The browser interface sends the selected files to the Python process listening on loopback. It runs offline after installation. Use `--port 8766` if port 8765 is occupied. The desktop interface needs a Python installation with Tk. Tested with Python 3.13 on Windows.

For your own reads, select the unedited control and mixed sample, sequenced in the same direction. Enter the 20-base DNA guide, excluding the PAM, and choose **Analyze traces**. In the browser select **My files** first. Optional base coordinates are 1-based and inclusive. **Cut after base** overrides guide matching when an independently known coordinate is available.

## Reproduce the example

```powershell
py AustinWong_TIDE.py
py AustinWong_TIDE.py --cut-after 187
py AustinWong_TIDE.py example1.ab1 example2.ab1 ATCACTCTCGGCATGGACGA --csv spectrum.csv
py -m unittest -v test_tide
```

The project's saved guide maps the break between bases **205 and 206**. The classic site's **Load Example Data** run uses a fit window of **202–310** and ends its upstream alignment at base **177**. With its published default margins these correspond to a cut after **187**. This discrepancy matters for the first post-cut base. The coordinate override above reproduces the site's window on the local files. Use the project's saved guide for the default run.

| Measurement | Local, saved guide | Local, cut after 187 | Classic site's built-in example |
| --- | ---: | ---: | ---: |
| Fit window (bp) | 220–310 | 202–310 | 202–310 |
| Estimated editing | 33.65% | 33.12% | 34.1% |
| −1 bp deletion | 23.18% | 22.81% | 23.2% |
| Zero shift | 64.08% | 64.53% | 62.8% |
| +1 bp insertion | 5.56% | 5.53% | 5.0% |

Classic values were read from the site's own built-in demo. They provide a comparison, rather than a ground truth for these files. The saved-guide run gives R² = 0.9773 and mean upstream aberrant signals of 4.83% (control) and 10.97% (edited). Inspect the aberrant-signal plot before interpreting the +1 composition. [Classic TIDE app and instructions](https://apps.datacurators.nl/tide/)

## How the fit works

1. **Decode measured signal.** Read the ABIF dye order (`FWO_1`), reorder `DATA9` through `DATA12` into A/C/G/T, and sample the four channels at the called peak scans (`PLOC2`, falling back to the matched version-1 base-call and location tags). Each model position represents one called base. The chromatogram view retains the original scan-level curves.
2. **Locate and align.** Find the guide or its reverse complement uniquely in the control. Match the upstream control sequence to the edited read with an ungapped offset. A short read can use an earlier alignment start. Ambiguous alignments and identity below 80% produce an input error. Apply the offset to every edited peak used in the fit and plots.
3. **Construct the model.** For each signed size from −s through +s, take the control peak at position `i − size` for each downstream position `i`. A deletion advances the trace, an insertion delays it, and zero represents the unshifted trace. Stack the four signals per position into one column per size. The default window leaves a margin of `s + 5` from the cut and from the end of the shared read.
4. **Fit frequencies.** Solve for nonnegative coefficients with SciPy NNLS on measured peak heights. Compute centered R² from the fitted trace. Scale the coefficients to sum to 100 × R². Estimated editing is the sum of the nonzero-size frequencies, including small and statistically uncertain components. The zero-shift component can also contain changes that preserve the reading length.
5. **Interpret the plots.** The aberrant signal is the percentage of dye signal inconsistent with the called control nucleotide. The table includes approximate two-sided regression p-values. Estimates near the nonnegative boundary or in correlated trace data require care. For +1 composition, subtract modeled zero-shift and deletion signal at the first post-cut base and normalize the positive residual across A/C/G/T. The app withholds the estimate when +1 lacks support, another insertion length is significant, or no positive residual remains. Composition is reported in the sequenced strand.

This is an independent implementation for same-direction AB1 pairs. It uses exact guide matching, ungapped upstream alignment, and one scan per called peak for fitting. Peak extraction, alignment, and statistical estimates can differ across implementations. An SCF reader and batch processing are outside the current interface. The fit estimates length classes and cannot identify individual alleles. [Brinkman et al., original method](https://doi.org/10.1093/nar/gku936)

## Project files

- `AustinWong_TIDE.py` contains the reusable `TideAnalyzer` and command-line entry point.
- `tide_gui.py` contains the Tk desktop interface. `AustinWong_TIDE_DASH.py` serves the browser interface from `web/`.
- `tide_plots.py` draws the same four figures for either interface.
- `TIDE_example.ipynb` demonstrates the public Python API. Open it with a Jupyter kernel containing the project dependencies.
- `test_tide.py` covers the bundled files, a control-versus-control comparison, a known mixture with two read offsets, reverse-guide coordinates, and browser uploads.
- `archive/` holds the earlier prototype and the 2025 working copy. The course slides and chromatogram figure are not included in this repository.
