# Does cell morphology expand the list of active compounds in retrospective screening?

The original comparison tested two model-selection rules. The post hoc analyses distinguish hits across assays from the number of distinct active compounds, at equal testing capacity.

## Code and data availability

This repository provides the analysis and plotting code. The article has one supplementary PDF with methods, figures S1–S7 and tables S1–S43. The revised per-compound predictions, intermediate tables, plotting inputs and local workbooks are not distributed here or with that PDF. The public repository alone cannot replay all revised results. The older snapshots in `reference_results/` cover only the earlier analysis.

### Checks available with a fresh clone

Install the dependencies as described below. Run `python -m unittest discover -s tests -v` for the original release checks. These tests do not validate the revised predictive comparisons.

### Replaying the revised comparisons with local inputs

If you have the original local fixed-prediction archive, run the following from the repository root, replacing the path with its actual location:

```text
python current/reproduce.py /path/to/predictions.zip
```

The command verifies the local bundle against its SHA256.json file and copies the CSV inputs under current/ into a new output directory. It reconstructs the selected lists, checks key summaries, and generates Figures 1–6 and S6 in outputs/revised/plots/. Choose a fresh directory with --out for another run. The replay reads fitted predictions and previously calculated reassignment estimates. It does not retrain models or repeat the reassignment simulation.

For Figure S2, the second argument below must contain Figure_S2_a.csv and Figure_S2_b.csv from the local paired contrasts. The script writes PDF, SVG and TIFF copies.

```text
python current/draw_s2.py outputs/s2 /path/to/Figure_source_data
```

### Source map

| Purpose | Files |
| --- | --- |
| Revised selection lists and checks of saved predictions | [replay.py](current/replay.py), [check_results.py](current/check_results.py) |
| Current main figures and Figure S6 | [draw_main.py](current/draw_main.py) |
| Figure S2 | [draw_s2.py](current/draw_s2.py) |
| Historical stress assays and earlier receptor extension | [stress comparisons](analysis/stress_comparisons/) |
| Selection-rule simulations | [run_simulations.py](analysis/EUOS_locked_fusion_evaluation_2026-09-21_v2/run_simulations.py) |
| Optional extraction from an existing local indexed workbook | [restore.py](tools/restore.py) |

The workbook utility is intended only for users who already have the study workbooks. It verifies the uncompressed input contents and restores the original directory structure. It does not supply missing study data. It is not needed for the public release tests.

## Analytical source

- `analysis/stress_comparisons` contains correction, repeated fit, model comparison and simulation checks.
- `analysis/panel_comparisons` contains assignment controls and the separately fitted Broad models. Original coverage metadata and intermediate Broad files belong in `data/broad_inputs`.
- `analysis/release14` contains revised structure joins, grading, model fitting and uncertainty calculations. Obtain the release 14 full archive at https://data.evebio.org/ and place it at `data/evebio_data_release14.zip`.
- `analysis/follow_up` contains the fixed-compound RXR analyses, missing-outcome bounds, stability checks and recalibration.

These scripts document the analytical stages. Full training depends on external data, preceding results and project-specific intermediate snapshots. The workflow above requires local predictions. The earlier 13-assay analysis is historical. The current receptor analysis uses nine eligible modes and 140 tests. The provenance manifest covers the original release.


## Installation and original release

Use Python 3.13 and an isolated environment. Install the tested dependency versions:

```text
git clone https://github.com/Ethan1990-code/cell-morphology-.git
cd cell-morphology-
python -m venv .venv
```

Activate the environment (`.venv\Scripts\Activate.ps1` in PowerShell, or `source .venv/bin/activate` in a POSIX shell), then:

```text
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

To regenerate the **earlier** four main and five supplementary figures and their source data (historical numbering):

```text
python tools/restore_reference_results.py
python figures/build_figures_v81.py
```

TIFF (600 dpi), PDF and SVG outputs appear in `outputs/Figures/`. Panel-level source data and PNG previews appear in `outputs/figure_build/`. This path replots supplied results; it does **not** rerun model training. Use a separate fresh clone for a raw-data rerun, following the [reproduction guide](docs/REPRODUCING.md).

## Original analysis layout (historical numbering)

| Directory | Purpose |
| --- | --- |
| `analysis/` | Final analyses and the earlier scripts on which they depend |
| `preprocessing/` | Public-data identity matching, profile preparation and count-proxy extraction |
| `figures/` | Original figure builder, historical numbering |
| `reference_results/` | Frozen result CSVs used for figures and tables, including compound-level predictions; no patient data |
| `docs/` | Data access, execution order, validation scope and mapping for Tables 1-2 and S1-S20 |
| `provenance/` | SHA-256 manifest connecting published files to their source versions |
| `tests/`, `tools/` | Bounded release checks and a non-overwriting result-restore helper |

See [data sources](docs/DATA_SOURCES.md), [table-to-result mapping](docs/table_source_map.json) and [validation record](docs/VALIDATION.md). Raw data, large archives, Word manuscripts and private working files are excluded. Dated directory names preserve the provenance and dependencies of the published analyses.

## Important interpretation and reproducibility limits

- Use **EUOS v2**, the final corrected analysis. A compound-identity/scaffold representation issue was corrected after v1 scores had been seen. This is a disclosed corrected reanalysis, not another independent blinded experiment.
- Only two EUOS endpoints qualified for the primary external evaluation. Supporting datasets address related but different questions; they are not interchangeable external replications.
- The adapted similarity comparator follows a documented formula slice, not a complete reproduction of the source publication's benchmark.
- The release was prepared by relocating paths, retaining statistical code and checking frozen outputs. A new complete raw-data model-fitting run was not performed for packaging. Package pins describe the tested packaging environment, not a claim that every historical run used identical versions.

## License and citation

Original software is released under the [MIT License](LICENSE). Upstream data and third-party software remain subject to their own licenses and attribution requirements; this repository does not relicense them. Consult the linked sources before redistribution.

For reproducible citation, use this repository URL and the exact commit used. No software DOI or paper publication DOI is asserted by this release. Please report reproducibility issues through the repository's issue tracker, including the commit, environment, command and error message, without uploading confidential data.
