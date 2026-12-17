# Aβ heptapeptide analysis

Analysis code for the Aβ heptapeptide aggregation experiments:

- **Microscopy:** image-level total fluorescence of aggregate images.
- **Plate assays:** ThT and CV aggregation kinetics from plate-reader data.

Only code and configuration are tracked here. Raw data and generated outputs
are not (see `.gitignore`).

## Layout

```
make_stats_table.py             # statistics table: one row per MD hypothesis per assay
microscopy/
  image_total_fluorescence.py  # sums each raw image, plots per sample, tests vs N-terminal peptides
  plotsettings.yaml            # samples, colours, output folder and test settings
  README.md                    # details of the microscopy analysis
plate_assays/
  ThT37-kinetics_graph.ipynb   # ThT 37 °C; also holds the plotting/statistics code shared by the CV notebooks
  CV37-kinetics_graph.ipynb    # CV 37 °C, dye-control corrected (runs ThT37-kinetics_graph.ipynb via %run)
  CV42-kinetics_graph.ipynb    # CV 42 °C, dye-control corrected (runs ThT37-kinetics_graph.ipynb via %run)
  settings.yaml                # read interval, smoothing window, font sizes, colours
  groups_<assay>.yaml          # well → peptide assignment for each plate, plus panel y-limits
  groups_<assay>_control.yaml  # dye-only control wells for each plate
```

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Data

All paths in the YAML files and notebooks are relative to their own folder, so
place the data next to the code.

**Microscopy:** one folder per sample inside `microscopy/` holding the raw
images in `All_Images/`, for example `microscopy/peptide1_1-7/All_Images/*.tif`
and `microscopy/control/All_images/*.tif`. The sample folders are listed in
`microscopy/plotsettings.yaml`.

**Plate assays:** the plate-reader exports go in `plate_assays/`:

| Dataset    | Data file                | Dye control file          |
|------------|--------------------------|---------------------------|
| ThT 37 °C  | `260716_ThT_37.xls`      | `261014_tht_control.xlsx` |
| CV 37 °C   | `260626_CV_37.xlsx`      | `cv_37_control.xls`       |
| CV 42 °C   | `cv_abeta_all_CV_42.xls` | `cv_42_dye_control.xls`   |

## Running

**Microscopy:**

```bash
cd microscopy
python image_total_fluorescence.py   # -> stats_output/
```

**Plate assays:** start Jupyter from inside `plate_assays/` (the notebooks
read their files from the working directory) and run a notebook top to bottom.
Results go to `plate_assays/notebook_output/<dataset>/` and publication PDFs to
`plate_assays/Ioanna_Figures_Export/`.

## Statistics table

`make_stats_table.py` collects the statistics for each MD-predicted hypothesis
across all four readouts into one table:

```bash
python make_stats_table.py                             # finds the data folders itself
python make_stats_table.py <plate dir> <microscopy dir>  # or name them
python make_stats_table.py <plate dir> --no-microscopy   # plate assays only
python make_stats_table.py -o out/                       # write elsewhere
```

This repository holds no data, so the script works on whichever folders hold
it. With no arguments it looks in the working directory and beside this
repository for the one folder holding `ThT37-kinetics_graph.ipynb` with the
plate-reader exports, and the one holding `plotsettings.yaml` with
`stats_output/image_total_fluorescence.csv`. It prints the folders it picked.
If several could match, it lists them and asks you to name one, rather than
guess which dataset you meant.

It writes to `plate_assays/notebook_output/stats_table/` by default:

- `stats_table_long.csv`: one row per hypothesis per assay, with the test used,
  group means and SDs, mean and median difference, effect size, interval, raw
  and multiplicity-adjusted P, direction, and the significance verdict.
- `stats_table.csv`: the compact version, hypotheses as rows and assays as
  columns, ending in a count of predictions supported.

The plate-assay numbers are not recomputed: the script runs the statistics
cells of `ThT37-kinetics_graph.ipynb` for each dataset, so the means and P
values are identical to the notebooks and to the exported
`notebook_output/<dataset>/statistical_analysis/` CSVs. It reads the plate
files and writes only to the output folder. Microscopy numbers come from
`microscopy/stats_output/image_total_fluorescence.csv`, so run
`image_total_fluorescence.py` first; they use the same one-sided Mann-Whitney U
test against the pooled N-terminal images, with Holm correction inside each
family.

Two conventions worth knowing when reading the table:

- The plate assays have 3 matched runs, so no confidence interval is reported
  for them; the notebook's `Not estimated defensibly (n=3)` is carried through,
  with the per-run spread given instead. Microscopy, with 15 images per sample,
  gets a percentile bootstrap interval.
- Direction follows the test. For the plate permutation tests that is the mean
  difference; for the rank-based microscopy test it is the rank-biserial `r`,
  because a few very bright reference images can pull the mean difference
  negative while most target images still rank higher (Aβ33–39 is such a case).
