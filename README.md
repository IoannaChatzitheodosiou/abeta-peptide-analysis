# Aβ heptapeptide analysis

Analysis code for the Aβ heptapeptide aggregation experiments:

- **Microscopy:** image-level total fluorescence of aggregate images.
- **Plate assays:** ThT and CV aggregation kinetics from plate-reader data.

Only code and configuration are tracked here. Raw data and generated outputs
are not (see `.gitignore`).

## Layout

```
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
