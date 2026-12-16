# Microscopy: image-level total fluorescence

`image_total_fluorescence.py` quantifies Aβ heptapeptide aggregates from the
raw fluorescence images. For each image it sums all the pixels. It does no
particle detection, segmentation, background subtraction or outlier removal,
so every image is one data point.

## Input

One folder per sample inside `microscopy/`, with the raw `.tif` images in an
`All_Images` subfolder (case-insensitive), e.g.:

```
microscopy/
  peptide1_1-7/All_Images/*.tif
  ...
  control/All_images/*.tif
```

Sample folders are listed under `Files` in `plotsettings.yaml`. Each entry
points at `<sample folder>/processed_All_Images_noback/all_results.csv`, but
the script uses that path only to find the sample folder. It reads the images
from `<sample folder>/All_Images`, and the CSV itself does not have to exist.

## Running

```bash
cd microscopy
python image_total_fluorescence.py
```

## Output

Written to `output_folder` (default `stats_output/`):

- `image_total_fluorescence.csv`: one row per image with the total, min, mean
  and max pixel value and saturation measures (`saturated_pixels`,
  `saturated_pixel_fraction`, `saturated_signal_fraction`).
- `image_total_fluorescence_by_sample.pdf`: box plot of image totals per
  sample. Images that contain saturated pixels are drawn as hollow points,
  because their totals are lower bounds. The dotted line is the mean of the
  N-terminal reference group.

A per-sample saturation summary and the statistics table are printed to the
console.

## Statistics

Each sample is compared with the pooled images of the N-terminal reference
group (`1-7`, `5-11`, `9-15`) by a Mann-Whitney U test.

- Samples in `confirmatory_samples` (the MD-predicted peptides) are
  Holm-corrected among themselves.
- All other samples use the unadjusted P value, and their stars carry
  `exploratory_marker` (default `†`).
- Samples in `unannotated_samples` (default `control`) are not tested.

Stars: `*` P < 0.05, `**` P < 0.01, `***` P < 0.001, `****` P < 0.0001.

## Settings (`plotsettings.yaml`)

| Key | Meaning |
|-----|---------|
| `Files` | Sample label → `all_results.csv` path (sets the sample folder and plot order). Comment a line out to drop that sample. |
| `Colours` | Sample label → box colour. |
| `output_folder` | Where the CSV and PDF are written. |
| `n_terminal_comparison_annotations.enabled` | Run the tests and draw stars. |
| `n_terminal_comparison_annotations.confirmatory_samples` | Samples Holm-corrected as the confirmatory family. |
| `n_terminal_comparison_annotations.exploratory_marker` | Marker added to stars of exploratory samples. |
| `n_terminal_comparison_annotations.unannotated_samples` | Samples excluded from testing. |
| `statistical_tests.mannwhitney_alternative` | `greater` (default, one-tailed "higher than N-terminal"), `less` or `two-sided`. |

`particle_filter`, `image_total_fluorescence_annotations` and
`n_terminal_comparison_annotations.correction` are not used by this script.
