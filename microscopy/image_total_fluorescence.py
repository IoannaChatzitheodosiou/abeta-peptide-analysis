"""Image-level total fluorescence: extract from the TIFFs and plot, in one pass.

Run from the microscopy folder (the one holding plotsettings.yaml and the sample folders):
    python3 image_total_fluorescence.py

Reads every raw .tif, sums its pixels, records how much of it is saturated, and
writes:
    <output_folder>/image_total_fluorescence.csv   one row per image
    <output_folder>/image_total_fluorescence_by_sample.pdf

Every image is one data point. No particle detection, segmentation or outlier
removal is involved: the total is just the sum of all pixels, so it does not
depend on anything the segmentation does. Pixels are summed raw, without
background subtraction.

Sample labels, order, colours, output folder and the star settings come from
plotsettings.yaml.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import tifffile
import yaml
from scipy.stats import mannwhitneyu

SETTINGS_FILE = "plotsettings.yaml"
CSV_NAME = "image_total_fluorescence.csv"
PDF_NAME = "image_total_fluorescence_by_sample.pdf"
VALUE = "image_total_fluorescence"

N_TERMINAL = ["1-7", "5-11", "9-15"]  # reference group for the statistics

STAR_THRESHOLDS = [(1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (5e-2, "*")]


# ---------------------------------------------------------------- extraction
def find_image_folder(results_csv):
    """The raw-image folder for a sample, from its all_results.csv path.

    plotsettings.yaml points at <sample>/processed_.../all_results.csv, and the
    images sit in <sample>/All_Images (spelled All_images for the control).
    """
    sample_folder = os.path.dirname(os.path.dirname(results_csv))
    for name in os.listdir(sample_folder):
        if name.lower() == "all_images":
            return os.path.join(sample_folder, name)
    raise FileNotFoundError(f"No All_Images folder in {sample_folder}")


def measure_image(path):
    """Total intensity of one image, plus how much of it is saturated."""
    pixels = tifffile.imread(path)
    ceiling = np.iinfo(pixels.dtype).max  # 65535 for uint16
    saturated = pixels >= ceiling
    total = float(pixels.sum(dtype=np.float64))
    return {
        VALUE: total,
        "n_pixels": pixels.size,
        "min_fluorescence": float(pixels.min()),
        "mean_fluorescence": float(pixels.mean(dtype=np.float64)),
        "max_fluorescence": float(pixels.max()),
        "saturation_ceiling": int(ceiling),
        "saturated_pixels": int(saturated.sum()),
        "saturated_pixel_fraction": float(saturated.mean()),
        # share of the image total contributed by pixels sitting on the ceiling,
        # i.e. how much of this number is a lower bound rather than a measurement
        "saturated_signal_fraction": float(pixels[saturated].sum(dtype=np.float64) / total)
        if saturated.any() and total > 0 else 0.0,
    }


def extract(files):
    """Measure every image of every sample."""
    rows = []
    for sample, results_csv in files.items():
        folder = find_image_folder(results_csv)
        images = sorted(f for f in os.listdir(folder) if f.lower().endswith((".tif", ".tiff")))
        print(f"  {sample:8} {len(images):3} images  ({folder})")
        for name in images:
            row = {"sample": sample, "image": name}
            row.update(measure_image(os.path.join(folder, name)))
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- stats
def holm(p_values):
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running_max = 0.0
    for rank, idx in enumerate(order):
        running_max = max(running_max, (len(p) - rank) * p[idx])
        adjusted[idx] = min(running_max, 1.0)
    return adjusted


def stars_for(p):
    for threshold, stars in STAR_THRESHOLDS:
        if p < threshold:
            return stars
    return ""


def compare_to_n_terminal(per_image, samples, alternative, confirmatory,
                          unannotated, exploratory_marker):
    """Mann-Whitney U of each sample vs the pooled N-terminal images.

    Confirmatory samples get Holm-corrected P values; other samples use the
    unadjusted P and get the exploratory marker. Returns {sample: label}.
    """
    reference = per_image.loc[per_image["sample"].isin(N_TERMINAL), VALUE]
    rows = []
    for sample in samples:
        if sample in N_TERMINAL or sample in unannotated:
            continue
        values = per_image.loc[per_image["sample"] == sample, VALUE]
        if values.empty:
            continue
        p = mannwhitneyu(values, reference, alternative=alternative).pvalue
        rows.append({"sample": sample, "n": len(values), "p": p,
                     "confirmatory": sample in confirmatory})
    results = pd.DataFrame(rows)

    conf = results["confirmatory"]
    results["p_used"] = results["p"]
    if conf.any():
        results.loc[conf, "p_used"] = holm(results.loc[conf, "p"])
    results["stars"] = [stars_for(p) for p in results["p_used"]]

    print(f"\nMann-Whitney U ({alternative}) vs N-terminal "
          f"(n = {len(reference)} images):")
    print(results.to_string(index=False))

    return {
        row["sample"]: row["stars"] + ("" if row["confirmatory"] else exploratory_marker)
        for _, row in results.iterrows() if row["stars"]
    }


def report_saturation(per_image):
    """Saturation per sample: a saturated total is a lower bound, not a measurement."""
    summary = per_image.groupby("sample").agg(
        images=("image", "size"),
        saturated_images=("saturated_pixels", lambda x: int((x > 0).sum())),
        max_saturated_pixel_pct=("saturated_pixel_fraction", lambda x: 100 * x.max()),
        max_saturated_signal_pct=("saturated_signal_fraction", lambda x: 100 * x.max()),
    )
    print("\nSaturation (clipped pixels cap the total, so affected images "
          "under-report):")
    print(summary.round(3).to_string())
    return summary


# ---------------------------------------------------------------- plot
def upper_whisker(values):
    q1, q3 = values.quantile(0.25), values.quantile(0.75)
    iqr = q3 - q1
    if iqr <= 0:
        return values.max()
    return values[values <= q3 + 1.5 * iqr].max()


def add_star_labels(ax, per_image, samples, labels):
    values = per_image[VALUE]
    offset = 0.01 * (values.max() - values.min())
    y_top = ax.get_ylim()[1]
    for x, sample in enumerate(samples):
        if sample not in labels:
            continue
        y = min(upper_whisker(per_image.loc[per_image["sample"] == sample, VALUE]) + offset,
                0.98 * y_top)
        ax.text(x, y, labels[sample], ha="center", va="bottom",
                fontsize=11, fontweight="bold")


def add_reference_bracket(ax, samples, label="N-terminal ref"):
    xs = [i for i, s in enumerate(samples) if s in N_TERMINAL]
    if len(xs) < 2:
        return
    y_min, y_max = ax.get_ylim()
    span = y_max - y_min
    y = y_max + 0.04 * span
    height = 0.03 * span
    x0, x1 = min(xs) - 0.25, max(xs) + 0.25
    ax.plot([x0, x0, x1, x1], [y, y + height, y + height, y],
            color="black", linewidth=1.2, clip_on=False)
    ax.text((x0 + x1) / 2, y + height + 0.01 * span, label,
            ha="center", va="bottom", fontsize=10)
    ax.set_ylim(y_min, y + height + 0.06 * span)


def plot(per_image, samples, palette, labels, out_path):
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.boxplot(data=per_image, x="sample", y=VALUE, order=samples,
                hue="sample", palette=palette, fliersize=0, dodge=False,
                legend=False, ax=ax)

    # saturated fields are hollow: their totals are lower bounds
    clean = per_image[per_image["saturated_pixels"] == 0]
    saturated = per_image[per_image["saturated_pixels"] > 0]
    sns.stripplot(data=clean, x="sample", y=VALUE, order=samples,
                  color="black", size=2.5, alpha=0.4, jitter=0.15, ax=ax)
    if not saturated.empty:
        sns.stripplot(data=saturated, x="sample", y=VALUE, order=samples,
                      facecolor="none", edgecolor="black", linewidth=0.8,
                      marker="o", size=5, alpha=0.9, jitter=0.15, ax=ax)

    n_terminal_mean = per_image.loc[per_image["sample"].isin(N_TERMINAL), VALUE].mean()
    ax.axhline(n_terminal_mean, color="#BEBEBE", linestyle=":", linewidth=1.5, alpha=0.9)

    add_star_labels(ax, per_image, samples, labels)
    add_reference_bracket(ax, samples)

    ax.set_title("Image-level Total Fluorescence by Sample")
    ax.set_xlabel("Sample")
    ax.set_ylabel("Image Total Fluorescence")
    # ax.set_ylim(0, 40000000000)
    ax.tick_params(axis="x", labelrotation=90)
    if not saturated.empty:
        ax.scatter([], [], facecolor="none", edgecolor="black", linewidth=0.8,
                   s=25, label="contains saturated pixels")
        ax.legend(loc="upper right", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    with open(SETTINGS_FILE) as f:
        settings = yaml.safe_load(f)

    files = settings["Files"]
    samples = list(files)
    palette = settings.get("Colours", "pastel")
    output_folder = settings["output_folder"]
    os.makedirs(output_folder, exist_ok=True)

    print("Reading images:")
    per_image = extract(files)

    csv_path = os.path.join(output_folder, CSV_NAME)
    per_image.to_csv(csv_path, index=False)

    report_saturation(per_image)

    labels = {}
    star_cfg = settings.get("n_terminal_comparison_annotations", {})
    if star_cfg.get("enabled", True):
        labels = compare_to_n_terminal(
            per_image,
            samples,
            alternative=settings.get("statistical_tests", {}).get("mannwhitney_alternative", "greater"),
            confirmatory=set(star_cfg.get("confirmatory_samples", [])),
            unannotated=set(star_cfg.get("unannotated_samples", ["control"])),
            exploratory_marker=star_cfg.get("exploratory_marker", "†"),
        )

    pdf_path = os.path.join(output_folder, PDF_NAME)
    plot(per_image, samples, palette, labels, pdf_path)
    print("\nSaved:", csv_path)
    print("Saved:", pdf_path)


if __name__ == "__main__":
    main()
