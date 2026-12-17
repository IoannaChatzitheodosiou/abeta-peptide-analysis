"""Build the statistics table: one row per MD hypothesis per assay, with the full test detail.

A companion to the Table 1 script. Table 1 reports one compact ΔFluorescence cell
per hypothesis and assay; this table reports, for the same hypotheses, the test
that was used, the group means, the effect size, the interval, and the raw and
multiplicity-adjusted P values.

Plate-assay numbers come from the notebook's own statistical architecture
(ThT37-kinetics_graph.ipynb, which the CV notebooks also use), so they match the
notebooks and the exported statistical_analysis CSVs exactly. Microscopy numbers
are recomputed here from image_total_fluorescence.csv with the same one-sided
Mann-Whitney U test that image_total_fluorescence.py applies.

Usage:
    python make_stats_table.py [<plate_assays dir>] [<microscopy dir>] [-o <out dir>]

<plate_assays dir> holds the notebooks, the YAML files and the plate-reader
exports. <microscopy dir> holds plotsettings.yaml and the stats_output folder
written by image_total_fluorescence.py; pass --no-microscopy for plate assays
only. Both are found automatically when exactly one folder nearby holds the
data; otherwise pass them (the code and the data may live in different places).
Writes stats_table_long.csv and stats_table.csv to the output folder
(default <plate_assays dir>/notebook_output/stats_table/). Nothing else is touched.
"""
import argparse
import contextlib
import io
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

ALPHA = 0.05
BOOTSTRAP_SAMPLES = 10000
BOOTSTRAP_SEED = 20260820  # same seed convention as the notebook's permutation code

NTER = ["1-7", "5-11", "9-15"]  # N-terminal reference group
ASSAYS = {"ThT 37°C": "ThT37", "CV 37°C": "CV37", "CV 42°C": "CV42"}

# (table label, members, notebook result table, key column, key value)
HYPOTHESES = [
    ("CHC > N-ter", ["16-22", "17-23"], "regional", "Contrast", "CHC vs N-terminal"),
    ("C-ter > N-ter", ["29-35", "33-39", "36-42"], "regional", "Contrast", "C-terminal vs N-terminal"),
    ("Aβ16–22 > N-ter", ["16-22"], "confirmatory", "System", "16-22"),
    ("Aβ29–35 > N-ter", ["29-35"], "confirmatory", "System", "29-35"),
    ("Aβ33–39 > N-ter", ["33-39"], "confirmatory", "System", "33-39"),
    # Not an MD prediction: reported with its unadjusted P, outside the Holm
    # families, so adding it does not change the confirmatory results above.
    ("Aβ25–31 > N-ter (exploratory)", ["25-31"], "exploratory", "System", "25-31"),
]

# Which P column of each notebook table is the multiplicity-adjusted one.
ADJUSTED_P = {
    "regional": ("Regional Holm sensitivity P", "Holm within the 2 regional contrasts"),
    "confirmatory": ("Three-test Holm P", "Holm within the 3 confirmatory peptides"),
    "exploratory": (None, "none (exploratory, reported unadjusted)"),
}

COLUMNS = [
    "Assay", "Hypothesis", "Family", "Comparison", "Endpoint", "Test", "Sidedness",
    "n reference", "n target", "Reference mean", "Reference SD", "Target mean", "Target SD",
    "Mean difference", "Median difference", "Fold change", "Effect size", "Effect size type", "95% CI",
    "Spread of unit differences", "Raw P", "Adjusted P", "Multiplicity correction",
    "Direction", "Direction matches MD", "Significant (adjusted P<0.05)",
]


# ---------------------------------------------------------------- locating data
NOTEBOOK_NAME = "ThT37-kinetics_graph.ipynb"
PLATE_FILES = ["260716_ThT_37.xls", "260626_CV_37.xlsx", "cv_abeta_all_CV_42.xls"]
MICROSCOPY_CSV = "image_total_fluorescence.csv"


def plate_dir_problem(path):
    """Why this folder cannot be used as the plate-assay folder, or None if it can."""
    if not path.is_dir():
        return "not a folder"
    if not (path / NOTEBOOK_NAME).is_file():
        return f"no {NOTEBOOK_NAME}"
    missing = [f for f in PLATE_FILES if not (path / f).is_file()]
    if missing:
        return "plate-reader exports missing: " + ", ".join(missing)
    return None


def microscopy_dir_problem(path):
    """Why this folder cannot be used as the microscopy folder, or None if it can."""
    if not path.is_dir():
        return "not a folder"
    settings = path / "plotsettings.yaml"
    if not settings.is_file():
        return "no plotsettings.yaml"
    import yaml
    output_folder = (yaml.safe_load(settings.read_text()) or {}).get("output_folder", "")
    if not (path / output_folder / MICROSCOPY_CSV).is_file():
        return (f"no {output_folder}/{MICROSCOPY_CSV} "
                f"(run image_total_fluorescence.py in this folder first)")
    return None


def locate(explicit, subfolder, problem, label):
    """Validate the folder given, or find the one folder nearby that holds the data.

    The code and the data may live in different folders, so rather than guess
    between several candidates this reports them and asks for an explicit path.
    """
    if explicit is not None:
        reason = problem(explicit)
        if reason:
            raise SystemExit(f"error: {explicit} cannot be used as the {label} folder: {reason}")
        return explicit

    here = Path.cwd().resolve()
    script_dir = Path(__file__).resolve().parent
    candidates, seen = [], set()
    roots = [here, here / subfolder, script_dir / subfolder]
    roots += sorted(p / subfolder for p in script_dir.parent.iterdir() if p.is_dir())
    for path in roots:
        path = path.resolve()
        if path in seen:
            continue
        seen.add(path)
        if problem(path) is None:
            candidates.append(path)

    if not candidates:
        raise SystemExit(
            f"error: no {label} folder found nearby. Pass one explicitly:\n"
            f"    python {Path(__file__).name} <plate_assays dir> [<microscopy dir>]\n"
            f"The {label} folder is the one holding "
            + (f"{NOTEBOOK_NAME} and the plate-reader exports."
               if label == "plate-assay" else
               f"plotsettings.yaml and stats_output/{MICROSCOPY_CSV}."))
    if len(candidates) > 1:
        listing = "\n".join(f"    {p}" for p in candidates)
        raise SystemExit(f"error: several possible {label} folders found; "
                         f"pass the one you mean:\n{listing}")
    print(f"Using {label} folder: {candidates[0]}")
    return candidates[0]


# ---------------------------------------------------------------- plate assays
@contextlib.contextmanager
def working_directory(path):
    """The notebook cells resolve their data files against the working directory."""
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def notebook_cell(notebook, index):
    """One code cell of the notebook, runnable outside Jupyter.

    Drops the IPython magics and the IPython import: the cells only use
    display(), and we pass in a no-op display() instead.
    """
    source = "".join(notebook["cells"][index]["source"])
    return "\n".join(l for l in source.splitlines()
                     if not l.lstrip().startswith("%")
                     and "IPython" not in l)


def plateau_wide(all_data, reads_to_skip):
    """Per-well 80–100 h plateau mean, pivoted to runs (rows) x systems (cols)."""
    columns = {}
    for group, df in all_data.items():
        d = df.iloc[:, reads_to_skip:]
        window = d.columns[(d.columns >= 80) & (d.columns <= 100)]
        columns[group] = (d[window] if len(window) else d).mean(axis=1).to_numpy()
    return pd.DataFrame(columns, index=[1, 2, 3])


def plate_assay_rows(data_dir):
    """Run the notebook's statistical architecture for each assay and read off each hypothesis."""
    notebook = json.loads((data_dir / "ThT37-kinetics_graph.ipynb").read_text())
    rows = []
    for assay, short in ASSAYS.items():
        print(f"  {short}: running the notebook's statistical architecture")
        ns = {"display": lambda *a, **k: None, "ACTIVE_DATASET": assay}
        # The executed cells (1, 3, 5, 7, 25) only read files; nothing is written.
        with working_directory(data_dir), contextlib.redirect_stdout(io.StringIO()):
            for i in (1, 3, 5, 7, 25):  # imports, settings, loading, grouping, statistics
                exec(notebook_cell(notebook, i), ns)
            skip = int(ns["settings"].get("reads_to_skip_on_plot", 0))
            wide = plateau_wide(ns["all_data"], skip)  # blank-subtracted, as plotted
            plateau_long = wide.reset_index(names="Replicate").melt(
                id_vars="Replicate", var_name="Group", value_name="Plateau Fluorescence")
            plateau_long["Well"] = [ns["all_data"][g].index[r - 1]
                                    for g, r in zip(plateau_long["Group"], plateau_long["Replicate"])]
            plateau_long = plateau_long.sort_values(
                ["Group", "Replicate"],
                key=lambda s: s.map(list(ns["all_data"]).index) if s.name == "Group" else s)
            stats = ns["run_ioanna_final_statistical_architecture"](
                plateau_long[["Group", "Well", "Plateau Fluorescence"]],
                assay, list(ns["all_data"]), True, False)

        reference = wide[NTER].mean(axis=1)
        for label, members, table, key, value in HYPOTHESES:
            r = stats[table].loc[stats[table][key].eq(value)].iloc[0]
            adjusted_column, correction = ADJUSTED_P[table]
            adjusted_p = float(r[adjusted_column]) if adjusted_column else float(r["Primary P"])
            target = wide[members].mean(axis=1)
            differences = (target - reference).to_numpy()
            # The notebook is the authority on the effect; fail loudly if we disagree.
            assert abs(np.mean(differences) - r["Mean difference"]) < 1e-6, (assay, label)
            matches_md = r["Direction"] == "higher"
            rows.append({
                "Assay": short,
                "Hypothesis": label,
                "Family": table,
                "Comparison": f"{', '.join(members)} vs {', '.join(NTER)}",
                "Endpoint": "Mean plateau fluorescence, 80–100 h (blank-subtracted, a.u.)",
                "Test": f"Blocked raw-value permutation, {r['Statistic'].lower()} statistic "
                        f"({int(r['Valid permutations'])} within-run permutations)",
                "Sidedness": "one-sided (upper tail)",
                "n reference": int(r["Independent n"]),
                "n target": int(r["Independent n"]),
                "Reference mean": float(r["N-terminal mean"]),
                "Reference SD": float(np.std(reference, ddof=1)),
                "Target mean": float(r["Target mean"]),
                "Target SD": float(np.std(target, ddof=1)),
                "Mean difference": float(r["Mean difference"]),
                "Median difference": float(r["Median run difference"]),
                "Fold change": float(r["Fold change"]) if pd.notna(r["Fold change"]) else np.nan,
                "Effect size": float(r["Observed statistic"]),
                "Effect size type": r["Statistic"],
                "95% CI": r["95% CI"],  # "Not estimated defensibly (n=3)"
                "Spread of unit differences": f"runs: {r['Run-difference range']}",
                "Raw P": float(r["Primary P"]),
                "Adjusted P": adjusted_p,
                "Multiplicity correction": correction,
                "Direction": r["Direction"],
                "Direction matches MD": matches_md,
                "Significant (adjusted P<0.05)": bool(matches_md and adjusted_p < ALPHA),
            })
    return rows


# ---------------------------------------------------------------- microscopy
def bootstrap_ci(target, reference, rng):
    """Percentile bootstrap interval for the difference in means."""
    draws = [rng.choice(target, target.size, replace=True).mean()
             - rng.choice(reference, reference.size, replace=True).mean()
             for _ in range(BOOTSTRAP_SAMPLES)]
    low, high = np.percentile(draws, [2.5, 97.5])
    return low, high


def microscopy_rows(microscopy_dir):
    """Image-level total fluorescence, tested the way image_total_fluorescence.py tests it."""
    import yaml
    from scipy.stats import mannwhitneyu
    from statsmodels.stats.multitest import multipletests

    settings = yaml.safe_load((microscopy_dir / "plotsettings.yaml").read_text())
    csv_path = microscopy_dir / settings["output_folder"] / "image_total_fluorescence.csv"
    if not csv_path.exists():
        raise FileNotFoundError(
            f"{csv_path} not found. Run image_total_fluorescence.py in {microscopy_dir} first.")
    per_image = pd.read_csv(csv_path, dtype={"sample": str})
    alternative = settings.get("statistical_tests", {}).get("mannwhitney_alternative", "greater")

    reference = per_image.loc[per_image["sample"].isin(NTER), "image_total_fluorescence"].to_numpy()
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    rows = []
    for label, members, table, _, _ in HYPOTHESES:
        target = per_image.loc[per_image["sample"].isin(members),
                               "image_total_fluorescence"].to_numpy()
        if target.size == 0:
            print(f"  skipping {label}: {', '.join(members)} not in {csv_path.name}")
            continue
        test = mannwhitneyu(target, reference, alternative=alternative)
        # Rank-biserial r: the usual effect size for Mann-Whitney U.
        r_rb = 2 * test.statistic / (target.size * reference.size) - 1
        low, high = bootstrap_ci(target, reference, rng)
        difference = target.mean() - reference.mean()
        median_difference = float(np.median(target) - np.median(reference))
        # The test is on ranks, so the direction follows the rank statistic, not the
        # mean: a few very bright reference images can pull the mean difference
        # negative while most target images still rank higher.
        higher = r_rb > 0
        rows.append({
            "Assay": "Microscopy",
            "Hypothesis": label,
            "Family": table,
            "Comparison": f"{', '.join(members)} vs {', '.join(NTER)}",
            "Endpoint": "Image total fluorescence (sum of raw pixels, a.u.)",
            "Test": "Mann-Whitney U on images",
            "Sidedness": f"one-sided ({alternative})" if alternative != "two-sided" else "two-sided",
            "n reference": reference.size,
            "n target": target.size,
            "Reference mean": reference.mean(),
            "Reference SD": reference.std(ddof=1),
            "Target mean": target.mean(),
            "Target SD": target.std(ddof=1),
            "Mean difference": difference,
            "Median difference": median_difference,
            "Fold change": target.mean() / reference.mean() if reference.mean() > 0 else np.nan,
            "Effect size": r_rb,
            "Effect size type": "Rank-biserial r",
            "95% CI": f"{low:.6g} to {high:.6g} (percentile bootstrap, {BOOTSTRAP_SAMPLES} resamples)",
            "Spread of unit differences": f"images: {target.min():.6g} to {target.max():.6g} "
                                          f"vs reference {reference.min():.6g} to {reference.max():.6g}",
            "Raw P": float(test.pvalue),
            "Adjusted P": np.nan,  # filled in per family below
            "Multiplicity correction": ADJUSTED_P[table][1],
            "Direction": "higher" if higher else ("lower" if r_rb < 0 else "equal"),
            "Direction matches MD": bool(higher),
            "Significant (adjusted P<0.05)": False,  # set below
        })

    micro = pd.DataFrame(rows)
    micro["Adjusted P"] = micro["Raw P"]  # exploratory rows stay unadjusted
    for family in ("regional", "confirmatory"):
        in_family = micro["Family"].eq(family)
        if in_family.any():
            micro.loc[in_family, "Adjusted P"] = multipletests(
                micro.loc[in_family, "Raw P"], method="holm")[1]
    micro["Significant (adjusted P<0.05)"] = (micro["Direction matches MD"]
                                              & (micro["Adjusted P"] < ALPHA))
    return micro.to_dict("records")


# ---------------------------------------------------------------- table
def compact_cell(row):
    """One assay's verdict for one hypothesis: effect, adjusted P, and a marker.

    The effect shown is the one its test is about: the mean difference for the
    plate-assay permutation tests, the median difference for the rank-based
    microscopy test.
    """
    if row["Significant (adjusted P<0.05)"]:
        mark = "✓"
    elif row["Direction matches MD"]:
        mark = "(↑)"
    else:
        mark = "✗"
    if row["Assay"] == "Microscopy":
        effect = row["Median difference"] / 1e9
    else:
        effect = row["Mean difference"]
    return f"{effect:+.3g} (P={row['Adjusted P']:.3g}) {mark}"


def build_compact(long):
    """Hypotheses as rows, assays as columns, plus a count of predictions supported."""
    assays = [a for a in list(ASSAYS.values()) + ["Microscopy"] if a in set(long["Assay"])]
    labels = [h[0] for h in HYPOTHESES if h[0] in set(long["Hypothesis"])]
    predictions = [h[0] for h in HYPOTHESES if h[2] != "exploratory" and h[0] in labels]

    table = pd.DataFrame({"MD prediction": labels})
    for assay in assays:
        by_hypothesis = long[long["Assay"].eq(assay)].set_index("Hypothesis")
        unit = " Δmedian (×10⁹ a.u.)" if assay == "Microscopy" else " Δmean (a.u.)"
        table[assay + unit] = [compact_cell(by_hypothesis.loc[h]) if h in by_hypothesis.index
                               else "" for h in labels]

    summary = {"MD prediction": "Significant / direction matched"}
    for assay, column in zip(assays, table.columns[1:]):
        rows = long[long["Assay"].eq(assay) & long["Hypothesis"].isin(predictions)]
        summary[column] = (f"{int(rows['Significant (adjusted P<0.05)'].sum())}/{len(predictions)}"
                           f"  /  {int(rows['Direction matches MD'].sum())}/{len(predictions)}")
    return pd.concat([table, pd.DataFrame([summary])], ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("plate_dir", type=Path, nargs="?",
                        help="folder with the notebooks, YAML files and plate-reader exports "
                             "(found automatically when unambiguous)")
    parser.add_argument("microscopy_dir", type=Path, nargs="?",
                        help="folder with plotsettings.yaml and stats_output")
    parser.add_argument("--no-microscopy", action="store_true",
                        help="plate assays only")
    parser.add_argument("-o", "--out", type=Path,
                        help="output folder (default <plate_dir>/notebook_output/stats_table)")
    args = parser.parse_args()

    plate_dir = locate(args.plate_dir.resolve() if args.plate_dir else None,
                       "plate_assays", plate_dir_problem, "plate-assay")
    microscopy_dir = None
    if not args.no_microscopy:
        microscopy_dir = locate(args.microscopy_dir.resolve() if args.microscopy_dir else None,
                                "microscopy", microscopy_dir_problem, "microscopy")
    out_dir = (args.out.resolve() if args.out
               else plate_dir / "notebook_output" / "stats_table")

    print("Plate assays:")
    rows = plate_assay_rows(plate_dir)
    if microscopy_dir:
        print("Microscopy:")
        rows += microscopy_rows(microscopy_dir)

    long = pd.DataFrame(rows)[COLUMNS]
    compact = build_compact(long)

    out_dir.mkdir(parents=True, exist_ok=True)
    long.to_csv(out_dir / "stats_table_long.csv", index=False)
    compact.to_csv(out_dir / "stats_table.csv", index=False)

    print()
    print(compact.to_string(index=False))
    print("\n✓ = significant in the predicted direction after correction; "
          "(↑) = predicted direction, not significant; ✗ = opposite direction.")
    print("\nWritten to", out_dir)


if __name__ == "__main__":
    main()
