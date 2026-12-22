#!/usr/bin/env python3
"""
Create overview stacked barplots of context-essential genes per Cancer Driver.

- Input: CSV/TSV table with at least columns:
  'Cancer_Driver', 'Gene', 'gene_classification', 'context', 'Tissues'
- Optional tissue table (e.g. Tincrease_sign_pot_associations_geneclass.csv) with
  'Gene', 'Tissues' to classify context-essential genes as tissue-essential with a
  driver boost vs driver-induced only.
- Output: Two-panel horizontal figure
    left (3/4 width): stacked barplot by gene_classification per cancer driver
    right (1/4 width): percentage of driver-induced genes per cancer driver (grey bars)
    shared y-axis: cancer drivers

Usage example:
    bin/cancerdrivers_overview.py \
        --input /path/to/CDincrease_sign_pot_associations_geneclass.csv \
        --tissue_input /path/to/Tincrease_sign_pot_associations_geneclass.csv \
        --output cancerdrivers_overview
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Project modules
from modules.plotting_functions import gene_category_color_map
from modules.basic_variables import (
    setup_matplotlib,
    set_plot_fontsizes,
    fontsizes,
)

# Figure size constants (inches) tuned for fontsizes [12, 10, 8]
FIG_TOTAL_WIDTH = 6.2
FIG_STACKED_BARH_ROW_INCH = 0.24
FIG_STACKED_BARH_MIN_HEIGHT = 3.0
DRIVER_INDUCED_BAR_COLOR = "#bdbdbd"

# Preferred order for categories; only those present will be used
PREFERRED_ORDER = [
    "common",
    "medium",
    "rare",
    "robustly_unique",
    "core_essential",
    "never_essential",
]

# Context-essential genes already tissue-essential vs only essential with driver mutation
TISSUE_OVERLAP_CATEGORIES = {
    "tissue_essential_boosted": "Tissue-essential (boosted)",
    "driver_induced": "Driver-induced only",
}
TISSUE_OVERLAP_ORDER = list(TISSUE_OVERLAP_CATEGORIES.keys())


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot a stacked horizontal bar chart of unique genes per gene_classification "
            "for each Cancer Driver."
        )
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to input CSV/TSV with columns: Cancer_Driver, Gene, gene_classification",
    )
    parser.add_argument(
        "--tissue_input",
        required=True,
        help=(
            "Path to tissue context-essentiality table "
            "(e.g. Tincrease_sign_pot_associations_geneclass.csv). "
        ),
    )
    parser.add_argument(
        "--tabletype",
        required=True,
        choices=["CDincrease", "CDdecrease"],
        help="Indicate if the passed tables are for increased or decreased essentiality",
    )
    parser.add_argument(
        "--output",
        default=".",
        help="Optional output prefix (without extension). If not set, .",
    )
    return parser.parse_args()


def load_table(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    # Auto-detect separator by suffix; default to comma
    sep = "," if p.suffix.lower() in {".csv", ""} else "\t"
    df = pd.read_csv(p, sep=sep)

    required = {"Cancer_Driver", "Gene", "gene_classification", "context", "Tissues"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"Input is missing required columns: {sorted(missing)}")

    # Coerce relevant columns to str and dropna in Gene
    df = df.dropna(subset=["Gene"]).copy()
    df["Cancer_Driver"] = df["Cancer_Driver"].astype(str)
    df["Gene"] = df["Gene"].astype(str)
    df["gene_classification"] = df["gene_classification"].astype(str)
    df["context"] = df["context"].astype(str)
    df["Tissues"] = df["Tissues"].astype(str)
    return df


def load_tissue_table(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Tissue input file not found: {path}")
    df = pd.read_csv(p)

    required = {"Gene", "Tissues"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"Tissue input is missing required columns: {sorted(missing)}")

    df = df.dropna(subset=["Gene", "Tissues"]).copy()
    df["Gene"] = df["Gene"].astype(str)
    df["Tissues"] = df["Tissues"].astype(str)
    return df


def build_tissue_essential_pairs(tissue_df: pd.DataFrame) -> set[tuple[str, str]]:
    return set(zip(tissue_df["Gene"], tissue_df["Tissues"], strict=True))


def annotate_tissue_overlap(
    cd_df: pd.DataFrame, tissue_essential_pairs: set[tuple[str, str]]
) -> pd.DataFrame:
    """Label each cancer-driver context gene by tissue baseline essentiality."""
    annotated = cd_df.copy()
    is_tissue_essential = [
        (gene, tissue) in tissue_essential_pairs
        for gene, tissue in zip(annotated["Gene"], annotated["Tissues"], strict=True)
    ]
    annotated["tissue_overlap"] = np.where(
        is_tissue_essential,
        "tissue_essential_boosted",
        "driver_induced",
    )
    return annotated


def compute_counts(df: pd.DataFrame) -> pd.DataFrame:
    """Return a wide table: index=Cancer_Driver, columns=gene_classification, values=nunique(Gene)."""
    gene_class = df.drop_duplicates(subset=["Cancer_Driver", "Gene"])[
        ["Cancer_Driver", "Gene", "gene_classification"]
    ]
    counts = (
        gene_class.groupby(["Cancer_Driver", "gene_classification"])["Gene"]
        .nunique()
        .unstack(fill_value=0)
    )
    # Restrict and order columns to present categories in preferred order
    present = [c for c in PREFERRED_ORDER if c in counts.columns]
    # If there are any unexpected categories, append them at end to not drop information
    unexpected = [c for c in counts.columns if c not in present]
    ordered_cols = present + unexpected
    counts = counts[ordered_cols]

    # Sort drivers by total descending
    counts = counts.assign(_total=counts.sum(axis=1)).sort_values("_total", ascending=False).drop(columns=["_total"])  # type: ignore[arg-type]
    return counts


def assign_gene_level_tissue_overlap(df: pd.DataFrame) -> pd.DataFrame:
    """Assign one tissue-overlap label per (Cancer_Driver, Gene) pair."""
    boosted = "tissue_essential_boosted"

    def _label(overlap_values: pd.Series) -> str:
        if (overlap_values == boosted).any():
            return boosted
        return "driver_induced"

    return df.groupby(["Cancer_Driver", "Gene"], as_index=False)["tissue_overlap"].agg(
        _label
    )


def compute_tissue_overlap_counts(df: pd.DataFrame) -> pd.DataFrame:
    """Return wide table: index=Cancer_Driver, columns=tissue_overlap, values=nunique(Gene)."""
    gene_overlap = assign_gene_level_tissue_overlap(df)
    counts = (
        gene_overlap.groupby(["Cancer_Driver", "tissue_overlap"])["Gene"]
        .nunique()
        .unstack(fill_value=0)
    )
    present = [c for c in TISSUE_OVERLAP_ORDER if c in counts.columns]
    unexpected = [c for c in counts.columns if c not in present]
    counts = counts[present + unexpected]
    counts = (
        counts.assign(_total=counts.sum(axis=1))
        .sort_values("_total", ascending=False)
        .drop(columns=["_total"])
    )
    return counts


def compute_driver_induced_percent(overlap_counts: pd.DataFrame) -> pd.Series:
    """Return the percentage of driver-induced genes per cancer driver."""
    totals = overlap_counts.sum(axis=1)
    if "driver_induced" not in overlap_counts.columns:
        return pd.Series(0.0, index=overlap_counts.index, name="driver_induced_percent")
    driver_induced = overlap_counts["driver_induced"]
    percent = driver_induced / totals * 100.0
    percent = percent.where(totals > 0, 0.0)
    percent.name = "driver_induced_percent"
    return percent


def compute_tissue_boost_percent(overlap_counts: pd.DataFrame) -> pd.Series:
    """Return the percentage of tissue-essential genes per cancer driver."""
    totals = overlap_counts.sum(axis=1)
    if "tissue_essential_boosted" not in overlap_counts.columns:
        return pd.Series(0.0, index=overlap_counts.index, name="tissue_boost_percent")
    tissue_essential_boosted = overlap_counts["tissue_essential_boosted"]
    percent = tissue_essential_boosted / totals * 100.0
    percent = percent.where(totals > 0, 0.0)
    percent.name = "tissue_boost_percent"
    return percent


def filter_drivers_by_contexts(df: pd.DataFrame, min_contexts: int = 3) -> pd.DataFrame:
    """Keep only rows for drivers that appear in at least `min_contexts` unique contexts.

    Parameters
    ----------
    df : pd.DataFrame
        Input table with columns 'Cancer_Driver' and 'context'.
    min_contexts : int
        Minimum number of unique contexts per driver to keep.
    """
    driver_ctx_counts = df.groupby("Cancer_Driver")["context"].nunique()
    keep = set(driver_ctx_counts[driver_ctx_counts >= int(min_contexts)].index)
    return df[df["Cancer_Driver"].isin(keep)].copy()


def _draw_classification_barh(
    ax: plt.Axes, y_pos: np.ndarray, counts: pd.DataFrame
) -> list:
    left = np.zeros(len(y_pos), dtype=float)
    legend_handles = []

    for col in counts.columns:
        values = counts[col].to_numpy(dtype=float)
        color = gene_category_color_map.get(col, "grey")
        label = col.replace("_", " ")
        bars = ax.barh(y_pos, values, left=left, color=color, label=label)
        left = left + values
        legend_handles.append(bars)

    return legend_handles


def plot_driver_overview(
    class_counts: pd.DataFrame,
    overlap_counts: pd.DataFrame,
    tabletype: str,
    save_prefix: str | None = None,
) -> None:
    """Plot gene-classification bars (left) and driver-induced % bars (right)."""
    setup_matplotlib()

    overlap_counts = overlap_counts.reindex(class_counts.index, fill_value=0)
    percent = compute_tissue_boost_percent(overlap_counts)

    drivers = class_counts.index.tolist()
    n_drivers = len(drivers)
    y_pos = np.arange(n_drivers)

    fig_h = max(FIG_STACKED_BARH_MIN_HEIGHT, FIG_STACKED_BARH_ROW_INCH * n_drivers)
    fig, (ax_class, ax_pct) = plt.subplots(
        1,
        2,
        figsize=(FIG_TOTAL_WIDTH, fig_h),
        sharey=True,
        gridspec_kw={"width_ratios": [3, 1]},
    )

    class_handles = _draw_classification_barh(ax_class, y_pos, class_counts)
    ax_pct.barh(
        y_pos,
        percent.to_numpy(dtype=float),
        color=DRIVER_INDUCED_BAR_COLOR,
        edgecolor=DRIVER_INDUCED_BAR_COLOR,
    )

    ax_class.set_yticks(y_pos)
    ax_class.set_yticklabels(drivers)
    ax_class.invert_yaxis()
    ax_class.margins(x=0.02)
    ax_pct.margins(x=0.02)

    genelabel = (
        "context-essential genes"
        if tabletype == "CDincrease"
        else "proliferation suppressor genes"
    )

    set_plot_fontsizes(
        ax_class,
        x_label=f"Number of {genelabel}",
        y_label="Cancer driver",
    )
    set_plot_fontsizes(
        ax_pct,
        x_label=f"% of tissue-boosted\ngenes",
        y_label="",
    )
    plt.setp(ax_pct.get_yticklabels(), visible=False)

    class_labels = [h.get_label() for h in class_handles]
    ax_class.legend(
        class_handles,
        class_labels,
        loc="lower left",
        bbox_to_anchor=(-0.2, 1.02),
        borderaxespad=0,
        ncol=max(1, len(class_handles)),
        frameon=False,
        fontsize=fontsizes[2],
        title=None,
    )

    plt.tight_layout()

    if save_prefix:
        fig.savefig(f"{save_prefix}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{save_prefix}.pdf", bbox_inches="tight")
        plt.close(fig)
        export_data = class_counts.copy()
        export_data.columns = [
            f"gene_classification__{col}" for col in export_data.columns
        ]
        for col in overlap_counts.columns:
            export_data[f"tissue_overlap__{col}"] = overlap_counts[col]
        export_data["total_genes"] = class_counts.sum(axis=1)
        export_data["tissue_boost_percent"] = percent
        export_data.to_csv(f"{save_prefix}_data.csv")
    else:
        plt.show()


def main() -> None:
    args = parse_args()
    df = load_table(args.input)
    # Filter to drivers with at least 3 unique contexts
    df = filter_drivers_by_contexts(df, min_contexts=3)

    # Report totals to stdout
    total_unique = df["Gene"].nunique()
    per_class = (
        df.groupby("gene_classification")["Gene"].nunique().sort_values(ascending=False)
    )
    print(f"Total unique genes: {total_unique}")
    for cls, n in per_class.items():
        print(f"  {cls}: {n}")

    counts = compute_counts(df)

    out_prefix = args.output

    tissue_input = args.tissue_input

    tissue_df = load_tissue_table(tissue_input)
    tissue_pairs = build_tissue_essential_pairs(tissue_df)
    overlap_df = annotate_tissue_overlap(df, tissue_pairs)
    gene_overlap = assign_gene_level_tissue_overlap(overlap_df)

    overlap_totals = (
        gene_overlap.groupby("tissue_overlap")["Gene"]
        .nunique()
        .sort_values(ascending=False)
    )
    print(f"\nTissue overlap summary (from {Path(tissue_input).name}):")
    for category, n in overlap_totals.items():
        print(f"  {TISSUE_OVERLAP_CATEGORIES[category]}: {n}")

    overlap_counts = compute_tissue_overlap_counts(overlap_df)
    plot_driver_overview(
        counts, overlap_counts, tabletype=args.tabletype, save_prefix=out_prefix
    )
    overlap_df.to_csv(f"{out_prefix}_tissue_overlap_annotated.csv", index=False)


if __name__ == "__main__":
    main()
