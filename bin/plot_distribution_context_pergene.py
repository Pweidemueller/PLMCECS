#!/usr/bin/env python3

"""
Plot distribution of contexts per gene from various input files.
Creates bar plots showing the distribution of different types of contexts
(cancer driver increase/decrease, tissue increase/decrease) across genes.
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
from matplotlib.patches import Patch
from matplotlib.ticker import LogLocator, MaxNLocator
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from modules import basic_variables
from modules.basic_variables import (
    set_plot_fontsizes,
    setup_matplotlib,
    colorblindfr,
    colors_palette,
)
from modules.plotting_functions import gene_category_color_map


def distribution_contexts_per_gene(df: pd.DataFrame) -> pd.DataFrame:
    """
    Distribution used for bar plots: for each k, how many genes have k contexts (rows).

    Columns: nb_contexts_per_gene, nb_genes
    """
    contexts_per_gene = df.groupby("Gene").size()
    value_counts = contexts_per_gene.value_counts().sort_index()
    x_range = np.arange(1, contexts_per_gene.max() + 1)
    heights = np.zeros(len(x_range), dtype=int)
    for i, x in enumerate(x_range):
        if x in value_counts.index:
            heights[i] = int(value_counts[x])
    return pd.DataFrame({"nb_contexts_per_gene": x_range, "nb_genes": heights})


def read_input_files(
    input_files: Dict[str, str], output_dir: Path
) -> Dict[str, pd.DataFrame]:
    # Create output directory if it doesn't exist
    output_dir.mkdir(parents=True, exist_ok=True)

    # Read all input files
    dfs = {
        "cd_increase": [
            pd.read_csv(input_files["cd_increase"]),
            "No. of tissue-\ncancer driver contexts",
            "Increased essentiality",
            "Nb_cdcontexts_increasedessentiality",
            gene_category_color_map["increased_essentiality"],
        ],
        "cd_decrease": [
            pd.read_csv(input_files["cd_decrease"]),
            "No. of tissue-\ncancer driver contexts",
            "Decreased essentiality",
            "Nb_cdcontexts_decreasedessentiality",
            gene_category_color_map["decreased_essentiality"],
        ],
        "t_increase": [
            pd.read_csv(input_files["t_increase"]),
            "No. of tissue\ncontexts",
            "Increased essentiality",
            "Nb_tissue_increasedessentiality",
            gene_category_color_map["increased_essentiality"],
        ],
        "t_decrease": [
            pd.read_csv(input_files["t_decrease"]),
            "No. of tissue\ncontexts",
            "Decreased essentiality",
            "Nb_tissue_decreasedessentiality",
            gene_category_color_map["decreased_essentiality"],
        ],
    }

    allgenes = pd.read_csv(input_files["allgenes"]).Gene.unique()

    return dfs, allgenes


def plot_contexts_per_gene(
    df: pd.DataFrame,
    ax: plt.Axes,
    xlabel: str,
    title: Optional[str] = None,
    ylog: bool = False,
    color: str = "grey",
    show_ylabel: bool = True,
) -> None:
    """
    Create a bar plot showing the distribution of contexts per gene.

    Parameters:
    -----------
    df : pandas.DataFrame
        DataFrame containing 'Gene' and context columns
    ax : matplotlib.axes.Axes
        Axis object to plot on
    xlabel : str
        Label for x-axis
    title : str, optional
        Plot title
    ylog : bool, default=False
        Whether to use log scale for y-axis
    color : str, default="grey"
        Color for the bars
    show_ylabel : bool, default=True
        Whether to show y-axis label
    """
    dist = distribution_contexts_per_gene(df)
    x_range = dist["nb_contexts_per_gene"].to_numpy()
    heights = dist["nb_genes"].to_numpy()

    # Create and customize plot
    ax.bar(x_range, heights, color=color)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    y_label = "No. of genes" if show_ylabel else ""
    set_plot_fontsizes(ax, x_label=xlabel, y_label=y_label, title=title)

    if ylog:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(numticks=6))
    else:
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))  # at most 6 y ticks


def create_panel_figures(
    dfs: Dict[str, List],
    output_dir: Path,
) -> None:
    """
    Create 2-panel figures (one with log scale, one without) with 4 subplots each.

    Parameters:
    -----------
    dfs : dict
        Dictionary with keys 'cd_increase', 'cd_decrease', 't_increase', 't_decrease'
        and values as lists containing [df, xlabel, title, output_prefix, color]
    output_dir : Path
        Directory to save output plots
    """
    panel_order = ["t_increase", "cd_increase", "t_decrease", "cd_decrease"]
    panel_tables = []
    for key in panel_order:
        part = distribution_contexts_per_gene(dfs[key][0])
        part.insert(0, "panel", key)
        panel_tables.append(part)
    panel_csv = output_dir / "Figure1_nb_contextgenes_panelfigure_distribution_data.csv"
    pd.concat(panel_tables, ignore_index=True).to_csv(panel_csv, index=False)

    for use_log in [True, False]:
        fig, axes = plt.subplots(2, 2, figsize=(4.0, 3), sharex="col")

        # Upper left: t_increase
        plot_contexts_per_gene(
            dfs["t_increase"][0],
            axes[0, 0],
            xlabel="",  # No xlabel on upper plots when sharing x-axis
            title=None,
            ylog=use_log,
            color=dfs["t_increase"][4],
            show_ylabel=True,
        )

        # Upper right: cd_increase
        plot_contexts_per_gene(
            dfs["cd_increase"][0],
            axes[0, 1],
            xlabel="",  # No xlabel on upper plots when sharing x-axis
            title=None,
            ylog=use_log,
            color=dfs["cd_increase"][4],
            show_ylabel=False,
        )

        # Lower left: t_decrease
        plot_contexts_per_gene(
            dfs["t_decrease"][0],
            axes[1, 0],
            xlabel=dfs["t_decrease"][1],
            title=None,
            ylog=use_log,
            color=dfs["t_decrease"][4],
            show_ylabel=True,
        )

        # Lower right: cd_decrease
        plot_contexts_per_gene(
            dfs["cd_decrease"][0],
            axes[1, 1],
            xlabel=dfs["cd_decrease"][1],
            title=None,
            ylog=use_log,
            color=dfs["cd_decrease"][4],
            show_ylabel=False,
        )

        # Create figure-level legend
        legend_elements = [
            Patch(
                facecolor=gene_category_color_map["increased_essentiality"],
                label="Increased essentiality\n(context-essential genes)",
            ),
            Patch(
                facecolor=gene_category_color_map["decreased_essentiality"],
                label="Decreased essentiality\n(proliferation suppressor genes)",
            ),
        ]
        fig.legend(
            handles=legend_elements,
            loc="upper center",
            frameon=False,
            fontsize=basic_variables.fontsizes[2],
            ncol=2,
        )

        # Adjust layout to make room for legend
        plt.tight_layout(rect=[0, 0, 1, 0.93])

        if not use_log:
            output_path = (
                output_dir / f"Figure1_nb_contextgenes_panelfigure_distribution.csv"
            )
        else:
            output_path = (
                output_dir
                / f"nb_contextgenes_panelfigure_distribution_log{use_log}.csv"
            )
        plt.savefig(
            output_path.with_suffix(".pdf"),
            dpi=300,
            bbox_inches="tight",
            transparent=True,
        )
        plt.savefig(
            output_path.with_suffix(".png"),
            dpi=300,
            bbox_inches="tight",
            transparent=True,
        )
        plt.close()


def create_plots(dfs: Dict[str, str], output_dir: Path) -> None:
    """
    Create and save all plots for the different context types.

    Parameters:
    -----------
    dfs : dict
        Dictionary with keys 'cd_increase', 'cd_decrease', 't_increase', 't_decrease'
        and values as lists containing [df, xlabel, title, output_prefix, color]
    output_dir : Path
        Directory to save output plots
    """

    # Create plots for each dataset, both with and without log scale
    for name, (df, xlabel, title, output_prefix, color) in dfs.items():
        if name == "t_increase":
            nb_context = df.Gene.value_counts()
            max_tissue = nb_context.max()
            nb_gene_maxtissue = len(nb_context[nb_context == max_tissue].index)
            nb_gene_mintissue = len(nb_context[nb_context == 1].index)
            print(
                f"Tissue-essential genes were either broadly essential ({nb_gene_maxtissue} genes were essential in all {max_tissue} tissues) or highly tissue-specific ({nb_gene_mintissue} genes were essential in only one tissue)"
            )
        else:
            nb_context = df.Gene.value_counts()
            median_context = nb_context.median()
            print(f"{name}: median number of contexts per gene: {median_context}")

        for use_log in [True, False]:
            fig, ax = plt.subplots(1, 1, figsize=(1, 1))
            plot_contexts_per_gene(
                df, ax, xlabel=xlabel, title=title, ylog=use_log, color=color
            )

            output_path = output_dir / f"{output_prefix}_log{use_log}"
            plt.savefig(
                output_path.with_suffix(".pdf"),
                dpi=300,
                bbox_inches="tight",
                transparent=True,
            )
            plt.savefig(
                output_path.with_suffix(".png"),
                dpi=300,
                bbox_inches="tight",
                transparent=True,
            )
            plt.close()

    # Create panel figures
    create_panel_figures(dfs, output_dir)


def parse_arguments() -> argparse.Namespace:
    """Set up and parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Create distribution plots of contexts per gene.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--cd-increase",
        required=True,
        help="Path to cancer driver increased essentiality file",
    )
    parser.add_argument(
        "--cd-decrease",
        required=True,
        help="Path to cancer driver decreased essentiality file",
    )
    parser.add_argument(
        "--t-increase", required=True, help="Path to tissue increased essentiality file"
    )
    parser.add_argument(
        "--t-decrease", required=True, help="Path to tissue decreased essentiality file"
    )
    parser.add_argument(
        "--allgenes",
        required=True,
        help="Path to all genes file",
    )
    parser.add_argument(
        "--output-dir", default=".", help="Directory to save output plots"
    )

    return parser.parse_args()


def print_stats(dfs, n_allgenes):
    # get number of unique genes across all input files
    unique_genes = set()
    for df in dfs.values():
        unique_genes.update(df.Gene.unique())
    print(
        f"PLMCECS identifies {len(unique_genes)} genes with differential context-specific essentiality (increase and/or decrease essentiality in at least one context)"
    )

    genes_increase_cd = set(dfs["cd_increase"].Gene.unique())
    genes_decrease_cd = set(dfs["cd_decrease"].Gene.unique())
    genes_increase_tissue = set(dfs["t_increase"].Gene.unique())
    genes_decrease_tissue = set(dfs["t_decrease"].Gene.unique())

    genes_increase = genes_increase_cd.union(genes_increase_tissue)
    genes_decrease = genes_decrease_cd.union(genes_decrease_tissue)

    print(
        f"PLMCECS identified {len(genes_increase):,} ({len(genes_increase)/n_allgenes*100:.0f}%) genes with significantly increased essentiality "
        f"in at least one context, hitherto referred to as context-essential genes, including "
        f"{len(genes_increase_tissue):,} genes essential in at least one tissue context and "
        f"{len(genes_increase_cd):,} genes essential in at least one tissue-cancer driver contexts"
    )

    print(
        f"PLMCECS also identified {len(genes_decrease):,} ({len(genes_decrease)/n_allgenes*100:.0f}%) genes with significantly decreased essentiality in at least one context, termed proliferation suppressor genes"
    )
    print(
        f"Among these, {len(genes_decrease_tissue):,} and {len(genes_decrease_cd):,} genes acted as PSG in at least one tissue context and tissue-cancer driver context respectively, respectively"
    )


def main():
    """Main function to run the plotting pipeline."""
    args = parse_arguments()

    setup_matplotlib()

    input_files = {
        "cd_increase": args.cd_increase,
        "cd_decrease": args.cd_decrease,
        "t_increase": args.t_increase,
        "t_decrease": args.t_decrease,
        "allgenes": args.allgenes,
    }
    output_dir = Path(args.output_dir)

    dfs, allgenes = read_input_files(input_files, output_dir)

    print_stats({i: j[0] for i, j in dfs.items()}, len(allgenes))

    create_plots(dfs, output_dir)


if __name__ == "__main__":
    main()
