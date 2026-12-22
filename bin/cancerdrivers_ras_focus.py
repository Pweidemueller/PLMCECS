#!/usr/bin/env python3
"""
Analyze context-essential genes focused on oncogenic Cancer_Drivers and plot a
Jaccard similarity bubble heatmap across contexts.

Inputs:
- A table of context essential genes with columns:
  'Gene', 'context', 'Tissues', 'Cancer_Driver', 'association_classification'
- A COSMIC census classification CSV for identifying oncogenes

Outputs:
- PNG/PDF bubble heatmap of Jaccard index across contexts
- CSV of the Jaccard index matrix
- CSV mapping of context to its (dominant) cancer driver label

Usage example:
    bin/cancerdrivers_ras_focus.py \
        --input context_contextessentials.csv 
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Tuple, Set, Optional

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import networkx as nx
from matplotlib.patches import Patch, Rectangle

from modules.data_wrangling_functions import (
    get_oncogenes,
    calculate_jaccard_index,
    calculate_jaccard_setA,
    shorten_tissues_Pacini,
)
from modules.plotting_functions import (
    plot_bubble_heatmap,
    box_jitter_cdf,
    significance_asteriks,
    gene_category_color_map,
)
from modules.basic_variables import (
    setup_matplotlib,
    set_plot_fontsizes,
    fontsizes,
    colors_palette,
)
from modules.enrichment_analysis import load_msigdb, test_enrichment
from scipy.stats import mannwhitneyu

# Figure size constants (inches) tuned for fontsizes [12, 10, 8]
FIG_SCATTER_WIDTH = 3.6
FIG_SCATTER_ROW_INCH = 0.36
FIG_SCATTER_MIN_HEIGHT = 3.0
FIG_BOXPLOT = (3.0, 2.0)
FIG_NETWORK_SMALL = (3.6, 3.6)
FIG_NETWORK_LARGE = (4.8, 4.8)
FIG_PATHWAY_BARS_WIDTH = 3.0
FIG_PATHWAY_BARS_ROW_INCH = 0.3
FIG_PATHWAY_BARS_MIN_HEIGHT = 2.0
FIG_BUBBLE_HEATMAP = (5.5, 5)
FIG_GENE_TISSUE_GRID_COL_INCH = 0.30
FIG_GENE_TISSUE_GRID_ROW_INCH = 0.20


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Compute Jaccard indices of context-essential gene sets for oncogenic "
            "cancer drivers and visualize as a bubble heatmap."
        )
    )
    parser.add_argument(
        "--cdincrease",
        required=True,
        help=(
            "CSV/TSV file with columns: 'Gene', 'context', 'Tissues', "
            "'Cancer_Driver', 'association_classification'"
        ),
    )
    parser.add_argument(
        "--all_genes",
        required=True,
        help=("CSV/TSV file with columns: 'Gene'"),
    )

    parser.add_argument(
        "--msigdb_pathways",
        default=None,
        help="Path to MSigDB Canonical Pathways gene set",
    )

    parser.add_argument(
        "--reactome_pathways", default=None, help="Path to Reactome pathway file"
    )

    parser.add_argument(
        "--string_network",
        required=False,
        default=None,
        help=(
            "STRING PPI file (TSV/CSV). Supported columns: "
            "['preferredName_A','preferredName_B','score'] or "
            "['protein1','protein2','combined_score'] or "
            "['geneA','geneB','score']"
        ),
    )
    parser.add_argument(
        "--string_protein_names",
        required=False,
        default=None,
        help=(
            "STRING protein names file (TSV/CSV). Supported columns: "
            "['#string_protein_id','preferred_name']"
        ),
    )
    parser.add_argument(
        "--string_min_score",
        type=float,
        default=900.0,
        help=(
            "Minimum STRING confidence score to keep an interaction (e.g. 700 for high confidence)."
        ),
    )
    parser.add_argument(
        "--omnipath_kinase_substrate",
        default=None,
        help="Path to Omnipath kinase substrate file",
    )
    parser.add_argument(
        "--omnipath_n_primary_sources",
        type=int,
        default=1,
        help="Minimum number of primary sources for a kinase-substrate relationship to be included (default: 1)",
    )
    parser.add_argument(
        "--omnipath_n_references",
        type=int,
        default=1,
        help="Minimum number of references for a kinase-substrate relationship to be included (default: 1)",
    )

    parser.add_argument(
        "--log_level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Logging level",
    )
    return parser.parse_args()


def setup_logging(level: str = "INFO") -> None:
    """Configure logging format and level.

    Log to stdout so Nextflow ``>> logfile`` captures INFO messages (stderr
    alone is not redirected by the process script).
    """
    logging.basicConfig(
        level=getattr(logging, level.upper(), logging.INFO),
        format="%(asctime)s - %(levelname)s - %(message)s",
        stream=sys.stdout,
    )
    # Reduce verbosity from third-party libraries (e.g., fontTools/matplotlib)
    # which can emit many INFO messages during PDF font subsetting.
    for noisy_logger in (
        "matplotlib",
        "matplotlib.font_manager",
        "matplotlib.backends.backend_pdf",
        "fontTools",
        "fontTools.subset",
        "PIL",
    ):
        logging.getLogger(noisy_logger).setLevel(logging.WARNING)


def load_reactome_pathways(path: str) -> dict[str, set[str]]:
    """Load Reactome pathway file and return a dataframe with the Gene column."""
    df = pd.read_table(path)
    df["Gene"] = df["MoleculeName"].str.split(" ").str[1]
    # Create a dictionary mapping each reactome_pathway_name to a set of genes
    reactome_pathways = (
        df.groupby("reactome_pathway_name")["Gene"]
        .apply(lambda genes: set(genes.dropna().astype(str)))
        .to_dict()
    )
    return reactome_pathways


def load_omnipath_kinase_substrate(
    path: str,
    background: set[str],
    min_set_size: int = 1,
    min_n_primary_sources: int = 1,
    min_n_references: int = 1,
) -> dict[str, set[str]]:
    """Load Omnipath kinase substrate file and return a dataframe with the Gene column."""
    df = pd.read_csv(path)
    df = df[df["enzyme_genesymbol"].isin(background)]
    df = df[df["substrate_genesymbol"].isin(background)]
    df = df[df["n_primary_sources"] >= min_n_primary_sources]
    df = df[df["n_references"] >= min_n_references]
    df = df[["enzyme_genesymbol", "substrate_genesymbol"]].drop_duplicates()
    # Filter for kinases with at least min_set_size substrates
    kinase_counts = df["enzyme_genesymbol"].value_counts()
    valid_kinases = kinase_counts[kinase_counts >= min_set_size].index
    df = df[df["enzyme_genesymbol"].isin(valid_kinases)]
    omnipath_kinase_substrate = (
        df.groupby("enzyme_genesymbol")["substrate_genesymbol"]
        .apply(lambda substrates: set(substrates.dropna().astype(str)))
        .to_dict()
    )
    return omnipath_kinase_substrate


def load_inputs(
    input_path: str,
    oncogenes: list[str],
    all_genes: str,
    msigdb_pathways_path: str,
    reactome_pathways_path: str,
    omnipath_kinase_substrate_path: str,
    omnipath_n_primary_sources: int = 1,
    omnipath_n_references: int = 1,
) -> Tuple[pd.DataFrame, np.ndarray]:
    """Load input tables and derive oncogene list.

    Returns the filtered context-essential table (significant + oncogenic drivers)
    and the array of oncogene names (for logging/reference).
    """
    logging.info("Loading input tables")
    # Attempt to auto-detect CSV vs TSV for the context-essential table
    input_suffix = Path(input_path).suffix.lower()
    sep = "," if input_suffix in {".csv", ""} else "\t"
    contextessentials = pd.read_csv(input_path, sep=sep)

    required_cols = {
        "Gene",
        "context",
        "Tissues",
        "Cancer_Driver",
        "association_classification",
        "gene_classification",
    }
    missing = required_cols.difference(contextessentials.columns)
    if missing:
        raise ValueError(f"Input is missing required columns: {sorted(missing)}")

    # Keep significant + potential rows for oncogene drivers
    oncogene_all = contextessentials[
        contextessentials["Cancer_Driver"].isin(oncogenes)
    ].copy()

    # Filter to significant associations and oncogene drivers
    filtered = oncogene_all[
        oncogene_all["association_classification"].astype(str).str.lower()
        == "significant"
    ].copy()
    logging.info(
        "Filtered to %d rows with significant associations and oncogene drivers",
        filtered.shape[0],
    )
    if filtered.empty:
        raise ValueError(
            "No rows remaining after filtering to significant and oncogene drivers."
        )

    all_genes = pd.read_csv(all_genes)
    background = set(all_genes["Gene"].dropna().astype(str))

    msigdb_pathways = None
    reactome_pathways = None
    omnipath_kinase_substrate = None
    if msigdb_pathways_path is not None:
        msigdb_pathways = load_msigdb(msigdb_pathways_path, min_set_size=5)
    if reactome_pathways_path is not None:
        reactome_pathways = load_reactome_pathways(
            reactome_pathways_path,
        )
    if omnipath_kinase_substrate_path is not None:
        omnipath_kinase_substrate = load_omnipath_kinase_substrate(
            omnipath_kinase_substrate_path,
            background,
            min_set_size=1,
            min_n_primary_sources=omnipath_n_primary_sources,
            min_n_references=omnipath_n_references,
        )
    return (
        filtered,
        oncogene_all,
        background,
        msigdb_pathways,
        reactome_pathways,
        omnipath_kinase_substrate,
    )


def build_context_sets_and_labels(
    df: pd.DataFrame,
    min_size_set: int = 1,
) -> Tuple[Mapping[str, set], List[str]]:
    """Build context->gene sets and a context->driver label list ordered by context.

    If a context maps to multiple drivers, use the most frequent label and append
    a suffix " (mixed)" for transparency.
    """
    logging.info("Building context gene sets and driver labels")

    # Build gene sets per context and filter by minimum set size
    context_gene_sets_all: Dict[str, set] = (
        df.groupby("context")["Gene"].apply(lambda s: set(s.dropna().astype(str)))
    ).to_dict()
    contexts_size_ok = [
        ctx
        for ctx, genes in context_gene_sets_all.items()
        if len(genes) >= int(min_size_set)
    ]

    if not contexts_size_ok:
        logging.warning(
            "No contexts meet min_size_set=%d; returning empty results", min_size_set
        )
        return {}, []

    df_filt = df[df["context"].isin(contexts_size_ok)].copy()

    # Remove drivers that only have a single remaining context
    driver_ctx_counts = df_filt.groupby("Cancer_Driver")["context"].nunique()
    drivers_to_keep = set(driver_ctx_counts[driver_ctx_counts > 1].index)
    df_filt = df_filt[df_filt["Cancer_Driver"].isin(drivers_to_keep)]

    # Remove tissues that only have a single remaining context
    tissue_ctx_counts = df_filt.groupby("Tissues")["context"].nunique()
    tissues_to_keep = set(tissue_ctx_counts[tissue_ctx_counts > 1].index)
    df_filt = df_filt[df_filt["Tissues"].isin(tissues_to_keep)]

    # Rebuild context gene sets after filtering drivers/tissues
    context_gene_sets: Dict[str, set] = (
        df_filt.groupby("context")["Gene"].apply(lambda s: set(s.dropna().astype(str)))
    ).to_dict()

    # Ensure order of labels matches order of contexts
    contexts_sorted = list(context_gene_sets.keys())
    # Recompute labels in this order
    labels_ordered = []
    for ctx in contexts_sorted:
        sub = df_filt[df_filt["context"] == ctx]
        driver_counts = sub["Cancer_Driver"].astype(str).value_counts()
        top_driver = driver_counts.index[0]
        if len(driver_counts) > 1:
            logging.warning(
                "Context '%s' has multiple drivers; using dominant label '%s'",
                ctx,
                top_driver,
            )
        label = top_driver if len(driver_counts) == 1 else f"{top_driver} (mixed)"
        labels_ordered.append(label)

    return context_gene_sets, labels_ordered


def jaccard_index_matrix(
    context_sets: Mapping[str, set],
    background: set,
    min_size_set: int = 1,
) -> Tuple[np.ndarray, List[str]]:
    """Compute a symmetric Jaccard index matrix across contexts.

    Contexts whose gene set size is smaller than ``min_size_set`` are ignored and
    will not be included in the resulting matrix or labels.
    """
    # Filter contexts by minimum set size
    filtered_contexts = [
        ctx for ctx, genes in context_sets.items() if len(genes) >= int(min_size_set)
    ]

    contexts = filtered_contexts
    n = len(contexts)
    mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        a = context_sets[contexts[i]]
        for j in range(n):
            if i != j:
                b = context_sets[contexts[j]]
                if not a and not b:
                    mat[i, j] = 0.0
                    continue
                mat[i, j] = calculate_jaccard_index(a, b)
                # mat[i, j] = calculate_jaccard_setA(a, b)
            else:
                # comparing the same contexts -> not informative for similarity visualization
                mat[i, j] = 0.0
    return mat, contexts


def save_matrix_csv(mat: np.ndarray, labels: Sequence[str], out_path: Path) -> None:
    df = pd.DataFrame(mat, index=labels, columns=labels)
    df.to_csv(out_path)
    logging.info("Wrote Jaccard matrix to %s", out_path)


def save_context_driver_mapping(
    contexts: Sequence[str], labels: Sequence[str], out_path: Path
) -> None:
    pd.DataFrame({"context": contexts, "driver_label": labels}).to_csv(
        out_path, index=False
    )
    logging.info("Wrote context-driver mapping to %s", out_path)


def shorten_context_label(context: str) -> str:
    """Shorten tissue name in a context label (format 'Tissue:Driver')."""
    if ":" in context:
        tissue, driver = context.split(":", 1)
        tissue_short = shorten_tissues_Pacini.get(tissue, tissue)
        return f"{tissue_short}:{driver}"
    return shorten_tissues_Pacini.get(context, context)


def _gene_tissue_grid_legend_patches() -> list[Patch]:
    legend_classifications = ["common", "medium", "rare"]
    patches = [
        Patch(
            facecolor=gene_category_color_map[cls],
            edgecolor="black",
            linewidth=0.3,
            label=cls.replace("_", " "),
        )
        for cls in legend_classifications
    ]
    patches.append(
        Patch(
            facecolor="lightgrey",
            edgecolor="black",
            linewidth=0.3,
            label="potential",
        )
    )
    return patches


def plot_gene_tissue_grid_legend(saveas: str, ncol: int = 2) -> None:
    """Export the gene-tissue grid legend as a standalone figure (no axes)."""
    setup_matplotlib()

    legend_patches = _gene_tissue_grid_legend_patches()
    n_rows = int(np.ceil(len(legend_patches) / ncol))
    fig_width = 2.8
    fig_height = max(0.35, 0.22 * n_rows + 0.12)

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    ax.axis("off")
    ax.legend(
        handles=legend_patches,
        loc="center",
        ncol=ncol,
        frameon=False,
        fontsize=fontsizes[2],
    )

    fig.savefig(f"{saveas}.png", dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(f"{saveas}.pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def plot_driver_gene_tissue_grid(
    df: pd.DataFrame,
    driver: str,
    min_nb_sign_tissues: int = 2,
    saveas: str | None = None,
) -> None:
    """Plot a gene-by-tissue grid for a single cancer driver.

    Each rectangle is colored by gene_classification when association is
    significant, grey when association is potential, and white (empty) when
    the gene is not essential in that tissue.

    Parameters
    ----------
    df : pd.DataFrame
        Full oncogene-driver table (significant + potential rows) with columns
        Gene, Tissues, Cancer_Driver, association_classification,
        gene_classification, nb_sign_tissues.
    driver : str
        Cancer driver to plot (e.g. "BRAF").
    min_nb_sign_tissues : int
        Minimum nb_sign_tissues to include a gene.
    saveas : str, optional
        File prefix to save PNG and PDF.
    """
    setup_matplotlib()

    drv_df = df[df["Cancer_Driver"] == driver].copy()
    drv_df = drv_df[drv_df["nb_sign_tissues"] >= min_nb_sign_tissues]
    drv_df = drv_df[drv_df["gene_classification"] != "robustly_unique"]
    if drv_df.empty:
        logging.warning(
            "No genes with nb_sign_tissues >= %d for %s", min_nb_sign_tissues, driver
        )
        return

    # Count tissues per gene and genes per tissue (significant + potential)
    gene_tissue_count = drv_df.groupby("Gene")["Tissues"].nunique().rename("n_tissues")
    tissue_gene_count = drv_df.groupby("Tissues")["Gene"].nunique().rename("n_genes")

    genes_sorted = gene_tissue_count.sort_values(ascending=True).index.tolist()
    tissues_sorted = tissue_gene_count.sort_values(ascending=False).index.tolist()

    gene_to_y = {g: i for i, g in enumerate(genes_sorted)}
    tissue_to_x = {t: i for i, t in enumerate(tissues_sorted)}

    n_genes = len(genes_sorted)
    n_tissues = len(tissues_sorted)

    fig_width = n_tissues * FIG_GENE_TISSUE_GRID_COL_INCH

    fig_height = n_genes * FIG_GENE_TISSUE_GRID_ROW_INCH

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    for _, row in drv_df.iterrows():
        gene = row["Gene"]
        tissue = row["Tissues"]
        if gene not in gene_to_y or tissue not in tissue_to_x:
            continue
        xi = tissue_to_x[tissue]
        yi = gene_to_y[gene]
        if str(row["association_classification"]).lower() == "potential":
            color = "lightgrey"
        else:
            color = gene_category_color_map.get(row["gene_classification"], "white")
        ax.add_patch(
            Rectangle(
                (xi - 0.4, yi - 0.4),
                0.8,
                0.8,
                facecolor=color,
                edgecolor="black",
                linewidth=0.3,
            )
        )

    ax.set_xlim(-0.5, n_tissues - 0.5)
    ax.set_ylim(-0.5, n_genes - 0.5)
    ax.set_xticks(range(n_tissues))
    ax.set_xticklabels(
        [shorten_tissues_Pacini.get(t, t) for t in tissues_sorted], rotation=90
    )
    ax.set_yticks(range(n_genes))
    ax.set_yticklabels(genes_sorted)
    set_plot_fontsizes(ax, x_label=None, y_label=None, title=driver)

    if saveas is not None:
        fig.savefig(f"{saveas}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{saveas}.pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        plt.show()


# helper to run enrichment for a single driver and a given driver->genes mapping
def run_driver_enrichment(
    driver: str, dsets: dict, gene_sets: dict, background: set
) -> pd.DataFrame:
    if driver not in dsets:
        return pd.DataFrame()
    cat_to_genes = {driver: set(dsets[driver])}
    # ensure sets with overlap to background only
    set_to_genes = {
        k: (v & background) for k, v in gene_sets.items() if len(v & background) > 0
    }
    set_id_to_name = {k: k for k in set_to_genes.keys()}
    res = test_enrichment(cat_to_genes, set_to_genes, set_id_to_name, background)
    # keep only the row for this driver (single category)
    res = res[res["gene_category"] == driver].copy()
    return res


# plotting helper per driver
def plot_enrichment_scatter(
    driver: str, res_shared: pd.DataFrame, res_potential: pd.DataFrame, save_prefix: str
) -> None:
    # select all terms significant in either set (adj p < 0.1)
    sig_terms = set(
        res_shared.loc[res_shared["p_value_adjusted"] < 0.1, "set_name"]
    ) | set(res_potential.loc[res_potential["p_value_adjusted"] < 0.1, "set_name"])
    if not sig_terms:
        logging.info(
            "No significant pathways (either set) for %s; skipping plot.", driver
        )
        return

    # restrict both tables to union of significant terms
    s = res_shared.copy()
    p = res_potential.copy()
    s = s[s["set_name"].isin(sig_terms)]
    p = p[p["set_name"].isin(sig_terms)]

    # compute ordering by potential number of enriching genes (descending)
    p = p.assign(nb_genes=lambda df: df["nb_genes_cat_set"].astype(int))
    order = (
        p.set_index("set_name")["nb_genes"].sort_values(ascending=False).index.tolist()
    )
    # ensure any terms missing in potential still appear (append them at end)
    missing_in_p = [t for t in sig_terms if t not in set(order)]
    order = order + missing_in_p
    # restrict to maximum 15 terms
    order = order[:15]

    # prepare mapping for fast access
    s_map = s.set_index("set_name")
    p_map = p.set_index("set_name")
    y_labels = order
    y_pos = np.arange(len(y_labels))

    # x positions: number of enriching genes
    x_s = [
        int(s_map.loc[t, "nb_genes_cat_set"]) if t in s_map.index else 0
        for t in y_labels
    ]
    x_p = [
        int(p_map.loc[t, "nb_genes_cat_set"]) if t in p_map.index else 0
        for t in y_labels
    ]

    # outlines: bold if that group's adj p < 0.1, else no outline
    lw_s = [
        (
            1.5
            if (t in s_map.index and float(s_map.loc[t, "p_value_adjusted"]) < 0.1)
            else 0.0
        )
        for t in y_labels
    ]
    lw_p = [
        (
            1.5
            if (t in p_map.index and float(p_map.loc[t, "p_value_adjusted"]) < 0.1)
            else 0.0
        )
        for t in y_labels
    ]

    setup_matplotlib()

    fig_h = max(FIG_SCATTER_MIN_HEIGHT, FIG_SCATTER_ROW_INCH * len(y_labels))
    fig, ax = plt.subplots(figsize=(FIG_SCATTER_WIDTH, fig_h))
    ax.scatter(
        x_s,
        y_pos,
        s=200,
        color="grey",
        alpha=0.5,
        edgecolors="black",
        linewidths=lw_s,
        label="Shared",
    )
    ax.scatter(
        x_p,
        y_pos,
        s=200,
        color=colors_palette[2],
        alpha=0.5,
        edgecolors="black",
        linewidths=lw_p,
        label="Shared",
    )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels)
    set_plot_fontsizes(
        ax,
        x_label="Number of genes",
        y_label=None,
        title=None,
        legend=True,
    )
    ax.invert_yaxis()
    plt.tight_layout()

    # Export data for reproducibility
    export_df = pd.DataFrame(
        {
            "pathway": y_labels,
            "n_genes_shared": x_s,
            "n_genes_shared_pot_shared": x_p,
        }
    )
    export_df.to_csv(f"{save_prefix}_{driver}_pathway_enrichment_data.csv", index=False)

    fig.savefig(
        f"{save_prefix}_{driver}_pathway_enrichment.png", dpi=300, bbox_inches="tight"
    )
    fig.savefig(
        f"{save_prefix}_{driver}_pathway_enrichment.pdf", dpi=300, bbox_inches="tight"
    )
    plt.close(fig)


def plot_same_group_jaccard_boxplot(
    same_tissue_vals: Sequence[float],
    same_driver_vals: Sequence[float],
    same_tissue_pairs: Optional[Sequence[Tuple[str, str]]] = None,
    same_driver_pairs: Optional[Sequence[Tuple[str, str]]] = None,
    save_prefix: str = "cancerdrivers_RAS_jaccard_cdvstissue_boxplot",
    colors: Tuple[str, str] = ("#1f77b4", "#ff7f0e"),
    point_size: float = 30,
    alphadots: float = 0.2,
    box_width: float = 0.6,
    jitter_seed: int = 42,
) -> Tuple[float, float]:
    """Plot combined two-group boxplot and add one-sided Mann–Whitney (driver > tissue) bar.

    Returns the one-sided p-value.
    """
    setup_matplotlib()

    fig, ax = plt.subplots(figsize=FIG_BOXPLOT)
    n_tissue = len(same_tissue_vals)
    n_driver = len(same_driver_vals)
    labels = [
        f"same tissue\n(n={n_tissue})",
        f"same cancer driver\n(n={n_driver})",
    ]

    box_jitter_cdf(
        ax_main=ax,
        data_to_plot=[list(same_tissue_vals), list(same_driver_vals)],
        labels=labels,
        colors=list(colors),
        metric_name="Jaccard index",
        title=None,
        alphadots=alphadots,
        widths=box_width,
        ax_hist=None,
        num_bins=100,
        jitter_seed=jitter_seed,
        rasterized=False,
        point_size=point_size,
    )

    # Mann–Whitney one-sided: H0 driver <= tissue, H1 driver > tissue
    try:
        if len(same_driver_vals) > 0 and len(same_tissue_vals) > 0:
            stat, p_one_sided = mannwhitneyu(
                same_driver_vals, same_tissue_vals, alternative="greater"
            )
        else:
            stat, p_one_sided = np.nan, np.nan
    except Exception:
        stat, p_one_sided = np.nan, np.nan

    # Log test results (stdout so Nextflow >> redirection captures it)
    mw_msg = (
        "Mann-Whitney U (driver > tissue): U=%s, p=%s | n_driver=%d, n_tissue=%d"
        % (
            f"{stat:.3f}" if not np.isnan(stat) else "nan",
            f"{p_one_sided:.3e}" if not np.isnan(p_one_sided) else "nan",
            len(same_driver_vals),
            len(same_tissue_vals),
        )
    )
    logging.info(mw_msg)
    print(mw_msg)

    if p_one_sided is not np.nan and not np.isnan(p_one_sided):
        stars = "ns"
        for thr in sorted(significance_asteriks.keys(), reverse=True):
            if p_one_sided < thr:
                stars = significance_asteriks[thr]

        # Place bar above maximum data point
        y_min, y_max = ax.get_ylim()
        data_max = 0.0
        if same_tissue_vals:
            data_max = max(data_max, float(np.nanmax(same_tissue_vals)))
        if same_driver_vals:
            data_max = max(data_max, float(np.nanmax(same_driver_vals)))
        yrange = y_max - y_min if y_max > y_min else 1.0
        y_line = data_max + 0.06 * yrange
        new_y_max = max(y_max, y_line + 0.08 * yrange)
        if new_y_max > y_max:
            ax.set_ylim(y_min, new_y_max)
            y_min, y_max = ax.get_ylim()
            yrange = y_max - y_min
        x1, x2 = 1, 3
        ax.plot([x1, x2], [y_line, y_line], color="black", linewidth=1.5)
        ax.plot(
            [x1, x1], [y_line - 0.02 * yrange, y_line], color="black", linewidth=1.5
        )
        ax.plot(
            [x2, x2], [y_line - 0.02 * yrange, y_line], color="black", linewidth=1.5
        )
        ax.text(
            (x1 + x2) / 2.0,
            y_line + 0.01 * yrange,
            stars,
            ha="center",
            va="bottom",
            fontsize=fontsizes[1],
        )

    set_plot_fontsizes(ax, y_label="Jaccard index")

    fig.tight_layout()

    # Export data for reproducibility (include context pair names when provided)
    tissue_pairs = (
        list(same_tissue_pairs)
        if same_tissue_pairs is not None
        else [("", "")] * len(same_tissue_vals)
    )
    driver_pairs = (
        list(same_driver_pairs)
        if same_driver_pairs is not None
        else [("", "")] * len(same_driver_vals)
    )
    if len(tissue_pairs) != len(same_tissue_vals):
        raise ValueError(
            "same_tissue_pairs length must match same_tissue_vals "
            f"({len(tissue_pairs)} != {len(same_tissue_vals)})"
        )
    if len(driver_pairs) != len(same_driver_vals):
        raise ValueError(
            "same_driver_pairs length must match same_driver_vals "
            f"({len(driver_pairs)} != {len(same_driver_vals)})"
        )
    export_rows = [
        {
            "group": "same_tissue",
            "jaccard": v,
            "contexts": f"{c1}|{c2}",
        }
        for v, (c1, c2) in zip(same_tissue_vals, tissue_pairs)
    ]
    export_rows += [
        {
            "group": "same_driver",
            "jaccard": v,
            "contexts": f"{c1}|{c2}",
        }
        for v, (c1, c2) in zip(same_driver_vals, driver_pairs)
    ]
    pd.DataFrame(export_rows).to_csv(f"{save_prefix}_data.csv", index=False)

    fig.savefig(f"{save_prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{save_prefix}.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return (
        float(stat) if stat is not np.nan else np.nan,
        float(p_one_sided) if p_one_sided is not np.nan else np.nan,
    )


def report_cross_context_gene_overlap(
    associations: pd.DataFrame, analysis_label: str
) -> None:
    """Print genes shared across drivers, within one tissue, or across tissues.

    Counts are unique genes. The denominator is every gene associated with at least
    one HRAS, KRAS, NRAS, or BRAF context in ``associations``.
    """
    pairs = associations[["Gene", "Tissues", "Cancer_Driver"]].drop_duplicates()
    pairs = pairs.dropna(subset=["Gene", "Tissues", "Cancer_Driver"])
    gene_union = set(pairs["Gene"].astype(str))

    drivers_per_gene = pairs.groupby("Gene")["Cancer_Driver"].nunique()
    shared_across_drivers = set(
        drivers_per_gene[drivers_per_gene >= 2].index.astype(str)
    )
    drivers_per_tissue = pairs.groupby(["Gene", "Tissues"])["Cancer_Driver"].nunique()
    same_tissue_diff_driver = set(
        drivers_per_tissue[drivers_per_tissue >= 2]
        .index.get_level_values("Gene")
        .astype(str)
    )
    tissues_per_driver = pairs.groupby(["Gene", "Cancer_Driver"])["Tissues"].nunique()
    same_driver_diff_tissue = set(
        tissues_per_driver[tissues_per_driver >= 2]
        .index.get_level_values("Gene")
        .astype(str)
    )

    n_union = len(gene_union)
    n_shared_drivers = len(shared_across_drivers)
    n_same_tissue = len(same_tissue_diff_driver)
    n_same_driver = len(same_driver_diff_tissue)
    msg = (
        f"{analysis_label}: {n_shared_drivers} of {n_union} genes are shared across "
        f"cancer drivers; {n_same_tissue} of {n_union} genes are found in the same "
        f"tissue with different cancer drivers; {n_same_driver} of {n_union} genes are "
        f"found with the same cancer driver in different tissues "
        f"(union of genes associated with at least one HRAS, KRAS, NRAS, or BRAF context)."
    )
    logging.info(msg)
    print(msg)


def plot_ras_context_jaccard(
    associations: pd.DataFrame,
    background: set,
    output_suffix: str = "",
    min_size_set: int = 3,
    analysis_label: str = "significant only",
) -> None:
    """Jaccard similarity of context gene sets, heatmaps, and the comparison boxplot.

    ``output_suffix`` is appended to each output stem, for example ``_potential``
    when potential associations are included in the gene sets.
    """
    report_cross_context_gene_overlap(associations, analysis_label)
    context_sets, driver_labels = build_context_sets_and_labels(
        associations, min_size_set=min_size_set
    )
    context_to_label = dict(zip(context_sets.keys(), driver_labels))

    mat, contexts = jaccard_index_matrix(context_sets, background)
    driver_labels_filtered = [context_to_label[c] for c in contexts]

    ctx_to_tissue = associations.groupby("context")["Tissues"].first().to_dict()
    tissue_labels_filtered = [ctx_to_tissue[c] for c in contexts]

    save_matrix_csv(mat, contexts, f"cancerdrivers_RAS_jaccard{output_suffix}.csv")

    context_labels_short = [shorten_context_label(c) for c in contexts]
    bubble_kwargs = dict(
        data=mat,
        row_labels=context_labels_short,
        col_labels=context_labels_short,
        cmap="Blues",
        title=None,
        xlabel=None,
        ylabel=None,
        cbar_title="Jaccard index",
        figsize=FIG_BUBBLE_HEATMAP,
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
    )

    order_by_driver = sorted(
        range(len(contexts)),
        key=lambda i: (driver_labels_filtered[i], tissue_labels_filtered[i]),
    )
    plot_bubble_heatmap(
        **bubble_kwargs,
        order=order_by_driver,
        separator_labels=driver_labels_filtered,
        saveas=f"Figure4_cancerdrivers_RAS_jaccard_sorted_by_driver{output_suffix}",
    )

    order_by_tissue = sorted(
        range(len(contexts)),
        key=lambda i: (tissue_labels_filtered[i], driver_labels_filtered[i]),
    )
    plot_bubble_heatmap(
        **bubble_kwargs,
        order=order_by_tissue,
        separator_labels=tissue_labels_filtered,
        saveas=f"Figure4_cancerdrivers_RAS_jaccard_sorted_by_tissue{output_suffix}",
    )

    same_tissue_vals: List[float] = []
    same_driver_vals: List[float] = []
    same_tissue_pairs: List[Tuple[str, str]] = []
    same_driver_pairs: List[Tuple[str, str]] = []
    n_ctx = len(contexts)
    for i in range(n_ctx):
        for j in range(i + 1, n_ctx):
            pair = (str(contexts[i]), str(contexts[j]))
            if str(tissue_labels_filtered[i]) == str(tissue_labels_filtered[j]):
                same_tissue_vals.append(float(mat[i, j]))
                same_tissue_pairs.append(pair)
            if str(driver_labels_filtered[i]) == str(driver_labels_filtered[j]):
                same_driver_vals.append(float(mat[i, j]))
                same_driver_pairs.append(pair)

    plot_same_group_jaccard_boxplot(
        same_tissue_vals=same_tissue_vals,
        same_driver_vals=same_driver_vals,
        same_tissue_pairs=same_tissue_pairs,
        same_driver_pairs=same_driver_pairs,
        save_prefix=f"Figure4_cancerdrivers_RAS_jaccard_cdvstissue_boxplot{output_suffix}",
        colors=("grey", "grey"),
        point_size=30,
        alphadots=0.5,
        box_width=0.3,
        jitter_seed=120,
    )


def build_driver_sets(df: pd.DataFrame) -> dict:
    df_shared = df[df["nb_sign_tissues"] > 1].copy()
    driver_to_genes_shared = (
        df_shared.groupby("Cancer_Driver")["Gene"].apply(
            lambda s: set(s.dropna().astype(str))
        )
    ).to_dict()
    print(f">Number of shared genes per driver:")
    for i, j in driver_to_genes_shared.items():
        print(f"{i}: {len(j)} genes in set: {', '.join(j)}")

    df_sharedpotshared = df[df["gene_classification"] != "robustly_unique"].copy()
    driver_to_genes_sharedpotshared = (
        df_sharedpotshared.groupby("Cancer_Driver")["Gene"].apply(
            lambda s: set(s.dropna().astype(str))
        )
    ).to_dict()
    print(f">Number of shared genes per driver (not robustly unique):")
    for i, j in driver_to_genes_sharedpotshared.items():
        print(f"{i}: {len(j)} genes in set.")

    df_unique = df[df["gene_classification"] == "robustly_unique"].copy()
    driver_to_genes_unique = (
        df_unique.groupby("Cancer_Driver")["Gene"].apply(
            lambda s: set(s.dropna().astype(str))
        )
    ).to_dict()
    print(f">Number of unique genes per driver:")
    for i, j in driver_to_genes_unique.items():
        print(f"{i}: {len(j)} genes in set.")
    return (
        driver_to_genes_shared,
        driver_to_genes_sharedpotshared,
        driver_to_genes_unique,
    )


def load_string_network(
    path_network: str,
    path_proteinnames: str,
    min_score: float,
    allowed_nodes: Optional[Set[str]] = None,
) -> nx.Graph:
    if path_network is None:
        return nx.Graph()
    df = pd.read_csv(path_network, compression="gzip", sep=" ")
    df_names = pd.read_csv(path_proteinnames, compression="gzip", sep="\t")
    protein_map = df_names.set_index("#string_protein_id")["preferred_name"]
    # normalize column names to lowercase for flexible matching
    df = df.rename(columns=str.lower)
    cols = set(df.columns)
    if {"preferredname_a", "preferredname_b", "score"}.issubset(cols):
        a, b, s = "preferredname_a", "preferredname_b", "score"
    elif {"protein1", "protein2", "combined_score"}.issubset(cols):
        a, b, s = "protein1", "protein2", "combined_score"
    elif {"genea", "geneb", "score"}.issubset(cols):
        a, b, s = "genea", "geneb", "score"
    else:
        raise ValueError(
            "Unsupported STRING file format; expected columns for names and score."
        )
    df = df[[a, b, s]].dropna()
    df[s] = pd.to_numeric(df[s], errors="coerce")
    df = df[df[s] >= float(min_score)]
    df[a] = df[a].astype(str)
    df[b] = df[b].astype(str)
    df["protein1_preferred_name"] = df["protein1"].map(protein_map)
    df["protein2_preferred_name"] = df["protein2"].map(protein_map)

    a = "protein1_preferred_name"
    b = "protein2_preferred_name"

    if allowed_nodes is not None:
        df = df[df[a].isin(allowed_nodes) & df[b].isin(allowed_nodes)]
    G = nx.Graph()
    for _, row in df.iterrows():
        G.add_edge(str(row[a]), str(row[b]), score=float(row[s]))
    return G


def build_combined_driver_sets(
    oncogenes: List[str], shared: dict, sharedpotshared: dict
) -> Dict[str, Set[str]]:
    out: Dict[str, Set[str]] = {}
    for drv in oncogenes:
        genes = set()
        if drv in shared:
            genes |= set(shared[drv])
        if drv in sharedpotshared:
            genes |= set(sharedpotshared[drv])
        if drv:
            genes.add(drv)
        out[drv] = genes
    return out


def build_oncogene_subgraphs(
    G: nx.Graph, drv_sets: Mapping[str, Set[str]]
) -> Dict[str, nx.Graph]:
    subgraphs: Dict[str, nx.Graph] = {}
    for drv, genes in drv_sets.items():
        nodes = [n for n in genes if n in G]
        if not nodes:
            subgraphs[drv] = nx.Graph()
            continue
        H = G.subgraph(nodes).copy()
        # Remove singlets: keep only nodes with at least one edge in the subgraph
        connected_nodes = [n for n in H.nodes() if H.degree(n) > 0]
        if connected_nodes:
            subgraphs[drv] = H.subgraph(connected_nodes).copy()
        else:
            subgraphs[drv] = nx.Graph()
    return subgraphs


def plot_ppi_subgraph(
    driver: str,
    G: nx.Graph,
    shared_set: Set[str],
    sharedpotshared_set: Set[str],
    prefix: str = "cancerdrivers_RAS_STRING",
) -> None:
    setup_matplotlib()

    fig, ax = plt.subplots(figsize=FIG_NETWORK_SMALL)
    if G.number_of_nodes() == 0:
        ax.text(
            0.5,
            0.5,
            f"No high-confidence interactions for {driver}",
            ha="center",
            va="center",
            fontsize=fontsizes[1],
        )
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(f"{prefix}_{driver}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{prefix}_{driver}.pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
        return

    # Node statuses
    def node_status(n: str) -> str:
        if n == driver:
            return "oncogene+shared" if n in shared_set else "oncogene"
        if n in shared_set:
            return "shared"
        if n in sharedpotshared_set:
            return "sharedpotshared"
        return "other"

    # Edge certainty and color list; black if both endpoints shared, else grey
    edge_colors = []
    edge_certainty = {}
    for u, v in G.edges():
        both_shared = (u in shared_set) and (v in shared_set)
        edge_colors.append("black" if both_shared else "#999999")
        edge_certainty[(u, v)] = "shared" if both_shared else "sharedpotshared"

    pos = nx.spring_layout(G, seed=42)
    node_colors = []
    for n in G.nodes():
        if n == driver:
            node_colors.append("#d62728")
        elif n in shared_set:
            node_colors.append("#1f77b4")
        elif n in sharedpotshared_set:
            node_colors.append("#9ecae1")
        else:
            node_colors.append("#9ecae1")
    nx.draw_networkx_edges(
        G, pos=pos, ax=ax, edge_color=edge_colors, width=1.2, alpha=0.9
    )
    nx.draw_networkx_nodes(
        G,
        pos=pos,
        ax=ax,
        node_size=320,
        node_color=node_colors,
        linewidths=0.5,
        edgecolors="black",
    )
    nx.draw_networkx_labels(G, pos=pos, ax=ax, font_size=fontsizes[2])
    ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(f"{prefix}_{driver}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{prefix}_{driver}.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Save edge and node CSVs
    edges_out = []
    for u, v, d in G.edges(data=True):
        score = float(d.get("score", np.nan))
        certainty = (
            edge_certainty.get((u, v))
            or edge_certainty.get((v, u))
            or "sharedpotshared"
        )
        edges_out.append(
            {"source": u, "target": v, "score": score, "certainty": certainty}
        )
    pd.DataFrame(edges_out).to_csv(f"{prefix}_{driver}_edges.csv", index=False)

    nodes_out = []
    for n in G.nodes():
        nodes_out.append({"node": n, "status": node_status(n)})
    pd.DataFrame(nodes_out).to_csv(f"{prefix}_{driver}_nodes.csv", index=False)


def plot_combined_oncogene_network(
    G_all: nx.Graph,
    driver_sets_shared: Mapping[str, Set[str]],
    driver_sets_sharedpotshared: Mapping[str, Set[str]],
    oncogenes: Sequence[str],
    prefix: str = "cancerdrivers_RAS_STRING_combined",
) -> None:
    drv_sets_combined = build_combined_driver_sets(
        list(oncogenes), driver_sets_shared, driver_sets_sharedpotshared
    )
    nodes_union: Set[str] = set()
    for s in drv_sets_combined.values():
        nodes_union |= set(s)
    if not nodes_union:
        return
    H = G_all.subgraph([n for n in nodes_union if n in G_all]).copy()
    connected_nodes = [n for n in H.nodes() if H.degree(n) > 0]
    setup_matplotlib()

    if not connected_nodes:
        fig, ax = plt.subplots(figsize=FIG_NETWORK_LARGE)
        ax.text(
            0.5,
            0.5,
            "No high-confidence interactions",
            ha="center",
            va="center",
            fontsize=fontsizes[1],
        )
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(f"{prefix}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{prefix}.pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
        return
    H = H.subgraph(connected_nodes).copy()

    gene_to_drivers_shared: Dict[str, Set[str]] = {}
    gene_to_drivers_pot: Dict[str, Set[str]] = {}
    for drv in oncogenes:
        for g in driver_sets_shared.get(drv, set()):
            gene_to_drivers_shared.setdefault(g, set()).add(drv)
        for g in driver_sets_sharedpotshared.get(drv, set()):
            gene_to_drivers_pot.setdefault(g, set()).add(drv)

    palette = [
        "#1f77b4",
        "#2ca02c",
        "#9467bd",
        "#17becf",
        "#bcbd22",
        "#8c564b",
    ]
    drv_color: Dict[str, str] = {
        drv: palette[i % len(palette)] for i, drv in enumerate(oncogenes)
    }

    pos = nx.spring_layout(H, seed=42)
    node_colors = []
    node_alphas = []
    for n in H.nodes():
        drivers_n = set()
        if n in gene_to_drivers_shared:
            drivers_n |= gene_to_drivers_shared[n]
        if n in gene_to_drivers_pot:
            drivers_n |= gene_to_drivers_pot[n]
        if len(drivers_n) >= 2:
            node_colors.append("#ff7f0e")
        else:
            drv = next(iter(drivers_n)) if drivers_n else None
            node_colors.append(drv_color.get(drv, "#7f7f7f"))
        if n in gene_to_drivers_shared:
            node_alphas.append(1.0)
        else:
            node_alphas.append(0.5)

    fig, ax = plt.subplots(figsize=FIG_NETWORK_LARGE)
    nx.draw_networkx_edges(H, pos=pos, ax=ax, edge_color="black", width=1.0, alpha=0.7)
    for n, a in zip(H.nodes(), node_alphas):
        nx.draw_networkx_nodes(
            H,
            nodelist=[n],
            pos=pos,
            ax=ax,
            node_size=320,
            node_color=[node_colors[list(H.nodes()).index(n)]],
            alpha=a,
            linewidths=0.5,
            edgecolors="black",
        )
    nx.draw_networkx_labels(H, pos=pos, ax=ax, font_size=fontsizes[2])
    legend_handles = []
    for drv in oncogenes:
        legend_handles.append(
            Patch(facecolor=drv_color.get(drv, "#7f7f7f"), edgecolor="black", label=drv)
        )
    legend_handles.append(
        Patch(facecolor="#ff7f0e", edgecolor="black", label="multi-oncogene")
    )
    ax.legend(
        handles=legend_handles,
        fontsize=fontsizes[2],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
    )
    ax.set_axis_off()
    fig.tight_layout()

    # Export node and edge data for reproducibility
    nodes_out = []
    for n_node in H.nodes():
        drivers_n = set()
        if n_node in gene_to_drivers_shared:
            drivers_n |= gene_to_drivers_shared[n_node]
        if n_node in gene_to_drivers_pot:
            drivers_n |= gene_to_drivers_pot[n_node]
        nodes_out.append(
            {
                "node": n_node,
                "drivers": ";".join(sorted(drivers_n)),
                "is_multi_oncogene": len(drivers_n) >= 2,
                "is_shared": n_node in gene_to_drivers_shared,
            }
        )
    pd.DataFrame(nodes_out).to_csv(f"{prefix}_nodes.csv", index=False)
    edges_out = []
    for u, v, d in H.edges(data=True):
        edges_out.append(
            {
                "source": u,
                "target": v,
                "score": float(d.get("score", np.nan)),
            }
        )
    pd.DataFrame(edges_out).to_csv(f"{prefix}_edges.csv", index=False)

    fig.savefig(f"{prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{prefix}.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)


def filter_for_pathways(gsets: dict) -> dict:
    out = {}
    for name, genes in gsets.items():
        nm = str(name).lower()
        if "pathway" in nm:
            out[name] = genes
    return out


def plot_pathway_string_network(
    G_all: nx.Graph,
    pathway_name: str,
    node_df: pd.DataFrame,
    oncogenes: Sequence[str],
    prefix: str = "cancerdrivers_RAS_reactome_pathwayenrichment",
) -> None:
    """Plot STRING network for a specific Reactome pathway with all cancer drivers together.

    Parameters
    ----------
    G_all : nx.Graph
        Full STRING network graph
    pathway_name : str
        Name of the pathway to plot
    node_df : pd.DataFrame
        DataFrame with columns: 'Gene', 'pathway_name', 'gene_classification', 'Cancer_Driver'
        Should be filtered to the specific pathway
    oncogenes : Sequence[str]
        List of oncogene names to highlight
    prefix : str
        Prefix for output files
    """
    # Filter node_df to this specific pathway
    pathway_nodes_df = node_df[node_df["pathway_name"] == pathway_name].copy()
    if pathway_nodes_df.empty:
        logging.warning(
            "No nodes found for pathway %s; skipping network plot.", pathway_name
        )
        return

    # Get all unique genes for this pathway
    pathway_genes = set(pathway_nodes_df["Gene"].astype(str))
    # Also include oncogenes if they're not already in the set
    pathway_genes |= set(oncogenes)

    # Filter network to only include nodes in pathway_genes
    nodes_in_graph = [n for n in pathway_genes if n in G_all]
    if not nodes_in_graph:
        logging.warning(
            "No nodes from pathway %s found in STRING network; skipping plot.",
            pathway_name,
        )
        return

    setup_matplotlib()

    H = G_all.subgraph(nodes_in_graph).copy()
    # Keep singlets
    connected_nodes = [n for n in H.nodes() if H.degree(n) >= 0]
    if not connected_nodes:
        fig, ax = plt.subplots(figsize=FIG_NETWORK_LARGE)
        ax.text(
            0.5,
            0.5,
            f"No high-confidence interactions for pathway {pathway_name}",
            ha="center",
            va="center",
            fontsize=fontsizes[1],
        )
        ax.set_axis_off()
        fig.tight_layout()
        safe_pathway_name = pathway_name.replace("/", "_").replace(" ", "_")[:50]
        fig.savefig(
            f"{prefix}_{safe_pathway_name}_STRING_network.png",
            dpi=300,
            bbox_inches="tight",
        )
        fig.savefig(
            f"{prefix}_{safe_pathway_name}_STRING_network.pdf",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)
        return

    H = H.subgraph(connected_nodes).copy()

    # Build gene to classification mapping for CSV output only (not used for visualization)
    gene_to_classification: Dict[str, str] = {}
    classification_priority = {"shared": 3, "sharedpotshared": 2, "robustlyunique": 1}

    for _, row in pathway_nodes_df.iterrows():
        gene = str(row["Gene"])
        classification = str(row["gene_classification"])
        if gene not in gene_to_classification:
            gene_to_classification[gene] = classification
        else:
            # Keep the classification with higher priority
            current_priority = classification_priority.get(
                gene_to_classification[gene], 0
            )
            new_priority = classification_priority.get(classification, 0)
            if new_priority > current_priority:
                gene_to_classification[gene] = classification

    # Plain network: single color for all nodes, uniform edges
    pos = nx.spring_layout(H, seed=42)
    node_color = colors_palette[2]

    fig, ax = plt.subplots(figsize=FIG_NETWORK_LARGE)
    nx.draw_networkx_edges(H, pos=pos, ax=ax, edge_color="black", width=1.0, alpha=0.7)
    nx.draw_networkx_nodes(
        H,
        pos=pos,
        ax=ax,
        node_size=320,
        node_color=node_color,
        linewidths=0.5,
        edgecolors="black",
    )
    nx.draw_networkx_labels(H, pos=pos, ax=ax, font_size=fontsizes[2])
    ax.set_axis_off()
    ax.set_title(pathway_name, fontsize=fontsizes[0], pad=20)
    fig.tight_layout()

    # Clean filename for pathway name
    safe_pathway_name = pathway_name.replace("/", "_").replace(" ", "_")[:50]
    fig.savefig(
        f"{prefix}_{safe_pathway_name}_STRING_network.png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        f"{prefix}_{safe_pathway_name}_STRING_network.pdf",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # Build gene to (Cancer_Driver, gene_classification) mapping with matched order
    # Process pathway_nodes_df to create ordered pairs for each gene
    gene_to_driver_class_pairs: Dict[str, List[Tuple[str, str]]] = {}
    for _, row in pathway_nodes_df.iterrows():
        gene = str(row["Gene"])
        driver = str(row["Cancer_Driver"])
        classification = str(row["gene_classification"])
        if gene not in gene_to_driver_class_pairs:
            gene_to_driver_class_pairs[gene] = []
        gene_to_driver_class_pairs[gene].append((driver, classification))

    # Sort pairs by Cancer_Driver for consistent ordering, then remove duplicates
    for gene in gene_to_driver_class_pairs:
        # Sort by driver, then classification to ensure consistent ordering
        pairs = sorted(
            set(gene_to_driver_class_pairs[gene]), key=lambda x: (x[0], x[1])
        )
        gene_to_driver_class_pairs[gene] = pairs

    # Save edge CSV
    edges_out = []
    for u, v, d in H.edges(data=True):
        score = float(d.get("score", np.nan))

        # Get matched driver-classification pairs for source node
        source_pairs = gene_to_driver_class_pairs.get(u, [])
        source_drivers = [pair[0] for pair in source_pairs]
        source_classifications = [pair[1] for pair in source_pairs]
        source_driver = ";".join(source_drivers) if source_drivers else ""
        source_classification = (
            ";".join(source_classifications) if source_classifications else ""
        )

        # Get matched driver-classification pairs for target node
        target_pairs = gene_to_driver_class_pairs.get(v, [])
        target_drivers = [pair[0] for pair in target_pairs]
        target_classifications = [pair[1] for pair in target_pairs]
        target_driver = ";".join(target_drivers) if target_drivers else ""
        target_classification = (
            ";".join(target_classifications) if target_classifications else ""
        )

        edges_out.append(
            {
                "source": u,
                "target": v,
                "score": score,
                "source_gene_classification": source_classification,
                "source_Cancer_Driver": source_driver,
                "target_gene_classification": target_classification,
                "target_Cancer_Driver": target_driver,
            }
        )
    pd.DataFrame(edges_out).to_csv(
        f"{prefix}_{safe_pathway_name}_STRING_network_edges.csv", index=False
    )


def plot_pathway_enrichment_bars(
    df: pd.DataFrame,
    pathway_name: str,
    save_prefix: str = "cancerdrivers_RAS_reactome_pathwayenrichment",
) -> None:
    """Plot odds ratio bars for each cancer driver, with offset bars for each gene classification.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with columns: 'Cancer_Driver', 'odds_ratio', 'gene_classification'
    pathway_name : str
        Name of the pathway (used for title and filename)
    save_prefix : str
        Prefix for output files
    """
    if df.empty:
        logging.warning("Empty dataframe for pathway %s; skipping plot.", pathway_name)
        return

    # only plot the robustly unique vs non robustly unique (=shared) categories
    df = df[df["gene_classification"].isin(["robustlyunique", "sharedpotshared"])]

    # Ensure required columns exist
    required_cols = {"Cancer_Driver", "odds_ratio", "gene_classification"}
    missing = required_cols.difference(df.columns)
    if missing:
        logging.warning(
            "Missing required columns %s for pathway %s; skipping plot.",
            missing,
            pathway_name,
        )
        return

    # Get unique cancer drivers and sort by "shared" odds ratio (descending)
    # Highest odds ratio will be at the bottom of the plot
    unique_drivers = df["Cancer_Driver"].unique()

    # Create a list of (driver, shared_odds_ratio) tuples
    driver_odds = []
    for driver in unique_drivers:
        driver_data = df[
            (df["Cancer_Driver"] == driver)
            & (df["gene_classification"] == "sharedpotshared")
        ]
        if not driver_data.empty:
            shared_odds_ratio = float(driver_data["odds_ratio"].iloc[0])
        else:
            shared_odds_ratio = 0.0
        driver_odds.append((driver, shared_odds_ratio))

    # Sort by shared odds ratio (descending), so highest is at bottom
    driver_odds.sort(key=lambda x: x[1], reverse=True)
    drivers = [driver for driver, _ in driver_odds]

    classifications = ["sharedpotshared", "robustlyunique"]

    # Define colors for each classification
    color_map = {
        # "shared": colors_palette[2],
        "sharedpotshared": colors_palette[4],
        "robustlyunique": colors_palette[3],
    }

    classification_labels = {
        # "shared": "shared",
        "sharedpotshared": "shared",
        "robustlyunique": "robustly unique",
    }

    setup_matplotlib()

    y_positions = np.arange(len(drivers))
    bar_width = 0.25
    offset = 0.3

    fig_h = max(FIG_PATHWAY_BARS_MIN_HEIGHT, FIG_PATHWAY_BARS_ROW_INCH * len(drivers))
    fig, ax = plt.subplots(figsize=(FIG_PATHWAY_BARS_WIDTH, fig_h))

    # Plot bars for each classification
    for i, classification in enumerate(classifications):
        # Calculate y position offset: -offset, 0, +offset
        y_offset = (i - 1) * offset
        # Get data for this classification
        classification_data = []
        for driver in drivers:
            driver_data = df[
                (df["Cancer_Driver"] == driver)
                & (df["gene_classification"] == classification)
            ]
            if not driver_data.empty:
                odds_ratio = float(driver_data["odds_ratio"].iloc[0])
            else:
                odds_ratio = 0.0
            classification_data.append(odds_ratio)

        # Plot horizontal bars
        ax.barh(
            y_positions + y_offset,
            classification_data,
            height=bar_width,
            label=classification_labels.get(classification, classification),
            color=color_map.get(classification, "#7f7f7f"),
            alpha=1.0,
        )

    # Set y-axis labels and ticks
    ax.set_yticks(y_positions)
    ax.set_yticklabels(drivers)

    # Add vertical line at odds_ratio = 1 (no enrichment)
    ax.axvline(x=1.0, color="gray", linestyle="--", linewidth=1, alpha=0.5)

    pathway_label = f"{pathway_name.split(" ")[0]}\n{' '.join(pathway_name.split(" ")[1:])}"


    # Set fontsizes
    set_plot_fontsizes(
        ax,
        x_label=f"Odds ratio of {pathway_label} enrichment",
        y_label="Cancer driver",
        legend=True,
    )

    safe_pathway_name = pathway_name.replace("/", "_").replace(" ", "_")[:50]

    plt.tight_layout()

    # Export plot data for reproducibility
    df[
        [
            "Cancer_Driver",
            "gene_classification",
            "odds_ratio",
            "p_value",
            "genes_cat_set",
            "nb_genes_cat_set",
            "nb_genes_NOTcat_set",
            "nb_genes_cat_NOTset",
            "nb_genes_NOTcat_NOTset",
        ]
    ].rename(
        columns={
            "genes_cat_set": "genes_inpathway_intersect",
            "nb_genes_cat_set": "nb_genes_inset_inpathway_intersect",
            "nb_genes_NOTcat_set": "nb_genes_NOTinset_inpathway",
            "nb_genes_cat_NOTset": "nb_genes_inset_NOTinpathway",
            "nb_genes_NOTcat_NOTset": "nb_genes_NOTinset_NOTinpathway",
        }
    ).to_csv(
        f"{save_prefix}_{safe_pathway_name}_data.csv",
        index=False,
    )

    fig.savefig(
        f"{save_prefix}_{safe_pathway_name}.png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        f"{save_prefix}_{safe_pathway_name}.pdf",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)


def main() -> None:
    args = parse_args()
    setup_logging(args.log_level)

    # MAPK pathway oncogenes
    oncogenes = ["KRAS", "NRAS", "HRAS", "BRAF"]

    (
        filtered,
        oncogene_all,
        background,
        msigdb_pathways,
        reactome_pathways,
        omnipath_kinase_substrate,
    ) = load_inputs(
        args.cdincrease,
        oncogenes,
        args.all_genes,
        args.msigdb_pathways,
        args.reactome_pathways,
        args.omnipath_kinase_substrate,
        args.omnipath_n_primary_sources,
        args.omnipath_n_references,
    )

    # Gene-tissue grid plots per cancer driver (legend exported separately)
    # only plots not robustly unique genes
    for drv in oncogenes:
        plot_driver_gene_tissue_grid(
            oncogene_all,
            driver=drv,
            min_nb_sign_tissues=1,
            saveas=f"Figure4_cancerdrivers_RAS_gene_tissue_grid_{drv}",
        )
    plot_gene_tissue_grid_legend(
        saveas="Figure4_cancerdrivers_RAS_gene_tissue_grid_legend"
    )

    # Enrichment analysis
    # 1) Build per-driver gene sets
    driver_sets_shared, driver_sets_sharedpotshared, driver_sets_unique = (
        build_driver_sets(filtered)
    )

    # run pathway enrichment analysis and plot per driver
    if msigdb_pathways is not None:
        res_shared_all: list[pd.DataFrame] = []
        res_potential_all: list[pd.DataFrame] = []
        for drv in oncogenes:
            res_s = run_driver_enrichment(
                drv, driver_sets_shared, msigdb_pathways, background
            )
            res_p = run_driver_enrichment(
                drv, driver_sets_sharedpotshared, msigdb_pathways, background
            )
            res_s["gene_classification"] = "shared"
            res_p["gene_classification"] = "sharedpotshared"
            if not res_s.empty:
                res_shared_all.append(res_s.assign(Cancer_Driver=drv))
            if not res_p.empty:
                res_potential_all.append(res_p.assign(Cancer_Driver=drv))
            plot_enrichment_scatter(
                drv,
                res_s,
                res_p,
                save_prefix="cancerdrivers_RAS_MSigDB_pathwayenrichment",
            )

        # Save aggregated CSVs (one for shared, one for potential) across all drivers
        if res_shared_all:
            pd.concat(res_shared_all, ignore_index=True).to_csv(
                "cancerdrivers_RAS_MSigDB_pathwayenrichment_shared_all.csv", index=False
            )
        if res_potential_all:
            pd.concat(res_potential_all, ignore_index=True).to_csv(
                "cancerdrivers_RAS_MSigDB_pathwayenrichment_sharedpotshared_all.csv",
                index=False,
            )

    if reactome_pathways is not None:
        reactome_pathways_map = {
            "R-HSA-5673001": "RAF/MAP kinase cascade",
            # "R-HSA-9648002": "RAS processing",
            # "R-HSA-5673001-2": "MAP2K and MAPK activation",
            # "R-HSA-5673001-4": "RAF activation",
            # "R-HSA-5673001-3": "Negative regulation of MAPK pathway",
        }
        res_shared_all: list[pd.DataFrame] = []
        res_potential_all: list[pd.DataFrame] = []
        res_unique_all: list[pd.DataFrame] = []
        # compare the odd's ratio of enrichment for a given reactome pathway for unique vs. !unique sets for each cancer driver
        for drv in oncogenes:
            res_s = run_driver_enrichment(
                drv, driver_sets_shared, reactome_pathways, background
            )
            res_p = run_driver_enrichment(
                drv, driver_sets_sharedpotshared, reactome_pathways, background
            )
            res_u = run_driver_enrichment(
                drv, driver_sets_unique, reactome_pathways, background
            )
            res_s["gene_classification"] = "shared"
            res_p["gene_classification"] = "sharedpotshared"
            res_u["gene_classification"] = "robustlyunique"
            if not res_s.empty:
                res_shared_all.append(res_s.assign(Cancer_Driver=drv))
            if not res_p.empty:
                res_potential_all.append(res_p.assign(Cancer_Driver=drv))
            if not res_u.empty:
                res_unique_all.append(res_u.assign(Cancer_Driver=drv))
        res_all = pd.concat(
            res_shared_all + res_potential_all + res_unique_all, ignore_index=True
        )
        res_all["pathway_name"] = res_all["set_name"].map(reactome_pathways_map)
        res_all.to_csv(
            "cancerdrivers_RAS_reactome_pathwayenrichment_all.csv",
            index=False,
        )
        # save just the intersecting genes for each pathway
        pathway_gene_rows = []
        # Get a reverse mapping from pathway name to gene set (Reactome pathways entries)
        for pathway_id, pathway_genes in reactome_pathways.items():
            pathway_name = reactome_pathways_map.get(pathway_id, pathway_id)
            pathway_genes_set = set(str(g) for g in pathway_genes)
            for drv, sets_labels in [
                (driver_sets_shared, "shared"),
                (driver_sets_sharedpotshared, "sharedpotshared"),
                (driver_sets_unique, "robustlyunique"),
            ]:
                for cancer_driver, geneset in drv.items():
                    intersect_genes = set(str(g) for g in geneset) & pathway_genes_set
                    for gene in sorted(intersect_genes):
                        pathway_gene_rows.append(
                            {
                                "Pathway": pathway_name,
                                "Cancer_Driver": cancer_driver,
                                "gene_classification": sets_labels,
                                "Gene": gene,
                            }
                        )
        pathway_gene_df = pd.DataFrame(pathway_gene_rows)
        pathway_gene_df.to_csv(
            "cancerdrivers_RAS_reactome_pathwayenrichment_gene_intersections.csv",
            index=False,
        )

        # make a node table
        # Expand 'genes_cat_set' into individual gene entries, one per row
        node_df = res_all[
            ["genes_cat_set", "pathway_name", "gene_classification", "Cancer_Driver"]
        ].copy()
        node_df = node_df.assign(gene=node_df["genes_cat_set"].str.split(";")).explode(
            "gene"
        )
        node_df["Gene"] = node_df["gene"].str.strip()
        node_df = node_df[node_df["Gene"].notnull() & (node_df["Gene"] != "")]
        node_df = node_df[
            ["Gene", "pathway_name", "gene_classification", "Cancer_Driver"]
        ]

        for pathwayname, df in res_all.groupby("pathway_name"):
            if pathwayname == "RAF/MAP kinase cascade":
                save_prefix = "Figure4_cancerdrivers_RAS_reactome_pathwayenrichment"
            else:
                save_prefix = "cancerdrivers_RAS_reactome_pathwayenrichment"
            plot_pathway_enrichment_bars(
                df=df,
                pathway_name=pathwayname,
                save_prefix=save_prefix,
            )

    # STRING network interactions within driver sets per oncogene
    if args.string_network:
        allowed_nodes = set(filtered["Gene"].astype(str)) | set(oncogenes)
        G_all = load_string_network(
            args.string_network,
            args.string_protein_names,
            args.string_min_score,
            allowed_nodes=allowed_nodes,
        )
        drv_sets_combined = build_combined_driver_sets(
            oncogenes, driver_sets_shared, driver_sets_sharedpotshared
        )
        subgraphs = build_oncogene_subgraphs(G_all, drv_sets_combined)
        for drv, subg in subgraphs.items():
            shared_set = set(driver_sets_shared.get(drv, set()))
            sharedpotshared_set = set(driver_sets_sharedpotshared.get(drv, set()))
            plot_ppi_subgraph(
                drv,
                subg,
                shared_set=shared_set,
                sharedpotshared_set=sharedpotshared_set,
                prefix="cancerdrivers_RAS_STRING",
            )
        # Combined network across all oncogenes
        plot_combined_oncogene_network(
            G_all=G_all,
            driver_sets_shared=driver_sets_shared,
            driver_sets_sharedpotshared=driver_sets_sharedpotshared,
            oncogenes=oncogenes,
            prefix="cancerdrivers_RAS_STRING_combined",
        )

        if reactome_pathways is not None:
            for pathwayname, df in res_all.groupby("pathway_name"):
                plot_pathway_string_network(
                    G_all=G_all,
                    pathway_name=pathwayname,
                    node_df=node_df,
                    oncogenes=oncogenes,
                    prefix="cancerdrivers_RAS_reactome_pathwayenrichment",
                )

    if omnipath_kinase_substrate is not None:
        res_shared_all: list[pd.DataFrame] = []
        res_potential_all: list[pd.DataFrame] = []
        res_unique_all: list[pd.DataFrame] = []
        for drv in oncogenes:
            # res_s = run_driver_enrichment(
            #     drv, driver_sets_shared, omnipath_kinase_substrate, background
            # )
            res_p = run_driver_enrichment(
                drv, driver_sets_sharedpotshared, omnipath_kinase_substrate, background
            )
            res_u = run_driver_enrichment(
                drv, driver_sets_unique, omnipath_kinase_substrate, background
            )
            # res_s["gene_classification"] = "shared"
            res_p["gene_classification"] = "shared"
            res_u["gene_classification"] = "robustlyunique"
            # if not res_s.empty:
            #     res_shared_all.append(res_s.assign(Cancer_Driver=drv))
            if not res_p.empty:
                res_potential_all.append(res_p.assign(Cancer_Driver=drv))
            if not res_u.empty:
                res_unique_all.append(res_u.assign(Cancer_Driver=drv))
        res_all = pd.concat(
            res_shared_all + res_potential_all + res_unique_all, ignore_index=True
        )
        res_all = res_all.sort_values(by="p_value_adjusted", ascending=True)
        res_all.to_csv(
            "cancerdrivers_RAS_omnipath_kinase_substrate_enrichment_all.csv",
            index=False,
        )

    # Significant associations only, then the same comparison with potential
    # associations included in the context gene sets.
    plot_ras_context_jaccard(filtered, background, analysis_label="significant only")
    plot_ras_context_jaccard(
        oncogene_all,
        background,
        output_suffix="_potential",
        analysis_label="significant + potential",
    )

    logging.info("Completed analysis and plotting.")


if __name__ == "__main__":
    main()
