#!/usr/bin/env python3
"""
Script to plot number of genes per gene_classification category for each tissue from a tissue context association CSV table.
"""
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from modules.basic_variables import (
    setup_matplotlib,
    set_plot_fontsizes,
    fontsizes,
)
from modules.data_wrangling_functions import (
    add_ncln_to_context_name,
    shorten_tissues_Pacini,
    germ_layers,
    calculate_jaccard_index,
)
from modules.plotting_functions import gene_category_color_map, plot_bubble_heatmap

# Figure sizes (inches) aligned with fontsizes [12, 10, 8] in basic_variables
FIG_SCATTER_GRID = (6, 6)
FIG_STACKED_BAR = (5.0, 5.0)

desired_order = ["common", "medium", "rare", "robustly_unique"]


def plot_essential_genes_vs_cls(table, saveas=None):
    """
    Create a 2x2 grid of subplots showing the relationship between number of cell lines (n_cls)
    and number of tissue-essential genes for each gene classification category.

    Args:
        table (pd.DataFrame): Input data containing 'Tissues', 'n_cls', 'Gene', and 'gene_classification' columns
        saveas (str, optional): If provided, save the plot with this base filename (without extension)
    """
    setup_matplotlib()

    tissue_stats = (
        table.groupby(["Tissues", "gene_classification"])
        .agg(
            {
                "n_cls": "first",
                "Gene": "nunique",
            }
        )
        .reset_index()
    )

    classifications = desired_order

    fig, axes = plt.subplots(2, 2, figsize=FIG_SCATTER_GRID, sharey=True)
    axes = axes.flatten()

    for i, classification in enumerate(classifications):

        ax = axes[i]
        mask = tissue_stats["gene_classification"] == classification
        data = tissue_stats[mask]

        color = gene_category_color_map.get(classification, "gray")

        ax.scatter(
            data["Gene"],
            data["n_cls"],
            color=color,
            alpha=0.7,
            s=40,
            label=classification.replace("_", " "),
        )

        rho, pval = stats.spearmanr(data["Gene"], data["n_cls"])

        text = f"r = {rho:.2f}\np = {pval:.1e}"
        text_x = 0.95 if classification in ("rare", "robustly_unique") else 0.05
        text_ha = "right" if classification in ("rare", "robustly_unique") else "left"
        ax.text(
            text_x,
            0.95,
            text,
            transform=ax.transAxes,
            verticalalignment="top",
            horizontalalignment=text_ha,
            fontsize=fontsizes[2],
        )
        print(
            f"Spearman correlation n tissue-essentials vs n cell lines for {classification}: r={rho:.2f}, p={pval:.1e}"
        )

        x_label = "Number of tissue-essential genes" if i > 1 else ""
        y_label = "Number of cell lines in tissue" if i % 2 == 0 else ""
        set_plot_fontsizes(
            ax, x_label=x_label, y_label=y_label, title=classification.replace("_", " ")
        )

    plt.tight_layout()

    if saveas is not None:
        fig.savefig(f"{saveas}.png", bbox_inches="tight", dpi=300)
        fig.savefig(f"{saveas}.pdf", bbox_inches="tight")
        plt.close(fig)
        tissue_stats.to_csv(f"{saveas}_data.csv", index=False)
    else:
        plt.show()


def plot_gene_categories_per_tissue(table, context_map, saveas=None):
    """
    Plots a stacked barplot of number of genes per gene_classification for each tissue.
    Args:
        table (pd.DataFrame): DataFrame with columns 'Tissues', 'association_classification', 'gene_classification'
        saveas (str or None): If not None, base filename to save the plot as PNG and PDF.
    """
    setup_matplotlib()

    category_counts = (
        table.groupby(["Tissues", "gene_classification"]).size().unstack(fill_value=0)
    )

    categories = [cat for cat in desired_order if cat in category_counts.columns]

    tissue_totals = category_counts.sum(axis=1)
    sorted_idx = tissue_totals.sort_values(ascending=False).index.tolist()
    category_counts = category_counts.loc[sorted_idx]
    tissues = category_counts.index.tolist()
    tissue_labels = [context_map.get(t, t) for t in tissues]

    fig, ax = plt.subplots(figsize=FIG_STACKED_BAR, constrained_layout=True)
    bottom = None

    for i, category in enumerate(categories):
        color = gene_category_color_map[category]
        values = category_counts[category].values
        ax.bar(
            tissues,
            values,
            label=category.replace("_", " "),
            bottom=bottom,
            color=color,
        )
        if bottom is None:
            bottom = values
        else:
            bottom = bottom + values

    set_plot_fontsizes(
        ax, x_label="Tissue", y_label="Number of\ntissue-essential genes"
    )
    ax.set_xticks(range(len(tissues)))
    ax.set_xticklabels(tissue_labels, rotation=90, fontsize=fontsizes[2])
    ax.margins(x=0.01)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.03),
        ncol=len(categories),
        frameon=False,
        fontsize=fontsizes[2],
    )
    if saveas:
        fig.savefig(f"{saveas}.png", bbox_inches="tight", dpi=300)
        fig.savefig(f"{saveas}.pdf", bbox_inches="tight")
        plt.close()
        category_counts[categories].to_csv(f"{saveas}_data.csv")
    else:
        plt.show()


def get_tissue_gene_sets(table, gene_categories=None):
    """
    Get sets of genes for each tissue based on specified gene categories.

    Args:
        table (pd.DataFrame): Input data with 'Tissues' and 'Gene' columns
        gene_categories (list, optional): List of gene categories to include.
                                         If None, includes all genes.

    Returns:
        dict: Dictionary mapping tissue names to sets of genes
    """
    if gene_categories is not None:
        table = table[table["gene_classification"].isin(gene_categories)]

    tissue_genes = table.groupby("Tissues")["Gene"].apply(set).to_dict()

    return tissue_genes


def calculate_tissue_similarity(tissue_genes):
    """
    Calculate Jaccard similarity matrix between all pairs of tissues.

    Args:
        tissue_genes (dict): Dictionary mapping tissues to gene sets

    Returns:
        tuple: (similarity_matrix, tissues) where similarity_matrix is a numpy array
               and tissues is the list of tissues in the same order as the matrix
    """
    tissues = sorted(tissue_genes.keys())
    n_tissues = len(tissues)
    similarity_matrix_jaccard = np.zeros((n_tissues, n_tissues))
    similarity_matrix_intersecting = np.zeros((n_tissues, n_tissues))

    for i in range(n_tissues):
        for j in range(i, n_tissues):
            jaccard = calculate_jaccard_index(
                tissue_genes[tissues[i]], tissue_genes[tissues[j]]
            )
            intersect_tissueA = len(
                tissue_genes[tissues[i]].intersection(tissue_genes[tissues[j]])
            ) / len(tissue_genes[tissues[i]])
            intersect_tissueB = len(
                tissue_genes[tissues[j]].intersection(tissue_genes[tissues[i]])
            ) / len(tissue_genes[tissues[j]])
            similarity_matrix_jaccard[i, j] = jaccard
            similarity_matrix_jaccard[j, i] = jaccard  # Symmetric matrix
            similarity_matrix_intersecting[i, j] = intersect_tissueA
            similarity_matrix_intersecting[j, i] = intersect_tissueB

    return similarity_matrix_jaccard, similarity_matrix_intersecting, tissues


def plot_tissue_similarity(table, gene_categories=None, saveas=None):
    """
    Plot tissue similarity based on Jaccard index of tissue-essential genes.

    Args:
        table (pd.DataFrame): Input data with 'Tissues', 'Gene', and 'gene_classification' columns
        gene_categories (list, optional): List of gene categories to include.
                                        If None, includes all genes.
        saveas (str, optional): Base filename to save the plot (without extension)
    """
    setup_matplotlib()

    tissue_genes = get_tissue_gene_sets(table, gene_categories)

    # Calculate similarity matrix
    similarity_matrix_jaccard, similarity_matrix_intersecting, tissues = (
        calculate_tissue_similarity(tissue_genes)
    )

    # Set diagonal to zero (tissue compared to itself)
    np.fill_diagonal(similarity_matrix_jaccard, 0)
    np.fill_diagonal(similarity_matrix_intersecting, 0)
    # Convert similarity matrix to long DataFrame
    sim_long = []
    for i, tissue_a in enumerate(tissues):
        for j, tissue_b in enumerate(tissues):
            sim_long.append(
                {
                    "TissueA": tissue_a,
                    "TissueB": tissue_b,
                    "Jaccard_index": similarity_matrix_jaccard[i, j],
                    "Intersecting_TissueA": similarity_matrix_intersecting[i, j],
                }
            )
    similarity_long_df = pd.DataFrame(sim_long)

    # Save similarity matrix to CSV
    similarity_long_df.to_csv(saveas + "_similarity.csv", index=False)

    # Create a more readable label for the plot
    if gene_categories is None:
        gene_label = "all genes"
    else:
        gene_label = " + ".join(gene_categories)
    # add number of genes
    tissues_shorten = [
        f"{shorten_tissues_Pacini[tissue]} (n={len(tissue_genes[tissue])})"
        for tissue in tissues
    ]

    # Create a reverse mapping from tissue name to germ layer
    tissue_to_germ = {
        tissue: layer for layer, tissues in germ_layers.items() for tissue in tissues
    }
    germ_layers_tissues = [tissue_to_germ[tissue] for tissue in tissues]

    germ_layer_colors = {
        "ectoderm": "#E41A1C",  # red
        "mesoderm": "#377EB8",  # blue
        "endoderm": "#4DAF4A",  # green
        "unclear": "grey",
    }

    # Plot the bubble heatmap
    plot_bubble_heatmap(
        data=similarity_matrix_jaccard,
        row_labels=tissues_shorten,
        xlabel="Tissue",
        ylabel="Tissue",
        cmap="Blues",
        cbar_title="Jaccard Index",
        alpha=1,
        saveas=saveas + "_jaccard",
    )
    plot_bubble_heatmap(
        data=similarity_matrix_jaccard,
        row_labels=tissues_shorten,
        xlabel="Tissue",
        ylabel="Tissue",
        cmap="Blues",
        cbar_title="Jaccard Index",
        alpha=1,
        saveas=saveas + "_jaccard_germlayers",
        x_annotation=germ_layers_tissues,
        y_annotation=germ_layers_tissues,
        annotation_colors=germ_layer_colors,
    )

    plot_bubble_heatmap(
        data=similarity_matrix_intersecting,
        row_labels=tissues_shorten,
        col_labels=tissues_shorten,
        xlabel="Tissue A",
        ylabel="Tissue B",
        cmap="Blues",
        cbar_title="Intersecting Genes / Genes Tissue A",
        alpha=1,
        saveas=saveas + "_intersecting",
    )

    plot_bubble_heatmap(
        data=similarity_matrix_intersecting,
        row_labels=tissues_shorten,
        col_labels=tissues_shorten,
        xlabel="Tissue A",
        ylabel="Tissue B",
        cmap="Blues",
        cbar_title="Intersecting Genes / Genes Tissue A",
        alpha=1,
        saveas=saveas + "_intersecting_germlayers",
        x_annotation=germ_layers_tissues,
        y_annotation=germ_layers_tissues,
        annotation_colors=germ_layer_colors,
    )


def main():
    parser = argparse.ArgumentParser(
        description="Plot gene categories per tissue from increase or decreased tissue context essentiality CSV table."
    )
    parser.add_argument(
        "--assoctable",
        required=True,
        help="Path to the tissue context association table CSV file.",
    )
    parser.add_argument(
        "--tabletype",
        required=True,
        choices=["Tincrease", "Tdecrease"],
        help="Indicate if the passed table is for increased or decreased essentiality",
    )
    args = parser.parse_args()

    # Read CSV
    table = pd.read_csv(args.assoctable)
    required_columns = {"Tissues", "association_classification", "gene_classification"}
    if not required_columns.issubset(table.columns):
        raise ValueError(f"Input CSV must contain columns: {required_columns}")

    total_unique_genes = table["Gene"].nunique()
    print(f"\nTotal unique genes in the dataset ({'Gene'}): {total_unique_genes}")
    print("Gene classification summary (unique genes per category):")

    classification_counts = table.groupby("gene_classification")["Gene"].nunique()

    for classification, count in classification_counts.items():
        classification_name = (
            "Unclassified" if pd.isna(classification) else str(classification)
        )
        print(
            f"  - {classification_name}: {count} unique genes out of {total_unique_genes} total unique genes"
        )
    print("")  # Add a blank line for separation after the summary

    context_map = add_ncln_to_context_name(table, "Tissues")

    table_sign = table.loc[table.association_classification == "significant"]

    # Plot stacked bar charts
    plot_gene_categories_per_tissue(
        table,
        context_map=context_map,
        saveas=f"gene_categories_per_tissue_{args.tabletype}",
    )
    plot_gene_categories_per_tissue(
        table_sign,
        context_map=context_map,
        saveas=f"Figure3_gene_categories_per_tissue_significant_{args.tabletype}",
    )

    # Generate scatter plots of essential genes vs. number of cell lines
    print(
        "Analysing essential genes vs. number of cell lines: significant and potential"
    )
    plot_essential_genes_vs_cls(
        table, saveas=f"essential_genes_vs_cls_signANDpot_{args.tabletype}"
    )
    print("Analysing essential genes vs. number of cell lines: significant")
    saveas = (
        f"Figure3_essential_genes_vs_cls_significant_Tincrease"
        if args.tabletype == "Tincrease"
        else f"essential_genes_vs_cls_significant_{args.tabletype}"
    )
    plot_essential_genes_vs_cls(
        table_sign,
        saveas=saveas,
    )

    # Plot tissue similarity
    # Create a base filename for the similarity plot
    base_name = f"tissue_similarity_{args.tabletype}"
    table_sign = table_sign.loc[table_sign.nb_sign_tissues >= 2]
    gene_categories = ["medium", "rare"]
    saveas = base_name + "_" + "_".join(gene_categories)
    # Plot for all genes
    plot_tissue_similarity(table_sign, gene_categories=gene_categories, saveas=saveas)
    gene_categories = ["rare"]
    saveas = base_name + "_" + "_".join(gene_categories)
    # Plot for all genes
    plot_tissue_similarity(table_sign, gene_categories=gene_categories, saveas=saveas)


if __name__ == "__main__":
    main()
