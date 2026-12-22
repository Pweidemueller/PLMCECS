#!/usr/bin/env python

import pandas as pd
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.collections import PathCollection

import upsetplot as upset
import argparse
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy import stats

from modules.basic_variables import *
from modules.plotting_functions import gene_category_color_map


def prepare_data(args, include_decreased=False):
    allcont_increase = pd.read_csv(args.increasecont)
    core_PLMCECS = pd.read_csv(args.coneannot)
    allcont_decrease = pd.read_csv(args.decreasecont)

    gene_annot = core_PLMCECS.copy()

    gene_annot["PLMCECS_increased_essentiality"] = gene_annot.Gene.isin(
        set(allcont_increase.Gene)
    )
    gene_annot["PLMCECS_decreased_essentiality"] = gene_annot.Gene.isin(
        set(allcont_decrease.Gene)
    )

    print(
        f"Number of genes in PLMCECS dataset annotated as core-essential (CoRe_FiPer_AUC): {len(gene_annot.loc[gene_annot.CoRe_FiPer_AUC == True])}"
    )
    print(
        f"Number of genes in PLMCECS dataset annotated as never-essential (CoRe_BAGEL_never): {len(gene_annot.loc[gene_annot.CoRe_BAGEL_never == True])}"
    )

    gene_annot.to_csv("gene_annotation_core_never_context.csv", index=False)

    if include_decreased:
        # this multi-level indexing is needed for upsetplot to work
        gene_annot = (
            gene_annot.set_index((gene_annot).PLMCECS_increased_essentiality == True)
            .set_index((gene_annot).PLMCECS_decreased_essentiality == True, append=True)
            .set_index((gene_annot).CoRe_FiPer_AUC == True, append=True)
            .set_index((gene_annot).CoRe_BAGEL_never == True, append=True)
        )

        map_naming = {False: "", True: "essential in most tissues"}
        gene_annot["core_essential_ntissues_map"] = gene_annot[
            "core_essential_ntissues"
        ].map(map_naming)

        # remove unclassified genes
        gene_annot = gene_annot.loc[
            ((gene_annot).PLMCECS_increased_essentiality == True)
            | ((gene_annot).PLMCECS_decreased_essentiality == True)
            | ((gene_annot).CoRe_FiPer_AUC == True)
            | ((gene_annot).CoRe_BAGEL_never == True)
        ]
        # remove genes that are both never and core and don't show up in PLMCECS
        a = (
            ((gene_annot).PLMCECS_increased_essentiality == False)
            & ((gene_annot).PLMCECS_decreased_essentiality == False)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Removing {sum(a)} genes that are both core and never and not PLMCECS from further analysis: {', '.join(gene_annot[a].Gene)}"
        )

        gene_annot = gene_annot.loc[~a]

        b = (
            ((gene_annot).PLMCECS_increased_essentiality == True)
            & ((gene_annot).PLMCECS_decreased_essentiality == False)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(b)}) are annotated as PLMCECS increased, CoRE core and never: {', '.join(gene_annot[b].Gene)}"
        )

        c = (
            ((gene_annot).PLMCECS_increased_essentiality == True)
            & ((gene_annot).PLMCECS_decreased_essentiality == True)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(c)}) are annotated as PLMCECS increased and decreased, CoRE core and never: {', '.join(gene_annot[c].Gene)}"
        )

        d = (
            ((gene_annot).PLMCECS_increased_essentiality == False)
            & ((gene_annot).PLMCECS_decreased_essentiality == True)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(d)}) are annotated as PLMCECS decreased, CoRE core and never: {', '.join(gene_annot[d].Gene)}"
        )

        gene_annot.index.names = [
            "PLMCECS increased essentiality",
            "PLMCECS proliferation suppressor",
            "Core",
            "Never",
        ]
    else:
        geneclass_df = pd.read_csv(args.geneclass)
        common_genes = set(
            geneclass_df.loc[
                geneclass_df.gene_classification == "common", "Gene"
            ].unique()
        )
        gene_annot["PLMCECS_common"] = gene_annot.Gene.isin(common_genes)
        gene_annot["PLMCECS_allcontext"] = gene_annot.PLMCECS_increased_essentiality

        gene_annot = (
            gene_annot.set_index((gene_annot).PLMCECS_common == True)
            .set_index((gene_annot).PLMCECS_allcontext == True, append=True)
            .set_index((gene_annot).CoRe_FiPer_AUC == True, append=True)
            .set_index((gene_annot).CoRe_BAGEL_never == True, append=True)
        )
        # remove unclassified genes
        gene_annot = gene_annot.loc[
            ((gene_annot).PLMCECS_common == True)
            | ((gene_annot).PLMCECS_allcontext == True)
            | ((gene_annot).CoRe_FiPer_AUC == True)
            | ((gene_annot).CoRe_BAGEL_never == True)
        ]

        # remove genes that are both never and core and don't show up in PLMCECS
        a = (
            ((gene_annot).PLMCECS_common == False)
            & ((gene_annot).PLMCECS_allcontext == False)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following {sum(a)} genes are annotated as CoRe common and never and not PLMCECS: {', '.join(gene_annot[a].Gene)}"
        )

        b = (
            ((gene_annot).PLMCECS_common == True)
            & ((gene_annot).PLMCECS_allcontext == False)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(b)}) are annotated as PLMCECS common, CoRE core and never: {', '.join(gene_annot[b].Gene)}"
        )

        c = (
            ((gene_annot).PLMCECS_common == True)
            & ((gene_annot).PLMCECS_allcontext == True)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(c)}) are annotated as PLMCECS common and context, CoRE core and never: {', '.join(gene_annot[c].Gene)}"
        )

        d = (
            ((gene_annot).PLMCECS_common == False)
            & ((gene_annot).PLMCECS_allcontext == True)
            & ((gene_annot).CoRe_FiPer_AUC == True)
            & ((gene_annot).CoRe_BAGEL_never == True)
        )

        print(
            f"Following genes (n={sum(d)}) are annotated as PLMCECS context, CoRE core and never: {', '.join(gene_annot[d].Gene)}"
        )

        gene_annot.index.names = [
            "PLMCECS common",
            "PLMCECS context",
            "CoRe core",
            "CoRe never",
        ]

    return gene_annot


def plot_tissue_distribution(gene_annot, ax=None):
    # Get the two groups
    context_core = gene_annot.loc[
        (gene_annot.CoRe_FiPer_AUC == True) & ~(gene_annot.PLMCECS_common == True)
    ]
    context_noncore = gene_annot.loc[
        ~(gene_annot.CoRe_FiPer_AUC == True)
        & ~(gene_annot.PLMCECS_common == True)
        & (gene_annot.PLMCECS_allcontext == True)
    ]

    # Perform Mann-Whitney U test
    statistic, pvalue = stats.mannwhitneyu(
        context_core["n_essential_tissues"],
        context_noncore["n_essential_tissues"],
        alternative="greater",  # Testing if context_core has larger values
    )

    # Create the plot if ax not provided
    if ax is None:
        fig, ax = plt.subplots(figsize=(2, 3))
        save_plot = True
    else:
        save_plot = False

    # Plot distributions
    all_values = pd.concat(
        [context_core["n_essential_tissues"], context_noncore["n_essential_tissues"]]
    )
    min_val, max_val = all_values.min(), all_values.max()
    bins = np.arange(min_val, max_val + 1)  # +2 to include max in right edge
    ax.hist(
        context_core["n_essential_tissues"],
        bins=bins,
        alpha=0.8,
        label="PLMCECS context\n+ CoRe",
        color=gene_category_color_map["core_essential"],
    )
    ax.hist(
        context_noncore["n_essential_tissues"],
        bins=bins,
        alpha=0.8,
        label="PLMCECS context\n+ not CoRe",
        color=gene_category_color_map["context"],
    )
    ax.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))
    # Use set_plot_fontsizes for consistent font sizing
    ax = set_plot_fontsizes(
        ax,
        x_label="No. of tissue contexts",
        y_label="No. of genes",
        title=None,
        legend=True if save_plot else False,
    )

    # Save the plot only if created standalone
    if save_plot:
        plt.savefig(
            "Figure1_comp_contextcorevsnoncore_tissue_distribution.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.savefig(
            "Figure1_comp_contextcorevsnoncore_tissue_distribution.pdf",
            dpi=300,
            bbox_inches="tight",
        )

    # Print statistics
    print(
        f"Comparing number of tissue contexts: Mann-Whitney U test results (alternative=greater):"
    )
    print(f"Statistic: {statistic:.2f}")
    print(f"P-value: {pvalue:.2e}")

    tissue_df = pd.concat(
        [
            context_core.assign(group="PLMCECS_allcontext_CoRe"),
            context_noncore.assign(group="PLMCECS_allcontext_not_CoRe"),
        ],
        ignore_index=True,
    )[["group", "Gene", "n_essential_tissues"]]
    tissue_df.to_csv(
        "Figure1_tissue_distribution_comp_contextcorevsnoncore_data.csv", index=False
    )

    return ax


def plot_cln_context_histogram(cln_cont_table, gene_annot, PLMCECS_allcontext, ax=None):
    """
    Plot histogram overlaying n_cls for PLMCECS_allcontext genes split by CoRe_FiPer_AUC status.
    Print Wilcoxon test for greater alternative.
    """
    # Subset as described
    gene_context_cln = cln_cont_table
    a = (
        gene_context_cln.loc[gene_context_cln.iscontext == "context"]
        .groupby("Gene")
        .size()
        .to_frame()
        .reset_index()
        .rename(columns={0: "n_cls"})
    )
    a["PLMCECS_allcontext"] = a.Gene.isin(PLMCECS_allcontext)
    a["CoRe_FiPer_AUC"] = a.Gene.isin(
        gene_annot.loc[(gene_annot.CoRe_FiPer_AUC == True)].Gene
    )

    # Select the two groups
    group_both = a.loc[
        (a.PLMCECS_allcontext == True) & (a.CoRe_FiPer_AUC == True), "n_cls"
    ]
    group_only = a.loc[
        (a.PLMCECS_allcontext == True) & (a.CoRe_FiPer_AUC == False), "n_cls"
    ]

    # Wilcoxon (Mann-Whitney U) test: greater alternative
    if len(group_both) > 0 and len(group_only) > 0:
        stat, pval = stats.mannwhitneyu(group_both, group_only, alternative="greater")
    else:
        stat, pval = np.nan, np.nan

    # Plot
    if ax is None:
        fig, ax = plt.subplots(figsize=(2, 3))
        save_plot = True
    else:
        save_plot = False

    all_values = pd.concat([group_both, group_only])
    min_val, max_val = all_values.min(), all_values.max()
    bins = np.linspace(min_val, max_val + 1, 20)
    ax.hist(
        group_both,
        bins=bins,
        alpha=0.8,
        label="PLMCECS context\n+ CoRe",
        color=gene_category_color_map["core_essential"],
    )
    ax.hist(
        group_only,
        bins=bins,
        alpha=0.8,
        label="PLMCECS context\n+ not CoRe",
        color=gene_category_color_map["context"],
    )
    # Use set_plot_fontsizes for consistent font sizing
    ax = set_plot_fontsizes(
        ax,
        x_label="No. of context matched c.l.",
        y_label="No. of genes",
        title=None,
        legend=True,
    )

    ax.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))

    # Save the plot only if created standalone
    if save_plot:
        plt.savefig(
            "Figure1_nclns_distribution_comp_contextcorevsnoncore.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.savefig(
            "Figure1_nclns_distribution_comp_contextcorevsnoncore.pdf",
            dpi=300,
            bbox_inches="tight",
        )

    print(
        "Comparing number of context cell lines: Wilcoxon (Mann-Whitney U) test results (alternative=greater):"
    )
    print(f"Statistic: {stat:.2f}")
    print(f"P-value: {pval:.2e}")

    both_df = a.loc[(a.PLMCECS_allcontext == True) & (a.CoRe_FiPer_AUC == True)]
    only_df = a.loc[(a.PLMCECS_allcontext == True) & (a.CoRe_FiPer_AUC == False)]
    cls_df = pd.concat(
        [
            both_df.assign(group="PLMCECS_allcontext_CoRe"),
            only_df.assign(group="PLMCECS_allcontext_not_CoRe"),
        ],
        ignore_index=True,
    ).rename(columns={"n_cls": "n_matching_context_cell_lines"})[
        ["group", "Gene", "n_matching_context_cell_lines"]
    ]
    cls_df.to_csv(
        "Figure1_nclns_distribution_comp_contextcorevsnoncore_data.csv", index=False
    )

    return ax


def plot_upsetplot(gene_annot, include_decreased=False):

    fig = plt.figure(figsize=(5.5, 3.0))

    custom_colours = ["grey", colors_palette[3]]
    custom_cmap = ListedColormap(custom_colours)

    # upsplot.style_subsets(
    #     present="Never", absent="Core", edgecolor=colors_palette[2], linewidth=4
    # )
    # upsplot.style_subsets(
    #     present="Core", absent="Never", edgecolor=colors_palette[4], linewidth=4
    # )

    elem_size = None

    if include_decreased:
        upsplot = upset.UpSet(
            gene_annot,
            intersection_plot_elements=0,
            show_counts=True,
            shading_color="lightgray",
            element_size=elem_size,
        )

        upsplot.add_stacked_bars(
            by="core_essential_ntissues_map",
            colors=custom_cmap,
            title="No. of genes",
            elements=10,
        )
        # upsplot.style_subsets(
        #     present=["PLMCECS increased essentiality", "Core"], edgecolor=colors_palette[4], linewidth=4
        # )
        # upsplot.style_subsets(
        #     present=["PLMCECS proliferation suppressor", "Core"],
        #     edgecolor=colors_palette[4],
        #     linewidth=4,
        # )
        plot_result = upsplot.plot(fig=fig)
    else:
        plot_result = upset.plot(
            gene_annot,
            show_counts=True,
            shading_color="lightgray",
            element_size=elem_size,
            fig=fig,
        )

    # shrink dots in the intersection matrix
    ax_matrix = plot_result["matrix"]
    for coll in ax_matrix.collections:
        if isinstance(coll, PathCollection):  # only the dots
            sizes = coll.get_sizes()
            new_size = 35.0
            coll.set_sizes([new_size] * len(sizes))

    # Use set_plot_fontsizes for consistent font sizing
    plot_result["totals"] = set_plot_fontsizes(
        plot_result["totals"],
        x_label="No. of genes",
        y_label="",
        title=None,
        legend=False,
    )
    plot_result["matrix"].tick_params(axis="y", labelsize=fontsizes[2])

    for text in plot_result["totals"].texts:
        text.set_fontsize(fontsizes[2])

    barchart_area = "extra0" if "extra0" in plot_result.keys() else "intersections"

    plot_result[barchart_area] = set_plot_fontsizes(
        plot_result[barchart_area],
        x_label="",
        y_label="No. of genes",
        title=None,
        legend=False,
    )

    for text in plot_result[barchart_area].texts:
        text.set_fontsize(fontsizes[2])

    legend = plot_result[barchart_area].get_legend()
    if legend:
        for text in legend.get_texts():
            text.set_fontsize(fontsizes[2])

    gene_annot.reset_index()[
        ["PLMCECS common", "PLMCECS context", "CoRe core", "CoRe never", "Gene"]
    ].to_csv("Figure1_intersections_core_never_context_data.csv", index=False)

    plt.savefig(
        "Figure1_intersections_core_never_context.png", dpi=300, bbox_inches="tight"
    )
    plt.savefig(
        "Figure1_intersections_core_never_context.pdf", dpi=300, bbox_inches="tight"
    )


if __name__ == "__main__":

    setup_matplotlib()

    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--increasecont",
        type=str,
        required=True,
        help="Path to the table with gene-context associations where gene has increased essentiality",
    )

    argParser.add_argument(
        "--decreasecont",
        type=str,
        required=True,
        help="Path to the table with gene-context associations where gene has decreased essentiality",
    )

    argParser.add_argument(
        "--coneannot",
        type=str,
        required=True,
        help="Table containing annotations of genes for different definitions of core essential genes",
    )

    argParser.add_argument(
        "--cln_cont_table",
        type=str,
        required=True,
    )

    argParser.add_argument(
        "--geneclass",
        type=str,
        required=True,
        help="Path to gene classification table with 'Gene' and 'gene_classification' columns (from classify_cd_context_genes)",
    )

    args = argParser.parse_args()

    gene_annot = prepare_data(args, include_decreased=False)

    plot_upsetplot(gene_annot, include_decreased=False)

    # Plot tissue distribution and n_cls histogram as subplots in the same row
    PLMCECS_allcontext = set(
        gene_annot.loc[gene_annot.PLMCECS_allcontext == True, "Gene"]
    )
    cln_cont_table = pd.read_csv(args.cln_cont_table)

    # Create figure with two subplots side by side
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(5.5, 3))

    # Plot tissue distribution on first subplot
    plot_tissue_distribution(gene_annot, ax=ax1)
    # Plot n_cls histogram on second subplot
    plot_cln_context_histogram(cln_cont_table, gene_annot, PLMCECS_allcontext, ax=ax2)

    ax2.set_ylabel(None)

    # Save the combined plot
    plt.savefig("Figure1_comp_contextcorevsnoncore.png", dpi=300, bbox_inches="tight")
    plt.savefig("Figure1_comp_contextcorevsnoncore.pdf", dpi=300, bbox_inches="tight")
    plt.close()
