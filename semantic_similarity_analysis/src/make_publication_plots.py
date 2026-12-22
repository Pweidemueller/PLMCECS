#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import pandas  # 2.1.4
from matplotlib import pyplot as plt

from plotting_functions import (
    colors_palette,
    save_plot,
    set_plot_fontsizes,
    setup_matplotlib,
)

# "suggestive tissue specificity" = fisher_pvalue in the lowest 10th percentile (per dataset)
# & OR >= 2 & intersection_(x) >= 4
# Matches the filter in 18.enrichment_analysis_for_tissue_specificity.py.
SUGGESTIVE_PVALUE_QUANTILE = 0.10
SUGGESTIVE_MIN_OR = 2
SUGGESTIVE_MIN_GENES = 4

PLOT_NAME = "n_communities_with_suggestive_tissue_specificity"
VOLCANO_PLOT_NAME = "tissue_specificity_volcano"

DATASETS = {
    "decreased_essentiality": {
        "filename": "results/decreased/louvain_clustering/enrichments/fisher_exact_results_GIC.tsv",
        "color": colors_palette[1],
        "plots_dir": "results/decreased/plots",
    },
    "increased_essentiality": {
        "filename": "results/increased/louvain_clustering/enrichments/fisher_exact_results_GIC.tsv",
        "color": colors_palette[3],
        "plots_dir": "results/increased/plots",
    },
}


def is_suggestive(df):
    threshold = df["fisher_pvalue"].quantile(SUGGESTIVE_PVALUE_QUANTILE)
    return (
        (df["fisher_pvalue"] <= threshold)
        & (df["OR"] >= SUGGESTIVE_MIN_OR)
        & (df["intersection_(x)"] >= SUGGESTIVE_MIN_GENES)
    )


def make_stacked_barplot(df, color, title):
    total_communities = df.groupby("cdg")["community"].nunique()

    suggestive_df = df.loc[is_suggestive(df)]
    suggestive_communities = suggestive_df.groupby("cdg")["community"].nunique()
    suggestive_communities = suggestive_communities.reindex(
        total_communities.index, fill_value=0
    )

    order_df = pandas.DataFrame(
        {"total": total_communities, "suggestive": suggestive_communities}
    )
    order = order_df.sort_values(by=["total", "suggestive"], ascending=False).index
    total_communities = total_communities.loc[order]
    suggestive_communities = suggestive_communities.loc[order]

    data = pandas.DataFrame(
        {
            "cdg": order,
            "total_communities": total_communities.values,
            "suggestive_communities": suggestive_communities.values,
            "no_specificity_communities": (
                total_communities.values - suggestive_communities.values
            ),
        }
    )

    fig, ax = plt.subplots(figsize=(0.13 * len(order) + 0.5, 3))
    x = range(len(order))

    ax.bar(x, total_communities, color=color, alpha=0.6, label="No tissue specificity")
    ax.bar(
        x,
        suggestive_communities,
        bottom=total_communities - suggestive_communities,
        color=color,
        label="Suggestive tissue specificity",
    )

    ax.set_xticks(list(x))
    ax.set_xticklabels(order, rotation=90)
    ax.set_xlim(-0.6, len(order) - 0.4)

    set_plot_fontsizes(
        ax,
        x_label="Cancer driver gene",
        y_label="Number of communities",
        title=title,
        legend=True,
    )
    plt.tight_layout()
    return fig, data


def make_volcano_plot(df, color, title):
    """Scatter of -log10(Fisher p-value) vs log2(OR) for every enrichment test."""
    plot_df = df.copy()
    plot_df["suggestive"] = is_suggestive(plot_df)
    plot_df["fisher_pvalue_percentile"] = plot_df["fisher_pvalue"].rank(pct=True)
    plot_df = plot_df[plot_df["OR"] > 0]

    plot_df["neg_log10_pvalue"] = -np.log10(plot_df["fisher_pvalue"])
    plot_df["log2_OR"] = np.log2(plot_df["OR"])

    fig, ax = plt.subplots(figsize=(4, 3))

    not_suggestive = plot_df[~plot_df["suggestive"]]
    ax.scatter(
        not_suggestive["neg_log10_pvalue"],
        not_suggestive["log2_OR"],
        color="lightgrey",
        s=10,
        label="No tissue specificity",
        edgecolors="none",
    )

    suggestive = plot_df[plot_df["suggestive"]]
    ax.scatter(
        suggestive["neg_log10_pvalue"],
        suggestive["log2_OR"],
        color=color,
        s=10,
        label="Suggestive tissue specificity",
        edgecolors="none",
    )

    set_plot_fontsizes(
        ax,
        x_label=r"$-\log_{10}$(Fisher's p-value)",
        y_label=r"$\log_2$(Odds ratio)",
        title=title,
        legend=True,
    )
    plt.tight_layout()

    source = plot_df[
        ["cdg", "community", "tissue", "fisher_pvalue", "fisher_pvalue_percentile",
         "OR", "intersection_(x)", "neg_log10_pvalue", "log2_OR", "suggestive"]
    ].reset_index(drop=True)
    return fig, source


if __name__ == "__main__":

    setup_matplotlib()

    titles = {
        "decreased_essentiality": "Proliferation suppressor networks",
        "increased_essentiality": "Context-essential gene networks",
    }

    for label, info in DATASETS.items():
        df = pandas.read_csv(info["filename"], sep="\t", index_col=0)

        fig, data = make_stacked_barplot(df, info["color"], title=titles[label])
        save_plot(fig, info["plots_dir"], PLOT_NAME, data=data)
        plt.close(fig)

        fig, data = make_volcano_plot(df, info["color"], title=titles[label])
        save_plot(fig, info["plots_dir"], VOLCANO_PLOT_NAME, data=data)
        plt.close(fig)
