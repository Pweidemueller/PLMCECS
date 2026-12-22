#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
For each cancer driver gene (cdg)'s combined (increased+decreased essentiality)
Louvain network, ask whether communities are "mixed" (both increased and
decreased genes present in similar proportions) or "split" (each community
dominated by one type). Also test whether the observed degree of splitting is
higher than expected if type labels were randomly distributed across genes,
by permutation.
"""

import glob
import os

import numpy
import pandas
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from plotting_functions import (
    colors_palette,
    save_plot,
    set_plot_fontsizes,
    setup_matplotlib,
)

NETWORK_DATA_DIR = (
    "combined_networks/louvain_clustering/enrichments_for_types/"
    "network_data_frames_GIC"
)
OUT_DIR = "results/combined_networks/louvain_clustering/enrichments_for_types"
PLOTS_DIR = "results/combined_networks/plots"

COMMUNITY_SUMMARY_OUT = f"{OUT_DIR}/community_mixing_summary.tsv"
CDG_SUMMARY_OUT = f"{OUT_DIR}/cdg_mixing_summary.tsv"
STACKED_BARPLOT_NAME = "community_mixing_percent_stacked"
PURITY_PERMUTATION_PLOT_NAME = "community_mixing_purity_vs_permutation"

# a community is called "increased"/"decreased" if that type makes up at least
# this fraction of its genes (excluding "both"-classified genes from the
# denominator does not apply -- "both" genes count toward the total and so
# dilute purity); otherwise the community is called "mixed"
DOMINANCE_PURITY_THRESHOLD = 0.8

N_PERMUTATIONS = 1000
RANDOM_SEED = 0

MIXING_COLORS = {
    "increased": colors_palette[3],
    "decreased": colors_palette[1],
    "mixed": "lightgrey",
}

# continuous diverging colormap used for the gene-weighted composition plot:
# 0.0 = fully decreased, 0.5 = perfectly balanced, 1.0 = fully increased
PURITY_CMAP = LinearSegmentedColormap.from_list(
    "purity_cmap", [colors_palette[1], "lightgrey", colors_palette[3]]
)


def get_cdg_order(cdg_summary_df):
    """cdg order shared by all plots: ascending observed size-weighted mean
    purity, i.e. most-mixed cdg on the left."""
    return cdg_summary_df.sort_values("size_weighted_mean_purity")["cdg"].tolist()


def compute_community_stats(cdg):
    nodes_df = pandas.read_csv(f"{NETWORK_DATA_DIR}/{cdg}.tsv", sep="\t", index_col=0)

    rows = []
    for community, community_df in nodes_df.groupby("community"):
        type_counts = community_df["type"].value_counts()
        n_increased = type_counts.get("increased", 0)
        n_decreased = type_counts.get("decreased", 0)
        n_both = type_counts.get("both", 0)
        total = n_increased + n_decreased + n_both

        purity = max(n_increased, n_decreased) / total
        dominant_type = "increased" if n_increased >= n_decreased else "decreased"
        category = dominant_type if purity >= DOMINANCE_PURITY_THRESHOLD else "mixed"

        rows.append(
            {
                "cdg": cdg,
                "community": community,
                "n_increased": n_increased,
                "n_decreased": n_decreased,
                "n_both": n_both,
                "total": total,
                "purity": purity,
                "category": category,
            }
        )
    return pandas.DataFrame(rows)


def size_weighted_mean_purity(community_stats_df):
    return numpy.average(
        community_stats_df["purity"], weights=community_stats_df["total"]
    )


def permute_size_weighted_mean_purity(nodes_df, rng):
    shuffled_types = rng.permutation(nodes_df["type"].values)
    permuted_df = nodes_df.assign(type=shuffled_types)

    purities = []
    weights = []
    for _, community_df in permuted_df.groupby("community"):
        type_counts = community_df["type"].value_counts()
        n_increased = type_counts.get("increased", 0)
        n_decreased = type_counts.get("decreased", 0)
        n_both = type_counts.get("both", 0)
        total = n_increased + n_decreased + n_both
        purities.append(max(n_increased, n_decreased) / total)
        weights.append(total)

    return numpy.average(purities, weights=weights)


def run_permutation_test(cdg, rng):
    nodes_df = pandas.read_csv(f"{NETWORK_DATA_DIR}/{cdg}.tsv", sep="\t", index_col=0)
    return numpy.array(
        [
            permute_size_weighted_mean_purity(nodes_df, rng)
            for _ in range(N_PERMUTATIONS)
        ]
    )


def build_cdg_summary(community_stats_df, permutation_results):
    rows = []
    for cdg, cdg_df in community_stats_df.groupby("cdg"):
        n_communities = len(cdg_df)
        category_pct = (
            cdg_df["category"]
            .value_counts(normalize=True)
            .reindex(["increased", "decreased", "mixed"], fill_value=0)
            * 100
        )

        observed_purity = size_weighted_mean_purity(cdg_df)
        perm_dist = permutation_results[cdg]
        perm_median = numpy.median(perm_dist)
        perm_lower = numpy.percentile(perm_dist, 2.5)
        perm_upper = numpy.percentile(perm_dist, 97.5)
        empirical_p = (perm_dist >= observed_purity).mean()

        rows.append(
            {
                "cdg": cdg,
                "n_communities": n_communities,
                "pct_increased_communities": category_pct["increased"],
                "pct_decreased_communities": category_pct["decreased"],
                "pct_mixed_communities": category_pct["mixed"],
                "size_weighted_mean_purity": observed_purity,
                "permutation_median_purity": perm_median,
                "permutation_2.5pct_purity": perm_lower,
                "permutation_97.5pct_purity": perm_upper,
                "empirical_p_value": empirical_p,
            }
        )
    return pandas.DataFrame(rows)


def plot_gene_weighted_composition(community_stats_df, cdg_summary_df):
    """Stack each cdg's communities by their share of genes in the network
    (same weighting as size_weighted_mean_purity), coloring each community
    continuously by its increased/decreased split rather than bucketing it
    into a hard-thresholded category. This keeps the plot visually consistent
    with the size-weighted mean purity shown in plot_purity_vs_permutation."""
    setup_matplotlib()

    order = get_cdg_order(cdg_summary_df)
    df = cdg_summary_df.set_index("cdg").loc[order]

    x = range(len(order))
    fig, ax = plt.subplots(figsize=(0.35 * len(order) + 1, 4))

    data_rows = []
    for i, cdg in enumerate(order):
        cdg_communities = community_stats_df.loc[community_stats_df["cdg"] == cdg]
        # signed purity so the stack reads as a coherent sweep from
        # decreased-dominated (bottom) to increased-dominated (top)
        signed_purity = (
            cdg_communities["n_increased"] - cdg_communities["n_decreased"]
        ) / (cdg_communities["n_increased"] + cdg_communities["n_decreased"]).replace(
            0, 1
        )
        cdg_communities = cdg_communities.assign(
            signed_purity=signed_purity
        ).sort_values("signed_purity")

        total_genes = cdg_communities["total"].sum()
        bottom = 0
        for _, community in cdg_communities.iterrows():
            height = 100 * community["total"] / total_genes
            n_inc, n_dec = community["n_increased"], community["n_decreased"]
            frac_increased = n_inc / (n_inc + n_dec) if (n_inc + n_dec) > 0 else 0.5
            color = PURITY_CMAP(frac_increased)
            ax.bar(
                i,
                height,
                bottom=bottom,
                width=0.8,
                color=color,
                edgecolor="white",
                linewidth=0.5,
            )
            data_rows.append(
                {
                    "cdg": cdg,
                    "cdg_order": i,
                    "community": community["community"],
                    "n_increased": n_inc,
                    "n_decreased": n_dec,
                    "n_both": community["n_both"],
                    "total": community["total"],
                    "frac_increased": frac_increased,
                    "stack_bottom_pct": bottom,
                    "stack_height_pct": height,
                }
            )
            bottom += height
    data = pandas.DataFrame(data_rows)

    # labels = [f"{cdg} (n={n})" for cdg, n in zip(order, df["n_communities"])]
    labels = [f"{cdg}" for cdg, n in zip(order, df["n_communities"])]
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels, rotation=90)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, 100)

    set_plot_fontsizes(ax, x_label="Cancer driver gene", y_label="% of genes")

    sm = plt.cm.ScalarMappable(cmap=PURITY_CMAP, norm=plt.Normalize(0, 1))
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.05, ticks=[0, 0.5, 1])
    cbar.ax.set_yticklabels(
        ["All proliferation\nsuppressors", "50 / 50", "All context-\nessential genes"],
        fontsize=8,
    )
    # cbar.set_label("Community composition", fontsize=8)

    plt.tight_layout()
    return fig, data


def plot_purity_vs_permutation(cdg_summary_df):
    setup_matplotlib()

    # keep the same cdg ordering as the composition barplot, for direct comparison
    order = get_cdg_order(cdg_summary_df)
    df = cdg_summary_df.set_index("cdg").loc[order]

    x = range(len(order))
    fig, ax = plt.subplots(figsize=(0.2 * len(order) + 0.5, 4))

    ax.plot(
        x,
        df["size_weighted_mean_purity"],
        color=colors_palette[2],
        marker="o",
        markersize=4,
        label="Observed",
    )
    ax.plot(
        x,
        df["permutation_median_purity"],
        color="grey",
        marker="o",
        markersize=4,
        label="Null median",
    )
    ax.fill_between(
        x,
        df["permutation_2.5pct_purity"],
        df["permutation_97.5pct_purity"],
        color="grey",
        alpha=0.3,
        label="Null 95% interval",
    )

    # labels = [f"{cdg} (n={n})" for cdg, n in zip(order, df["n_communities"])]
    labels = [f"{cdg}" for cdg, n in zip(order, df["n_communities"])]
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels, rotation=90)
    ax.set_xlim(-0.6, len(order) - 0.4)

    set_plot_fontsizes(
        ax,
        x_label="Cancer driver gene",
        y_label="Mean community purity",
    )
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(-0.08, 1.01),
        fontsize=8,
        frameon=False,
        ncols=3,
    )
    plt.tight_layout()

    data = df.reset_index()[
        [
            "cdg",
            "n_communities",
            "size_weighted_mean_purity",
            "permutation_median_purity",
            "permutation_2.5pct_purity",
            "permutation_97.5pct_purity",
        ]
    ]
    data.insert(1, "cdg_order", range(len(order)))
    return fig, data


if __name__ == "__main__":

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(PLOTS_DIR, exist_ok=True)

    cdgs = sorted(
        os.path.splitext(os.path.basename(f))[0]
        for f in glob.glob(f"{NETWORK_DATA_DIR}/*.tsv")
    )

    community_stats_df = pandas.concat(
        [compute_community_stats(cdg) for cdg in cdgs], ignore_index=True
    )
    community_stats_df.to_csv(COMMUNITY_SUMMARY_OUT, sep="\t", index=False)

    rng = numpy.random.default_rng(RANDOM_SEED)
    permutation_results = {cdg: run_permutation_test(cdg, rng) for cdg in cdgs}

    cdg_summary_df = build_cdg_summary(community_stats_df, permutation_results)
    cdg_summary_df.to_csv(CDG_SUMMARY_OUT, sep="\t", index=False)

    fig, data = plot_gene_weighted_composition(community_stats_df, cdg_summary_df)
    save_plot(fig, PLOTS_DIR, STACKED_BARPLOT_NAME, data=data)
    plt.close(fig)

    fig, data = plot_purity_vs_permutation(cdg_summary_df)
    save_plot(fig, PLOTS_DIR, PURITY_PERMUTATION_PLOT_NAME, data=data)
    plt.close(fig)

    print(cdg_summary_df.sort_values("size_weighted_mean_purity"))
