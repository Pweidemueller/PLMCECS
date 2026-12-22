#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gene-level Fisher's exact tests for Louvain community labels."""

import numpy  # 1.26.4
import pandas  # 2.1.4
from scipy.stats import fisher_exact  # 1.11.4
from scipy.stats.contingency import odds_ratio
from statsmodels.stats import multitest  # 0.14.1


FISHER_COLUMNS = [
    "community",
    "criterion",
    "fisher_pvalue",
    "network_size_(M)",
    "tissue_genes_(n)",
    "community_genes_(N)",
    "intersection_(x)",
    "OR",
    "OR_low",
    "OR_high",
]


def gene_has_label(labels, value):
    """Return True if a gene's label list contains value."""
    return value in labels


def collect_unique_labels(label_lists):
    """Collect the distinct labels present on any gene."""
    unique_labels = set()
    for labels in label_lists:
        unique_labels.update(labels)
    return sorted(unique_labels)


def count_genes_with_label(label_lists, value):
    """Count genes whose label list contains value."""
    return sum(gene_has_label(labels, value) for labels in label_lists)


def fisher_greater_stats(x, n, N, M):
    """One-sided Fisher test and odds-ratio interval for a 2x2 gene table.

    Table layout:
        [[x, n - x],
         [N - x, M - (n + N) + x]]
    """
    if x == 0:
        return 1.0, 0.0, 0.0, 0.0

    table = numpy.array([[x, n - x], [N - x, M - (n + N) + x]])
    pvalue = fisher_exact(table, alternative="greater").pvalue
    odds = odds_ratio(table)
    ci_low, ci_high = odds.confidence_interval(confidence_level=0.9)
    return pvalue, odds.statistic, ci_low, ci_high


def run_gene_level_fisher(nodes_df, label_col):
    """Test each community for over-representation of each gene label.

    M is the number of genes in the network, N is the number of genes in the
    community, n is the number of genes with the label, and x is the number of
    community genes with the label. A gene with several labels is counted once
    in each corresponding test.
    """
    label_lists = nodes_df.loc[:, label_col].tolist()
    network_size = len(nodes_df)
    unique_labels = collect_unique_labels(label_lists)
    unique_communities = sorted(set(nodes_df.loc[:, "community"].tolist()))

    rows = []
    for community in unique_communities:
        community_df = nodes_df.loc[nodes_df.loc[:, "community"] == community, :]
        community_labels = community_df.loc[:, label_col].tolist()
        community_size = len(community_df)

        for value in unique_labels:
            n_label_genes = count_genes_with_label(label_lists, value)
            n_overlap = count_genes_with_label(community_labels, value)
            pvalue, odds, ci_low, ci_high = fisher_greater_stats(
                n_overlap, n_label_genes, community_size, network_size
            )
            rows.append(
                [
                    community,
                    value,
                    pvalue,
                    network_size,
                    n_label_genes,
                    community_size,
                    n_overlap,
                    odds,
                    ci_low,
                    ci_high,
                ]
            )

    fisher_stats_df = pandas.DataFrame(rows, columns=FISHER_COLUMNS)
    adjusted = multitest.multipletests(
        fisher_stats_df.loc[:, "fisher_pvalue"].tolist(), method="fdr_bh"
    )
    fisher_stats_df.loc[:, "fdr"] = adjusted[1]
    return fisher_stats_df


def select_significant_fisher_results(fisher_stats_df):
    """Keep community-label tests in the lowest p-value decile with OR and overlap filters."""
    pvalue_threshold = numpy.percentile(fisher_stats_df.loc[:, "fisher_pvalue"], 10)
    significant_df = fisher_stats_df.loc[
        fisher_stats_df.loc[:, "intersection_(x)"] >= 4, :
    ]
    significant_df = significant_df.sort_values(by="fisher_pvalue", ascending=True)
    significant_df = significant_df.loc[
        (significant_df.loc[:, "fisher_pvalue"] < pvalue_threshold)
        & (significant_df.loc[:, "OR"] >= 2),
        :,
    ]
    return significant_df.reset_index(drop=True)
