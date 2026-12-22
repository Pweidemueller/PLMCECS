#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import json  # 2.0.9
import os
import sys

import igraph  # 0.11.4
import pandas  # 2.1.4

sys.path.insert(0, os.path.dirname(__file__))
from gene_level_enrichment import (
    run_gene_level_fisher,
    select_significant_fisher_results,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Gene-level tissue or cancer-driver enrichment of Louvain "
            "communities in the combined MAPK-driver network."
        )
    )
    parser.add_argument(
        "--criterion",
        required=True,
        choices=["tissue", "cdg"],
        help="Gene label set to test.",
    )
    parser.add_argument(
        "--output_dir",
        default=None,
        help=(
            "Directory for Fisher tables and node tables. Defaults to "
            "results/selected_mapk_cdgs/louvain_clustering/enrichments_for_<criterion>s/."
        ),
    )
    return parser.parse_args()


def load_selected_communities(input_dir, sem_sim_metric):
    clustering_results_df = pandas.read_csv(
        input_dir + "louvain_clustering/silhouette_scores.tsv",
        sep="\t",
        index_col=0,
    )

    max_sil_scores_dfs = []
    for cdg, cdg_df in clustering_results_df.groupby(by="cdg"):
        for metric, metric_df in cdg_df.groupby(by="metric"):
            score = metric_df.iloc[metric_df.sil_score.argmax(), :].sil_score
            n = metric_df.iloc[metric_df.sil_score.argmax(), :].n
            max_sil_scores_dfs.append([cdg, metric, score, n])
    max_sil_scores_df = pandas.DataFrame(
        max_sil_scores_dfs, columns=["cdg", "metric", "sil_score", "n"]
    )
    max_sil_scores_df = max_sil_scores_df.loc[
        max_sil_scores_df.metric == sem_sim_metric, :
    ]

    filename = input_dir + "louvain_clustering/global_labels_dict.json"
    with open(filename, "r") as fobj:
        communities = json.load(fobj)

    selected_communities = {}
    for cdg, cdg_dict in communities.items():
        n = str(
            max_sil_scores_df.loc[max_sil_scores_df.loc[:, "cdg"] == cdg, "n"].iloc[0]
        )
        selected_communities[cdg] = cdg_dict[sem_sim_metric][n]
    return selected_communities


if __name__ == "__main__":

    ###########################################################################
    # Enrichment analysis to identify either tissue-specific clusters or cancer
    # driver gene-specific clusters in the derived clustering structure of the
    # MAPK driver genes network. The analysis is performed using a gene-level
    # Fisher's exact test and the BH method for correction.
    ###########################################################################

    args = parse_args()
    input_dir = "selected_mapk_cdgs/"
    criterion = args.criterion
    sem_sim_metric = "GIC"
    cdg = "selected_cdgs"

    if criterion == "tissue":
        label_col = "tissues"
        default_output_dir = (
            "results/selected_mapk_cdgs/louvain_clustering/enrichments_for_tissues/"
        )
    else:
        label_col = "cdgs"
        default_output_dir = (
            "results/selected_mapk_cdgs/louvain_clustering/enrichments_for_cdgs/"
        )

    output_dir = args.output_dir if args.output_dir is not None else default_output_dir
    if not output_dir.endswith("/"):
        output_dir = output_dir + "/"

    selected_communities = load_selected_communities(input_dir, sem_sim_metric)
    network = igraph.Graph.Read_Pickle(
        input_dir + "cdg_networks_with_semantics/" + cdg + ".pkl"
    )

    node_table_dir = output_dir + "network_data_frames_" + sem_sim_metric + "/"
    os.makedirs(node_table_dir, exist_ok=True)

    nodes_df = network.get_vertex_dataframe()
    nodes_df.loc[:, "community"] = selected_communities[cdg]

    fisher_stats_df = run_gene_level_fisher(nodes_df, label_col)
    fisher_stats_df.loc[:, "cdg"] = cdg

    nodes_df.cdgs = nodes_df.cdgs.apply(lambda x: ";".join(x))
    nodes_df.to_csv(node_table_dir + cdg + ".tsv", sep="\t")

    fisher_stats_df.to_csv(
        output_dir + "fisher_exact_results_" + sem_sim_metric + ".tsv", sep="\t"
    )

    significant_fisher_stats_df = select_significant_fisher_results(fisher_stats_df)
    significant_fisher_stats_df.to_csv(
        output_dir + "significant_fisher_exact_results_" + sem_sim_metric + ".tsv",
        sep="\t",
    )
