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
            "Gene-level tissue or essentiality-type enrichment of Louvain "
            "communities in the combined cancer-driver networks."
        )
    )
    parser.add_argument(
        "--criterion",
        required=True,
        choices=["tissue", "type"],
        help="Gene label set to test.",
    )
    parser.add_argument(
        "--output_dir",
        default=None,
        help=(
            "Directory for Fisher tables and node tables. Defaults to "
            "results/combined_networks/louvain_clustering/enrichments_for_<criterion>s/."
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


def load_networks(input_dir):
    network_dir = input_dir + "cdg_networks_with_semantics/"
    networks = {}
    for filename in os.listdir(network_dir):
        network = igraph.Graph.Read_Pickle(network_dir + filename)
        cdg = filename.split(".")[0]
        networks[cdg] = network
    return networks


if __name__ == "__main__":

    ###########################################################################
    # Enrichment analysis to identify either tissue-specific clusters or clusters
    # enriched in 'increased' or 'decreased' genes, in the derived clustering
    # structures of the cancer driver gene-specific networks. The analysis is
    # performed using a gene-level Fisher's exact test and the BH method for
    # correction.
    ###########################################################################

    args = parse_args()
    input_dir = "combined_networks/"
    criterion = args.criterion
    sem_sim_metric = "GIC"

    if criterion == "tissue":
        label_col = "tissues"
        default_output_dir = (
            "results/combined_networks/louvain_clustering/enrichments_for_tissues/"
        )
    else:
        label_col = "types"
        default_output_dir = (
            "results/combined_networks/louvain_clustering/enrichments_for_types/"
        )

    output_dir = args.output_dir if args.output_dir is not None else default_output_dir
    if not output_dir.endswith("/"):
        output_dir = output_dir + "/"

    selected_communities = load_selected_communities(input_dir, sem_sim_metric)
    networks = load_networks(input_dir)

    node_table_dir = output_dir + "network_data_frames_" + sem_sim_metric + "/"
    os.makedirs(node_table_dir, exist_ok=True)

    all_fisher_stats_dfs = []
    for cdg in networks.keys():
        network = networks[cdg]
        nodes_df = network.get_vertex_dataframe()
        nodes_df.loc[:, "community"] = selected_communities[cdg]

        fisher_stats_df = run_gene_level_fisher(nodes_df, label_col)
        fisher_stats_df.loc[:, "cdg"] = cdg
        all_fisher_stats_dfs.append(fisher_stats_df)

        nodes_df.tissues = nodes_df.tissues.apply(lambda x: ";".join(x))
        nodes_df.to_csv(node_table_dir + cdg + ".tsv", sep="\t")

    fisher_stats_df = pandas.concat(all_fisher_stats_dfs, axis=0)
    fisher_stats_df.to_csv(
        output_dir + "fisher_exact_results_" + sem_sim_metric + ".tsv", sep="\t"
    )

    significant_fisher_stats_df = select_significant_fisher_results(fisher_stats_df)
    significant_fisher_stats_df.to_csv(
        output_dir + "significant_fisher_exact_results_" + sem_sim_metric + ".tsv",
        sep="\t",
    )
