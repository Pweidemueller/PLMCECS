#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import itertools
import os
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import networkx  # 3.6.1
import numpy  # 1.26.4
import pandas  # 2.1.4

from plotting_functions import (
    colorblindfr,
    colors_palette,
    set_plot_fontsizes,
    setup_matplotlib,
)

sys.path.insert(0, "data/community_enrichment")
from enrichment_analysis import load_msigdb, test_enrichment

GO_BP_GMT_FILE = "data/community_enrichment/c5.go.bp.v2025.1.Hs.symbols.gmt.txt"
BACKGROUND_GENES_FILE = "data/results/gene_annotation_core_never_context.csv"
PVAL_ADJ_THRESHOLD = 0.1

# term-similarity network: keep GO terms that are specific enough to be
# informative but not so small that a couple of shared genes make two
# unrelated terms look connected
TERM_SIZE_MIN = 500
TERM_SIZE_MAX = 1500
JACCARD_THRESHOLD = 0.15
TERM_NETWORK_PALETTE = (
    colorblindfr["main"]
    + colorblindfr["additional"]
    + ["#882255", "#44AA99", "#DDCC77"]
)
TERM_NODE_SIZE = 60

GENE_NETWORK_MATRIX = (
    "selected_mapk_cdgs/louvain_clustering/matrices/selected_cdgs_GIC.tsv"
)
GENE_NETWORK_EDGE_THRESHOLD = 2500
GENE_NODE_SIZE = 40

# NOTE: hand-written summaries of each gene-overlap cluster in the term-similarity
# network (Figure 3), keyed by the cluster's representative term (lowest adjusted
# p-value in that cluster). These were written by reading the actual term members
# of each cluster produced from the current enrichment results (assumes the input
# data/communities are final). If the upstream data, the significance/size
# filters, or JACCARD_THRESHOLD change, the clusters can change membership or a
# new representative term can appear -- in that case a cluster's representative
# term may not be a key in this dict any more, so re-inspect the clusters (e.g.
# print set_name members per cluster) and update this mapping by hand.
CLUSTER_DESCRIPTIONS = {
    "GOBP_REGULATION_OF_PROGRAMMED_CELL_DEATH": "Regulation of cell death, growth and developmental signaling",
    "GOBP_NEGATIVE_REGULATION_OF_SIGNALING": "Regulation of signal transduction and protein homeostasis",
    "GOBP_CELLULAR_RESPONSE_TO_OXYGEN_CONTAINING_COMPOUND": "Cellular response to hormones and small-molecule stimuli",
    "GOBP_REGULATION_OF_RESPONSE_TO_STRESS": "Regulation of immune and defense responses",
    "GOBP_CELL_DIVISION": "Cell division and mitotic cytoskeletal organization",
    "GOBP_CELL_CYCLE_PHASE_TRANSITION": "Cell cycle progression and DNA damage repair",
    "GOBP_ORGANOPHOSPHATE_METABOLIC_PROCESS": "Small-molecule and lipid metabolism",
    "GOBP_POSITIVE_REGULATION_OF_TRANSCRIPTION_BY_RNA_POLYMERASE_II": "Transcriptional regulation and chromatin remodeling",
    "GOBP_MODIFICATION_DEPENDENT_MACROMOLECULE_CATABOLIC_PROCESS": "Protein degradation via the ubiquitin-proteasome pathway",
    "GOBP_INTRACELLULAR_TRANSPORT": "Intracellular protein transport and membrane organization",
    "GOBP_RNA_PROCESSING": "RNA processing and translation",
    "GOBP_REGULATION_OF_HORMONE_LEVELS": "Regulation of hormone levels",
}


def save_figure(fig, output_dir, basename):
    fig.savefig(output_dir + basename + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(output_dir + basename + ".pdf", bbox_inches="tight")


def run_go_bp_enrichment(
    community_genes, gene_sets, set_id_to_name, background_genes, community
):
    cat_to_genes = {f"selected_cdgs_community_{community}": set(community_genes)}
    results_df = test_enrichment(
        cat_to_genes, gene_sets, set_id_to_name, background_genes
    )
    return results_df


def clean_term_label(set_name):
    return set_name.replace("GOBP_", "").replace("_", " ").lower()


def build_term_similarity_graph(terms_df):
    """Nodes are significant GO BP terms, edges connect terms whose
    community-specific overlap genes (genes_cat_set) are similar (Jaccard).
    Louvain clustering on this graph then groups redundant/overlapping terms
    into thematic clusters, instead of just picking the top-X terms."""
    graph = networkx.Graph()
    graph.add_nodes_from(terms_df.index)
    for i, j in itertools.combinations(terms_df.index, 2):
        genes_i = terms_df.loc[i, "gene_set"]
        genes_j = terms_df.loc[j, "gene_set"]
        jaccard = len(genes_i & genes_j) / len(genes_i | genes_j)
        if jaccard > JACCARD_THRESHOLD:
            graph.add_edge(i, j, weight=jaccard)

    clusters = networkx.community.louvain_communities(graph, weight="weight", seed=1234)
    return graph, clusters


def plot_gene_network(nodes_df, matrix_file, community_palette, output_dir):
    """Plot the gene-level semantic network, coloring nodes by Louvain community."""
    setup_matplotlib()

    matrix = pandas.read_csv(matrix_file, sep="\t", index_col=0)
    genes = nodes_df["name"].tolist()
    gene_to_community = dict(zip(nodes_df["name"], nodes_df["community"]))

    sub = matrix.loc[genes, genes]

    graph = networkx.Graph()
    graph.add_nodes_from(genes)
    for i, gi in enumerate(genes):
        for gj in genes[i + 1 :]:
            w = sub.loc[gi, gj]
            if w >= GENE_NETWORK_EDGE_THRESHOLD:
                graph.add_edge(gi, gj, weight=w)

    isolated = [n for n in graph.nodes() if graph.degree(n) == 0]
    graph.remove_nodes_from(isolated)

    communities_present = sorted(set(gene_to_community[n] for n in graph.nodes()))
    node_colors = [community_palette[gene_to_community[n]] for n in graph.nodes()]

    pos = networkx.spring_layout(graph, weight="weight", seed=1234, k=0.4)

    fig, ax = plt.subplots(figsize=(11, 9))

    networkx.draw_networkx_edges(
        graph, pos, ax=ax, width=0.5, edge_color="lightgrey", alpha=0.4
    )
    networkx.draw_networkx_nodes(
        graph,
        pos,
        ax=ax,
        node_color=node_colors,
        node_size=GENE_NODE_SIZE,
        edgecolors="white",
        linewidths=0.3,
    )

    legend_handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=community_palette[c],
            markersize=8,
            label=f"C{c}",
        )
        for c in communities_present
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper left",
        bbox_to_anchor=(1.0, 1.0),
        fontsize=8,
        frameon=False,
        title="Community",
    )
    ax.axis("off")
    fig.tight_layout()

    basename = "gene_semantic_network"
    save_figure(fig, output_dir, basename)
    plt.close(fig)

    edge_data = pandas.DataFrame(
        [(u, v, graph[u][v]["weight"]) for u, v in graph.edges()],
        columns=["gene_1", "gene_2", "weight"],
    )
    edge_data.to_csv(output_dir + basename + "_edges_data.csv", index=False)

    node_data = pandas.DataFrame(
        [
            {
                "gene": n,
                "community": gene_to_community[n],
                "x": pos[n][0],
                "y": pos[n][1],
            }
            for n in graph.nodes()
        ]
    )
    node_data.to_csv(output_dir + basename + "_nodes_data.csv", index=False)

    print(
        f"Gene network: {graph.number_of_nodes()} nodes, "
        f"{graph.number_of_edges()} edges "
        f"(threshold >= {GENE_NETWORK_EDGE_THRESHOLD}), "
        f"{len(isolated)} isolated nodes removed"
    )


if __name__ == "__main__":

    setup_matplotlib()

    parser = argparse.ArgumentParser()
    parser.add_argument("--output_dir", default="results/selected_mapk_cdgs/plots/")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    input_dir = "selected_mapk_cdgs/louvain_clustering/enrichments_for_cdgs/"
    fisher_results_file = (
        "results/selected_mapk_cdgs/louvain_clustering/enrichments_for_cdgs/"
        "fisher_exact_results_GIC.tsv"
    )
    enrichment_out_dir = (
        "results/selected_mapk_cdgs/louvain_clustering/enrichments_for_cdgs/"
    )
    os.makedirs(enrichment_out_dir, exist_ok=True)
    bar_color = colors_palette[3]
    heatmap_cmap = LinearSegmentedColormap.from_list(
        "cdg_enrichment", ["white", colors_palette[3]]
    )

    ###########################################################################
    # Figure 1: gene-level and community-level cancer-driver counts
    ###########################################################################
    nodes_df = pandas.read_csv(
        input_dir + "network_data_frames_GIC/selected_cdgs.tsv", sep="\t", index_col=0
    )
    cdgs_col = "cdgs" if "cdgs" in nodes_df.columns else "criterion"
    nodes_df.loc[:, "cdgs_list"] = nodes_df.loc[:, cdgs_col].apply(
        lambda x: x.split(";")
    )

    n_possible_cdgs = len(set(cdg for l in nodes_df.loc[:, "cdgs_list"] for cdg in l))
    full_range = pandas.RangeIndex(1, n_possible_cdgs + 1)

    # number of cancer drivers associated with each gene
    n_cdgs_per_gene = nodes_df.loc[:, "cdgs_list"].apply(len)
    genes_per_n_cdgs = (
        n_cdgs_per_gene.value_counts().reindex(full_range, fill_value=0).sort_index()
    )

    # number of distinct cancer drivers present in each community
    community_cdgs = nodes_df.groupby("community")["cdgs_list"].agg(
        lambda lists: set(cdg for l in lists for cdg in l)
    )
    n_cdgs_per_community = community_cdgs.apply(len)
    communities_per_n_cdgs = (
        n_cdgs_per_community.value_counts()
        .reindex(full_range, fill_value=0)
        .sort_index()
    )

    fig, axes = plt.subplots(1, 2, figsize=(3.5, 2.5))

    ax = axes[0]
    ax.bar(genes_per_n_cdgs.index.astype(str), genes_per_n_cdgs.values, color=bar_color)
    set_plot_fontsizes(
        ax,
        x_label="Number of cancer\ndrivers/gene",
        y_label="Number of genes",
        title=None,
    )

    ax = axes[1]
    ax.bar(
        communities_per_n_cdgs.index.astype(str),
        communities_per_n_cdgs.values,
        color=bar_color,
    )
    set_plot_fontsizes(
        ax,
        x_label="Number of cancer\ndrivers/community",
        y_label="Number of communities",
        title=None,
    )

    fig.tight_layout()
    basename = "gene_and_community_cdg_counts"
    save_figure(fig, args.output_dir, basename)
    plt.close(fig)

    source_data = pandas.DataFrame(
        {
            "n_cdgs": full_range,
            "n_genes": genes_per_n_cdgs.values,
            "n_communities": communities_per_n_cdgs.values,
        }
    )
    source_data.to_csv(args.output_dir + basename + "_data.csv", index=False)

    ###########################################################################
    # Figure 2: heatmap of community x cancer-driver enrichment
    ###########################################################################
    fisher_df = pandas.read_csv(fisher_results_file, sep="\t", index_col=0)
    fisher_df.loc[:, "neg_log10_pvalue"] = -numpy.log10(
        fisher_df.loc[:, "fisher_pvalue"]
    )

    fisher_cdgs_col = "cdgs" if "cdgs" in fisher_df.columns else "criterion"
    heatmap_df = fisher_df.pivot(
        index="community", columns=fisher_cdgs_col, values="neg_log10_pvalue"
    )
    heatmap_df = heatmap_df.sort_index(axis=0).sort_index(axis=1)

    community_sizes = nodes_df.groupby("community").size()
    y_labels = [f"C{c}\n(n={community_sizes[c]})" for c in heatmap_df.index]
    y_labels_flat = [f"C{c} (n={community_sizes[c]})" for c in heatmap_df.index]

    fig, ax = plt.subplots(figsize=(4, 6))
    im = ax.imshow(heatmap_df.values, aspect="auto", cmap=heatmap_cmap, vmin=0)

    ax.set_xticks(range(len(heatmap_df.columns)))
    ax.set_xticklabels(heatmap_df.columns)
    ax.set_yticks(range(len(heatmap_df.index)))
    ax.set_yticklabels(y_labels)
    set_plot_fontsizes(
        ax,
        x_label="MAPK cancer driver",
        y_label="Community",
        title=None,
        remove_spines=False,
    )

    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("-log10(fisher p-value)")

    fig.tight_layout()
    basename = "community_cdg_enrichment_heatmap"
    save_figure(fig, args.output_dir, basename)
    plt.close(fig)

    source_data = heatmap_df.copy()
    source_data.index = y_labels_flat
    source_data.index.name = "community"
    source_data.to_csv(args.output_dir + basename + "_data.csv")

    ###########################################################################
    # GO Biological Process enrichment for each community
    ###########################################################################
    background_genes = set(
        pandas.read_csv(BACKGROUND_GENES_FILE)["Gene"].drop_duplicates().tolist()
    )
    gene_sets = load_msigdb(GO_BP_GMT_FILE)
    gene_sets = {name: genes & background_genes for name, genes in gene_sets.items()}
    gene_sets = {name: genes for name, genes in gene_sets.items() if genes}
    set_id_to_name = {name: name for name in gene_sets}

    communities = sorted(nodes_df.loc[:, "community"].unique())
    all_significant_dfs = []
    for community in communities:
        community_genes = nodes_df.loc[nodes_df.community == community, "name"].tolist()

        go_bp_enrichment_df = run_go_bp_enrichment(
            community_genes, gene_sets, set_id_to_name, background_genes, community
        )
        basename = f"selected_cdgs_C{community}_go_bp_enrichment"
        go_bp_enrichment_df.to_csv(
            enrichment_out_dir + basename + "_full.tsv", sep="\t", index=False
        )

        significant_go_bp_df = go_bp_enrichment_df.loc[
            go_bp_enrichment_df["p_value_adjusted"] < PVAL_ADJ_THRESHOLD
        ]
        significant_go_bp_df.to_csv(
            enrichment_out_dir + basename + ".tsv", sep="\t", index=False
        )
        if len(significant_go_bp_df) > 0:
            significant_go_bp_df = significant_go_bp_df.copy()
            significant_go_bp_df.loc[:, "community"] = community
            all_significant_dfs.append(significant_go_bp_df)

        print(
            f"Community {community}: {len(significant_go_bp_df)} GO BP terms with adjusted p-value < {PVAL_ADJ_THRESHOLD}"
        )

    ###########################################################################
    # Figure 3: GO BP term-similarity network, colored by community
    ###########################################################################
    terms_df = pandas.concat(all_significant_dfs, axis=0)
    terms_df.loc[:, "set_size"] = (
        terms_df.loc[:, "nb_genes_cat_set"] + terms_df.loc[:, "nb_genes_NOTcat_set"]
    )
    terms_df = terms_df.loc[
        (terms_df.loc[:, "set_size"] > TERM_SIZE_MIN)
        & (terms_df.loc[:, "set_size"] < TERM_SIZE_MAX),
        :,
    ]
    terms_df = terms_df.reset_index(drop=True)
    terms_df.loc[:, "gene_set"] = terms_df.loc[:, "genes_cat_set"].apply(
        lambda x: set(x.split(";"))
    )
    terms_df.loc[:, "neg_log10_padj"] = -numpy.log10(
        terms_df.loc[:, "p_value_adjusted"].clip(lower=1e-300)
    )

    graph, clusters = build_term_similarity_graph(terms_df)
    representative_ids = [
        terms_df.loc[list(cluster), "p_value_adjusted"].idxmin() for cluster in clusters
    ]

    communities_with_terms = sorted(terms_df.loc[:, "community"].unique())
    community_colors = {
        c: TERM_NETWORK_PALETTE[i % len(TERM_NETWORK_PALETTE)]
        for i, c in enumerate(communities_with_terms)
    }
    node_colors = [
        community_colors[terms_df.loc[n, "community"]] for n in graph.nodes()
    ]

    pos = networkx.spring_layout(graph, weight="weight", seed=1234, k=0.3)

    fig, ax = plt.subplots(figsize=(11, 9))
    edge_weights = [graph[u][v]["weight"] for u, v in graph.edges()]
    networkx.draw_networkx_edges(
        graph, pos, ax=ax, width=edge_weights, edge_color="lightgrey"
    )
    networkx.draw_networkx_nodes(
        graph, pos, ax=ax, node_color=node_colors, node_size=TERM_NODE_SIZE
    )

    legend_handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=community_colors[c],
            markersize=8,
            label=f"C{c}",
        )
        for c in communities_with_terms
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper left",
        bbox_to_anchor=(1.0, 1.0),
        fontsize=8,
        frameon=False,
        title="Community",
    )

    ax.axis("off")

    fig.tight_layout()
    basename = "community_go_bp_term_network"
    save_figure(fig, args.output_dir, basename)
    plt.close(fig)

    node_to_cluster_id = {n: ci for ci, cluster in enumerate(clusters) for n in cluster}
    cluster_id_to_description = {
        ci: CLUSTER_DESCRIPTIONS.get(
            terms_df.loc[rep, "set_name"],
            clean_term_label(terms_df.loc[rep, "set_name"]),
        )
        for ci, rep in enumerate(representative_ids)
    }

    nodes_data = terms_df.loc[
        :,
        [
            "community",
            "gene_category",
            "set_name",
            "set_size",
            "p_value_adjusted",
            "neg_log10_padj",
        ],
    ].copy()
    nodes_data.loc[:, "is_cluster_representative"] = nodes_data.index.isin(
        representative_ids
    )
    nodes_data.loc[:, "cluster_id"] = [node_to_cluster_id[n] for n in nodes_data.index]
    nodes_data.loc[:, "cluster_description"] = nodes_data.loc[:, "cluster_id"].map(
        cluster_id_to_description
    )
    nodes_data.loc[:, "x"] = [pos[n][0] for n in nodes_data.index]
    nodes_data.loc[:, "y"] = [pos[n][1] for n in nodes_data.index]
    nodes_data.to_csv(args.output_dir + basename + "_nodes_data.csv", index=False)

    edges_data = pandas.DataFrame(
        [(u, v, graph[u][v]["weight"]) for u, v in graph.edges()],
        columns=["node_1", "node_2", "jaccard_similarity"],
    )
    edges_data.to_csv(args.output_dir + basename + "_edges_data.csv", index=False)

    ###########################################################################
    # Figure 4: gene-level semantic network colored by community
    ###########################################################################
    all_communities = sorted(nodes_df["community"].unique())
    community_palette = {
        c: TERM_NETWORK_PALETTE[i % len(TERM_NETWORK_PALETTE)]
        for i, c in enumerate(all_communities)
    }
    plot_gene_network(nodes_df, GENE_NETWORK_MATRIX, community_palette, args.output_dir)
