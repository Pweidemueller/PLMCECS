#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""GO Biological Process enrichment for Louvain communities of each
increased-setting cancer-driver network.

Benjamini-Hochberg correction is applied once per cancer-driver network,
across every community-by-term test in that network.
"""

import argparse
import os
import sys

import pandas

sys.path.insert(0, "data/community_enrichment")
from enrichment_analysis import load_msigdb, test_enrichment

GO_BP_GMT_FILE = "data/community_enrichment/c5.go.bp.v2025.1.Hs.symbols.gmt.txt"
BACKGROUND_GENES_FILE = "data/results/gene_annotation_core_never_context.csv"
DEFAULT_INPUT_DIR = (
    "increased/louvain_clustering/enrichments/network_data_frames_GIC"
)
DEFAULT_OUTPUT_DIR = "results/increased/louvain_clustering/enrichment_gobp"
PVAL_ADJ_THRESHOLD = 0.1


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Test each Louvain community of each increased-setting cancer-driver "
            "network for GO Biological Process enrichment."
        )
    )
    parser.add_argument("--input_dir", default=DEFAULT_INPUT_DIR)
    parser.add_argument("--output_dir", default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def load_background_genes():
    return set(
        pandas.read_csv(BACKGROUND_GENES_FILE)["Gene"].drop_duplicates().tolist()
    )


def load_go_bp_gene_sets(background_genes):
    gene_sets = load_msigdb(GO_BP_GMT_FILE)
    gene_sets = {name: genes & background_genes for name, genes in gene_sets.items()}
    gene_sets = {name: genes for name, genes in gene_sets.items() if genes}
    set_id_to_name = {name: name for name in gene_sets}
    return gene_sets, set_id_to_name


def community_categories(nodes_df, cdg):
    """Map each Louvain community to its genes.

    Category labels follow the STK11 table style
    (`{cancer driver}_community_{community id}`) so each output row names
    the community it belongs to.
    """
    cat_to_genes = {}
    for community in sorted(nodes_df["community"].unique()):
        genes = nodes_df.loc[nodes_df["community"] == community, "name"]
        cat_to_genes[f"{cdg}_community_{community}"] = set(genes)
    return cat_to_genes


def run_go_bp_enrichment(cat_to_genes, gene_sets, set_id_to_name, background_genes):
    """Fisher's exact test of every community in one cancer-driver network.

    All communities are passed in a single call so the Benjamini-Hochberg
    adjustment inside test_enrichment covers this network only.
    """
    results_df = test_enrichment(
        cat_to_genes, gene_sets, set_id_to_name, background_genes
    )
    return results_df


def significant_associations(enrichment_df):
    return enrichment_df.loc[
        enrichment_df["p_value_adjusted"] < PVAL_ADJ_THRESHOLD
    ].copy()


def cancer_driver_network_files(input_dir):
    return sorted(
        os.path.join(input_dir, name)
        for name in os.listdir(input_dir)
        if name.endswith(".tsv")
    )


def enrich_cancer_driver(network_file, gene_sets, set_id_to_name, background_genes):
    cdg = os.path.splitext(os.path.basename(network_file))[0]
    nodes_df = pandas.read_csv(network_file, sep="\t", index_col=0)
    cat_to_genes = community_categories(nodes_df, cdg)
    enrichment_df = run_go_bp_enrichment(
        cat_to_genes, gene_sets, set_id_to_name, background_genes
    )
    return cdg, significant_associations(enrichment_df)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    background_genes = load_background_genes()
    gene_sets, set_id_to_name = load_go_bp_gene_sets(background_genes)

    network_files = cancer_driver_network_files(args.input_dir)
    for network_file in network_files:
        cdg, significant_df = enrich_cancer_driver(
            network_file, gene_sets, set_id_to_name, background_genes
        )
        out_file = os.path.join(args.output_dir, f"{cdg}.tsv")
        significant_df.to_csv(out_file, sep="\t", index=False)
        print(
            f"{cdg}: {len(significant_df)} community-GO BP associations "
            f"with adjusted p-value < {PVAL_ADJ_THRESHOLD}"
        )


if __name__ == "__main__":
    main()
