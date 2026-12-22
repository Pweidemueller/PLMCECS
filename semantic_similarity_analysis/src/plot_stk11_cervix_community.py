#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys

import networkx
import pandas
from matplotlib import pyplot as plt

from plotting_functions import colors_palette, save_plot, setup_matplotlib

sys.path.insert(0, "data/community_enrichment")
from enrichment_analysis import test_enrichment

CDG = "STK11"
TISSUE = "Cervix"
COMMUNITY = 1

NETWORK_NODES_FILE = (
    f"increased/louvain_clustering/enrichments/"
    f"network_data_frames_GIC/{CDG}.tsv"
)
NETWORK_MATRIX_FILE = f"increased/louvain_clustering/matrices/{CDG}_GIC.tsv"

INTERPRO_FAMILIES_FILE = "data/community_enrichment/interpro_toplevel_families.tsv"
UNIPROT_INTERPRO_FILE = "data/community_enrichment/uniprot_human_interpro_swissprot.tsv"
BACKGROUND_GENES_FILE = "data/results/gene_annotation_core_never_context.csv"

OUT_DIR = "results/increased/louvain_clustering/enrichments"
PLOTS_DIR = "results/increased/plots"
NETWORK_PLOT_NAME = f"{CDG}_{TISSUE}_community_network"
ENRICHMENT_TABLE_OUT = f"{OUT_DIR}/{CDG}_{TISSUE}_community_interpro_enrichment.tsv"
FULL_ENRICHMENT_TABLE_OUT = (
    f"{OUT_DIR}/{CDG}_{TISSUE}_community_interpro_enrichment_full.tsv"
)

PVAL_ADJ_THRESHOLD = 0.1

COMPLEX_COLORS = {
    "Complex I (NADH dehydrogenase)": colors_palette[0],
    "Complex III (cytochrome bc1)": colors_palette[2],
    "V-ATPase (vacuolar, not oxidative phosphorylation)": colors_palette[4],
    "Not electron transport chain": "lightgrey",
}


def get_community_genes():
    nodes_df = pandas.read_csv(NETWORK_NODES_FILE, sep="\t", index_col=0)
    community_df = nodes_df.loc[nodes_df["community"] == COMMUNITY]
    return community_df["name"].tolist()


def get_background_genes():
    return pandas.read_csv(BACKGROUND_GENES_FILE)["Gene"].drop_duplicates().tolist()


def get_gene_to_family_names(genes):
    """Map each gene to the names of its ENTRY_TYPE=='Family' InterPro entries."""
    uniprot_df = pandas.read_csv(UNIPROT_INTERPRO_FILE, sep="\t")
    families_df = pandas.read_csv(INTERPRO_FAMILIES_FILE, sep="\t")
    families_df = families_df[families_df["ENTRY_TYPE"] == "Family"]
    family_id_to_name = dict(zip(families_df["ENTRY_AC"], families_df["ENTRY_NAME"]))

    genes = set(genes)
    gene_to_names = {gene: [] for gene in genes}
    for _, row in uniprot_df.iterrows():
        if pandas.isna(row["Gene Names"]) or pandas.isna(row["InterPro"]):
            continue
        ids = [i.strip() for i in str(row["InterPro"]).split(";") if i.strip()]
        names = [family_id_to_name[i] for i in ids if i in family_id_to_name]
        for gene in str(row["Gene Names"]).split():
            if gene in genes:
                gene_to_names[gene].extend(names)
    return gene_to_names


def classify_electron_transport_chain_complex(gene, family_names):
    """Classify a gene into an oxidative-phosphorylation complex using its InterPro
    Family-type entry names, falling back to HGNC gene-symbol prefix conventions
    when a gene has no Family-type InterPro entry (e.g. NDUFV2)."""
    text = " ".join(family_names).lower()

    if (
        "nadh dehydrogenase" in text
        or "nadh-ubiquinone" in text
        or "nad(p)h-quinone" in text
    ):
        return "Complex I (NADH dehydrogenase)"
    if (
        "cytochrome b-c1" in text
        or "cytochrome c1" in text
        or "ubiquinol-cytochrome" in text
    ):
        return "Complex III (cytochrome bc1)"
    if "cytochrome c oxidase" in text:
        return "Complex IV (cytochrome c oxidase)"
    if "atp synthase" in text:
        return "Complex V (ATP synthase)"
    if "atpase, v" in text or gene.startswith("ATP6V"):
        return "V-ATPase (vacuolar, not oxidative phosphorylation)"

    if gene.startswith("NDUF"):
        return "Complex I (NADH dehydrogenase)"
    if gene.startswith("SDH"):
        return "Complex II (succinate dehydrogenase)"
    if gene.startswith("UQCR") or gene == "CYTB":
        return "Complex III (cytochrome bc1)"
    if gene.startswith("COX") or gene.startswith("MT-CO"):
        return "Complex IV (cytochrome c oxidase)"
    if gene.startswith("ATP5"):
        return "Complex V (ATP synthase)"

    return "Not electron transport chain"


def plot_community_network(genes, matrix):
    setup_matplotlib()

    gene_to_family_names = get_gene_to_family_names(genes)
    gene_to_complex = {
        gene: classify_electron_transport_chain_complex(
            gene, gene_to_family_names[gene]
        )
        for gene in genes
    }
    node_colors = [
        COMPLEX_COLORS.get(gene_to_complex[gene], "lightgrey") for gene in genes
    ]

    sub_matrix = matrix.loc[genes, genes]

    graph = networkx.Graph()
    graph.add_nodes_from(genes)
    edge_rows = []
    for i, gene_i in enumerate(genes):
        for gene_j in genes[i + 1 :]:
            weight = sub_matrix.loc[gene_i, gene_j]
            if weight > 0:
                graph.add_edge(gene_i, gene_j, weight=weight)
                edge_rows.append(
                    {
                        "gene_1": gene_i,
                        "gene_2": gene_j,
                        "weight": weight,
                        "gene_1_complex": gene_to_complex[gene_i],
                        "gene_2_complex": gene_to_complex[gene_j],
                    }
                )
    data = pandas.DataFrame(edge_rows)

    weights = [graph[u][v]["weight"] for u, v in graph.edges()]
    max_weight = max(weights)
    edge_widths = [0.3 + 1.0 * (w / max_weight) for w in weights]

    pos = networkx.circular_layout(graph)

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    networkx.draw_networkx_edges(
        graph, pos, ax=ax, width=edge_widths, edge_color="grey", alpha=0.6
    )
    networkx.draw_networkx_nodes(
        graph, pos, ax=ax, node_color=node_colors, node_size=500
    )
    networkx.draw_networkx_labels(graph, pos, ax=ax, font_size=8)

    legend_handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=color,
            markersize=10,
            label=label,
        )
        for label, color in COMPLEX_COLORS.items()
        if label in gene_to_complex.values()
        if label != "Not electron transport chain"
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.0),
        fontsize=8,
        frameon=False,
    )

    # ax.set_title(f"{CDG}-{TISSUE} community")
    ax.axis("off")

    plt.tight_layout()
    return fig, data


def build_gene_to_interpro(uniprot_df, background_genes):
    gene_to_interpro = {}
    for _, row in uniprot_df.iterrows():
        if pandas.isna(row["Gene Names"]) or pandas.isna(row["InterPro"]):
            continue
        ids = [i.strip() for i in str(row["InterPro"]).split(";") if i.strip()]
        for gene in str(row["Gene Names"]).split():
            if gene not in background_genes:
                continue
            gene_to_interpro.setdefault(gene, set()).update(ids)
    return gene_to_interpro


def run_interpro_enrichment(community_genes, background_genes):
    background_genes = set(background_genes)

    uniprot_df = pandas.read_csv(UNIPROT_INTERPRO_FILE, sep="\t")
    gene_to_interpro = build_gene_to_interpro(uniprot_df, background_genes)

    families_df = pandas.read_csv(INTERPRO_FAMILIES_FILE, sep="\t")
    families_df = families_df[families_df["ENTRY_TYPE"] == "Family"]
    family_ids = set(families_df["ENTRY_AC"])
    family_id_to_name = dict(zip(families_df["ENTRY_AC"], families_df["ENTRY_NAME"]))

    fam_to_genes = {}
    for gene in background_genes:
        for fam in gene_to_interpro.get(gene, set()) & family_ids:
            fam_to_genes.setdefault(fam, set()).add(gene)

    cat_to_genes = {f"{CDG}_{TISSUE}_community_{COMMUNITY}": set(community_genes)}

    results_df = test_enrichment(
        cat_to_genes, fam_to_genes, family_id_to_name, background_genes
    )
    return results_df


if __name__ == "__main__":

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(PLOTS_DIR, exist_ok=True)

    community_genes = get_community_genes()
    background_genes = get_background_genes()

    matrix = pandas.read_csv(NETWORK_MATRIX_FILE, sep="\t", index_col=0)
    fig, network_data = plot_community_network(community_genes, matrix)
    save_plot(fig, PLOTS_DIR, NETWORK_PLOT_NAME, data=network_data)
    plt.close(fig)

    enrichment_df = run_interpro_enrichment(community_genes, background_genes)
    enrichment_df.to_csv(FULL_ENRICHMENT_TABLE_OUT, sep="\t", index=False)

    significant_df = enrichment_df.loc[
        enrichment_df["p_value_adjusted"] < PVAL_ADJ_THRESHOLD
    ]
    significant_df.to_csv(ENRICHMENT_TABLE_OUT, sep="\t", index=False)

    print(
        f"{len(significant_df)} InterPro families with adjusted p-value < {PVAL_ADJ_THRESHOLD}"
    )
    print(significant_df)
