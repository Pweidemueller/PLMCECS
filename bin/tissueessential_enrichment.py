#!/usr/bin/env python3
"""
Tissue Essential Enrichment Analysis

Performs gene set enrichment analysis for TFs across gene categories in assoctable table.
"""
import argparse
import pandas as pd
import matplotlib.pyplot as plt

from modules.basic_variables import (
    setup_matplotlib,
    set_plot_fontsizes,
    fontsizes,
)
from modules.data_wrangling_functions import get_tfs, shorten_tissues_Pacini
from modules.plotting_functions import (
    gene_category_color_map,
    plot_network,
    tissue_colors,
)
from modules.enrichment_analysis import test_enrichment

# Figure sizes (inches) aligned with fontsizes [12, 10, 8] in basic_variables
FIG_ENRICHMENT_BAR = (3.5, 1.5)
FIG_LINEAGE_TF_WIDTH = 3.5
FIG_LINEAGE_TF_ROW_INCH = 0.25


def plot_enrichment(
    results_df, x_label="Odds ratio", y_label="Gene category", save_as=None
):
    """Plot odds ratios for gene category enrichment among TFs."""
    setup_matplotlib()

    fig, ax = plt.subplots(figsize=FIG_ENRICHMENT_BAR)
    y_labels = results_df["gene_category"]
    colors = [
        (
            gene_category_color_map[cat]
            if cat in gene_category_color_map.keys()
            else "grey"
        )
        for cat in y_labels
    ]
    odds_ratios = results_df["odds_ratio"]
    ax.barh(y_labels, odds_ratios, color=colors)
    set_plot_fontsizes(ax, x_label=x_label, y_label=y_label)
    odds_max = odds_ratios.max()
    pad = (odds_max - odds_ratios.min()) * 0.1 if odds_max > 1 else 0.5
    text_xmax = odds_max + pad
    for i, (odds, pval) in enumerate(zip(odds_ratios, results_df["p_value"])):
        ax.text(
            odds + pad * 0.05,
            i,
            f"p={pval:.2e}",
            va="center",
            ha="left",
            fontsize=fontsizes[2],
        )
        text_xmax = max(text_xmax, odds + 1)
    ax.axvline(x=1, color="grey", lw=1)
    ax.set_yticks(range(len(y_labels)))
    ax.set_yticklabels([i.replace("_", " ") for i in y_labels])

    ax.set_xlim(left=0, right=text_xmax)

    fig.tight_layout()
    if save_as is not None:
        fig.savefig(save_as + ".png", dpi=300, bbox_inches="tight")
        fig.savefig(save_as + ".pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
        results_df.to_csv(save_as + "_data.csv", index=False)
    else:
        plt.show()


def test_TF_enrichment(all_genes, tfs):
    # Create gene category to genes mapping
    gene_categories = set(
        all_genes["gene_classification"].dropna().unique()
    ).difference({"not_tissue_essential"})
    cat_to_genes = {
        cat: set(all_genes[all_genes["gene_classification"] == cat]["Gene"])
        for cat in gene_categories
    }

    # Create TF to genes mapping
    tfs = set(tfs)
    tf_genes = set(all_genes[all_genes["Gene"].isin(tfs)]["Gene"])
    set_to_genes = {"TF": tf_genes}
    set_id_to_name = {"TF": "Transcription Factors"}

    results_df = test_enrichment(
        cat_to_genes, set_to_genes, set_id_to_name, set(all_genes["Gene"])
    )

    return results_df


def test_proteinfam_enrichment(all_genes, family_ids, family_id_to_name):
    # Build nested dictionary: gene_category -> InterPro family ID -> list of genes
    gene_categories = set(
        all_genes["gene_classification"].dropna().unique()
    ).difference({"not_tissue_essential"})
    cat_to_genes = {
        cat: set(all_genes[all_genes["gene_classification"] == cat]["Gene"])
        for cat in gene_categories
    }
    fam_to_genes = {
        fam: set(all_genes[all_genes["Family_IDs"].apply(lambda x: fam in x)]["Gene"])
        for fam in family_ids
    }
    background = set(all_genes["Gene"])

    results_df = test_enrichment(
        cat_to_genes, fam_to_genes, family_id_to_name, background
    )

    return results_df


def plot_lineage_specific_tfs_by_tissue(lineage_specific_tfs, save_as=None):
    """Plot a histogram of the number of lineage-specific TFs per tissue, colored by robustly unique genes.

    Parameters
    ----------
    lineage_specific_tfs : pandas.DataFrame
        DataFrame containing lineage-specific TFs with columns 'Gene', 'Tissues', and 'gene_classification'
    save_as : str, optional
        If provided, save the plot to this path (without extension).
        Both .png and .pdf will be saved.

    Returns
    -------
    matplotlib.figure.Figure
        The generated figure
    """
    setup_matplotlib()

    tissue_counts = (
        lineage_specific_tfs["context"].value_counts().sort_values(ascending=True)
    )

    tissues = tissue_counts.index.tolist()

    robust_counts = []

    for tissue in tissues:
        tissue_genes = lineage_specific_tfs[lineage_specific_tfs["context"] == tissue]
        robust_count = (tissue_genes["gene_classification"] == "robustly_unique").sum()
        robust_counts.append(robust_count)

    fig, ax = plt.subplots(
        figsize=(FIG_LINEAGE_TF_WIDTH, max(2.4, len(tissues) * FIG_LINEAGE_TF_ROW_INCH))
    )

    tissue_labels = [shorten_tissues_Pacini[tissue] for tissue in tissues]

    ax.barh(
        tissue_labels, robust_counts, color=gene_category_color_map["robustly_unique"]
    )

    set_plot_fontsizes(ax, x_label="Number of lineage-specific TFs")

    plt.tight_layout()

    if save_as is not None:
        fig.savefig(f"{save_as}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{save_as}.pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
        plot_data = pd.DataFrame(
            {"tissue": tissue_labels, "n_lineage_specific_TFs": robust_counts}
        )
        plot_data.to_csv(f"{save_as}_data.csv", index=False)
    else:
        plt.show()

    return fig


def main():
    parser = argparse.ArgumentParser(description="Tissue Essential Enrichment Analysis")
    parser.add_argument(
        "--assoctable", required=True, help="Path to assoctable table (CSV)"
    )
    parser.add_argument(
        "--all_genes", required=True, help="Path to all genes table (CSV)"
    )
    parser.add_argument("--tfs", required=True, help="Path to TFs table (CSV)")
    parser.add_argument(
        "--interpro_families",
        required=True,
        help="Path to InterPro families table (CSV)",
    )
    parser.add_argument(
        "--uniprot_interpro",
        required=True,
        help="Path to UniProt human InterPro Swissprot table (CSV)",
    )
    parser.add_argument("--output_dir", default=".", help="Output directory")
    parser.add_argument(
        "--small_fam_thr",
        default=5,
        type=int,
        help="Number of genes in InterPro family to be considered small",
    )
    parser.add_argument(
        "--pval_thr",
        default=0.05,
        type=float,
        help="P-value threshold for enrichment analysis",
    )
    parser.add_argument(
        "--pvaladj_thr",
        default=0.1,
        type=float,
        help="Adjusted P-value threshold for false discovery rate correction",
    )
    args = parser.parse_args()

    # Load input tables
    assoctable_assocs = pd.read_csv(args.assoctable)
    all_genes = pd.read_csv(args.all_genes)[["Gene"]].drop_duplicates()
    tfs_table = pd.read_csv(args.tfs)
    tfs = get_tfs(tfs_table)
    tfs = set(tfs).intersection(set(all_genes["Gene"]))

    assoctable = assoctable_assocs.loc[
        assoctable_assocs["association_classification"] == "significant"
    ]

    assoctable = assoctable[["Gene", "gene_classification"]].drop_duplicates()

    ## Peform enrichment analysis on InterPro families
    # Map gene names to InterPro IDs
    uniprot_df = pd.read_csv(args.uniprot_interpro, sep="\t")
    gene_to_interpro = {}
    interpro_to_gene = {}
    # UniProt: 'Gene Names' may have multiple gene names separated by space
    gene_col = "Gene Names" if "Gene Names" in uniprot_df.columns else "Gene Name"
    interpro_col = (
        "Cross-reference (InterPro)"
        if "Cross-reference (InterPro)" in uniprot_df.columns
        else "InterPro"
    )

    for _, row in uniprot_df.iterrows():
        if pd.isna(row[gene_col]) or pd.isna(row[interpro_col]):
            continue
        for gene in str(row[gene_col]).split():
            if gene not in all_genes["Gene"].values:
                continue
            ids = str(row[interpro_col]).split(";")
            ids = [i.strip() for i in ids if i.strip()]
            if gene not in gene_to_interpro:
                gene_to_interpro[gene] = set()
            gene_to_interpro[gene].update(ids)
            # Update interpro_to_gene dictionary
            for interpro_id in ids:
                if interpro_id not in interpro_to_gene:
                    interpro_to_gene[interpro_id] = set()
                interpro_to_gene[interpro_id].add(gene)

    # Output list of genes that could not be mapped
    unmapped_genes = set(all_genes["Gene"]).difference(set(gene_to_interpro.keys()))
    with open(args.output_dir + "/CRISPR_genes_notin_UniProt.txt", "w") as f:
        for gene in sorted(unmapped_genes):
            f.write(f"{gene}\n")
    print(
        f"Genes in all genes not found in UniProt mapping: {len(unmapped_genes)} / {len(all_genes)}"
    )

    # Assign InterPro IDs to genes in the CRISPR gene
    all_genes["InterPro_IDs"] = all_genes["Gene"].map(
        lambda g: gene_to_interpro.get(g, set())
    )

    # Subset InterPro IDs to those in interpro_families where ENTRY_TYPE==Family
    families_df = pd.read_csv(args.interpro_families, sep="\t")
    families_df = families_df[families_df["ENTRY_TYPE"] == "Family"]
    family_ids = set(families_df["ENTRY_AC"])
    family_id_to_name = dict(zip(families_df["ENTRY_AC"], families_df["ENTRY_NAME"]))

    small_fams = []
    for fam, genes in interpro_to_gene.items():
        if fam in family_ids:
            if len(genes) <= args.small_fam_thr:
                small_fams.append(fam)
    print(
        f"Removing InterPro families with {args.small_fam_thr} or less genes: {len(small_fams)} / {len(family_ids.intersection(interpro_to_gene.keys()))}"
    )

    # For each gene, keep only InterPro IDs that are in family_ids
    all_genes["Family_IDs"] = all_genes["InterPro_IDs"].apply(
        lambda ids: set(ids) & family_ids
    )

    # Annotate tissue gene essentiality classification
    all_genes = all_genes.merge(
        assoctable[["Gene", "gene_classification"]], on="Gene", how="left"
    )
    unmapped_genes = unmapped_genes.intersection(set(assoctable["Gene"]))
    with open(args.output_dir + "/assoctable_genes_notin_UniProt.txt", "w") as f:
        for gene in sorted(unmapped_genes):
            f.write(f"{gene}\n")
    print(
        f"assoctable genes not found in UniProt mapping: {len(unmapped_genes)} / {len(set(assoctable['Gene']))}"
    )

    # Replace NaN with 'not_essential' <- these genes did not have a tissue essentiality classification, i.e. they are not essential in any tissue
    all_genes["gene_classification"] = all_genes["gene_classification"].fillna(
        "not_tissue_essential"
    )

    all_genes = all_genes[
        ["Gene", "gene_classification", "Family_IDs"]
    ].drop_duplicates(subset=["Gene", "gene_classification"])
    # Extract family IDs that are assigned to at least X CRISPR gene, i.e. only test enrichment for family IDs that contain at least X genes in the background
    family_ids_interest = set(all_genes["Family_IDs"].explode().dropna().unique())
    family_ids_interest = family_ids_interest.difference(set(small_fams))
    print(
        f"Number of InterPro families that are assigned to more than {args.small_fam_thr} CRISPR genes (background): {len(family_ids_interest)}"
    )
    proteinfam_enrich = test_proteinfam_enrichment(
        all_genes, family_ids_interest, family_id_to_name
    )
    proteinfam_enrich.to_csv(
        args.output_dir + "/interpro_family_enrichment.csv", index=False
    )
    # Get significantly enriched InterPro families
    proteinfam_enrich_sign = proteinfam_enrich[
        (proteinfam_enrich["p_value"] < args.pval_thr)
        & (proteinfam_enrich["p_value_adjusted"] < args.pvaladj_thr)
    ]
    proteinfam_enrich_sign_allgenecat = proteinfam_enrich[
        proteinfam_enrich["set_ID"].isin(proteinfam_enrich_sign["set_ID"].unique())
    ].sort_values(["set_ID", "p_value"])

    gene_categories = set(
        all_genes["gene_classification"].dropna().unique()
    ).difference({"not_tissue_essential"})
    cat_to_genes = {
        cat: set(all_genes[all_genes["gene_classification"] == cat]["Gene"])
        for cat in gene_categories
    }
    fam_to_genes = {
        fam: set(all_genes[all_genes["Family_IDs"].apply(lambda x: fam in x)]["Gene"])
        for fam in family_ids_interest
    }

    for group, df_sub in proteinfam_enrich_sign_allgenecat.groupby(
        ["set_ID", "set_name", "gene_category"]
    ):
        intersect = cat_to_genes[group[2]].intersection(fam_to_genes[group[0]])
        print(
            f"Intersection of {group[0]} ({group[1]}) and {group[2]} n={len(intersect)}:"
        )
        if len(intersect) > 0:
            print(", ".join(intersect))
        if (group[2] == "robustly_unique") & (
            (df_sub["p_value_adjusted"] < args.pvaladj_thr).all()
        ):
            genes_ofinterest = intersect
            a = assoctable_assocs.loc[
                assoctable_assocs["association_classification"] == "significant"
            ]
            a = a.loc[(a.Gene.isin(genes_ofinterest)) & (a.sign_association == True)]
            for i, df in a.iterrows():
                print(f"Gene {df.Gene} is essential in {df.context}")

    proteinfam_enrich_sign_allgenecat.to_csv(
        args.output_dir + "/interpro_family_enrichment_significant_allgenecat.csv",
        index=False,
    )

    # hit in the Tincrease table
    if (
        "Receptor Tyrosine Kinase"
        in proteinfam_enrich_sign_allgenecat["set_name"].unique()
    ):

        receptortyrkinases = proteinfam_enrich_sign_allgenecat.loc[
            proteinfam_enrich_sign_allgenecat["set_name"] == "Receptor Tyrosine Kinase"
        ]
        receptortyrkinases.to_csv(
            args.output_dir + "/Figure3_Receptor_Tyrosine_Kinase_enrichment_data.csv",
            index=False,
        )
        plot_enrichment(
            receptortyrkinases,
            x_label="Odds ratio of Receptor\nTyrosine Kinase enrichment",
            y_label=None,
            save_as=args.output_dir + "/Figure3_Receptor_Tyrosine_Kinase_enrichment",
        )
    # hit in the Tdecrease table
    elif (
        "Immunoglobulin superfamily BTN/MOG domain-containing protein"
        in proteinfam_enrich_sign_allgenecat["set_name"].unique()
    ):
        btnmogdomaincontainingproteins = proteinfam_enrich_sign_allgenecat.loc[
            proteinfam_enrich_sign_allgenecat["set_name"]
            == "Immunoglobulin superfamily BTN/MOG domain-containing protein"
        ]
        btnmogdomaincontainingproteins.to_csv(
            args.output_dir + "/Figure3_Immunoglobulinfam_enrichment_data.csv",
            index=False,
        )
        plot_enrichment(
            btnmogdomaincontainingproteins,
            x_label="Odds ratio of Immunoglobulin superfamily\nTBTN/MOG domain-containing\nprotein enrichment",
            y_label=None,
            save_as=args.output_dir + "/Figure3_Immunoglobulinfam_enrichment",
        )

    print(
        f"Number of TFs that are in all CRISPR genes: {len(set(tfs).intersection(set(all_genes['Gene'])))}"
    )
    results_df = test_TF_enrichment(all_genes, tfs)
    plot_enrichment(
        results_df,
        x_label="Odds ratio of TF enrichment",
        y_label=None,
        save_as=args.output_dir + "/Figure3_TF_enrichment",
    )

    lineage_specific_TFs = assoctable_assocs.loc[
        (assoctable_assocs["gene_classification"] == "robustly_unique")
        & (assoctable_assocs["Gene"].isin(tfs))
    ]
    lineage_specific_TFs.to_csv(
        args.output_dir + "/lineage_specific_TFs.csv", index=False
    )
    plot_lineage_specific_tfs_by_tissue(
        lineage_specific_TFs,
        save_as=args.output_dir + "/lineage_specific_TFs_by_tissue",
    )

    # plot "network" of TFs with their tissues
    # to make plot more readable subset to the top 20 entries by essentiality strength
    lineage_specific_TFs = lineage_specific_TFs.sort_values(
        "posterior_mean", ascending=False
    ).head(20)
    networks_df = (
        lineage_specific_TFs[["Tissues", "Gene"]]
        .drop_duplicates()
        .rename(columns={"Tissues": "Tissue"})
    )
    # add dummy column to work with the plotting function:
    networks_df["proportion_true_strict"] = 1
    networks_df["found_in_n_sources_strict"] = 1

    networks_df.to_csv(
        args.output_dir + "/Figure3_lineage_specific_TFs_network_data.csv", index=False
    )
    plot_network(
        networks_df,
        tissue_colors=tissue_colors,
        network_type="bipartite",
        tfs=tfs,
        saveas=args.output_dir + "/Figure3_lineage_specific_TFs_network",
    )


if __name__ == "__main__":
    main()
