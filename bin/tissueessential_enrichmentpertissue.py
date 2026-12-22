#!/usr/bin/env python3
"""
Tissue Essential Per-Tissue Enrichment Analysis

Performs gene set enrichment analysis for TFs across gene categories per tissue in assoctable table.
"""
import argparse
import pandas as pd
import itertools

from modules.enrichment_analysis import (
    test_enrichment,
    load_msigdb,
    check_intersect_genes_sets,
    filter_gene_sets,
)


def load_collectri_regulons(regulons_file, min_size=1, max_size=None):
    """
    Load collectri regulons from a TSV file.

    Args:
        regulons_file (str): Path to the collectri regulons TSV file

    Returns:
        dict: Dictionary with source genes as keys and sets of target genes as values
    """
    regulons = {}
    # Read the TSV file
    df = pd.read_csv(regulons_file, sep="\t")
    regulons = df.groupby("source")["target"].agg(set).to_dict()

    regulons = {k: v for k, v in regulons.items() if len(v) >= min_size}
    if max_size is not None:
        regulons = {k: v for k, v in regulons.items() if len(v) <= max_size}

    return regulons


def test_enrichment_pertissue(tissue_to_genes, geneset_to_genes, background):

    set_id_to_name = {i: i for i in geneset_to_genes.keys()}

    results_df = test_enrichment(
        tissue_to_genes, geneset_to_genes, set_id_to_name, background
    )

    return results_df


def analyze_tissue_pairs(
    set_category_enrich_sign, tissue_to_genes, output_dir, set_name
):
    """
    Calculate intersections between tissue pairs for both terms and genes.

    Args:
        set_category_enrich_sign: DataFrame with significant enrichments
        tissue_to_genes: Dictionary mapping tissues to sets of genes
        output_dir: Directory to save output files
        set_name: Name of the gene set being analyzed
    """
    tissues = sorted(tissue_to_genes.keys())

    # Create a dictionary to map tissues to their significant terms
    tissue_to_terms = (
        set_category_enrich_sign.groupby("gene_category")["set_name"]
        .apply(set)
        .to_dict()
    )

    for tissue in tissues:
        if tissue not in tissue_to_terms:
            tissue_to_terms[tissue] = set()

    # Prepare results
    results = []

    # Compare all pairs of tissues
    for tissue_a, tissue_b in itertools.combinations(tissues, 2):
        # Calculate term intersections
        terms_a = tissue_to_terms[tissue_a]
        terms_b = tissue_to_terms[tissue_b]

        # Calculate gene intersections
        genes_a = tissue_to_genes[tissue_a]
        genes_b = tissue_to_genes[tissue_b]

        # Calculate intersection counts
        nb_intersecting_terms = len(terms_a.intersection(terms_b))
        nb_intersecting_genes = len(genes_a.intersection(genes_b))

        # Calculate Jaccard indices
        jaccard_terms = (
            nb_intersecting_terms / len(terms_a.union(terms_b))
            if terms_a.union(terms_b)
            else 0
        )
        jaccard_genes = (
            nb_intersecting_genes / len(genes_a.union(genes_b))
            if genes_a.union(genes_b)
            else 0
        )

        results.append(
            {
                "TissueA": tissue_a,
                "TissueB": tissue_b,
                "nb_intersecting_terms": nb_intersecting_terms,
                "nb_intersecting_genes": nb_intersecting_genes,
                "Jaccard_intersecting_terms": jaccard_terms,
                "Jaccard_intersecting_genes": jaccard_genes,
            }
        )

    results_df = pd.DataFrame(results)
    output_file = f"{output_dir}/{set_name}_tissue_pairs_intersections.csv"
    results_df.to_csv(output_file, index=False)
    print(f"Saved tissue pair intersections to {output_file}")


def analyze_tissue_pairs_perterm(
    set_category_enrich_sign, tissue_to_genes, output_dir, set_name
):
    """
    Calculate gene intersections for tissue pairs sharing the same term.

    Args:
        set_category_enrich_sign: DataFrame with significant enrichments
        tissue_to_genes: Dictionary mapping tissues to sets of genes
        output_dir: Directory to save output files
        set_name: Name of the gene set being analyzed
    """
    # Group by term and collect all tissues that have this term
    term_to_tissues = (
        set_category_enrich_sign.groupby("set_name")["gene_category"]
        .apply(set)
        .to_dict()
    )

    # Prepare results
    results = []

    # For each term, find all pairs of tissues that share it
    for term, tissues in term_to_tissues.items():
        tissues = sorted(tissues)
        # Generate all unique pairs of tissues for this term
        for tissue_a, tissue_b in itertools.combinations(tissues, 2):
            # Get gene sets for both tissues
            genes_a = tissue_to_genes[tissue_a]
            genes_b = tissue_to_genes[tissue_b]

            # Calculate intersection and Jaccard index
            nb_intersecting_genes = len(genes_a.intersection(genes_b))
            jaccard_genes = (
                nb_intersecting_genes / len(genes_a.union(genes_b))
                if genes_a.union(genes_b)
                else 0
            )

            # genes enriching the term
            genes_a_entry = set_category_enrich_sign[
                (set_category_enrich_sign["gene_category"] == tissue_a)
                & (set_category_enrich_sign["set_name"] == term)
            ]["genes_cat_set"]
            genes_a_term = set()
            if not genes_a_entry.empty:
                genes_a_term = set(genes_a_entry.iloc[0].split(";"))

            genes_b_entry = set_category_enrich_sign[
                (set_category_enrich_sign["gene_category"] == tissue_b)
                & (set_category_enrich_sign["set_name"] == term)
            ]["genes_cat_set"]
            genes_b_term = set()
            if not genes_b_entry.empty:
                genes_b_term = set(genes_b_entry.iloc[0].split(";"))

            nb_intersecting_genes_term = len(genes_a_term.intersection(genes_b_term))
            jaccard_genes_term = (
                nb_intersecting_genes_term / len(genes_a_term.union(genes_b_term))
                if genes_a_term.union(genes_b_term)
                else 0
            )

            intersect_genes_a_term = nb_intersecting_genes_term / len(genes_a_term)
            intersect_genes_b_term = nb_intersecting_genes_term / len(genes_b_term)

            results.append(
                {
                    "TissueA": tissue_a,
                    "TissueB": tissue_b,
                    "Term": term,
                    "nb_genes_a": len(genes_a),
                    "nb_genes_b": len(genes_b),
                    "nb_intersecting_genes_all": nb_intersecting_genes,
                    "Jaccard_intersecting_genes_all": jaccard_genes,
                    "nb_genes_a_term": len(genes_a_term),
                    "nb_genes_b_term": len(genes_b_term),
                    "nb_intersecting_genes_term": nb_intersecting_genes_term,
                    "Jaccard_intersecting_genes_term": jaccard_genes_term,
                    "percent_intersect_genes_a_term": intersect_genes_a_term,
                    "percent_intersect_genes_b_term": intersect_genes_b_term,
                }
            )

    results_df = pd.DataFrame(results)
    output_file = f"{output_dir}/{set_name}_tissue_pairs_per_term.csv"
    results_df.to_csv(output_file, index=False)
    print(f"Saved tissue pair per-term intersections to {output_file}")


def main():
    parser = argparse.ArgumentParser(description="Tissue Essential Enrichment Analysis")
    parser.add_argument(
        "--assoctable", required=True, help="Path to assoctable table (CSV)"
    )
    parser.add_argument(
        "--all_genes", required=True, help="Path to all genes table (CSV)"
    )
    parser.add_argument(
        "--tf_regulons", required=True, help="Path to TF regulons table (TSV)"
    )
    parser.add_argument(
        "--msigdb_c5gobp", required=True, help="Path to GO BP table (TSV)"
    )
    parser.add_argument(
        "--msigdb_c2cp", required=True, help="Path to C2 Canonical pathways table (TSV)"
    )
    parser.add_argument(
        "--msigdb_c6",
        required=True,
        help="Path to C6 Oncogenic signature gene sets table (TSV)",
    )
    parser.add_argument(
        "--msigdb_c8",
        required=True,
        help="Path to C8 Cell type signature gene sets table (TSV)",
    )
    parser.add_argument("--output_dir", default=".", help="Output directory")
    parser.add_argument(
        "--small_set_thr",
        default=5,
        type=int,
        help="Number of genes in gene set to be considered small",
    )
    parser.add_argument(
        "--large_set_thr",
        default=None,
        type=int,
        help="Number of genes in gene set to be considered large",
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

    assoctable_assocs = pd.read_csv(args.assoctable)
    all_genes = set(pd.read_csv(args.all_genes).Gene)

    assoctable_assocs = assoctable_assocs.loc[
        assoctable_assocs["association_classification"] == "significant"
    ]

    assoctable_assocs = assoctable_assocs[
        ["Gene", "Tissues", "gene_classification"]
    ].drop_duplicates()
    # only consider genes specifically essential in only a few tissues, i.e. rare and robustly_unique genes
    assoctable = assoctable_assocs[
        assoctable_assocs["gene_classification"].isin(["rare", "robustly_unique"])
    ]

    tf_regulons = load_collectri_regulons(
        args.tf_regulons, args.small_set_thr, args.large_set_thr
    )
    msigdb_c5gobp = load_msigdb(
        args.msigdb_c5gobp, args.small_set_thr, args.large_set_thr
    )
    msigdb_c2cp = load_msigdb(args.msigdb_c2cp, args.small_set_thr, args.large_set_thr)
    msigdb_c6 = load_msigdb(args.msigdb_c6, args.small_set_thr, args.large_set_thr)
    msigdb_c8 = load_msigdb(args.msigdb_c8, args.small_set_thr, args.large_set_thr)

    print("> Checking intersection of genesets with tissue-essential genes:")
    check_intersect_genes_sets("TF regulons", tf_regulons, set(assoctable.Gene))
    check_intersect_genes_sets("MSigDB C5 GO BP", msigdb_c5gobp, set(assoctable.Gene))
    check_intersect_genes_sets(
        "MSigDB C2 Canonical pathways", msigdb_c2cp, set(assoctable.Gene)
    )
    check_intersect_genes_sets(
        "MSigDB C6 Oncogenic signature gene sets", msigdb_c6, set(assoctable.Gene)
    )
    check_intersect_genes_sets(
        "MSigDB C8 Cell type signature gene sets", msigdb_c8, set(assoctable.Gene)
    )

    # Extract sets that are assigned to at least one CRISPR gene, i.e. background
    print("> Checking intersection of genesets with all genes:")
    tf_regulons = filter_gene_sets("TF regulons", tf_regulons, all_genes)
    msigdb_c5gobp = filter_gene_sets("MSigDB C5 GO BP", msigdb_c5gobp, all_genes)
    msigdb_c2cp = filter_gene_sets(
        "MSigDB C2 Canonical pathways", msigdb_c2cp, all_genes
    )
    msigdb_c6 = filter_gene_sets(
        "MSigDB C6 Oncogenic signature gene sets", msigdb_c6, all_genes
    )
    msigdb_c8 = filter_gene_sets(
        "MSigDB C8 Cell type signature gene sets", msigdb_c8, all_genes
    )

    print(
        f"There are {len(tf_regulons)} TF regulons, {len(msigdb_c5gobp)} MSigDB C5 GO BP, {len(msigdb_c2cp)} MSigDB C2 Canonical pathways, {len(msigdb_c6)} MSigDB C6 Oncogenic signature gene sets, and {len(msigdb_c8)} MSigDB C8 Cell type signature gene sets assigned to at least one CRISPR gene."
    )

    tissue_to_genes = assoctable.groupby("Tissues")["Gene"].agg(set).to_dict()

    set_categories = {
        "tf_regulons": tf_regulons,
        "msigdb_c5gobp": msigdb_c5gobp,
        "msigdb_c2cp": msigdb_c2cp,
        "msigdb_c6": msigdb_c6,
        "msigdb_c8": msigdb_c8,
    }

    gene_tissue_pairs = set(
        zip(assoctable_assocs["Gene"], assoctable_assocs["Tissues"])
    )

    for name, set_category in set_categories.items():
        print(f">Testing enrichment with {name} ({len(set_category)} sets): ")
        set_category_enrichment = test_enrichment_pertissue(
            tissue_to_genes, set_category, all_genes
        )

        if name == "tf_regulons":
            # Add a column indicating if the TF is essential in the given tissue
            set_category_enrichment["TF_essential_intissue"] = [
                (tf, tissue) in gene_tissue_pairs
                for tf, tissue in zip(
                    set_category_enrichment["set_name"],
                    set_category_enrichment["gene_category"],
                )
            ]

        set_category_enrichment.to_csv(
            args.output_dir + f"/{name}_enrichment.csv", index=False
        )
        set_category_enrich_sign = set_category_enrichment[
            (set_category_enrichment["p_value"] < args.pval_thr)
            & (set_category_enrichment["p_value_adjusted"] < args.pvaladj_thr)
        ]

        print(
            f"Found {len(set_category_enrich_sign)} significant associations with tissue-essential genes and {name}."
        )
        set_category_enrich_sign.to_csv(
            args.output_dir + f"/{name}_enrichment_sign.csv", index=False
        )

        # Analyze tissue pairs for significant enrichments
        if not set_category_enrich_sign.empty:
            analyze_tissue_pairs(
                set_category_enrich_sign, tissue_to_genes, args.output_dir, name
            )
            analyze_tissue_pairs_perterm(
                set_category_enrich_sign, tissue_to_genes, args.output_dir, name
            )


if __name__ == "__main__":
    main()
