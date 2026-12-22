#!/usr/bin/env python3
"""
GnomAD Constraint Analysis

Analyzes gnomAD constraint metrics across gene categories:
- Common tissue-essential
- Medium tissue-essential
- Rare tissue-essential
- Robustly unique tissue-essential
- Core-essential
- Never-essential
"""
import argparse
import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

from modules.basic_variables import (
    setup_matplotlib,
    set_plot_fontsizes,
    fontsizes,
)
from modules.plotting_functions import gene_category_color_map, significance_asteriks

# Figure sizes (inches) aligned with fontsizes [12, 10, 8] in basic_variables
FIG_CONSTRAINT = (4, 3.2)


def extract_gene_sets(assoctable_df, all_genes_df):
    """
    Extract gene sets from assoctable and all_genes dataframes.

    Parameters
    ----------
    assoctable_df : pandas.DataFrame
        DataFrame containing assoctable data with gene classifications
    all_genes_df : pandas.DataFrame
        DataFrame containing all genes with essentiality information

    Returns
    -------
    dict
        Dictionary containing sets of genes for each category
    """
    # Initialize gene sets dictionary
    gene_sets = {
        "common": set(),
        "medium": set(),
        "rare": set(),
        "robustly_unique": set(),
        "never_essential": set(),
    }

    # Extract never essential genes from all_genes_df
    if "CoRe_BAGEL_never" in all_genes_df.columns:
        never_essential_genes = set(
            all_genes_df[all_genes_df["CoRe_BAGEL_never"] == True]["Gene"]
        )
        gene_sets["never_essential"].update(never_essential_genes)

    # Process assoctable data to get tissue essential genes
    assoctable_df = assoctable_df.loc[
        assoctable_df["association_classification"] == "significant"
    ]
    # Group by gene_classification and association_classification, then get unique genes
    grouped = (
        assoctable_df.groupby(["gene_classification"])["Gene"].apply(list).to_dict()
    )

    for key, value in grouped.items():
        gene_sets[key] = set(value)

    # If a gene was both annotated as tissue- and never-essential it is assigned only to the tissue-essential group.
    # the never-essential gene group will only contain genes that are not annotated as any tissue-essential category
    for cat in ["common", "medium", "rare", "robustly_unique"]:
        gene_sets["never_essential"] = gene_sets["never_essential"].difference(
            gene_sets[cat]
        )

    # Print counts for debugging
    print("Gene set sizes:")
    for category, genes in gene_sets.items():
        print(f"- {category}: {len(genes)} genes")

    return gene_sets


def load_gnomad_constraint(gnomad_file):
    """
    Load and preprocess gnomAD constraint metrics.

    Parameters
    ----------
    gnomad_file : str
        Path to gnomAD constraint metrics TSV file.

    Returns
    -------
    pandas.DataFrame
        Processed DataFrame with constraint metrics.
    """
    print(f"Loading gnomAD constraint data from {gnomad_file}")
    # Load the gnomAD constraint data
    df = pd.read_csv(gnomad_file, sep="\t")

    # Check if required columns exist
    required_columns = ["gene", "lof.oe", "mis.oe", "syn.oe"]
    missing_columns = [col for col in required_columns if col not in df.columns]
    if missing_columns:
        raise ValueError(
            f"Missing required columns in gnomAD file: {', '.join(missing_columns)}"
        )

    df["mane_select"] = df["mane_select"].astype(str)
    df["canonical"] = df["canonical"].astype(str)

    # Step 1: Filter for mane_select == 'TRUE'
    # MANE stands for Matched Annotation from NCBI and EMBL-EBI and MANE Select identifies one high-quality representative transcript per protein-coding gene that is well-supported by experimental data and represents the biology of the gene
    filtered = df[df["mane_select"] == "True"]

    # Step 2: For genes with multiple entries, prefer the one where transcript starts with 'NM_'
    def choose_transcript(group):
        nm_transcripts = group[group["transcript"].str.startswith("NM_")]
        return nm_transcripts.iloc[0] if not nm_transcripts.empty else group.iloc[0]

    df = (
        filtered.groupby("gene", group_keys=False)
        .apply(choose_transcript, include_groups=True)
        .reset_index(drop=True)
    )

    # make sure for every gene there is exactly one entry:
    tmp = df["gene"].value_counts()
    if len(tmp[tmp > 1]) > 0:
        raise ValueError(f"Multiple entries for genes: {tmp[tmp > 1].index}")

    # Select and rename relevant columns
    df = df[required_columns]

    print(f"Loaded constraint data for {len(df)} genes")
    return df


def categorize_genes(gnomad_df, gene_sets):
    """
    Categorize genes based on the 6 gene sets.

    Parameters
    ----------
    gnomad_df : pandas.DataFrame
        DataFrame with gnomAD constraint metrics.
    gene_sets : dict
        Dictionary containing sets of genes for each category:
        - common_tissue_essential
        - medium_tissue_essential
        - rare_tissue_essential
        - robustly_unique_tissue_essential
        - never_essential

    Returns
    -------
    pandas.DataFrame
        DataFrame with added 'category' column.
    """
    # Make a copy to avoid modifying the original
    df = gnomad_df.copy()

    # Initialize category column
    df["category"] = "other"

    # Define the order of priority for categorization
    # (later categories take precedence over earlier ones)
    categories = ["never_essential", "robustly_unique", "rare", "medium", "common"]

    # Categorize genes (order matters for priority)
    print("\nGenes not found in gnomAD data:")
    for category in categories:
        if category in gene_sets and gene_sets[category]:
            genes_in_category = gene_sets[category]
            mask = df["gene"].isin(genes_in_category)
            df.loc[mask, "category"] = category

            # Calculate and report missing genes
            missing_genes = len(genes_in_category) - mask.sum()
            if missing_genes > 0:
                print(
                    f"- {category}: {missing_genes} of {len(genes_in_category)} genes not found"
                )

    # Print category counts for debugging
    print("\nGene categories (counts):")
    for category in categories + ["other"]:
        count = (df["category"] == category).sum()
        if count > 0 or category in gene_sets:
            print(f"- {category}: {count} genes")

    return df


def run_statistical_tests(df, comparisons):
    """
    Run Wilcoxon rank sum tests for specified gene category comparisons.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame with constraint metrics and gene categories.
    comparisons : list of tuples
        List of tuples containing category pairs and test alternatives.

    Returns
    -------
    pandas.DataFrame or None
        DataFrame with test results, or None if no tests could be performed.
    """

    test_results = []

    # Run Wilcoxon tests for each comparison and mutation type
    for mut_type in ["lof.oe", "mis.oe", "syn.oe"]:
        comps = comparisons[mut_type]
        results = []
        for group1, group2, alternative in comps:
            # Get data for the two groups
            data1 = df[df["category"] == group1][mut_type].dropna()
            data2 = df[df["category"] == group2][mut_type].dropna()

            # Skip if either group has insufficient data
            if len(data1) < 3 or len(data2) < 3:
                print(f"Skipping {group1} vs {group2} for {mut_type}: not enough data")
                continue

            # Run Wilcoxon rank sum test
            try:
                stat, pval = stats.ranksums(data1, data2, alternative=alternative)
                results.append(
                    {
                        "mutation_type": mut_type,
                        "group1": group1,
                        "group2": group2,
                        "test": f"Wilcoxon rank sum ({alternative})",
                        "statistic": stat,
                        "p_value": pval,
                        "group1_median": data1.median(),
                        "group2_median": data2.median(),
                        "group1_count": len(data1),
                        "group2_count": len(data2),
                    }
                )
            except Exception as e:
                print(f"Error in {group1} vs {group2} for {mut_type}: {str(e)}")
        results_df = pd.DataFrame(results)
        results_df = results_df.sort_values("p_value")
        results_df["p_value_adjusted"] = stats.false_discovery_control(
            results_df["p_value"].values, method="bh"
        )
        test_results.append(results_df)

    return pd.concat(test_results)


def plot_constraint_metrics(
    df,
    output_prefix,
    plot_significance=False,
    test_df=None,
    pval_threshold=0.05,
    pval_adj_threshold=0.1,
):
    """
    Generate plots for constraint metrics across gene categories using matplotlib.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame with constraint metrics and categories.
    output_prefix : str
        Prefix for output files.
    plot_significance : bool, optional
        Whether to add significance annotations between groups, by default False
    test_df : pandas.DataFrame, optional
        DataFrame containing statistical test results from run_statistical_tests()
    pval_threshold : float, optional
        P-value threshold for significance, by default 0.05
    pval_adj_threshold : float, optional
        P-value adjusted threshold for significance, by default 0.1
    """
    setup_matplotlib()

    category_order = ["common", "medium", "rare", "robustly_unique", "never_essential"]
    category_labels = ["common", "medium", "rare", "robustly unique", "never"]
    metrics = ["lof.oe", "mis.oe", "syn.oe"]
    titles = ["Loss-of-function", "Missense", "Synonymous"]
    ylabel = "Observed/Expected Ratio"

    available_categories = [
        cat for cat in category_order if cat in df["category"].unique()
    ]
    available_labels = [
        label
        for cat, label in zip(category_order, category_labels)
        if cat in available_categories
    ]

    for metric, title in zip(metrics, titles):
        fig, ax = plt.subplots(figsize=FIG_CONSTRAINT, constrained_layout=True)

        data = []
        positions = []
        colors = []
        labels_with_counts = []
        for i, (cat, label) in enumerate(zip(available_categories, available_labels)):
            values = df[df["category"] == cat][metric].dropna()
            count = len(values)
            if count > 0:
                data.append(values)
                positions.append(i)
                colors.append(gene_category_color_map[cat])
                labels_with_counts.append(f"{label}\n(n={count})")

        bp = ax.boxplot(
            data,
            positions=positions,
            patch_artist=True,
            widths=0.6,
            showfliers=True,
            medianprops={"color": "black", "linewidth": 1.5},
            boxprops=dict(color="black", linewidth=1),
            whiskerprops=dict(color="black", linewidth=1),
            capprops=dict(color="black", linewidth=1),
        )

        for patch, color in zip(bp["boxes"], colors):
            patch.set_facecolor(color)

        ax.set_xticks(range(len(available_labels)))
        ax.set_xticklabels(labels_with_counts)
        set_plot_fontsizes(ax, x_label="", y_label=ylabel, title=title)

        ax.axhline(y=1, color="gray", linestyle="--", alpha=0.7, zorder=0)

        if plot_significance and len(available_categories) > 1:
            if test_df is not None and not test_df.empty:
                metric_tests = test_df[
                    (test_df["mutation_type"] == metric)
                    & (test_df["p_value"] < pval_threshold)
                    & (test_df["p_value_adjusted"] < pval_adj_threshold)
                ]

                def get_test_key(row):
                    idx1 = available_categories.index(row["group1"])
                    idx2 = available_categories.index(row["group2"])
                    return (abs(idx1 - idx2), min(idx1, idx2))

                sorted_tests = []
                for _, test in metric_tests.iterrows():
                    if (
                        test["group1"] in available_categories
                        and test["group2"] in available_categories
                    ):
                        sorted_tests.append(test)

                sorted_tests.sort(key=get_test_key)

                y_min, y_max = ax.get_ylim()
                y_range = y_max - y_min
                h = y_range * 0.01
                data_max = max([j for i in data for j in i])
                y_offset = y_range * 0.05

                for i, test in enumerate(sorted_tests):
                    idx1 = available_categories.index(test["group1"])
                    idx2 = available_categories.index(test["group2"])
                    x1, x2 = sorted([idx1, idx2])

                    data1 = df[df["category"] == test["group1"]][metric].dropna()
                    data2 = df[df["category"] == test["group2"]][metric].dropna()

                    if not data1.empty and not data2.empty:
                        y = data_max + y_offset * i
                        ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1, c="black")

                        pval = test["p_value"]
                        pval_min = min(
                            [
                                pval_limit
                                for pval_limit in significance_asteriks.keys()
                                if pval < pval_limit
                            ]
                        )
                        pval_text = significance_asteriks[pval_min]
                        ax.text(
                            (x1 + x2) * 0.5,
                            y + (h * 2),
                            pval_text,
                            ha="center",
                            va="center",
                            fontsize=fontsizes[2],
                        )

            else:
                print("Warning: No test results provided for significance annotations")

        if plot_significance:
            y_min, y_max = ax.get_ylim()
            ax.set_ylim(y_min, y_max * 1.05)

        for ext in ["png", "pdf"]:
            output_file = f"{output_prefix}_{metric}_constraint.{ext}"
            fig.savefig(output_file, dpi=300, bbox_inches="tight")
            print(f"Saved {output_file}")

        plt.close(fig)

    # Export underlying data for all metrics at once
    export_df = df[df["category"].isin(available_categories)][
        ["gene", "category"] + metrics
    ].copy()
    export_df.to_csv(f"{output_prefix}_constraint_plot_data.csv", index=False)


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Analyze gnomAD constraint metrics across gene categories"
    )
    parser.add_argument(
        "--gnomad_constraint",
        required=True,
        help="Path to gnomAD constraint metrics TSV file",
    )
    parser.add_argument(
        "--assoctable",
        required=True,
        help="Path to assoctable table (CSV) containing gene classifications",
    )
    parser.add_argument(
        "--all_genes",
        required=True,
        help="Path to all genes table (CSV) with essentiality information",
    )
    parser.add_argument(
        "--output_dir", default=".", help="Output directory for results"
    )
    parser.add_argument(
        "--output_prefix",
        default="constraint_analysis",
        help="Prefix for output files (will be saved in output_dir)",
    )
    args = parser.parse_args()

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)
    output_prefix = os.path.join(args.output_dir, args.output_prefix)

    print("Starting gnomAD constraint analysis...")
    print(f"Input files:")
    print(f"- gnomAD constraint: {args.gnomad_constraint}")
    print(f"- assoctable table: {args.assoctable}")
    print(f"- All genes table: {args.all_genes}")
    print(f"Output will be saved with prefix: {output_prefix}_*")

    try:
        # Load and process data
        print("\nLoading gnomAD constraint data...")
        gnomad_df = load_gnomad_constraint(args.gnomad_constraint)

        print("\nLoading gene classification data...")
        assoctable_df = pd.read_csv(args.assoctable)
        all_genes_df = pd.read_csv(args.all_genes)

        # Extract the 6 gene sets
        print("\nExtracting gene sets from assoctable table...")
        gene_sets = extract_gene_sets(assoctable_df, all_genes_df)

        # Categorize genes based on the 6 gene sets
        print("\nCategorizing genes...")
        categorized_df = categorize_genes(gnomad_df, gene_sets)

        # Generate summary statistics
        print("\nCalculating summary statistics...")
        summary = (
            categorized_df.groupby("category")
            .agg(
                {
                    "lof.oe": ["count", "mean", "std", "median"],
                    "mis.oe": ["mean", "std", "median"],
                    "syn.oe": ["mean", "std", "median"],
                }
            )
            .round(4)
        )

        # Save the processed data
        print("\nSaving results...")
        metrics_file = f"{output_prefix}_metrics.csv"
        categorized_df.to_csv(metrics_file, index=False)
        print(f"Saved metrics to {metrics_file}")

        # Save the summary statistics
        summary_file = f"{output_prefix}_summary.csv"
        summary.to_csv(summary_file)
        print(f"Saved summary statistics to {summary_file}")

        # Run statistical tests
        print("\nRunning statistical tests...")
        # Define all the type of comparisons where we want to test associations for
        categories = ["common", "medium", "rare", "robustly_unique", "never_essential"]
        comparisons = {"lof.oe": [], "mis.oe": [], "syn.oe": []}
        for i in categories[:-1]:
            comparisons["lof.oe"].append((i, "never_essential", "less"))
            comparisons["mis.oe"].append((i, "never_essential", "less"))
            comparisons["syn.oe"].append((i, "never_essential", "less"))
        for i in categories[1:-1]:
            comparisons["lof.oe"].append(("common", i, "less"))
            comparisons["mis.oe"].append(("common", i, "less"))
            comparisons["syn.oe"].append(("common", i, "less"))

        # # Add all pairwise comparisons where i < j to avoid duplicates
        # for i in range(len(categories)):
        #     for j in range(i + 1, len(categories)):
        #         comparisons['syn.oe'].append((categories[i], categories[j], 'two-sided'))

        test_df = run_statistical_tests(categorized_df, comparisons)

        # Save test results if any were generated
        if test_df is not None and not test_df.empty:
            test_file = f"{output_prefix}_statistical_tests.csv"
            test_df.to_csv(test_file, index=False)
            print(f"Saved statistical test results to {test_file}")
        else:
            print("No statistical tests could be performed due to insufficient data")

        # Generate plots
        print("\nGenerating plots...")

        figure3_prefix = os.path.join(
            os.path.dirname(output_prefix),
            "Figure3_" + os.path.basename(output_prefix),
        )
        plot_constraint_metrics(
            categorized_df, figure3_prefix, plot_significance=True, test_df=test_df
        )

        print("\nAnalysis complete!")

    except Exception as e:
        print(f"\nError: {str(e)}", file=sys.stderr)
        import traceback

        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
