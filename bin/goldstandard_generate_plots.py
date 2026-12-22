#!/usr/bin/env python
# coding: utf-8

import argparse
import os

import pandas as pd
import numpy as np
import upsetplot as usp
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.collections import PathCollection

from modules.basic_variables import (
    colorblindfr,
    fontsizes,
    set_plot_fontsizes,
    setup_matplotlib,
)
from modules.data_wrangling_functions import *
from modules.enrichment_analysis import test_enrichment
from modules.plotting_functions import tissue_colors, plot_network

# Figure sizes (inches) aligned with fontsizes [12, 10, 8] in basic_variables
FIG_STACKED_BAR = (3, 3.5)
FIG_SENSITIVITY = (3, 2.4)
FIG_TESTED_SOURCES = (3, 1.9)
CONTEXT_BARH_ROW_INCH = 0.28
# UpSet: cap longer side at 13 in; width is the usual long edge for intersection layouts
FIG_UPSET_MAX_IN = 12
FIG_UPSET = (FIG_UPSET_MAX_IN, 4.0)

def _shrink_upset_matrix_dots(matrix_ax):
    for coll in matrix_ax.collections:
        if not isinstance(coll, PathCollection):
            continue
        n = len(coll.get_offsets())
        if n == 0:
            continue
        new_size = 35.0
        coll.set_sizes([float(new_size)] * n)



def _gene_str_set(genes):
    """Gene symbols as str set, dropping NA (for Fisher enrichment intersections)."""
    return {str(x) for x in genes if pd.notna(x)}


def plot_intersect_upset(df, tiss_in_columns, saveas=None, figsize=FIG_UPSET):
    setup_matplotlib()

    # Rename columns to remove 'in_' prefix and replace '_' with spaces
    col_rename = {col: col.replace('in_', '').replace('_', ' ').replace(" strict", "") for col in tiss_in_columns}
    df = df.rename(columns=col_rename).copy()
    
    df = df[df[col_rename.values()].any(axis=1)]
    df = df.set_index(df["PLMCECS"])

    for publ in [i for i in col_rename.values() if "PLMCECS" not in i]:
        df = df.set_index(df[publ], append=True)

    upset_rc = {
        "font.size": fontsizes[2],
        "axes.labelsize": fontsizes[1],
        "axes.titlesize": fontsizes[0],
        "xtick.labelsize": fontsizes[2],
        "ytick.labelsize": fontsizes[2],
        "legend.fontsize": fontsizes[2],
    }
    with plt.rc_context(upset_rc):
        fig = plt.figure(figsize=figsize)
        # Default element_size causes make_grid() to overwrite fig width/height; None keeps figsize.
        upset_axes = usp.UpSet(
            df,
            subset_size="count",
            show_counts="%d",
            element_size=None,
        ).plot(fig=fig)
        _shrink_upset_matrix_dots(upset_axes["matrix"])
        ax_inters = upset_axes.get("intersections")
        if ax_inters is not None:
            # Default upset label is "Intersection size"; horizontal layout uses y-axis here.
            ax_inters.set_ylabel("No. of associations", fontsize=fontsizes[1])
        for ax in fig.axes:
            ax.tick_params(axis="both", labelsize=fontsizes[2])
        plt.tight_layout()
    if saveas is not None:
        fig.savefig(saveas + ".png", dpi=300, bbox_inches="tight")
        fig.savefig(saveas + ".pdf", bbox_inches="tight")
        plt.close(fig)
        df.to_csv(saveas + "_data.csv", index=True)


def plot_distr_prop_found(
    df,
    base_color,
    prop_col="proportion_true_strict",
    foundin_col="found_in_n_sources_strict",
    ylabel="No. of strict associations",
    saveas=None,
):
    setup_matplotlib()

    # filter for entries that were found in at least one resource
    # this is only relevant when using the strict setting
    # for the lenient setting by definition at least one resource found the association
    df = df.loc[df[foundin_col] > 0].copy()

    # this will lead to the following bins: (-0.1, 0.249] < (0.249, 0.499] < (0.499, 0.749] < (0.749, 1.0]
    bins = [-0.1, 0.249, 0.499, 0.749, 1.0]
    labels = ["0-24%", "25-49%", "50-74%", "75-100%"]
    df["proportion_bin"] = pd.cut(df[prop_col], bins=bins, labels=labels, right=True)

    grouped = (
        df.groupby(["proportion_bin", foundin_col], observed=True)
        .size()
        .unstack(fill_value=0)
    )

    # Plot
    fig, ax = plt.subplots(figsize=FIG_STACKED_BAR)

    # Generate color palette based on type
    n_colors = len(grouped.columns)
    
    # Create a linear color palette around the base color
    # Convert hex to RGB and create a gradient
    base_rgb = matplotlib.colors.to_rgb(base_color)
    # Create lighter and darker versions by adjusting the RGB values
    colors = []
    for i in range(n_colors):
        # Linear interpolation between lighter and base color
        factor = 0.3 + (0.7 * i / (n_colors - 1)) if n_colors > 1 else 0.5
        r = min(1.0, base_rgb[0] + (1 - base_rgb[0]) * (1 - factor))
        g = min(1.0, base_rgb[1] + (1 - base_rgb[1]) * (1 - factor))
        b = min(1.0, base_rgb[2] + (1 - base_rgb[2]) * (1 - factor))
        colors.append((r, g, b))
    
    # Plot with the custom color palette
    grouped.plot(kind="bar", stacked=True, ax=ax, color=colors, rot=0)

    set_plot_fontsizes(
        ax,
        x_label="Fraction of studies in which\nassociation was a hit",
        y_label=ylabel,
        legend=False,
    )
    ax.legend(
        title="Hit in x studies",
        fontsize=fontsizes[2],
        title_fontsize=fontsizes[2],
        frameon=False,
    )

    plt.tight_layout()
    if saveas is not None:
        plt.savefig(saveas + ".png", dpi=300, bbox_inches="tight")
        plt.savefig(saveas + ".pdf", bbox_inches="tight")
        plt.close()
        grouped.to_csv(saveas + "_data.csv", index=True)

        
    else:
        plt.show()

def calculate_validation_metrics(df, min_tested_sources, min_hits_sources, tabletype='tiss', saveas=None):
    """Calculate sensitivity, specificity, and precision for each data source.
    
    Args:
        df (pd.DataFrame): Table containing tissue-gene associations
        min_tested_sources (int): Minimum number of sources that need to have tested an association
        min_hits_sources (int): Minimum number of sources that need to have found a hit other than the resource in question to be considered a true positive
        tabletype (str, optional): Type of table to calculate metrics for. Defaults to 'tiss'.
        saveas (str, optional): Path to save the figure. If None, display only.
    Returns:
        pd.DataFrame: Table with metrics for each data source
    """
    # Subset to associations tested in sufficient number of sources
    df = df[df['likely_tested_in_n_sources'] >= min_tested_sources].copy()

    # Create all possible combinations
    if tabletype == 'tiss':
        names = ['Tissue', 'Gene']
    elif tabletype == 'tisscd':
        names = ['Tissue', 'Gene', 'Cancer_Driver']
    
    # Get relevant columns (in_ columns without lenient)
    source_columns = [col for col in df.columns if col.startswith('in_') and 'lenient' not in col and col != "in_Srivatsa_CERES"]
    
    
    
    # Calculate metrics for each source
    metrics = []
    for source in source_columns:
        # only consider associations that were likely tested by that resource
        if source != 'in_PLMCECS':
            df_complete = df.loc[df[f"likely_tested_in_{source.split("_")[1]}"]][names+ source_columns]
        else:
            df_complete = df[names+ source_columns]
        # Create mask for hits in other sources
        other_sources = [col for col in source_columns if col != source]
        other_hits = df_complete[other_sources].sum(axis=1) >= min_hits_sources
        
        # Calculate metrics
        true_positives = sum(df_complete[source] & other_hits)
        false_positives = sum(df_complete[source] & ~other_hits)
        false_negatives = sum(~df_complete[source] & other_hits)
        
        # Calculate derived metrics
        sensitivity = true_positives / (true_positives + false_negatives) if (true_positives + false_negatives) > 0 else 0
        precision = true_positives / (true_positives + false_positives) if (true_positives + false_positives) > 0 else 0
        
        metrics.append({
            'Source': source,
            'True_Positives': true_positives,
            'False_Positives': false_positives,
            'False_Negatives': false_negatives,
            'Sensitivity': sensitivity,
            'Precision': precision
        })
    
    if saveas is not None:
        pd.DataFrame(metrics).to_csv(saveas + ".csv", index=False)
    return pd.DataFrame(metrics)

def plot_sensitivity(df, base_color=colorblindfr["main"][2], saveas=None, y_label_add=""):
    """Create a bar plot comparing sensitivities between two sets of metrics.
    
    Args:
        df (pd.DataFrame): Metrics dataframe
        saveas (str, optional): Path to save the figure. If None, display only.
    """
    setup_matplotlib()

    # Prepare data and sort by high sensitivity
    df = df.sort_values('Sensitivity', ascending=False)

    sources = df['Source'].str.replace('in_', '').str.replace('_', ' ').str.replace(" strict", "")
    sens = df['Sensitivity']
    
    # Set up the plot
    fig, ax = plt.subplots(figsize=FIG_SENSITIVITY)

    # Set the width of each bar and positions of the bars
    width = 0.5
    x = np.arange(len(sources))
    # Create bars
    rects = ax.bar(x, sens, width, color=base_color)
    
    # Customize the plot
    ax.set_xticks(x)
    ax.set_xticklabels(sources, rotation=90)
    set_plot_fontsizes(ax, x_label="", y_label="Sensitivity" + y_label_add, title=None)

    # Adjust layout and save
    plt.tight_layout()
    
    if saveas is not None:
        plt.savefig(saveas + ".png", dpi=300, bbox_inches='tight')
        plt.savefig(saveas + ".pdf", bbox_inches='tight')
        plt.close()
        df.to_csv(saveas + "_data.csv", index=True)

def plot_sensitivity_comparison(df_low, df_high, min_sources, base_color=colorblindfr["main"][2], saveas=None, y_label_add=""):
    """Create a bar plot comparing sensitivities between two sets of metrics.
    
    Args:
        df_low (pd.DataFrame): Metrics dataframe with lower threshold
        df_high (pd.DataFrame): Metrics dataframe with higher threshold
        saveas (str, optional): Path to save the figure. If None, display only.
    """
    setup_matplotlib()

    # Prepare data and sort by high sensitivity
    df_low = df_low.sort_values('Sensitivity', ascending=False)
    df_high = df_high.set_index('Source').reindex(df_low['Source']).reset_index()
    
    sources = df_low['Source'].str.replace('in_', '').str.replace('_', ' ').str.replace(" strict", "")
    sens_low = df_low['Sensitivity']
    sens_high = df_high['Sensitivity']
    
    # Set up the plot
    fig, ax = plt.subplots(figsize=FIG_SENSITIVITY)

    # Set the width of each bar and positions of the bars
    width = 0.35
    x = np.arange(len(sources))
    # Create lighter version by converting to RGBA and increasing lightness
    base_rgb = matplotlib.colors.to_rgba(base_color)
    factor = 0.3 + (0.7 * 0.3)
    r = min(1.0, base_rgb[0] + (1 - base_rgb[0]) * (1 - factor))
    g = min(1.0, base_rgb[1] + (1 - base_rgb[1]) * (1 - factor))
    b = min(1.0, base_rgb[2] + (1 - base_rgb[2]) * (1 - factor))
    light_color = (r, g, b)
    # Create bars
    rects1 = ax.bar(x - width/2, sens_low, width, label=f'minimum {min_sources} sources', color=base_color)
    rects2 = ax.bar(x + width/2, sens_high, width, label='all sources', color=light_color)
    
    # Customize the plot
    ax.set_xticks(x)
    ax.set_xticklabels(sources)
    set_plot_fontsizes(
        ax,
        x_label="",
        y_label="Sensitivity" + y_label_add,
        title=None,
        legend=True,
        legend_title="Likely tested in",
    )

    # Adjust layout and save
    plt.tight_layout()

    if saveas is not None:
        plt.savefig(saveas + ".png", dpi=300, bbox_inches='tight')
        plt.savefig(saveas + ".pdf", bbox_inches='tight')
        plt.close()

def create_flow_data(df, target_name):
    in_columns = [col for col in df.columns if col.startswith('in_')]
    flows = []
    
    for col in in_columns:
        true_count = df[col].sum()
        if true_count > 0:  # Only include non-zero flows
            flows.append({
                'source': col,
                'target': target_name,
                'value': int(true_count)
            })
    
    return pd.DataFrame(flows)


def parse_arguments():
    parser = argparse.ArgumentParser(description="Generate plots for gold standard dataset intersections")
    parser.add_argument("--tiss_assoc_table", required=True, help="Tissue associations table")
    parser.add_argument("--tisscd_assoc_table", required=True, help="Tissue-cancer driver associations table")
    parser.add_argument("--tfs", default=None, help='Table of transcription factor genes')
    parser.add_argument("--all_genes", required=True, help="Table of all genes")
    parser.add_argument("--cosmic_census", default=None, help='Table of cosmic census genes')
    parser.add_argument("--output_dir", default=".", help="Output directory")
    return parser.parse_args()

def plot_optimized_network(df, tissue_colors, tfs=set(), prop_threshold=0.5, source_threshold=3, saveas=None):
    """Create an optimized bipartite network visualization where genes are positioned near their tissue.
    
    Args:
        df (pd.DataFrame): Table containing tissue-gene associations
        tissue_colors (dict): Dictionary mapping tissues to colors
        tfs (set, optional): Set of transcription factors
        prop_threshold (float): Minimum proportion_true_strict threshold
        source_threshold (int): Minimum found_in_n_sources_strict threshold
        saveas (str, optional): Path to save the figure. If None, display only.
    """
    # Check if this is a tissue-cancer driver-gene table
    is_tripartite = 'Cancer_Driver' in df.columns

    # Filter associations based on thresholds
    if prop_threshold is not None and source_threshold is not None:
        filtered_df = df[
            (df['proportion_true_strict'] >= prop_threshold) &
            (df['found_in_n_sources_strict'] >= source_threshold)
        ].copy()
    else:
        filtered_df = df.copy()

    filtered_df.to_csv(saveas + "_data.csv", index=False)
    
    # Call plot_network with appropriate network type
    plot_network(filtered_df, 
                tissue_colors=tissue_colors,
                network_type='tripartite' if is_tripartite else 'bipartite',
                tfs=tfs,
                saveas=saveas)
    
    

def plot_context_distribution(df, base_color, column_context="Tissue", column_numbers="found_in_n_sources_strict", xlabel="No. of hits", legend_title = 'No. of studies', show_max_ncol=None, saveas=None):
    """Create a horizontal stacked bar plot showing the distribution of hits across tissues.
    
    Args:
        df (pd.DataFrame): DataFrame containing column_context and column_numbers columns
        base_color (str): Base color for the stacked bars
        column_context (str): Column name to use for the y-axis categories (default: 'Tissue')
        column_numbers (str): Column name to use for the x-axis categories (default: 'found_in_n_sources_strict')
        show_max_ncol (int, optional): If provided, show only the top N categories with most hits
        saveas (str, optional): Path to save the figure. If None, display only.
    """
    # Create a pivot table counting occurrences for each category and number of sources
    pivot_data = pd.crosstab(df[column_context], df[column_numbers])
    
    # Sort categories by total number of hits (descending)
    pivot_data['total'] = pivot_data.sum(axis=1)
    pivot_data = pivot_data.sort_values('total', ascending=False)  # Sort descending to get top N
    
    # If show_max_ncol is provided, keep only the top N categories
    if show_max_ncol is not None:
        pivot_data = pivot_data.head(show_max_ncol)
    
    # Sort ascending for plot (to have highest values at top)
    pivot_data = pivot_data.sort_values('total', ascending=True)
    pivot_data = pivot_data.drop('total', axis=1)

    setup_matplotlib()

    n_rows = len(pivot_data)
    fig, ax = plt.subplots(
        figsize=(FIG_STACKED_BAR[0], max(5.0, n_rows * CONTEXT_BARH_ROW_INCH))
    )

    # Plot stacked bars
    # Create a linear color palette around the base color
    # Convert hex to RGB and create a gradient
    base_rgb = matplotlib.colors.to_rgb(base_color)
    # Create lighter and darker versions by adjusting the RGB values
    n_colors = len(pivot_data.columns)
    colors = []
    for i in range(n_colors):
        # Linear interpolation between lighter and base color
        factor = 0.3 + (0.7 * i / (n_colors - 1)) if n_colors > 1 else 0.5
        r = min(1.0, base_rgb[0] + (1 - base_rgb[0]) * (1 - factor))
        g = min(1.0, base_rgb[1] + (1 - base_rgb[1]) * (1 - factor))
        b = min(1.0, base_rgb[2] + (1 - base_rgb[2]) * (1 - factor))
        colors.append((r, g, b))
    pivot_data.plot(kind='barh', stacked=True, ax=ax, 
                   color=colors)

    set_plot_fontsizes(ax, x_label=xlabel, y_label="Context", legend=False)
    legend_labels = pivot_data.columns
    ax.legend(
        legend_labels,
        title=legend_title,
        bbox_to_anchor=(1.05, 1),
        loc='upper left',
        fontsize=fontsizes[2],
        title_fontsize=fontsizes[2],
        frameon=False,
    )

    plt.tight_layout()
    
    if saveas is not None:
        plt.savefig(saveas + ".png", dpi=300, bbox_inches='tight')
        plt.savefig(saveas + ".pdf", bbox_inches='tight')
        plt.close()

def plot_tested_sources_distribution(df, bar_color, saveas=None):
    """Create a bar plot showing the distribution of likely_tested_in_n_sources.
    
    Args:
        df (pd.DataFrame): DataFrame containing the 'likely_tested_in_n_sources' column
        bar_color (str): Color for the bars
        saveas (str, optional): Path to save the figure. If None, display only.
    """
    setup_matplotlib()

    # Get value counts and sort by index
    counts = df['likely_tested_in_n_sources'].value_counts().sort_index()

    # Create the plot
    fig, ax = plt.subplots(figsize=FIG_TESTED_SOURCES)

    # Plot bars
    counts.plot(kind='bar', color=bar_color, ax=ax)
    
    # Customize labels
    labels = ax.get_xticklabels()
    new_labels = []
    for label in labels:
        if label.get_text() == '1':
            new_labels.append('PLMCECS only')
        else:
            new_labels.append(label.get_text())
    ax.set_xticklabels(new_labels, rotation=0)

    set_plot_fontsizes(
        ax,
        x_label="No. of studies",
        y_label="No. of tested assoc.",
    )

    plt.tight_layout()
    
    if saveas is not None:
        plt.savefig(saveas + ".png", dpi=300, bbox_inches="tight")
        plt.savefig(saveas + ".pdf", bbox_inches="tight")
        plt.close()
        counts.to_csv(saveas + "_data.csv", index=True)

def main():
    args = parse_arguments()
    os.makedirs(args.output_dir, exist_ok=True)

    def out(name: str) -> str:
        return os.path.join(args.output_dir, name)

    # Read the tables
    tiss_assoc_table = pd.read_csv(args.tiss_assoc_table)
    tisscd_assoc_table = pd.read_csv(args.tisscd_assoc_table)
    all_genes_df = pd.read_csv(args.all_genes)
    background_genes = set(tiss_assoc_table["Gene"].dropna().astype(str).unique())

    if args.tfs is not None:
        tfs_table = pd.read_csv(args.tfs)
        tfs = get_tfs(tfs_table)
    else:
        tfs = set()
    
    # Get column names for plotting
    tiss_in_columns = [col for col in tiss_assoc_table.columns if col.startswith('in_')]
    # don't include Srivatsa_CERES in tisscd_in_columns because their main paper as about using essentiality data from RNAi instead of CRISPR
    tisscd_in_columns = [col for col in tisscd_assoc_table.columns if col.startswith('in_') and col != "in_Srivatsa_CERES"]
    
    # for upsetplots plot all associations
    df_tiss = tiss_assoc_table
    df_tisscd = tisscd_assoc_table

    # print and plot some stats
    # number of associations that are hits in only a single resource vs. at least two
    a = df_tiss.loc[df_tiss['found_in_n_sources_strict'] >= 1]
    print(f">>>There are overall {a.shape[0]} unique strict tissue context associations.")
    print("Number of tissue context associations that were tested in at least X resources:")
    print(a['likely_tested_in_n_sources'].value_counts().sort_index())
    print("Number of tissue context associations that are hits in X resources:")
    print(a['found_in_n_sources_strict'].value_counts().sort_index())
    print("Number of tissue context associations that were hits in at least 2 resources:")
    print(a.loc[a['found_in_n_sources_strict'] >= 2].shape[0])
    

    b = df_tisscd.loc[df_tisscd['found_in_n_sources_strict'] >= 1].copy()
    print(f">>>There are overall {b.shape[0]} unique strict tissue-cancer driver context associations.")
    print("Number of tissue-cancer driver context associations that were tested in at least X resources:")
    print(b['likely_tested_in_n_sources'].value_counts().sort_index())
    print("Number of tissue-cancer driver context associations that are hits in X resources:")
    print(b['found_in_n_sources_strict'].value_counts().sort_index())
    print("Number of tissue-cancer driver context associations that were hits in at least 2 resources:")
    print(b.loc[b['found_in_n_sources_strict'] >= 2].shape[0])

    plot_tested_sources_distribution(
        a, colorblindfr["main"][2], saveas=out("Figure2_tiss_tested_sources")
    )
    plot_tested_sources_distribution(
        b, colorblindfr["main"][3], saveas=out("Figure2_tisscd_tested_sources")
    )

    a['Tissue_short'] = a['Tissue'].map(shorten_tissues_Pacini)
    plot_context_distribution(a, colorblindfr["main"][2], column_context="Tissue_short", column_numbers="likely_tested_in_n_sources", xlabel="No. of associations\n that are hits in at least one study", legend_title='No. of studies\nthat tested association', show_max_ncol=None, saveas=out("tiss_hit_tested_distribution"))
    b["Tissue_CD"] = b["Tissue"].map(shorten_tissues_Pacini) + " " + b["Cancer_Driver"]
    plot_context_distribution(b, colorblindfr["main"][3], column_context="Tissue_CD", column_numbers="likely_tested_in_n_sources", xlabel="No. of associations\n that are hits in at least one study", legend_title='No. of studies\nthat tested association', show_max_ncol=20, saveas=out("tisscd_hit_tested_distribution"))


    # Generate upsetplots
    plot_intersect_upset(
        df_tiss,
        [i for i in tiss_in_columns if "lenient" not in i],
        saveas=out("Figure2_upsetplot_tiss_strict"),
    )

    plot_intersect_upset(
        df_tisscd,
        [i for i in tisscd_in_columns if "lenient" not in i],
        saveas=out("Figure2_upsetplot_tisscd_strict"),
        figsize=(4.5,3.2)
    )

    # focus on oncogene addictions
    cosmic_classification = pd.read_csv(args.cosmic_census)
    oncos = cosmic_classification.loc[~cosmic_classification["Role in Cancer"].isna()]
    oncos = oncos.loc[oncos["Role in Cancer"].str.contains("oncogene")]
    # remove oncogenes that can also be tumor suppressors
    oncos = oncos.loc[~oncos["Role in Cancer"].str.contains("TSG")][
        "Gene Symbol"
    ].unique()
    b = df_tisscd.loc[(df_tisscd['Cancer_Driver'].isin(oncos)) & (df_tisscd['Cancer_Driver'] == df_tisscd['Gene'])]
    b.to_csv(out("oncogene_addict.csv"), index=False)
    plot_intersect_upset(
        b,
        [i for i in tisscd_in_columns if "lenient" not in i],
        saveas=out("Figure2_upsetplot_tisscd_strict_oncogene_addiction"),
        figsize=(3.0,3.2)
    )

    
    # define gold-standard sets
    # only plot associations that are hits in at least 2 resources
    df_tiss = tiss_assoc_table.loc[
        tiss_assoc_table["found_in_n_sources_strict"] >= 2
    ]
    df_tisscd = tisscd_assoc_table.loc[
        tisscd_assoc_table["found_in_n_sources_strict"] >= 2
    ]

    plot_distr_prop_found(
        df_tiss,
        base_color=colorblindfr["main"][2],
        prop_col="proportion_true_strict",
        foundin_col="found_in_n_sources_strict",
        ylabel="No. of tissue associations",
        saveas=out("Figure2_proportion_true_tiss_strict"),
    )

    plot_distr_prop_found(
        df_tisscd,
        base_color=colorblindfr["main"][3],
        prop_col="proportion_true_strict",
        foundin_col="found_in_n_sources_strict",
        ylabel="No. of tissue-cancer driver associations",
        saveas=out("Figure2_proportion_true_tisscd_strict"),
    )

    # gold-standard sets
    tiss_assoc_goldstandard = tiss_assoc_table.loc[(tiss_assoc_table["is_goldstandard_strict"] == True)]
    tisscd_assoc_goldstandard = tisscd_assoc_table.loc[(tisscd_assoc_table["is_goldstandard_strict"] == True)]
    print(">>>Gold-standard sets")
    print(f"No. of tissue associations in gold-standard: {tiss_assoc_goldstandard.shape[0]}")
    print(f"No. of tissue-cancer driver associations in gold-standard: {tisscd_assoc_goldstandard.shape[0]}")
    gs_tfs = set(tiss_assoc_goldstandard.Gene).intersection(tfs)
    print(f"The tissue context goldstandard associations contain {len(gs_tfs)} transcription factors.")
    # Calculate sensitivity metrics for the gold-standard set
    # since this is already filtered for number of hits and proportion of hits, I can set the parameters for min_tested_sources and min_hits_sources to 1
    sens_tiss = calculate_validation_metrics(
        tiss_assoc_goldstandard,
        min_tested_sources=1,
        min_hits_sources=1,
        tabletype="tiss",
        saveas=out("goldstandard_sensitivity_tiss"),
    )
    sens_tisscd = calculate_validation_metrics(
        tisscd_assoc_goldstandard,
        min_tested_sources=1,
        min_hits_sources=1,
        tabletype="tisscd",
        saveas=out("goldstandard_sensitivity_tisscd"),
    )

    plot_sensitivity(
        sens_tiss,
        base_color=colorblindfr["main"][2],
        saveas=out("Figure2_goldstandard_sensitivity_tiss"),
        y_label_add="\n(tissue)",
    )
    plot_sensitivity(
        sens_tisscd,
        base_color=colorblindfr["main"][3],
        saveas=out("Figure2_goldstandard_sensitivity_tisscd"),
        y_label_add="\n(tissue-cancer driver)",
    )

    # TF enrichment: category TF vs set = gold-standard tissue genes; universe = all_genes
    background = _gene_str_set(background_genes)
    cat_to_genes = {"TF": _gene_str_set(tfs) & background}
    set_to_genes = {
        "goldstandard_tiss": _gene_str_set(
            tiss_assoc_goldstandard["Gene"].unique()
        )
        & background
    }
    set_id_to_name = {"goldstandard_tiss": "Gold-standard tissue associations"}
    tf_enrichment_tiss = test_enrichment(
        cat_to_genes, set_to_genes, set_id_to_name, background
    )
    tf_enrichment_tiss.to_csv(
        out("goldstandard_tiss_tf_enrichment.csv"), index=False
    )

    # Generate different visualizations of the tissue-gene associations
    plot_optimized_network(
        tiss_assoc_goldstandard,
        tissue_colors,
        tfs=tfs,
        prop_threshold=0.75,
        source_threshold=4,
        saveas=out("Figure2_goldstandard_tiss_network"),
    )
    plot_optimized_network(
        tisscd_assoc_goldstandard,
        tissue_colors,
        tfs=tfs,
        prop_threshold=None,
        source_threshold=None,
        saveas=out("Figure2_goldstandard_tisscd_network"),
    )
    # plot_bipartite_network(tiss_assoc_table, prop_threshold=0.75, source_threshold=4, layouts=['bipartite'], saveas="tiss_network_bipartite")

if __name__ == "__main__":
    main()
