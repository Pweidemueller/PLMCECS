#!/usr/bin/env python

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse

from modules.basic_variables import *
from modules.data_wrangling_functions import softplus
from modules.plotting_functions import gene_category_color_map


def load_data(essentiality_file, softplus_coeffs_file):
    """
    Load the essentiality scores and softplus coefficients files.

    Args:
        essentiality_file (str): Path to essentiality_scores.csv file.
        softplus_coeffs_file (str): Path to softplus_mean_std_fit_coeffs.csv file.

    Returns:
        tuple: A tuple containing the essentiality DataFrame and softplus coefficients DataFrame.
    """
    essentiality_wide = pd.read_csv(essentiality_file)
    coeffs_df = pd.read_csv(softplus_coeffs_file)

    return essentiality_wide, coeffs_df


def calculate_statistics(essentiality_wide):
    """
    Calculate mean, std, and variance of essentiality scores across cell lines,
    and find indices for core-essential and never-essential genes.

    Args:
        essentiality_wide (pandas.DataFrame): DataFrame with Gene, gene_type columns
            and cell line columns.

    Returns:
        tuple: A tuple containing (mus, stds, vars, ce_ind, ne_ind)
    """
    # Get cell line columns (all columns except Gene and gene_type)
    cell_line_cols = [
        col for col in essentiality_wide.columns if col not in ["Gene", "gene_type"]
    ]

    # Calculate statistics across cell lines
    mus = essentiality_wide[cell_line_cols].values.mean(axis=1)
    stds = essentiality_wide[cell_line_cols].values.std(axis=1)
    vars = essentiality_wide[cell_line_cols].values.var(axis=1)

    # Find indices for core-essential and never-essential genes
    ce_ind = essentiality_wide.loc[
        essentiality_wide.gene_type.isin(["CE"])
    ].index.values
    ne_ind = essentiality_wide.loc[
        essentiality_wide.gene_type.isin(["NE"])
    ].index.values

    return mus, stds, vars, ce_ind, ne_ind


def plot_essentiality_var_relationship(mus, stds, vars, ce_ind, ne_ind, outputdir):
    """
    Plots the relationship between mean essentiality scores and variance/standard deviation
    of essentiality scores across all cell lines.

    Args:
        mus (numpy.ndarray): Array of mean essentiality scores of genes across all cell lines.
        stds (numpy.ndarray): Array of standard deviations of essentiality scores of genes across all cell lines.
        vars (numpy.ndarray): Array of variances of essentiality scores of genes across all cell lines.
        ce_ind (numpy.ndarray): Array of indices corresponding to core-essential genes.
        ne_ind (numpy.ndarray): Array of indices corresponding to never-essential genes.
        outputdir (str): Directory path where the output plots will be saved.

    Returns:
        None
    """
    # Plot mean vs variance
    fig, ax = plt.subplots(1, 1, figsize=(3, 3))
    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        vars[~np.isin(np.arange(vars.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="lightgray",
        alpha=0.5,
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ne_ind],
        vars[ne_ind],
        color=gene_category_color_map["never_essential"],
        alpha=0.5,
        label="never-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ce_ind],
        vars[ce_ind],
        color=gene_category_color_map["core_essential"],
        alpha=0.5,
        label="core-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    set_plot_fontsizes(
        ax,
        x_label="Mean essentiality score\nacross cell lines",
        y_label="Variance of essentiality scores\nacross cell lines",
    )
    ax.legend(fontsize=fontsizes[2], frameon=False)
    plt.tight_layout()
    plt.savefig(outputdir + "mean_var_CENE.png", dpi=1200, bbox_inches="tight")
    plt.savefig(outputdir + "mean_var_CENE.pdf", dpi=1200, bbox_inches="tight")
    plt.close()

    # Plot mean vs standard deviation
    fig, ax = plt.subplots(1, 1, figsize=(3, 3))
    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        stds[~np.isin(np.arange(stds.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="lightgray",
        alpha=0.5,
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ne_ind],
        stds[ne_ind],
        color=gene_category_color_map["never_essential"],
        alpha=0.5,
        label="never-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ce_ind],
        stds[ce_ind],
        color=gene_category_color_map["core_essential"],
        alpha=0.5,
        label="core-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    set_plot_fontsizes(
        ax,
        x_label="Mean essentiality score\nacross cell lines",
        y_label="Std of essentiality scores\nacross cell lines",
    )
    ax.legend(fontsize=fontsizes[2], frameon=False)
    plt.tight_layout()
    plt.savefig(outputdir + "mean_std_CENE.png", dpi=1200, bbox_inches="tight")
    plt.savefig(outputdir + "mean_std_CENE.pdf", dpi=1200, bbox_inches="tight")
    plt.close()


def plot_softplus_fit(
    mus, stds, ce_ind, ne_ind, coeffs_df, essentiality_wide, outputdir
):
    """
    Plots the softplus fit to the mean-std relationship.

    Args:
        mus (numpy.ndarray): Array of mean essentiality scores of genes across all cell lines.
        stds (numpy.ndarray): Array of standard deviations of essentiality scores of genes across all cell lines.
        ce_ind (numpy.ndarray): Array of indices corresponding to core-essential genes.
        ne_ind (numpy.ndarray): Array of indices corresponding to never-essential genes.
        coeffs_df (pandas.DataFrame): DataFrame containing the softplus coefficients.
        essentiality_wide (pandas.DataFrame): Same table used to compute mus/stds (Gene, gene_type, ...).
        outputdir (str): Directory path where the output plot will be saved.

    Also writes ``Figure1_mean_std_CENE_softplusfit_data.csv`` with per-gene
    mean/std and repeated fit and axis-limit columns for reproducing the figure.

    Returns:
        None
    """
    # Recalculate linear fit from the data
    x = mus[np.append(ne_ind, ce_ind)]
    y = stds[np.append(ne_ind, ce_ind)]
    coeffs = np.polyfit(x, y, deg=1)

    # Extract softplus coefficients from the DataFrame
    coeffs_dict = dict(zip(coeffs_df["parameter"], coeffs_df["value"]))
    k = coeffs_dict["softplus_k"]
    beta = coeffs_dict["softplus_beta"]
    offset = coeffs_dict["softplus_offset"]

    # Create the plot
    fig, ax = plt.subplots(1, 1, figsize=(3.5, 3.5))
    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        stds[~np.isin(np.arange(stds.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="lightgray",
        alpha=0.5,
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ne_ind],
        stds[ne_ind],
        color=gene_category_color_map["never_essential"],
        alpha=0.5,
        label="never-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )
    ax.scatter(
        mus[ce_ind],
        stds[ce_ind],
        color=gene_category_color_map["core_essential"],
        alpha=0.5,
        label="core-essentials",
        linewidth=0,
        edgecolors="none",
        s=5,
        rasterized=True,
    )

    # Plot linear and softplus fits
    x_min = mus.min() - 0.2
    x_max = mus.max() + 0.2
    x_lin = np.linspace(x_min, x_max, 100)
    y_linear_fit = coeffs[0] * x_lin + coeffs[1]
    ax.plot(x_lin, y_linear_fit, label="linear fit", color="gray")
    y_softplus = softplus(x_lin, k, beta, offset)
    ax.plot(x_lin, y_softplus, label="softplus fit", color="black")

    # Calculate y-values for mu=0 and mu=1 using linear fit
    y_at_mu0 = coeffs[0] * 0 + coeffs[1]
    y_at_mu1 = coeffs[0] * 1 + coeffs[1]

    # Calculate y-axis limits for vertical lines and final axis limits
    # Y range: include all stds data and fit line values
    y_data_min = stds.min()
    y_data_max = stds.max()
    y_fit_min = min(y_linear_fit.min(), y_softplus.min())
    y_fit_max = max(y_linear_fit.max(), y_softplus.max())
    y_min = min(y_data_min, y_fit_min)
    y_max = max(y_data_max, y_fit_max)

    # Add vertical dashed lines at mu=0 and mu=1
    # Vertical line at mu=0 from bottom to horizontal line at y=linear_fit(0)
    ax.plot(
        [0, 0],
        [y_min, y_at_mu0],
        color="gray",
        linestyle="--",
        linewidth=0.8,
    )
    # Vertical line at mu=1 from bottom to horizontal line at y=linear_fit(1)
    ax.plot(
        [1, 1],
        [y_min, y_at_mu1],
        color="gray",
        linestyle="--",
        linewidth=0.8,
    )

    # Add horizontal dashed lines
    # Horizontal line at y=linear_fit(0) from y-axis (x=0) to vertical line at mu=0 (x=0)
    # Since both are at x=0, draw from x_min to x=0
    ax.plot(
        [x_min, 0],
        [y_at_mu0, y_at_mu0],
        color="gray",
        linestyle="--",
        linewidth=0.8,
    )

    # Horizontal line at y=linear_fit(1) from y-axis (x=0) to vertical line at mu=1 (x=1)
    ax.plot(
        [x_min, 1],
        [y_at_mu1, y_at_mu1],
        color="gray",
        linestyle="--",
        linewidth=0.8,
    )

    set_plot_fontsizes(
        ax,
        x_label="Mean essentiality score\nacross cell lines",
        y_label="Std of essentiality scores\nacross cell lines",
    )
    ax.legend(fontsize=fontsizes[2], loc="lower right", frameon=False)
    plt.tight_layout()

    # Set axis limits to match data range exactly (no padding) after tight_layout
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)

    reproduction_df = pd.DataFrame(
        {
            "Gene": essentiality_wide["Gene"].values,
            "gene_type": essentiality_wide["gene_type"].values,
            "mean_essentiality": mus,
            "std_essentiality": stds,
            "linear_slope": coeffs[0],
            "linear_intercept": coeffs[1],
            "softplus_k": k,
            "softplus_beta": beta,
            "softplus_offset": offset,
        }
    )
    reproduction_csv = outputdir + "Figure1_mean_std_CENE_softplusfit_data.csv"
    reproduction_df.to_csv(reproduction_csv, index=False)

    plt.savefig(
        outputdir + "Figure1_mean_std_CENE_softplusfit.png",
        dpi=1200,
        bbox_inches="tight",
    )
    plt.savefig(
        outputdir + "Figure1_mean_std_CENE_softplusfit.pdf",
        dpi=1200,
        bbox_inches="tight",
    )
    plt.close()


def main(args):
    """
    Main function to recreate plots from prepare_PLMCECS_input.py outputs.

    Args:
        args: Command line arguments containing file paths and output directory.
    """
    setup_matplotlib()

    # Load data
    essentiality_wide, coeffs_df = load_data(
        args.essentiality_scores, args.softplus_coeffs
    )

    # Calculate statistics
    mus, stds, vars, ce_ind, ne_ind = calculate_statistics(essentiality_wide)

    # Create plots
    plot_essentiality_var_relationship(mus, stds, vars, ce_ind, ne_ind, args.outputdir)
    plot_softplus_fit(
        mus, stds, ce_ind, ne_ind, coeffs_df, essentiality_wide, args.outputdir
    )


def parse_arguments():
    """
    Parse command line arguments.

    Returns:
        argparse.Namespace: Parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Recreate plots from prepare_PLMCECS_input.py outputs."
    )
    parser.add_argument(
        "--essentiality_scores",
        type=str,
        required=True,
        help="Path to essentiality_scores.csv file (output from prepare_PLMCECS_input.py)",
    )
    parser.add_argument(
        "--softplus_coeffs",
        type=str,
        required=True,
        help="Path to softplus_mean_std_fit_coeffs.csv file (output from prepare_PLMCECS_input.py)",
    )
    parser.add_argument(
        "--outputdir",
        type=str,
        required=True,
        help="Output directory for the plots",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_arguments()
    main(args)
