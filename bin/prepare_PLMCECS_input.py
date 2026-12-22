#!/usr/bin/env python

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse

import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42

from modules.basic_variables import *
from modules.data_wrangling_functions import *


def count_nb_clns_context(modelmatrix):
    """
    Count the number of cell lines per context.

    Args:
        modelmatrix (pandas.DataFrame):  The model matrix containing annotation of contexts in the cell lines.

    Returns:
        pandas.DataFrame: A DataFrame containing the count of cell lines per context.
            The DataFrame has the following columns:
                - 'context': The shortened context name.
                - 'n_cls': The number of cell lines in the context.
                - 'context_long': The original context name.
                - 'context_type': The type of the context ('complex' or 'clean').
    """
    cont_ncls = (
        modelmatrix.drop(columns="dummyID")
        .sum(axis=0)
        .to_frame()
        .reset_index()
        .rename(columns={"index": "context", 0: "n_cls"})
        .sort_values("n_cls")
    )
    cont_ncls["context_long"] = cont_ncls.context
    cont_ncls.context = [shorten_context_name(i) for i in cont_ncls.context]
    cont_ncls["context_type"] = [
        "complex" if "AND" in i or "SPACE" in i else "clean" for i in cont_ncls.context
    ]

    return cont_ncls


def load_files(modelmatrix_file, essentiality_file, goldstandards_files):
    """
    Load files required for PLMCECS input.

    Args:
        modelmatrix_file (str): Path to the model matrix file.
        essentiality_file (str): Path to the file containing essentiality scores.
        goldstandards_files (dict): Dictionary containing paths to the core- and never-essential gold standard files.

    Returns:
        tuple: A tuple containing the loaded model matrix, essentiality scores, and gold standards.

    """
    modelmatrix = pd.read_csv(modelmatrix_file)
    essentiality = pd.read_csv(essentiality_file)

    ceg, neg = load_coreneveressentials(
        goldstandards_files["CEG"], goldstandards_files["NEG"]
    )
    goldstandards = {"CEG": ceg, "NEG": neg}

    return (modelmatrix, essentiality, goldstandards)


def print_context_info(contexts):
    """
    Prints information about the different types of contexts in the given list.

    Args:
        contexts (list): A list of all contexts in the model matrix.

    Returns:
        None
    """
    # extract cancer drivers present in clean contexts
    cds = np.unique([i.split(':')[1].replace('TRUE', "") for i in contexts if ":" in i and "AND" not in i and "SPACE" not in i])


    print(
        "Number of clean tissue contexts: {}".format(
            len([i for i in contexts if "Tissue" in i and ":" not in i])
        ),
    )
    print(
        "Number of clean cancer driver contexts: {}".format(
            len(
                [
                    i
                    for i in contexts
                    if ":" in i and "AND" not in i and "SPACE" not in i
                ]
            )
        )
    )
    print(
        "Number of unique cancer drivers in clean contexts: {}".format(len(cds))
    )
    print(
        "Number of complex contexts: {}".format(
            len([i for i in contexts if "AND" in i or "SPACE" in i])
        )
    )


def print_basic_info(modelmatrix, essentiality_wide):
    """
    Prints basic information about the input data.

    Args:
        modelmatrix (numpy.ndarray): The model matrix.
        essentiality_wide (numpy.ndarray): The wide format of the essentiality data.

    Returns:
        None
    """
    print(f"Number of genes: {essentiality_wide.shape[0]}")
    print(f"Number of cell lines: {essentiality_wide.shape[1]-2}")
    print(f"Number of contexts: {modelmatrix.shape[1]-1}")


def subset_celllines(modelmatrix, essentiality):
    """
    Subset the essentiality data based on the cell lines present in the model matrix.

    Args:
        modelmatrix (pandas.DataFrame): The model matrix containing annotation of contexts in the cell lines.
        essentiality (pandas.DataFrame): The essentiality data.

    Returns:
        pandas.DataFrame: The subset of essentiality data that corresponds to the cell lines present in the model matrix.
    """
    clns_use = modelmatrix.dummyID.unique()
    essentiality = essentiality.loc[essentiality.dummyID.isin(clns_use)]
    return essentiality


def plot_essentiality_var_relationship(mus, stds, vars, ce_ind, ne_ind, outputdir):
    """
    Plots the relationship between mean essentiality scores and variance/standard deviation of essentiality scores
    across all cell lines.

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
    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        vars[~np.isin(np.arange(vars.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="gray",
        alpha=0.5,
    )
    ax.scatter(
        mus[ne_ind],
        vars[ne_ind],
        color=colors_palette[3],
        alpha=0.5,
        label="never-essentials",
    )
    ax.scatter(
        mus[ce_ind],
        vars[ce_ind],
        color=colors_palette[0],
        alpha=0.5,
        label="core-essentials",
    )
    set_plot_fontsizes(
        ax,
        x_label="Mean essentiality score\nacross all cell lines",
        y_label="Variance of essentiality scores\nacross all cell lines",
    )
    ax.legend(fontsize=fontsizes[2])
    plt.tight_layout()
    plt.savefig(outputdir + "mean_var_CENE.png", dpi=300)

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        stds[~np.isin(np.arange(stds.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="gray",
        alpha=0.5,
    )
    ax.scatter(
        mus[ne_ind],
        stds[ne_ind],
        color=colors_palette[3],
        alpha=0.5,
        label="never-essentials",
    )
    ax.scatter(
        mus[ce_ind],
        stds[ce_ind],
        color=colors_palette[0],
        alpha=0.5,
        label="core-essentials",
    )
    set_plot_fontsizes(
        ax,
        x_label="Mean essentiality score\nacross all cell lines",
        y_label="Standard deviation of essentiality scores\nacross all cell lines",
    )
    ax.legend(fontsize=fontsizes[2])
    plt.tight_layout()
    plt.savefig(outputdir + "mean_std_CENE.png", dpi=300)


def fit_softplus(mus, stds, ce_ind, ne_ind, outputdir, softplus_offset=0.05):
    """
    Fits a softplus function to the mean-std relationship of a set of gene with no added variance due to context-dependency, i.e. core- and never-essential genes.

    Args:
        mus (numpy.ndarray): Array of mean essentiality scores of genes across all cell lines.
        stds (numpy.ndarray):Array of standard deviations of essentiality scores of genes across all cell lines.
        ce_ind (numpy.ndarray): Array of indices corresponding to core-essential genes.
        ne_ind (numpy.ndarray): Array of indices corresponding to never-essential genes.
        outputdir (str): Directory path where the output plot will be saved.
        softplus_offset (float, optional): Offset value for the softplus function. Defaults to 0.05.

    Returns:
        pandas.DataFrame: DataFrame containing the fitted coefficients.

    """
    # fit a linear regression to the never- and core-essentials to get
    # an estimate for mean-std relationship for genes with no added variance due to context essentiality

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    x = mus[np.append(ne_ind, ce_ind)]
    y = stds[np.append(ne_ind, ce_ind)]
    coeffs = np.polyfit(x, y, deg=1)

    # fit beta and scaling factor k using two points on the linear fit above
    # mu0=0 and mu1=1 (expected standard deviation of the average NE and CE gene, respectively)
    mu1 = 1.0
    y1 = mu1 * coeffs[0] + coeffs[1]
    if softplus_offset is None:
        k = (coeffs[1] * np.log2(2 ** (y1 / coeffs[1]) - 1)) / mu1
        beta = (k * np.log(2)) / coeffs[1]
        offset = 0.0
    else:
        k = (
            (coeffs[1] - softplus_offset)
            * np.log2(2 ** ((y1 - softplus_offset) / (coeffs[1] - softplus_offset)) - 1)
        ) / mu1
        beta = (k * np.log(2)) / (coeffs[1] - softplus_offset)
        offset = softplus_offset

    ax.scatter(
        mus[~np.isin(np.arange(mus.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        stds[~np.isin(np.arange(stds.shape[0]), np.concatenate([ce_ind, ne_ind]))],
        color="gray",
        alpha=0.5,
    )
    ax.scatter(
        mus[ne_ind],
        stds[ne_ind],
        color=colors_palette[3],
        alpha=0.5,
        label="never-essentials",
    )
    ax.scatter(
        mus[ce_ind],
        stds[ce_ind],
        color=colors_palette[0],
        alpha=0.5,
        label="core-essentials",
    )
    x_lin = np.linspace(-1, 3, 100)
    ax.plot(x_lin, coeffs[0] * x_lin + coeffs[1], label="linear fit")
    y_softplus = softplus(x_lin, k, beta, offset)
    ax.plot(x_lin, y_softplus, label="softplus fit")
    set_plot_fontsizes(
        ax, x_label="mu across all cell lines", y_label="std across all cell lines"
    )
    ax.legend(fontsize=fontsizes[2])
    plt.tight_layout()
    plt.savefig(outputdir + "mean_std_CENE_softplusfit.png", dpi=300)

    coeffs_dict = {
        "lin_fit_a": coeffs[0],
        "lin_fit_b": coeffs[1],
        "softplus_k": k,
        "softplus_beta": beta,
        "softplus_offset": offset,
    }
    coeffs_df = pd.DataFrame(coeffs_dict.items(), columns=["parameter", "value"])

    return coeffs_df


def calculate_parameters_softplus(essentiality_wide, outputdir):
    """
    Calculate parameters for softplus function.

    Args:
        essentiality_wide (pandas.DataFrame): DataFrame containing essentiality data.
        outputdir (str): Output directory path.

    Returns:
        pandas.DataFrame: DataFrame containing softplus coefficients.
    """

    mus = essentiality_wide.iloc[:, 2:].values.mean(axis=1)
    stds = essentiality_wide.iloc[:, 2:].values.std(axis=1)
    vars = essentiality_wide.iloc[:, 2:].values.var(axis=1)

    # find index of never and core-essential genes
    ce_ind = essentiality_wide.loc[
        essentiality_wide.gene_type.isin(["CE"])
    ].index.values
    ne_ind = essentiality_wide.loc[
        essentiality_wide.gene_type.isin(["NE"])
    ].index.values

    plot_essentiality_var_relationship(mus, stds, vars, ce_ind, ne_ind, outputdir)

    # fit softplus coefficients
    coeffs_df = fit_softplus(mus, stds, ce_ind, ne_ind, outputdir, softplus_offset=0.05)

    return coeffs_df


def prepare_PLMCECS_input(modelmatrix, essentiality, goldstandards, outputdir):
    """
    Prepare input for PLMCECS analysis. Following datafiles are saved in the output directory:
    - A table containing the calculated coefficients of the softplus function fitted on the mean-standard deviation relationship of essentiality scores of core- and never-essential genes.
    - A table containing the essentiality scores of all genes in all cell lines present in the model matrix.
    - A table of number of cell lines per context.
    - A list of all genes.

    Args:
        modelmatrix (pandas.DataFrame):  The model matrix containing annotation of contexts in the cell lines.
        essentiality (pandas.DataFrame): The essentiality data for the genes.
        goldstandards (dict): A dictionary containing the gold standard gene sets.
        outputdir (str): The directory where the output files will be saved.

    Returns:
        None
    """

    ceg = goldstandards["CEG"]
    neg = goldstandards["NEG"]

    cont_ncls = count_nb_clns_context(modelmatrix)

    contexts = [i for i in modelmatrix.columns if i != "dummyID"]
    print_context_info(contexts)

    essentiality = subset_celllines(modelmatrix, essentiality)

    # Genes that are both in the set of core and never-essential genes will be annoated as core essential
    gene_type = {
        gene: ("CE" if gene in ceg else "NE" if gene in neg else "not_annotated")
        for gene in essentiality.Gene.unique()
    }
    essentiality["gene_type"] = essentiality["Gene"].map(gene_type)

    essentiality_wide = essentiality.pivot(
        index=["Gene", "gene_type"], columns="dummyID", values="essentiality_score"
    ).reset_index(drop=False)

    print_basic_info(modelmatrix, essentiality_wide)

    coeffs_df = calculate_parameters_softplus(essentiality_wide, outputdir)

    # save necessary information
    np.savetxt(
        outputdir + "all_genes.txt",
        essentiality_wide.Gene.values,
        delimiter="\t",
        fmt="%s",
    )
    cont_ncls.sort_values(["context_type", "context"]).to_csv(
        outputdir + "ncls_percontext.csv", index=False
    )
    essentiality_wide.to_csv(outputdir + "essentiality_scores.csv", index=False)
    coeffs_df.to_csv(outputdir + "softplus_mean_std_fit_coeffs.csv", index=False)


if __name__ == "__main__":

    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--modelmatrix",
        type=str,
        dest="modelmatrix",
        help="Design matrix for the linear model containing tissue and tissue:cancer driver features",
    )

    argParser.add_argument(
        "--essentialityscores",
        type=str,
        dest="essentialityscores",
        help="Table containing essentiality scores for each gene per cell line in long format",
    )

    argParser.add_argument(
        "--ceg_file",
        type=str,
        dest="ceg_file",
        help="File containing the gold standard core essential genes",
    )

    argParser.add_argument(
        "--neg_file",
        type=str,
        dest="neg_file",
        help="File containing the gold standard never essential genes",
    )

    argParser.add_argument(
        "--outputdir",
        type=str,
        dest="outputdir",
        help="Output directory for the results",
    )

    args = argParser.parse_args()

    goldstandards_files = {"CEG": args.ceg_file, "NEG": args.neg_file}

    modelmatrix, essentiality, goldstandards = load_files(
        args.modelmatrix, args.essentialityscores, goldstandards_files
    )

    prepare_PLMCECS_input(modelmatrix, essentiality, goldstandards, args.outputdir)
