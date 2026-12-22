#!/usr/bin/env python
import argparse
import pandas as pd
import numpy as np


def load_bagel_genes(essen_file, non_essen_file):
    """
    Load essential and non-essential genes from the provided files.

    Args:
        essen_file (str): Path to the file containing essential genes.
        non_essen_file (str): Path to the file containing non-essential genes.

    Returns:
        tuple: A tuple containing lists of essential and non-essential genes.
    """
    BEG = [line.split("\t")[0].strip("\n") for line in open(essen_file).readlines()]
    BNEG = [
        line.split("\t")[0].strip("\n") for line in open(non_essen_file).readlines()
    ]
    return (BEG[1:], BNEG[1:])


def scale(df, essential, non_essential, metric=np.median):
    """
    Scale a DataFrame based on provided essential and non-essential genes.

    Args:
        df (pd.DataFrame): The DataFrame to scale.
        essential (list): List of essential genes.
        non_essential (list): List of non-essential genes.
        metric (function, optional): Function to use to compute the metrics for scaling. Defaults to np.median.

    Returns:
        pd.DataFrame: The scaled DataFrame.
    """
    essential_intersect = list(set(essential).intersection(df.index))
    notessential_intersect = list(set(non_essential).intersection(df.index))

    print(
        f"Of the {df.shape[0]} genes in the essentiality data, {len(essential_intersect)} are core-essential and {len(notessential_intersect)} non-essential genes."
    )

    essential_metric = metric(df.reindex(essential_intersect).dropna(), axis=0)
    non_essential_metric = metric(df.reindex(notessential_intersect).dropna(), axis=0)
    df = df.subtract(non_essential_metric).divide(
        non_essential_metric - essential_metric
    )
    df = df * -1
    return df


def quantileNormalize(df):
    """
    Perform quantile normalization on a DataFrame.

    Args:
        df (pd.DataFrame): The DataFrame to normalize.

    Returns:
        pd.DataFrame: The quantile normalized DataFrame.
    """
    # Sort each cell line so each row is a rank position, not a gene, a cell contains the ranked LFCs for a given cell line and rank
    df_sorted = pd.DataFrame(
        np.sort(df.values, axis=0), index=df.index, columns=df.columns
    )
    # Mean across cell lines (axis=1) of the value at each rank
    df_mean = df_sorted.mean(axis=1)
    # Label those rank means from 1 so they can be looked up by rank
    df_mean.index = np.arange(1, len(df_mean) + 1)
    # Replace each gene's within-cell-line rank with the reference value at that rank
    df_qn = df.rank(method="min").stack().astype(int).map(df_mean).unstack()
    return df_qn


def main():
    parser = argparse.ArgumentParser(description="Get input files")
    parser.add_argument("logfc_file")
    parser.add_argument("output_folder")
    parser.add_argument("ceg_file")
    parser.add_argument("neg_file")
    parser.add_argument(
        "--remove_g_cls", choices=["gene", "cellline"], default="cellline"
    )
    args = parser.parse_args()

    logfc = pd.read_csv(args.logfc_file, sep="\t", index_col=0)
    ceg, neg = load_bagel_genes(args.ceg_file, args.neg_file)

    print(
        f"The original essentiality dataset had {logfc.shape[1]} cell line and {logfc.shape[0]} genes."
    )

    # remove NaN entries
    # in the new dataset 1921 genes don't have a LFC in all cell lines, instead they have missing values (NaN) in at least one of 9 cell lines. Arrrrgh.
    # Options to proceed:
    # remove any gene that has at least one NaN: this would remove 1921 out of 17486 genes.
    # remove any cell lines that has at least one NaN: this would remove 9 out of 908 cell lines.

    # OPTION 1 #
    if args.remove_g_cls == "gene":
        # remove genes that don't have a measurement in ALL cell lines
        logfc_full = logfc.loc[~logfc.isna().any(axis=1)]
        # save genes that were removed
        genes_nan = logfc.loc[logfc.isna().any(axis=1)].index.values
        np.savetxt(
            args.output_folder + "removed_genes_missingval.txt",
            genes_nan,
            delimiter="\t",
            fmt="%s",
        )
        # save the cell lines that don't have measurements for all genes
        cls_nan = logfc.columns[logfc.isna().any(axis=0)].tolist()
        np.savetxt(
            args.output_folder + "celllines_missingval.txt",
            cls_nan,
            delimiter="\t",
            fmt="%s",
        )

        print(
            f"{len(genes_nan)} genes were removed from the dataset. {len(cls_nan)} cell lines had genes with missing values."
        )
    # OTPION 2 #
    else:
        # remove cell lines that don't have a measurement in ALL genes
        cls_nan = logfc.columns[logfc.isna().any(axis=0)].tolist()
        np.savetxt(
            args.output_folder + "removed_celllines_missingval.txt",
            cls_nan,
            delimiter="\t",
            fmt="%s",
        )
        logfc_full = logfc.drop(cls_nan, axis=1)
        # save genes that had at least one NaN in any of the above cell lines
        genes_nan = logfc.loc[logfc.isna().any(axis=1)].index.values
        np.savetxt(
            args.output_folder + "genes_missingval.txt",
            genes_nan,
            delimiter="\t",
            fmt="%s",
        )
        print(
            f"{len(cls_nan)} cell lines were removed from the dataset. {len(genes_nan)} genes had missing values."
        )

    # quantile normalization
    QN_intgrtd_logfc = quantileNormalize(logfc_full)

    # scaling
    print(
        f"Data will be scaled to the median of essential (n={len(ceg)}) and non-essential genes (n={len(neg)})."
    )
    QN_intgrtd_logfc = scale(QN_intgrtd_logfc, essential=ceg, non_essential=neg)

    QN_intgrtd_logfc.to_csv(
        args.output_folder + "integrated_qnorm_scaled_LFC.txt", sep="\t"
    )


if __name__ == "__main__":
    main()
