#!/usr/bin/env python
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import json
from modules.basic_variables import *
from modules.data_wrangling_functions import get_oncogenes
import argparse


def load_data(args):
    with open(args.thresholds, "r") as file:
        thresholds = json.load(file)

    cont_incr = pd.read_csv(args.increase_cd)
    cosmic_classification = pd.read_csv(args.cosmic_census)
    assoc_classif = pd.read_csv(args.assoc_classif)

    return (thresholds, cont_incr, cosmic_classification, assoc_classif)


def subset_to_oncos(oncos, assoc_classif, cont_incr):
    oncogenes = cont_incr.loc[
        (cont_incr.Gene == cont_incr.Cancer_Driver)
        & (cont_incr.Cancer_Driver.isin(oncos))
    ]

    oncogenes_classif = assoc_classif.loc[
        (assoc_classif.Gene == assoc_classif.Cancer_Driver)
        & (assoc_classif.Cancer_Driver.isin(oncos))
    ]
    return (oncogenes, oncogenes_classif)


def plot_onco_addiction(data, oncogenes_classif, thresholds):

    gene_grouped = data.groupby("Gene")
    tissue_counts = gene_grouped["Tissues"].nunique()
    sorted_genes = tissue_counts.sort_values().index

    gene_grouped = data.groupby("Gene")
    total_tissues = gene_grouped["cancer_driver_context"].nunique()

    # count where context_increase_essentiality_pval < threshold -> increased essentiality
    increased_essent_tissues = gene_grouped.apply(
        lambda x: (
            x["context_increase_essentiality_pval"] < thresholds["pval_thr"]
        ).sum()
    )

    # count where a potential association was detected
    a = oncogenes_classif.loc[
        oncogenes_classif.association_classification == "potential"
    ]
    a = a.groupby("Gene")["context"].nunique()
    potential_tissues = pd.Series(0, index=data.Gene.unique(), name="count")
    potential_tissues.update(a)

    # count where significant association was detected
    significant_tissues = gene_grouped.apply(
        lambda x: (x["context_increase_essentiality"] == True).sum()
    )

    total_tissues = total_tissues.loc[sorted_genes]
    increased_essent_tissues = increased_essent_tissues.loc[sorted_genes]
    potential_tissues = potential_tissues.loc[sorted_genes]
    significant_tissues = significant_tissues.loc[sorted_genes]

    # this is just for easier plotting
    potential_tissues = potential_tissues + significant_tissues

    fig, ax = plt.subplots(figsize=(3.0, 3.0))
    bar_height = 0.7  # Decrease the bar height (default is 0.8 in matplotlib)
    ax.barh(
        total_tissues.index, total_tissues.values, color="lightgrey", height=bar_height
    )
    ax.barh(
        increased_essent_tissues.index,
        increased_essent_tissues.values,
        color=colorblindfr["additional"][0],
        height=bar_height,
    )
    # ax.barh(
    #     potential_tissues.index,
    #     potential_tissues.values,
    #     color=colors_palette[0],
    #     label=f"Potential addiction",
    #     height=bar_height,
    # )
    ax.barh(
        significant_tissues.index,
        significant_tissues.values,
        color=colors_palette[3],
        height=bar_height,
    )

    set_plot_fontsizes(
        ax,
        x_label="Number of tissue-\ncancer driver contexts",
        y_label="Oncogene",
        legend=False,
    )

    # Create figure-level legend
    legend_elements = [
        Patch(facecolor=colors_palette[3], label="Increased\nessentiality"),
        Patch(
            facecolor=colorblindfr["additional"][0],
            label="Potentially\nincr. essentiality",
        ),
    ]
    fig.legend(
        handles=legend_elements,
        loc="upper center",
        frameon=False,
        fontsize=fontsizes[2],
        ncol=2,
    )

    # Adjust layout to make room for legend
    plt.tight_layout(rect=[0, 0, 1, 0.95])

    bar_df = pd.DataFrame(
        {
            "Gene": sorted_genes,
            "n_total_tissue_driver_contexts": total_tissues.values,
            "n_contexts_pval_below_threshold": increased_essent_tissues.values,
            "n_contexts_significant_increased_essentiality": significant_tissues.values,
        }
    )
    bar_df.to_csv("Figure1_oncogene_addiction_data.csv", index=False)

    plt.savefig("Figure1_oncogene_addiction.png", dpi=300, bbox_inches="tight")
    plt.savefig("Figure1_oncogene_addiction.pdf", dpi=300, bbox_inches="tight")


def investigate_oncogene_addiction(args):
    thresholds, cont_incr, cosmic_classification, assoc_classif = load_data(args)

    oncos = get_oncogenes(cosmic_classification)

    oncogenes, oncogenes_classif = subset_to_oncos(oncos, assoc_classif, cont_incr)

    plot_onco_addiction(oncogenes, oncogenes_classif, thresholds)


if __name__ == "__main__":

    setup_matplotlib()

    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--thresholds",
        type=str,
        required=True,
        help="Path to thresholds file",
    )

    argParser.add_argument(
        "--increase_cd",
        type=str,
        required=True,
        help="Path to the table wigh genes with increased essentiality in a cancer driver mutation",
    )

    argParser.add_argument(
        "--assoc_classif",
        type=str,
        required=True,
        help="Table with classification of associations into significant and potential",
    )

    argParser.add_argument(
        "--cosmic_census",
        type=str,
        required=True,
        help="Table with COSMIC classification of genes",
    )

    args = argParser.parse_args()

    investigate_oncogene_addiction(args)
