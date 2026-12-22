#!/usr/bin/env python
import argparse
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

from modules.basic_variables import *
from modules.data_wrangling_functions import *
from modules.plotting_functions import gene_category_color_map


def calc_p_shared_othertiss(df):
    # iterate over all tissues that are significant
    sign_tiss = df.loc[df["sign_association"] == True]["Tissues"].values
    for tiss in sign_tiss:
        unique_mean = df.loc[df.Tissues == tiss, "posterior_mean"].values[0]
        p_othertiss = stats.norm(df.posterior_mean, df.posterior_scale).cdf(unique_mean)
        # this is a two-sided test to see if weight_thres is unlikely part of context weight posterior
        p_othertiss = np.where(p_othertiss > 0.5, 1 - p_othertiss, p_othertiss) * 2
        df[f"p_othertiss_{tiss}"] = p_othertiss
    return df


def generate_layout(num_subplots):
    layout = []
    current_row = []

    number_rows = (
        1
        if num_subplots < 3
        else (
            2
            if num_subplots < 7
            else 3 if num_subplots < 9 else 4 if num_subplots < 15 else 5
        )
    )
    if num_subplots >= 15:
        number_rows += (num_subplots - 15) // 4
    if number_rows == 1:
        if num_subplots == 1:
            layout = [[8]]
        else:
            layout = [[4, 4]]
        return layout
    elif number_rows == 2:
        if num_subplots == 3:
            layout += [[8], [4, 4]]
            return layout
        else:
            layout += [[4, 4]]
        remaining_plots = num_subplots - 2
        current_row = [8]
        min_thr = 2
    elif number_rows == 3:
        layout += [[4, 4]]
        layout += [[4, 4]]
        remaining_plots = num_subplots - 4
        current_row = [8]
        min_thr = 1
    elif number_rows == 4:
        layout += [[4, 4]]
        layout += [[4, 4]]
        layout += [[4, 4]]
        remaining_plots = num_subplots - 6
        current_row = [8]
        min_thr = 1
    elif number_rows >= 5:
        layout += [[4, 4]]
        layout += [[4, 4]]
        layout += [[4, 4]]
        remaining_plots = num_subplots - 6
        for j in range(number_rows - 4):
            layout += [[2, 2, 2, 2]]
            remaining_plots -= 4
        current_row = [2, 2, 2, 2]
        min_thr = 1
        remaining_plots -= 3
    for i in range(remaining_plots):
        if i == (remaining_plots - 1):
            #                 print(i, "finish", current_row)
            layout.append(current_row)
        else:
            old_row = current_row.copy()
            elements_row = len(old_row)
            #             print(i, old_row, elements_row, layout)
            if old_row[-1] > min_thr:
                #                 current_row = []
                #                 if elements_row > 1:
                #                     current_row = [j for j in old_row[:-1]]
                #                 current_row.append(old_row[-1]/2)
                #                 current_row.append(old_row[-1]/2)
                current_row = old_row[:-1]
                current_row.append(int(old_row[-1] / 2))
                current_row.append(int(old_row[-1] / 2))
            elif old_row[-3] > min_thr:
                current_row = old_row[:-3]
                current_row.append(int(old_row[-3] / 2))
                current_row.append(int(old_row[-3] / 2))
                current_row += old_row[-2:]
            elif old_row[-5] > min_thr:
                current_row = old_row[:-5]
                current_row.append(int(old_row[-5] / 2))
                current_row.append(int(old_row[-5] / 2))
                current_row += old_row[-4:]
            elif old_row[-7] > min_thr:
                current_row = old_row[:-7]
                current_row.append(int(old_row[-7] / 2))
                current_row.append(int(old_row[-7] / 2))
                current_row += old_row[-6:]
            else:
                # row is complete
                layout.append(current_row)
    #             print(i, current_row)

    return layout


def plot_bars_sign_vs_potential(
    ax, df, x_label=None, y_label="Number of genes", title=None, legend=True
):

    tissue_label_map = add_ncln_to_context_name(df, "Tissues")

    total_genes = df.groupby("Tissues")["Gene"].nunique().sort_values(ascending=False)
    tissues = total_genes.index.values
    total_genes = total_genes.values
    total_sign_genes = []
    for tissue in tissues:
        tmp = df.loc[df.Tissues == tissue]
        a = (
            tmp.loc[tmp.association_classification == "significant"]
            .Gene.unique()
            .shape[0]
        )
        total_sign_genes += [a]

    ax.bar(tissues, total_genes, label="potential", color=colors_palette[0])
    ax.bar(tissues, total_sign_genes, label="significant", color=colors_palette[3])

    if legend:
        ax.legend(
            title="Associations", title_fontsize=fontsizes[1], fontsize=fontsizes[2]
        )

    ax.set_xticks(np.arange(0, len(tissues)))
    ax.set_xticklabels([tissue_label_map[i] for i in tissues], rotation=90)

    set_plot_fontsizes(ax, x_label=x_label, y_label=y_label, title=title)


def plot_bars_robust_unique(
    ax, df, x_label=None, y_label="Number of genes", title=None, legend=True
):
    tissue_label_map = add_ncln_to_context_name(df, "Tissues")

    total_genes = df.groupby("Tissues")["Gene"].nunique().sort_values(ascending=False)
    tissues = total_genes.index.values
    total_genes = total_genes.values

    catagories_order = [
        "not_enough_tissues",
        "common",
        "medium",
        "rare",
        "robustly_unique",
    ]
    colors_order = [gene_category_color_map[i] for i in catagories_order]
    categories = df["gene_classification"].unique()
    gene_categs = {i: [] for i in categories}

    for tissue in tissues:
        df_sub = df.loc[df.Tissues == tissue]
        for categ in categories:
            tmp = (
                df_sub.loc[df_sub["gene_classification"] == categ]
                .Gene.unique()
                .shape[0]
            )
            gene_categs[categ] += [tmp]

    gene_categs = {i: np.array(j) for i, j in gene_categs.items()}

    #     ax.bar(tissues, total_genes, label='total', color='grey')
    bottom = 0
    # there is some weird bug narrowing the ylim if subsequent gene categories are not present = 0 in the first bar
    max_ylim = 0
    for i, categ in enumerate(catagories_order):
        if categ in gene_categs.keys():
            ax.bar(
                tissues,
                gene_categs[categ],
                label=categ.replace("_", " "),
                color=colors_order[i],
                bottom=bottom,
            )
            max_ylim = ax.get_ylim()[1] if ax.get_ylim()[1] > max_ylim else max_ylim
            bottom += gene_categs[categ]
    ax.set_ylim(0, max_ylim)
    if legend:
        # make a manual legend
        legend_elements = [
            Patch(facecolor=color, label=label.replace("_", " "))
            for label, color in zip(catagories_order, colors_order)
        ]
        ax.legend(
            handles=legend_elements,
            title="Gene type",
            title_fontsize=fontsizes[1],
            fontsize=fontsizes[2],
        )

    ax.set_xticks(np.arange(0, len(tissues)))
    ax.set_xticklabels([tissue_label_map[i] for i in tissues], rotation=90)

    set_plot_fontsizes(ax, x_label=x_label, y_label=y_label, title=title)


def plot_cd_nb_context_genes(
    df, layout, figsize, plot_function, y_label="Number of genes"
):
    # adjust plot sizes based on number of tissues for each cancer driver
    df_grouped = df.groupby("Cancer_Driver")["Tissues"].nunique()
    sorted_drivers = df_grouped.sort_values(ascending=False)

    fig = plt.figure(figsize=figsize)
    gs = gridspec.GridSpec(len(layout), 8)

    # Create subplots
    i = 0
    for row in range(len(layout)):
        end_prev_plot = 0
        col_ind = 0
        for col in layout[row]:
            if i < len(sorted_drivers):
                cd = sorted_drivers.index[i]
                ax = fig.add_subplot(
                    gs[row, end_prev_plot : end_prev_plot + layout[row][col_ind]]
                )

                ylab = y_label if col_ind == 0 else None
                plot_legend = True if row == 0 and col_ind == 0 else False

                df_cd = df.loc[df.Cancer_Driver == cd]

                legend = True if i == 0 else False
                plot_function(
                    ax, df_cd, x_label=None, y_label=ylab, title=cd, legend=legend
                )

                end_prev_plot += layout[row][col_ind]
                col_ind += 1
                i += 1

    plt.tight_layout()
    return fig


def perform_gene_classification(df):

    n_tissues = df.Tissues.unique().shape[0]
    # If there are fewer than 3 tissues, do not perform classification
    # Assign all genes to "not_enough_tissues" and return NaN thresholds
    if n_tissues < 3:
        df["gene_classification"] = "not_enough_tissues"
        thresholds = [np.nan, np.nan, n_tissues]
        return (df, thresholds)
    rare_cutoff = int(0.25 * n_tissues)
    rare_cutoff = 1 if rare_cutoff < 1 else rare_cutoff
    medium_cutoff = int(0.75 * n_tissues)

    # genes that are robustly unique
    a = df.Gene.value_counts()
    robust_unique_genes = a[a < 2].index.tolist()

    # genes that are rare
    rare_genes = df.loc[df.nb_sign_tissues <= rare_cutoff].Gene.unique()
    rare_genes = set(rare_genes).difference(robust_unique_genes)

    # genes that are medium
    medium_genes = df.loc[
        (df.nb_sign_tissues > rare_cutoff) & (df.nb_sign_tissues <= medium_cutoff)
    ].Gene.unique()

    # common genes
    common_genes = df.loc[(df.nb_sign_tissues > medium_cutoff)].Gene.unique()

    gene_map = {gene: "robustly_unique" for gene in robust_unique_genes}
    tmp = {gene: "rare" for gene in rare_genes}
    gene_map.update(tmp)
    tmp = {gene: "medium" for gene in medium_genes}
    gene_map.update(tmp)
    tmp = {gene: "common" for gene in common_genes}
    gene_map.update(tmp)

    df["gene_classification"] = df.Gene.map(gene_map)

    thresholds = [rare_cutoff, medium_cutoff, n_tissues]

    return (df, thresholds)


def detect_significance_column(df):
    if "context_increase_essentiality" in df.columns:
        significance_column = "context_increase_essentiality"
    elif "context_decrease_essentiality" in df.columns:
        significance_column = "context_decrease_essentiality"
    else:
        significance_column = None
        print("No essentiality column found.")

    return significance_column


def prepare_data(df_all, df_sign, groupbycols):

    significance_column = detect_significance_column(df_sign)

    df_all = df_all.rename(
        columns={"tissue_context": "context", "cancer_driver_context": "context"}
    )
    df_sign = df_sign.rename(
        columns={"tissue_context": "context", "cancer_driver_context": "context"}
    )

    # get number of tissues a gene is significantly essential in when a given cancer driver is mutated
    a = (
        df_sign.groupby(groupbycols)
        .size()
        .reset_index()
        .rename(columns={0: "nb_sign_tissues"})
    )
    df_all_contgenes = df_all.drop(columns=significance_column).merge(a, on=groupbycols)

    # indicate in which tissues the gene is significant, since there was some selection (filter out highly essential tissue genes) after the df_all significance_column was set
    # we need to remerge it here
    df_all_contgenes = df_all_contgenes.merge(
        df_sign[["Gene", "context", significance_column]],
        on=["Gene", "context"],
        how="left",
    ).rename(columns={significance_column: "sign_association"})

    df_all_contgenes["sign_association"] = df_all_contgenes["sign_association"].fillna(
        False
    )

    if "Tissues" not in df_all_contgenes.columns:
        df_all_contgenes["Tissues"] = df_all_contgenes["context"]

    return df_all_contgenes


def calculate_potential_associations(df_all_contgenes, unique_thr, groupbycols):
    # for each significant association calculate the probability of the significant-tissue mean being part of the posteriors of the other tissues in for the gene
    # if cancer driver table: in the same cancer driver context
    if df_all_contgenes.shape[0] > 0:
        df_all_contgenes = df_all_contgenes.groupby(
            groupbycols, as_index=False, group_keys=False
        ).apply(lambda x: calc_p_shared_othertiss(x))
        tiss_consider = [i for i in df_all_contgenes.columns if "p_othertiss" in i]
        for tiss in tiss_consider:
            tissname = tiss.split("_", maxsplit=2)[2]
            df_all_contgenes[f"gene_potent_ess_relative_to_tissue_{tissname}"] = (
                df_all_contgenes[tiss].apply(
                    lambda x: np.nan if pd.isna(x) else x > unique_thr
                )
            )
    else:
        print("Input dataframe is empty. Returning None.")
        df_all_contgenes = None

    return df_all_contgenes


def calculate_potential_associations_pval(df_all_contgenes, pval_thr, groupbycols):
    # for each significant association, create columns for potential associations based on p-value threshold
    # if cancer driver table: in the same cancer driver context
    if df_all_contgenes.shape[0] > 0:
        df_all_contgenes = df_all_contgenes.groupby(
            groupbycols, as_index=False, group_keys=False
        ).apply(lambda x: _calc_potential_associations_pval_group(x, pval_thr))
    else:
        print("Input dataframe is empty. Returning None.")
        df_all_contgenes = None

    return df_all_contgenes


def _calc_potential_associations_pval_group(df_group, pval_thr):
    # find the right column name for the p-value column
    pval_col = [i for i in df_group.columns if "pval" in i][0]
    df_group[f"gene_potent_ess"] = df_group[pval_col].apply(
        lambda x: np.nan if pd.isna(x) else x < pval_thr
    )
    return df_group


def construct_sign_potential_table(df_all_contgenes):
    # create table showing significant and potential associations
    cols_keep = [
        i
        for i in df_all_contgenes.columns
        if "gene_potent_ess" not in i
        if "p_othertiss" not in i
    ]
    sign_assocs = df_all_contgenes.loc[df_all_contgenes["sign_association"] == True][
        cols_keep
    ].copy()
    sign_assocs["association_classification"] = "significant"

    potential_assocs = df_all_contgenes.copy()
    potential_assocs = potential_assocs.loc[
        potential_assocs["sign_association"] == False
    ]
    potential_tiss_cols = [
        i for i in potential_assocs.columns if i.startswith("gene_potent_ess")
    ]
    potential_assocs["association_classification"] = potential_assocs.apply(
        lambda row: (
            "potential"
            if any(row[col] == True for col in potential_tiss_cols)
            else "not_increased"
        ),
        axis=1,
    )
    potential_assocs = potential_assocs.loc[
        potential_assocs["association_classification"] == "potential"
    ]
    potential_assocs = potential_assocs[cols_keep + ["association_classification"]]
    associations = pd.concat([sign_assocs, potential_assocs])

    return associations


def plot_sign_vs_potential_assocs_CD(associations, tabletype):
    n_cd = associations["Cancer_Driver"].unique().shape[0]
    layout = generate_layout(n_cd)
    figsize = (12, 3 * len(layout))
    df = associations
    fig = plot_cd_nb_context_genes(df, layout, figsize, plot_bars_sign_vs_potential)

    fig.savefig(
        f"{tabletype}_sign_vs_potential_associations.png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        f"{tabletype}_sign_vs_potential_associations.pdf",
        dpi=300,
        bbox_inches="tight",
    )


def plot_robust_unique_shared_genes_CD(associations, tabletype):
    n_cd = associations["Cancer_Driver"].unique().shape[0]
    layout = generate_layout(n_cd)
    figsize = (12, 3 * len(layout))
    df = associations.loc[associations.association_classification == "significant"]
    fig = plot_cd_nb_context_genes(df, layout, figsize, plot_bars_robust_unique)

    fig.savefig(
        f"{tabletype}_robust_unique_shared_genes.png", dpi=300, bbox_inches="tight"
    )
    fig.savefig(
        f"{tabletype}_robust_unique_shared_genes.pdf", dpi=300, bbox_inches="tight"
    )


def plot_sign_vs_potential_assocs_T(associations, tabletype):
    fig, ax = plt.subplots(1, 1, figsize=(12, 6))
    df = associations
    plot_bars_sign_vs_potential(
        ax, df, x_label=None, y_label="Number of genes", title=None, legend=True
    )

    fig.savefig(
        f"{tabletype}_sign_vs_potential_associations.png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        f"{tabletype}_sign_vs_potential_associations.pdf",
        dpi=300,
        bbox_inches="tight",
    )


def plot_robust_unique_shared_genes_T(associations, tabletype):
    fig, ax = plt.subplots(1, 1, figsize=(12, 6))
    df = associations.loc[associations.association_classification == "significant"]
    plot_bars_robust_unique(
        ax, df, x_label=None, y_label="Number of genes", title=None, legend=True
    )
    fig.savefig(
        f"{tabletype}_robust_unique_shared_genes.png", dpi=300, bbox_inches="tight"
    )
    fig.savefig(
        f"{tabletype}_robust_unique_shared_genes.pdf", dpi=300, bbox_inches="tight"
    )


def classify_genes(args):

    all_assocs = pd.read_csv(args.contgenes_all)
    sign_assocs = pd.read_csv(args.contgenes_sign)

    if "CD" in args.tabletype:
        sign_assocs = sign_assocs.loc[sign_assocs.Cancer_Driver != "many"]
        groupbycols = ["Cancer_Driver", "Gene"]
    else:
        groupbycols = ["Gene"]

    df_all_contgenes = prepare_data(all_assocs, sign_assocs, groupbycols)

    if args.effectsize_potentialassocs:
        unique_thr = float(args.uniquethr)
        df_all_contgenes = calculate_potential_associations(
            df_all_contgenes, unique_thr, groupbycols
        )
    else:
        pval_thr = float(args.pval_thr)
        df_all_contgenes = calculate_potential_associations_pval(
            df_all_contgenes, pval_thr, groupbycols
        )
    associations = construct_sign_potential_table(df_all_contgenes)

    # classify genes into robustly unique, rare, medium, common
    if "CD" in args.tabletype:
        dfs = []
        tissue_thresholds = []
        for cd, df_sub in associations.groupby("Cancer_Driver"):
            tmp, thresholds = perform_gene_classification(df_sub)
            tissue_thresholds += [[cd] + thresholds]
            dfs += [tmp]

        associations = pd.concat(dfs).reset_index(drop=True)
        tissue_thresholds = pd.DataFrame(
            tissue_thresholds,
            columns=[
                "Cancer_Driver",
                "rare_threshold_smallerequal",
                "medium_threshold_smallerequal",
                "total_tested_tissuecontexts",
            ],
        )
        plot_sign_vs_potential_assocs_CD(associations, tabletype=args.tabletype)
        plot_robust_unique_shared_genes_CD(associations, tabletype=args.tabletype)
    else:
        associations, thresholds = perform_gene_classification(associations)
        tissue_thresholds = pd.DataFrame(
            [thresholds],
            columns=[
                "rare_threshold_smallerequal",
                "medium_threshold_smallerequal",
                "total_tested_tissuecontexts",
            ],
        )
        plot_sign_vs_potential_assocs_T(associations, tabletype=args.tabletype)
        plot_robust_unique_shared_genes_T(associations, tabletype=args.tabletype)

    tissue_thresholds.to_csv(
        f"{args.tabletype}_geneclassification_tissue_thresholds.csv", index=False
    )
    associations.to_csv(
        f"{args.tabletype}_sign_pot_associations_geneclass.csv",
        index=False,
    )
    df_all_contgenes.to_csv(
        f"{args.tabletype}_potential_association_test.csv",
        index=False,
    )


if __name__ == "__main__":

    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--contgenes_all",
        type=str,
        required=True,
        help="Path to the table with all gene-context association tests with cancer driver contexts",
    )

    argParser.add_argument(
        "--contgenes_sign",
        type=str,
        required=True,
        help="Path to the table with significant gene-context associations with cancer driver contexts",
    )

    argParser.add_argument(
        "--tabletype",
        type=str,
        required=True,
        choices=["CDincrease", "CDdecrease", "Tincrease", "Tdecrease"],
        help="Indicate if the passed tables are for increased or decreased essentiality",
    )

    argParser.add_argument(
        "--uniquethr",
        type=str,
        default=None,
        help="Threshold for calling robustly unique genes (required if --effectsize_potentialassocs is set)",
    )

    argParser.add_argument(
        "--effectsize_potentialassocs",
        action="store_true",
        help="Use effect size-based potential associations (requires --uniquethr). If not set, uses p-value based associations.",
    )

    argParser.add_argument(
        "--pval_thr",
        type=str,
        default="0.01",
        help="P-value threshold for potential associations (default: 0.01). Only used if --effectsize_potentialassocs is not set.",
    )

    args = argParser.parse_args()

    # Validate that uniquethr is provided when effectsize_potentialassocs is set
    if args.effectsize_potentialassocs and args.uniquethr is None:
        argParser.error(
            "--uniquethr is required when --effectsize_potentialassocs is set"
        )

    classify_genes(args)
