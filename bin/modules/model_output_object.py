import pandas as pd
import numpy as np
import h5py
import re
import os
from scipy import stats
import itertools
from scipy.stats import ttest_ind
from statsmodels.stats import multitest
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42

from modules.basic_variables import *
from modules.data_wrangling_functions import *


# NEEDED
def suffix_to_save(weight_thr, sign_thrs):
    return (
        f'{weight_thr}essentthr_{"_".join(f"{thr}{i}" for i, thr in sign_thrs.items())}'
    )


# NEEDED
def read_model_param(file):
    with open(file) as f:
        lines = f.readlines()
        for l in lines:
            if "Model parameters" in l:
                model_param = l.split(": ")[1].strip("\n")
                model_param = [float(i) for i in model_param.strip("()[]").split(", ")]

    return model_param


# NEEDED
def investigate_gene_contextdiff(
    gene,
    df,
    sign_suffix,
    saveoutputdir,
    account_decr_cont=False,
    save_app="",
    plot=False,
):
    save_app = save_app + "_decr_cont" if account_decr_cont else save_app

    metric = "essentiality_score"
    if account_decr_cont:
        # remove entries where cell lines have also context that decreases essentiality of gene
        not_context = df.loc[(df.iscontext == "not_context"), metric].values
        context = df.loc[
            (df.iscontext == "context") & (df.context_decrease == "not_decreased"),
            metric,
        ].values
    else:
        not_context = df.loc[(df.iscontext == "not_context"), metric].values
        context = df.loc[(df.iscontext == "context"), metric].values
    if len(context) > 0 and len(not_context) > 0:
        context_mean = context.mean()
        not_context_mean = not_context.mean()
        essent_diff = context_mean - not_context_mean
        _, essent_pval = ttest_ind(context, not_context, alternative="two-sided")

        if plot:
            fig, ax = plt.subplots(1, 1, figsize=(6, 3.6))
            groups = {
                "context cell lines": context,
                "not context cell lines": not_context,
            }
            colors = {
                "context cell lines": [colors_palette[3], "context cls"],
                "not context cell lines": [colors_palette[0], "not context cls"],
            }
            group_naming = {
                "context cell lines": "Cell lines with context\nwhere {} is essential".format(
                    gene
                ),
                "not context cell lines": "Cell lines with context\nwhere {} is not essential".format(
                    gene
                ),
            }

            essent_pval = plot_context_boxplot(
                groups,
                colors,
                group_naming,
                y_metric=f"{metric} of {gene}",
                ax=ax,
                title=f"Essentiality of {gene}\n",
                ret_pval=True,
            )

            if essent_diff < 0:
                plt.tight_layout()
                fig.savefig(
                    saveoutputdir
                    + f"individual_genes/model_fit_{gene}_essentiality_{sign_suffix}{save_app}.pdf",
                    bbox_inches="tight",
                )
            plt.close()
    else:
        context_mean = np.nan
        not_context_mean = np.nan
        essent_diff = np.nan
        essent_pval = np.nan

    return [
        gene,
        context_mean,
        not_context_mean,
        essent_diff,
        essent_pval,
        len(context),
        len(not_context),
    ]


# NEEDED
def plot_context_boxplot(
    groups,
    colors,
    group_naming,
    y_metric,
    title="",
    ax=None,
    ret_pval=False,
    legend=True,
    vert=True,
    test_title=True,
):
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(7.2, 3.6))
    if vert:
        ax.axhline(y=0, color="grey", alpha=0.7, zorder=5)
    else:
        ax.axvline(x=0, color="grey", alpha=0.7, zorder=5)
    max_val = np.concatenate(list(groups.values())).max()
    min_val = np.concatenate(list(groups.values())).min()
    prop = (max_val - min_val) / 10
    for i, j in enumerate(groups.keys()):
        ax.boxplot(
            groups[j].flatten(),
            positions=[i],
            patch_artist=True,
            flierprops={
                "marker": ".",
                "markerfacecolor": colors[j][0],
                "markeredgecolor": colors[j][0],
            },
            medianprops={"color": "black", "linewidth": 2.5},
            boxprops={"linewidth": 3, "color": colors[j][0], "facecolor": colors[j][0]},
            whiskerprops={"linewidth": 3, "color": "black"},
            capprops={"linewidth": 3, "color": "black"},
            widths=0.7,
            vert=vert,
        )
    if vert:
        ax.set_xticks(np.arange(0, len(groups)))
        ax.set_xticklabels(
            [
                f"{group_naming[i]}\n(n={len(groups[i]):,}, $\mu$={groups[i].mean():.1E})"
                for i in groups.keys()
            ]
        )
        ax.set_ylabel(y_metric, size=fontsizes[1])
    else:
        ax.set_yticks(np.arange(0, len(groups)))
        ax.set_yticklabels(
            [
                f"{group_naming[i]}\n(n={len(groups[i]):,}, $\mu$={groups[i].mean():.1E})"
                for i in groups.keys()
            ]
        )
        ax.set_xlabel(y_metric, size=fontsizes[1])
    ax.tick_params(axis="both", labelsize=fontsizes[2])
    if legend:
        patches = [
            mpatches.Patch(color=colors[i][0], label=colors[i][1])
            for i in groups.keys()
        ]
        ax.legend(handles=patches, prop={"size": fontsizes[2]}, bbox_to_anchor=(1, 1))

    group_pos = dict(zip(groups.keys(), np.arange(0, len(groups))))

    if (
        len(groups["context cell lines"]) >= 3
        and len(groups["not context cell lines"]) >= 3
    ):
        tests = [("context cell lines", "not context cell lines")]
        for i, test in enumerate(tests):
            _, p = ttest_ind(groups[test[0]], groups[test[1]], alternative="two-sided")
            pos_line_y = (
                [max_val + prop / 2 * (i + 1), max_val + prop / 2 * (i + 1)]
                if vert
                else [group_pos[test[0]], group_pos[test[1]]]
            )
            pos_line_x = (
                [group_pos[test[0]], group_pos[test[1]]]
                if vert
                else [max_val + prop / 2 * (i + 1), max_val + prop / 2 * (i + 1)]
            )
            lw = 1 if vert else 2
            ax.plot(pos_line_x, pos_line_y, color="black", lw=lw)
            delta = groups[test[0]].mean() - groups[test[1]].mean()
            pos_text = (
                (group_pos[test[0]], max_val + prop * 0.6 + prop / 2 * i)
                if vert
                else (max_val + prop * 0.6 + prop / 2 * i, group_pos[test[0]])
            )
            text = (
                "p-val={:.1E}, $\Delta$={:.1E}"
                if vert
                else "p-val={:.1E},\n$\Delta$={:.1E}"
            )
            rot = 0 if vert else 270
            ax.annotate(
                text.format(p, delta), xy=pos_text, size=fontsizes[2], rotation=rot
            )
            if test_title:
                ax.set_title(title + "\ntwo-sample t-test", fontsize=fontsizes[0])
            else:
                ax.set_title(title, fontsize=fontsizes[0])
            axis_lim = (
                [
                    -0.5,
                    len(groups) - 0.5,
                    min_val - prop,
                    max_val + prop * 1.5 * (len(tests) + 1),
                ]
                if vert
                else [
                    min_val - prop,
                    max_val + prop * 1.5 * (len(tests) + 1),
                    -0.5,
                    len(groups) - 0.5,
                ]
            )
            ax.axis(axis_lim)
    else:
        p = np.nan
        ax.set_title(title, fontsize=fontsizes[0])
    if ax is None:
        plt.tight_layout()
    if ret_pval:
        return p


# NEEDED
def plot_CENI_totalvsunique(
    title,
    df,
    ax,
    color=[],
    ylab="Number of genes",
    show_nonsign=False,
    dataversion="pacini2021",
):
    """
    Plot a bar plot showing the tissues on the x axis and the number of genes on the y axis.
    Overlay the number of unique genes of each tissue as a second set of bars.

    Parameters
    ----------
    title : str
        The title of the plot.

    df : pandas DataFrame
        A pandas DataFrame with columns ['n', 'Tissues', 'Nb_genes'].
        Each row corresponds to one bar that needs to be plotted. Only rows where n={0,1} are considered.

    color : list of str, optional
        The color of the two bars. As default blue is used for the total number and orange for the unique number.

    ax : matplotlib.axes._subplots.AxesSubplot
        The axis onto where to draw the bar plot.

    ylab : str, optional
        Optional y axis label.

    """
    short_tiss_names = (
        shorten_tissues if dataversion == "biorxiv" else shorten_tissues_Pacini
    )
    extend_lim = False
    # order tissues by the number of total genes
    labels_org = (
        df.loc[(df["n"] == 1),]
        .sort_values(by=["Nb_genes"], ascending=False)["Tissues"]
        .tolist()
    )
    labels_cd_context_org = df.loc[df.cd_in_context == True].Tissues.unique()

    totalCENIs = [
        df.loc[(df["n"] == 1) & (df["Tissues"] == i), "Nb_genes"].item()
        for i in labels_org
    ]
    max_bar = max(totalCENIs)
    uniqueCENIs = [
        df.loc[(df["n"] == 0) & (df["Tissues"] == i), "Nb_genes"].item()
        for i in labels_org
    ]
    width = 0.35  # the width of the bars

    # replace long tissue names
    labels = [
        short_tiss_names[i] if i in short_tiss_names.keys() else i for i in labels_org
    ]
    labels_cd_context = [
        short_tiss_names[i] if i in short_tiss_names.keys() else i
        for i in labels_cd_context_org
    ]

    if len(color) == 0:
        color.append(colors_palette[0])
        color.append(colors_palette[3])
    x = np.arange(len(labels))
    ax.set_xticks(x)
    ax.bar(x, totalCENIs, width, color="grey")  # , label='total'
    ax.bar(x, uniqueCENIs, width, label="unique", color=color[1])
    #     ax.set_xticklabels(labels, rotation=45)#, ha='center')
    for tiss in labels_org:
        tiss_idx = np.where(np.array(labels_org) == tiss)[0][0]
        y = totalCENIs[tiss_idx]
        if tiss in labels_cd_context_org:
            ax.text(tiss_idx, y, "*", fontsize=fontsizes[2], ha="center")
        elif show_nonsign:
            p = df.loc[df.Tissues == tiss, "cd_in_context_pval"].values[0]
            ax.text(
                tiss_idx,
                y + max_bar / 20,
                "{:.1e}".format(p),
                fontsize=fontsizes[2] - 2,
                ha="center",
                rotation=90,
            )
            if tiss_idx < 2:
                extend_lim = True
    ax.tick_params(axis="both", labelsize=fontsizes[2])
    ax.set_ylabel(ylab, fontsize=fontsizes[1])
    ax.set_title(title, fontsize=fontsizes[0])
    ax.legend(prop={"size": fontsizes[2]})
    if extend_lim:
        ax.set_ylim(0, max_bar + max_bar / 4)
    #     plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha="right" )
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")
    # return(ax)


# NEEDED
def plot_CENI_totalvsuniquevsrobust(
    title,
    df,
    ax,
    color=[],
    ylab="Number of genes",
    show_nonsign=False,
    dataversion="pacini2021",
    plot_legend=True,
):
    """
    Plot a bar plot showing the tissues on the x axis and the number of genes on the y axis.
    Overlay the number of unique genes of each tissue as a second set of bars.

    Parameters
    ----------
    title : str
        The title of the plot.

    df : pandas DataFrame
        A pandas DataFrame with columns ['n', 'Tissues', 'Nb_genes'].
        Each row corresponds to one bar that needs to be plotted. Only rows where n={0,1} are considered.

    color : list of str, optional
        The color of the two bars. As default blue is used for the total number and orange for the unique number.

    ax : matplotlib.axes._subplots.AxesSubplot
        The axis onto where to draw the bar plot.

    ylab : str, optional
        Optional y axis label.

    """
    short_tiss_names = (
        shorten_tissues if dataversion == "biorxiv" else shorten_tissues_Pacini
    )

    extend_lim = False
    # order tissues by the number of total genes
    labels_org = df.sort_values(by=["nb_total_sign_genes"], ascending=False)[
        "Tissues"
    ].tolist()
    labels_org_nclns = (
        df.sort_values(by=["nb_total_sign_genes"], ascending=False)
        .apply(lambda row: f"{row['Tissues']} (n={int(row['n_cls'])})", axis=1)
        .tolist()
    )
    labels_cd_context_org = df.loc[df.cd_in_context == True].Tissues.unique()

    totalCENIs = [
        df.loc[(df["Tissues"] == i), "nb_total_sign_genes"].item() for i in labels_org
    ]
    max_bar = max(totalCENIs)
    uniqueCENIs = [
        df.loc[(df["Tissues"] == i), "nb_sign_unique_genes"].item() for i in labels_org
    ]
    robustCENIs = [
        df.loc[(df["Tissues"] == i), "nb_robust_unique_genes"].item()
        for i in labels_org
    ]
    width = 0.35  # the width of the bars

    # replace long tissue names
    labels = [
        (
            short_tiss_names[i.split(" ")[0]] + i.split(" ")[1]
            if i.split(" ")[0] in short_tiss_names.keys()
            else i
        )
        for i in labels_org_nclns
    ]

    if len(color) == 0:
        color.append(colors_palette[0])
        color.append(colors_palette[3])
    x = np.arange(len(labels))
    ax.set_xticks(x)
    ax.bar(x, totalCENIs, width, label="shared", color="grey")  # , label='total'
    ax.bar(x, uniqueCENIs, width, label="pot. shared", color=color[0])
    ax.bar(x, robustCENIs, width, label="robustly unique", color=color[1])
    for tiss in labels_org:
        tiss_idx = np.where(np.array(labels_org) == tiss)[0][0]
        y = totalCENIs[tiss_idx]
        if show_nonsign:
            if tiss in labels_cd_context_org:
                ax.text(tiss_idx, y, "*", fontsize=fontsizes[2], ha="center")
            elif show_nonsign:
                p = df.loc[df.Tissues == tiss, "cd_in_context_pval"].values[0]
            ax.text(
                tiss_idx,
                y + max_bar / 20,
                "{:.1e}".format(p),
                fontsize=fontsizes[2] - 2,
                ha="center",
                rotation=90,
            )
        if tiss_idx < 2:
            if show_nonsign:
                extend = max_bar / 4
            else:
                extend = max_bar / 8
            extend_lim = True
    ax.tick_params(axis="both", labelsize=fontsizes[2])
    ax.set_ylabel(ylab, fontsize=fontsizes[1])
    ax.set_title(title, fontsize=fontsizes[0])
    if plot_legend:
        ax.legend(prop={"size": fontsizes[2]})
    if extend_lim:
        ax.set_ylim(0, max_bar + extend)
    #     plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha="right" )
    ax.set_xticklabels(
        labels, rotation=90, ha="right", va="center", rotation_mode="anchor"
    )
    # return(ax)


# NEEDED
def calc_p_unique_othertiss(df):
    unique_mean = df.loc[
        df.context_increase_essentiality == True, "posterior_mean"
    ].values[0]
    p_othertiss = stats.norm(df.posterior_mean, df.posterior_scale).cdf(unique_mean)

    # this is a two-sided test to see if weight_thres is unlikely part of context weight posterior
    p_othertiss = np.where(p_othertiss > 0.5, 1 - p_othertiss, p_othertiss) * 2
    df["p_othertiss"] = p_othertiss
    return df


# NEEDED
def calc_p_shared_othertiss(df):
    # iterate over all tissues that are significant
    sign_tiss = df.loc[df.context_increase_essentiality == True]["Tissues"].values
    for tiss in sign_tiss:
        unique_mean = df.loc[df.Tissues == tiss, "posterior_mean"].values[0]
        p_othertiss = stats.norm(df.posterior_mean, df.posterior_scale).cdf(unique_mean)
        # this is a two-sided test to see if weight_thres is unlikely part of context weight posterior
        p_othertiss = np.where(p_othertiss > 0.5, 1 - p_othertiss, p_othertiss) * 2
        df[f"p_othertiss_{tiss}"] = p_othertiss
    return df


# NEEDED
def generate_gene_cls_context_table(
    model_matrix,
    lfcs,
    context_gene_assoc,
    cd_context_gene_assoc_decr,
    context_genes,
    noness_genes,
):
    """
    Generates a table partitioning cell lines into context and non-context depending ob the context-specific essentiality of genes.

    Parameters:
    model_matrix (pd.DataFrame): DataFrame where columns represent contexts and rows represent cell lines.
    lfcs (pd.DataFrame): DataFrame containing log fold changes for genes in cell lines.
    context_gene_assoc (pd.DataFrame): DataFrame associating genes with contexts (tissue and cancer driver contexts) where they are essential.
    cd_context_gene_assoc_decr (pd.DataFrame): DataFrame associating genes with contexts (only cancer driver contexts) where their essentiality is decreased.
    context_genes (list): List of context genes.
    noness_genes (pd.DataFrame): DataFrame associating genes with contexts where they are non-essential.

    Returns:
    pd.DataFrame: DataFrame indicating the context-specific essentiality of genes in cell lines.
    """
    # prepare the model matrix such that it indicates the context a cell line belongs to
    tmp = model_matrix
    tmp.columns = [shorten_context_name(i) for i in tmp.columns]
    cls_context = model_matrix.melt(
        id_vars="dummyID", var_name="context", value_name="cls_has_context"
    )
    # remove rows where the cell line is not positive for a context -> these wouldn't have a meaning
    cls_context = cls_context.loc[cls_context.cls_has_context == True]

    # indicate for which genes essentiality is decreased by which context in which cell line
    cls_context_ser = cls_context.groupby("dummyID").apply(
        lambda x: x["context"].unique()
    )
    context_genes_pos_decr_ser = cd_context_gene_assoc_decr.groupby("Gene").apply(
        lambda x: x["cancer_driver_context"].unique()
    )

    tmp = list(
        itertools.product(context_genes_pos_decr_ser.items(), cls_context_ser.items())
    )
    set_intersect = [set(i[0][1]).intersection(i[1][1]) for i in tmp]
    set_intersect = [
        "not_decreased" if len(i) < 1 else "decreased" for i in set_intersect
    ]

    genes = [i[0][0] for i in tmp]
    celllines = [i[1][0] for i in tmp]
    gene_cont = [i[0][1] for i in tmp]
    cln_cont = [i[1][1] for i in tmp]

    context_decr_gene_cls = pd.DataFrame(
        {
            "Gene": genes,
            "Gene_context_decrease": gene_cont,
            "dummyID": celllines,
            "cln_contexts": cln_cont,
            "context_decrease": set_intersect,
        }
    )
    if not len(context_decr_gene_cls.dummyID.unique()) == len(
        model_matrix.dummyID.unique()
    ):
        raise ValueError("Cell line numbers don't match")

    # indicate which genes are essential in which cell lines based on the context
    cls_context_ser = cls_context.groupby("dummyID").apply(
        lambda x: x["context"].unique()
    )
    context_genes_pos_ser = context_gene_assoc.groupby("Gene").apply(
        lambda x: x["context"].unique()
    )

    tmp = list(
        itertools.product(context_genes_pos_ser.items(), cls_context_ser.items())
    )
    set_intersect = [set(i[0][1]).intersection(i[1][1]) for i in tmp]
    set_intersect = ["unclear" if len(i) < 1 else "context" for i in set_intersect]

    genes = [i[0][0] for i in tmp]
    celllines = [i[1][0] for i in tmp]
    gene_cont = [i[0][1] for i in tmp]
    cln_cont = [i[1][1] for i in tmp]

    context_gene_cls = pd.DataFrame(
        {
            "Gene": genes,
            "Gene_context_increase": gene_cont,
            "dummyID": celllines,
            "cln_contexts": cln_cont,
            "iscontext": set_intersect,
        }
    )
    if not len(context_gene_cls.dummyID.unique()) == len(model_matrix.dummyID.unique()):
        raise ValueError("Cell line numbers don't match")

    if not len(context_gene_cls.Gene.unique()) == len(context_genes):
        raise ValueError("Context gene numbers don't match")
    context_gene_incr_contexts = context_gene_cls[
        ["Gene", "Gene_context_increase"]
    ].drop_duplicates(subset="Gene")

    # indicate in which contexts the genes are definitely non-essential in
    # calculate the proportion of cell line contexts in which a gene is non-essential in -> if it's non-essential in all contexts of that cell line -> not_context
    ne_genes_ser = noness_genes.groupby("Gene").apply(lambda x: x["context"].unique())

    tmp = list(itertools.product(ne_genes_ser.items(), cls_context_ser.items()))
    set_intersect = [
        len(set(i[0][1]).intersection(i[1][1])) / len(i[1][1]) for i in tmp
    ]
    set_intersect = ["unclear" if i < 1 else "not_context" for i in set_intersect]

    genes = [i[0][0] for i in tmp]
    celllines = [i[1][0] for i in tmp]
    gene_cont = [i[0][1] for i in tmp]
    cln_cont = [i[1][1] for i in tmp]

    ne_gene_cls = pd.DataFrame(
        {
            "Gene": genes,
            "Gene_context_notessential": gene_cont,
            "dummyID": celllines,
            "cln_contexts": cln_cont,
            "iscontext": set_intersect,
        }
    )
    ne_gene_contexts = ne_gene_cls[
        ["Gene", "Gene_context_notessential"]
    ].drop_duplicates(subset="Gene")

    ne_gene_cls = ne_gene_cls.loc[ne_gene_cls.iscontext != "unclear"]
    context_gene_cls = context_gene_cls.loc[context_gene_cls.iscontext != "unclear"]

    context_gene_cls = pd.concat(
        [
            context_gene_cls[["Gene", "dummyID", "cln_contexts", "iscontext"]],
            ne_gene_cls[["Gene", "dummyID", "cln_contexts", "iscontext"]],
        ]
    )

    context_gene_cls = context_gene_cls.merge(lfcs, on=["Gene", "dummyID"]).merge(
        context_decr_gene_cls, on=["Gene", "dummyID"], how="left"
    )
    # fill NAs because for those genes no decreasing context was found
    context_gene_cls = context_gene_cls.fillna(
        value={"context_decrease": "not_decreased"}
    )

    context_gene_cls = context_gene_cls.merge(
        context_gene_incr_contexts, on="Gene", how="left"
    )
    context_gene_cls = context_gene_cls.merge(ne_gene_contexts, on="Gene", how="left")

    context_gene_cls = context_gene_cls.rename(
        columns={"cln_contexts_x": "cln_contexts"}
    ).drop(columns=["cln_contexts_y"])

    return context_gene_cls


class ContextPrediction:
    def __init__(
        self,
        plmcecs_inputs,
        plmcecs_outputs,
        modelchoice="linear_softplus_log",
        dataversion="pacini2021",
        prior="normal",
    ):
        self.linear_softplus_coeffs = {}
        self.modelchoice = modelchoice
        self.dataversion = dataversion
        self.weight_thres = {"increase": np.nan, "decrease": np.nan, "tissue": np.nan}
        self.signf_thres = {"increase": np.nan, "decrease": np.nan, "tissue": np.nan}
        self.core_genes = {}
        # process all kinds of information stored in the model matrix
        self.features_data = pd.read_csv(plmcecs_inputs["model_matrix"])
        self.contexts = np.array(
            [i for i in self.features_data.columns if i != "dummyID"]
        )
        self.contexts_clean = [
            i for i in self.contexts if "SPACE" not in i and "AND" not in i
        ]
        # make a feature table containing only cell lines from non-complex tissues
        proper_tissues = [i for i in self.contexts_clean if ":" not in i]
        self.tissues_clean = proper_tissues
        self.tissues_clean_short = [shorten_context_name(i) for i in proper_tissues]
        proper_cds = [i for i in self.contexts_clean if ":" in i]
        self.cds_clean = proper_cds
        self.cds_clean_short = [shorten_context_name(i) for i in proper_cds]
        print(f"Clean tissue contexts: {len(proper_tissues)}")
        print(f"Clean cancer driver contexts: {len(proper_cds)}")
        print(f"Clean contexts: {len(self.contexts_clean)}")
        a = self.features_data[self.contexts_clean].sum(axis=1)
        presentcls = a[a > 0].index
        self.features_data_noncomplex = (
            self.features_data.loc[presentcls, ["dummyID"] + self.contexts_clean]
            .reset_index(drop=True)
            .copy()
        )

        # process LFC table
        self.lfcs = pd.read_csv(plmcecs_inputs["lfcs"])
        self.gene_types = self.lfcs.gene_type.unique()
        self.idx2gene = self.lfcs["Gene"].to_dict()
        self.gene2idx = {j: i for i, j in self.idx2gene.items()}

        # process prior choice
        if prior == "laplace":
            self.prior = np.random.laplace
            self.priorstr = "L"
        else:
            self.prior = np.random.normal
            self.priorstr = "N"

        # get mean-variance softplus parameters
        if self.modelchoice in ["linear_softplus_log"]:
            tmp = pd.read_csv(plmcecs_inputs["softplus_mean_std_fit_coeffs"])
            self.linear_softplus_coeffs["softplus_k"] = tmp.loc[
                tmp.parameter == "softplus_k", "value"
            ].values[0]
            self.linear_softplus_coeffs["softplus_beta"] = tmp.loc[
                tmp.parameter == "softplus_beta", "value"
            ].values[0]
            self.linear_softplus_coeffs["softplus_offset"] = tmp.loc[
                tmp.parameter == "softplus_offset", "value"
            ].values[0]

        # store model parameters
        self.model_param = read_model_param(plmcecs_outputs["README"])

        # process trace
        print("loading trace...")
        self.trace = {}
        with h5py.File(plmcecs_outputs["trace"], "r") as f:
            for data in f.keys():
                self.trace[data] = np.array(f[data])

        # process credibility intervals
        print("loading credibility interval...")
        self.cred_interv = {}
        with h5py.File(plmcecs_outputs["credibility_intervals"], "r") as f:
            for data in f.keys():
                self.cred_interv[data] = np.array(f[data])
        self.guide_loc_scale = {}
        with h5py.File(plmcecs_outputs["guide_loc_scale"], "r") as f:
            for data in f.keys():
                self.guide_loc_scale[data] = np.array(f[data])

    # NEEDED
    def analyse_single_gene(self, geneid, genen, **kwargs):
        tmp = self.lfcs.loc[self.lfcs.Gene == genen]
        genet = tmp["gene_type"].values[0]
        gtrace = {i: j[:, geneid, :] for i, j in self.trace.items()}
        lfcs = tmp.drop(columns=["Gene", "gene_type"]).values.flatten()
        cred_interval = {
            i: j if i == "quantiles" else j[:, geneid, :]
            for i, j in self.cred_interv.items()
        }
        GeneTest = GenePrediction(
            genen,
            genet,
            gtrace,
            lfcs,
            cred_interval,
            self.contexts,
            self.model_param,
            self.linear_softplus_coeffs,
            modelchoice=self.modelchoice,
            prior=self.prior,
            priorstr=self.priorstr,
        )
        return GeneTest

    # NEEDED
    def get_ne_associations(self, saveoutputdir, cls_per_context, sig_thr=0.9):
        # capture associations where 0 is likely part of the posterior
        weight_thres = 0
        weight_thr_str = str(np.round(weight_thres, 3)).replace(".", "-")
        sig_thr_str = str(sig_thr).replace(".", "-")

        coeff_context_indices, coeff_context = zip(
            *[(i, j) for i, j in enumerate(self.contexts) if "SPACE" not in j]
        )
        coeff_context = [shorten_context_name(i) for i in coeff_context]

        signf = stats.norm(
            self.guide_loc_scale["location"][:, coeff_context_indices],
            self.guide_loc_scale["scale"][:, coeff_context_indices],
        ).cdf(weight_thres)

        # this is a two-sided test to see if 0 is likely part of context weight posterior
        signf = np.where(signf > 0.5, 1 - signf, signf) * 2

        tmp = pd.DataFrame(
            self.guide_loc_scale["location"][:, coeff_context_indices],
            columns=coeff_context,
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_mean = tmp.melt(
            id_vars="Gene", var_name="context", value_name=f"posterior_mean"
        )

        tmp = pd.DataFrame(
            self.guide_loc_scale["scale"][:, coeff_context_indices],
            columns=coeff_context,
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_scale = tmp.melt(
            id_vars="Gene", var_name="context", value_name=f"posterior_scale"
        )

        tmp = pd.DataFrame(signf, columns=coeff_context)
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_cont_probabil = tmp.melt(
            id_vars="Gene",
            var_name="context",
            value_name=f"context_ne_essentiality_pval",
        )

        gene_cont_probabil = gene_cont_probabil.merge(
            gene_post_mean, on=["Gene", "context"]
        ).merge(gene_post_scale, on=["Gene", "context"])
        gene_cont_probabil = gene_cont_probabil.merge(
            cls_per_context, left_on="context", right_on="context", how="left"
        )

        gene_non_essent = gene_cont_probabil.loc[
            gene_cont_probabil.context_ne_essentiality_pval > sig_thr
        ]

        if not os.path.exists(saveoutputdir + "associations/"):
            os.makedirs(saveoutputdir + "associations/")
        gene_cont_probabil.to_csv(
            saveoutputdir
            + f"associations/integrated_nonessential_context_associations_probabilities_{weight_thr_str}essenthr.csv",
            index=False,
        )
        gene_non_essent.to_csv(
            saveoutputdir
            + f"associations/integrated_nonessential_context_associations_probabilities_{weight_thr_str}essenthr_{sig_thr_str}pval.csv",
            index=False,
        )

        self.gene_noness_probabil = gene_cont_probabil
        self.gene_noness = gene_non_essent

    # NEEDED
    def get_cd_context_associations(
        self,
        saveoutputdir,
        cls_per_context,
        sig_test="increase",
        weight_thres=0.1,
        fdrmethod="indep",
    ):
        self.weight_thres[sig_test] = weight_thres
        weight_thr_str = str(np.round(weight_thres, 3)).replace(".", "-")

        coeff_cancdriv_indices, coeff_cancdriv = zip(
            *[(i, j) for i, j in enumerate(self.contexts) if j in self.cds_clean]
        )
        coeff_cancdriv = [shorten_context_name(i) for i in coeff_cancdriv]

        signf = stats.norm(
            self.guide_loc_scale["location"][:, coeff_cancdriv_indices],
            self.guide_loc_scale["scale"][:, coeff_cancdriv_indices],
        ).cdf(weight_thres)

        if sig_test == "increase":
            # test for increase in essentiality -> 0 should be on the left side of the guide distribution
            # -> small p-value means 0 is likely not part of the distribution
            signf = signf
        elif sig_test == "two-sided":
            # this is a two-sided test to see if weight_thres is unlikely part of context weight posterior
            signf = np.where(signf > 0.5, 1 - signf, signf) * 2
        elif sig_test == "decrease":
            signf = 1 - signf

        #     plt.scatter(range(signf.size), signf.reshape(signf.size));
        #     plt.yscale('log')
        tmp = pd.DataFrame(
            self.guide_loc_scale["location"][:, coeff_cancdriv_indices],
            columns=coeff_cancdriv,
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_mean = tmp.melt(
            id_vars="Gene",
            var_name="cancer_driver_context",
            value_name=f"posterior_mean",
        )

        tmp = pd.DataFrame(
            self.guide_loc_scale["scale"][:, coeff_cancdriv_indices],
            columns=coeff_cancdriv,
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_scale = tmp.melt(
            id_vars="Gene",
            var_name="cancer_driver_context",
            value_name=f"posterior_scale",
        )

        # save the probabilities for each gene to be essential in each context
        tmp = pd.DataFrame(signf, columns=coeff_cancdriv)
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_cont_probabil = tmp.melt(
            id_vars="Gene",
            var_name="cancer_driver_context",
            value_name=f"context_{sig_test}_essentiality_pval",
        )

        gene_cont_probabil = gene_cont_probabil.merge(
            gene_post_mean, on=["Gene", "cancer_driver_context"]
        ).merge(gene_post_scale, on=["Gene", "cancer_driver_context"])
        gene_cont_probabil = gene_cont_probabil.merge(
            cls_per_context,
            left_on="cancer_driver_context",
            right_on="context",
            how="left",
        ).drop(columns=["context"])

        # calculate FDR per context
        # use Benjamini/Yekutieli for general or negatively correlated tests instead of Benjamini/Hochberg
        # do I need to set the alpha to my FDR cutoff that I will be later using?
        # -> according to multitest manual: Except for ‘fdr_twostage’, the p-value correction is independent of the alpha specified as argument
        a = gene_cont_probabil.groupby("cancer_driver_context")[
            f"context_{sig_test}_essentiality_pval"
        ].transform(lambda x: multitest.fdrcorrection(x, method=fdrmethod)[1])
        gene_cont_probabil = gene_cont_probabil.merge(
            pd.DataFrame(a.rename(f"context_{sig_test}_essentiality_FDR")),
            left_index=True,
            right_index=True,
        ).reset_index(drop=True)

        gene_cont_probabil["Tissues"] = [
            re.split(":|_OR|_AND", i)[0]
            for i in gene_cont_probabil.cancer_driver_context
        ]
        gene_cont_probabil["Cancer_Drivers"] = [
            re.findall(":([0-9a-zA-Z]+)_*", i)
            for i in gene_cont_probabil.cancer_driver_context
        ]
        gene_cont_probabil["Cancer_Driver"] = [
            i[0] if len(i) < 2 else "many" for i in gene_cont_probabil.Cancer_Drivers
        ]

        if not os.path.exists(saveoutputdir + "associations/"):
            os.makedirs(saveoutputdir + "associations/")
        gene_cont_probabil.to_csv(
            saveoutputdir
            + f"associations/integrated_{sig_test}_context_associations_probabilities_{weight_thr_str}essenthr.csv",
            index=False,
        )

        if sig_test == "increase":
            self.gene_incrcont_probabil = gene_cont_probabil
        elif sig_test == "decrease":
            self.gene_decrcont_probabil = gene_cont_probabil

    # NEEDED
    def get_tissue_context_associations(
        self,
        saveoutputdir,
        cls_per_context,
        sig_test="increase",
        weight_thres=0.1,
        fdrmethod="indep",
    ):
        self.weight_thres[f"tissue_{sig_test}"] = weight_thres
        weight_thr_str = str(np.round(weight_thres, 3)).replace(".", "-")
        # define tissue contexts
        # only choose the "clean" tissues, which don't appear as a complex column (can't discriminate tissue only and tissue:cancer driver)
        coeff_tissue_indices, coeff_tissue = zip(
            *[(i, j) for i, j in enumerate(self.contexts) if j in self.tissues_clean]
        )
        coeff_tissue = [shorten_context_name(i) for i in coeff_tissue]

        # test for increase in essentiality -> essentiality threshold should be on the left side of the guide distribution
        # -> small p-value means essentiality threshold is likely not part of the distribution
        signf = stats.norm(
            self.guide_loc_scale["location"][:, coeff_tissue_indices],
            self.guide_loc_scale["scale"][:, coeff_tissue_indices],
        ).cdf(weight_thres)

        if sig_test == "increase":
            # test for increase in essentiality -> weight_thres should be on the left side of the guide distribution
            # -> small p-value means weight_thres is likely not part of the distribution
            signf = signf
        elif sig_test == "two-sided":
            # this is a two-sided test to see if weight_thres is unlikely part of context weight posterior
            signf = np.where(signf > 0.5, 1 - signf, signf) * 2
        elif sig_test == "decrease":
            signf = 1 - signf

        tmp = pd.DataFrame(
            self.guide_loc_scale["location"][:, coeff_tissue_indices],
            columns=coeff_tissue,
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_mean = tmp.melt(
            id_vars="Gene", var_name="tissue_context", value_name=f"posterior_mean"
        )

        tmp = pd.DataFrame(
            self.guide_loc_scale["scale"][:, coeff_tissue_indices], columns=coeff_tissue
        )
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_post_scale = tmp.melt(
            id_vars="Gene", var_name="tissue_context", value_name=f"posterior_scale"
        )

        # save the probabilities for each gene to be essential in each context
        tmp = pd.DataFrame(signf, columns=coeff_tissue)
        tmp.insert(0, "Gene", [self.idx2gene[i] for i in tmp.index])
        gene_tissuecont_probabil = tmp.melt(
            id_vars="Gene",
            var_name="tissue_context",
            value_name=f"context_{sig_test}_essentiality_pval",
        )
        gene_tissuecont_probabil = gene_tissuecont_probabil.merge(
            gene_post_mean, on=["Gene", "tissue_context"]
        ).merge(gene_post_scale, on=["Gene", "tissue_context"])
        gene_tissuecont_probabil = gene_tissuecont_probabil.merge(
            cls_per_context, left_on="tissue_context", right_on="context", how="left"
        ).drop(columns=["context"])

        # calculate FDR per context
        a = gene_tissuecont_probabil.groupby("tissue_context")[
            f"context_{sig_test}_essentiality_pval"
        ].transform(lambda x: multitest.fdrcorrection(x, method=fdrmethod)[1])
        gene_tissuecont_probabil = gene_tissuecont_probabil.merge(
            pd.DataFrame(a.rename(f"context_{sig_test}_essentiality_FDR")),
            left_index=True,
            right_index=True,
        ).reset_index(drop=True)

        if not os.path.exists(saveoutputdir + "associations/"):
            os.makedirs(saveoutputdir + "associations/")
        gene_tissuecont_probabil.to_csv(
            saveoutputdir
            + f"associations/integrated_tissuecontext_{sig_test}_associations_probabilities_{weight_thr_str}essenthr.csv",
            index=False,
        )

        if sig_test == "increase":
            self.gene_tissuecont_probabil = gene_tissuecont_probabil
        elif sig_test == "decrease":
            self.gene_tissuecont_probabil_decrease = gene_tissuecont_probabil

    # NEEDED
    def define_context_genes(
        self,
        signf_thresholds,
        saveoutputdir,
        tiss_cd_cont_thrs=None,
        core_genes=None,
        remove_core="no",
        tiss_essent_thr=None,
        defo_notcont_thr=0.9,
    ):
        """
        Define context genes based on various parameters.

        Parameters:
            signf_thresholds (list): A list of significance thresholds.
            saveoutputdir (str): Path to save the output.
            tiss_cd_cont_thrs (float, optional): Threshold for tissue cell type contribution. Default is None.
            core_genes (list, optional): A list of core genes. Default is None.
            remove_core (str, optional): Flag to specify core gene removal. Allowed values are 'no', 'core', and 'tissue'. Default is 'no'.
        """
        allowed_options = ["no", "core", "tissue"]
        if remove_core not in allowed_options:
            raise ValueError(
                f"Invalid value for remove_core. Allowed options are: {', '.join(allowed_options)}"
            )

        self.signf_thres = signf_thresholds
        self.tiss_cd_cont_thrs = {
            "increase": tiss_cd_cont_thrs,
            "decrease": -1 * tiss_cd_cont_thrs,
        }
        signf_thr_str = {
            i: {kind: str(val).replace(".", "-") for kind, val in thr.items()}
            for i, thr in signf_thresholds.items()
        }
        weight_thr_str = {
            i: str(np.round(thr, 3)).replace(".", "-")
            for i, thr in self.weight_thres.items()
        }
        self.save_suffixes = {
            i: suffix_to_save(weight_thr_str[i], signf_thr_str[i])
            for i in signf_thr_str.keys()
        }
        self.save_suffixes["increase"] += "_{}tisscdcont".format(
            str(np.round(self.tiss_cd_cont_thrs["increase"], 3)).replace(".", "-")
        )
        self.save_suffixes["decrease"] += "_{}tisscdcont".format(
            str(np.round(self.tiss_cd_cont_thrs["decrease"], 3)).replace(".", "-")
        )
        all_genes = self.gene_tissuecont_probabil.Gene.unique()
        tissue_context_genes = self.gene_tissuecont_probabil.copy()
        tissue_notcontext_genes = tissue_context_genes.loc[
            (tissue_context_genes.context_increase_essentiality_pval > defo_notcont_thr)
        ].copy()
        tissue_context_genes["context_increase_essentiality"] = (
            (
                tissue_context_genes.context_increase_essentiality_pval
                < signf_thresholds["tissue_increase"]["pval"]
            )
            & (
                tissue_context_genes.context_increase_essentiality_FDR
                < signf_thresholds["tissue_increase"]["FDR"]
            )
            & (
                tissue_context_genes.n_cls
                >= signf_thresholds["tissue_increase"]["ncls"]
            )
        )
        tissue_context_genes = tissue_context_genes.sort_values(
            by=["Gene", "context_increase_essentiality", "tissue_context"]
        ).reset_index(drop=True)

        tissue_context_genes_decrease = self.gene_tissuecont_probabil_decrease.copy()
        tissue_context_genes_decrease["context_decrease_essentiality"] = (
            (
                tissue_context_genes_decrease.context_decrease_essentiality_pval
                < signf_thresholds["tissue_decrease"]["pval"]
            )
            & (
                tissue_context_genes_decrease.context_decrease_essentiality_FDR
                < signf_thresholds["tissue_decrease"]["FDR"]
            )
            & (
                tissue_context_genes_decrease.n_cls
                >= signf_thresholds["tissue_decrease"]["ncls"]
            )
        )
        tissue_context_genes_decrease = tissue_context_genes_decrease.sort_values(
            by=["Gene", "context_decrease_essentiality", "tissue_context"]
        ).reset_index(drop=True)

        # gene_tissuecont_probabil can be used for both increasing and decreasing context, no need to use gene_tissuecont_probabil_decrease because 'tissue_context', 'posterior_mean' should be the same between those tables
        keep_cols = ["Gene", "tissue_context", "posterior_mean"]
        tiss_effect = self.gene_tissuecont_probabil[keep_cols].rename(
            columns={"posterior_mean": "posterior_mean_tissue"}
        )

        context_genes_incr = self.gene_incrcont_probabil.copy()

        notcontext_genes_incr = context_genes_incr.loc[
            (context_genes_incr.context_increase_essentiality_pval > defo_notcont_thr)
        ].copy()

        # some tissues are not clean (either they co-occur with cancer driver or are a linear combination of other contexts)
        # remove cancer driver contexts in tissues that don't have a clean tissue context
        context_genes_incr = (
            context_genes_incr.merge(
                tiss_effect,
                left_on=["Gene", "Tissues"],
                right_on=["Gene", "tissue_context"],
                how="left",
            )
            .drop(columns="tissue_context")
            .dropna()
        )
        context_genes_incr["context_and_tissue_weight"] = (
            context_genes_incr["posterior_mean"]
            + context_genes_incr["posterior_mean_tissue"]
        )

        tmp = (
            (
                context_genes_incr.context_increase_essentiality_pval
                < signf_thresholds["increase"]["pval"]
            )
            & (
                context_genes_incr.context_increase_essentiality_FDR
                < signf_thresholds["increase"]["FDR"]
            )
            & (context_genes_incr.n_cls >= signf_thresholds["increase"]["ncls"])
        )

        if tiss_cd_cont_thrs is not None:
            tmp = tmp & (
                context_genes_incr.context_and_tissue_weight
                > self.tiss_cd_cont_thrs["increase"]
            )
        context_genes_incr["context_increase_essentiality"] = tmp
        context_genes_incr = context_genes_incr.sort_values(
            by=["Gene", "context_increase_essentiality", "cancer_driver_context"]
        ).reset_index(drop=True)

        context_genes_decr = self.gene_decrcont_probabil.copy()
        context_genes_decr = (
            context_genes_decr.merge(
                tiss_effect,
                left_on=["Gene", "Tissues"],
                right_on=["Gene", "tissue_context"],
                how="left",
            )
            .drop(columns="tissue_context")
            .dropna()
        )
        context_genes_decr["context_and_tissue_weight"] = (
            context_genes_decr["posterior_mean"]
            + context_genes_decr["posterior_mean_tissue"]
        )

        tmp = (
            (
                context_genes_decr.context_decrease_essentiality_pval
                < signf_thresholds["decrease"]["pval"]
            )
            & (
                context_genes_decr.context_decrease_essentiality_FDR
                < signf_thresholds["decrease"]["FDR"]
            )
            & (context_genes_decr.n_cls >= signf_thresholds["decrease"]["ncls"])
        )

        if tiss_cd_cont_thrs is not None:
            tmp = tmp & (
                context_genes_decr.context_and_tissue_weight
                < self.tiss_cd_cont_thrs["decrease"]
            )
        context_genes_decr["context_decrease_essentiality"] = tmp
        context_genes_decr = context_genes_decr.sort_values(
            by=["Gene", "context_decrease_essentiality", "cancer_driver_context"]
        ).reset_index(drop=True)

        context_genes_pos = context_genes_incr.loc[
            context_genes_incr.context_increase_essentiality == True
        ].copy()
        context_genes_decrease_pos = context_genes_decr.loc[
            context_genes_decr.context_decrease_essentiality == True
        ].copy()
        tissue_context_genes_pos = tissue_context_genes.loc[
            tissue_context_genes.context_increase_essentiality == True
        ].copy()
        tissue_context_genes_decrease_pos = tissue_context_genes_decrease.loc[
            tissue_context_genes_decrease.context_decrease_essentiality == True
        ].copy()

        print(
            f"{context_genes_pos.Gene.unique().shape} ({(context_genes_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have increased essentiality in at least one cancer driver context"
        )
        print(
            f"{context_genes_decrease_pos.Gene.unique().shape}({(context_genes_decrease_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have decreased essentiality in at least one cancer driver context"
        )
        print(
            f"{tissue_context_genes_pos.Gene.unique().shape}({(tissue_context_genes_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have increased essentiality in at least one tissue context"
        )
        print(
            f"{tissue_context_genes_decrease_pos.Gene.unique().shape}({(tissue_context_genes_decrease_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have decreased essentiality in at least one tissue context"
        )

        # define core-essentials based on in how many tissues they are essential
        a = tissue_context_genes_pos.Gene.value_counts()

        # 25.11.2022: decided against removing (likely) core-essentials!
        if remove_core == "core":
            core_genes_str = "external list"
            print(
                "REMOVING {} CORE ESSENTIALS - {}".format(
                    len(core_genes), core_genes_str
                )
            )
            # remove core-essentials from cancer driver context essential genes
            context_genes_pos = context_genes_pos.loc[
                ~context_genes_pos.Gene.isin(core_genes)
            ]

            print(
                f"{context_genes_pos.Gene.unique().shape} ({(context_genes_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have increased essentiality in at least one cancer driver context"
            )
        if remove_core == "tissue":
            print(
                f"REMOVING GENES WITH HIGH TISSUE-ESSENTIALITY (posterior mean > {tiss_essent_thr}) FROM GENES WITH INCREASED ESSENTIALITY IN CANCER DRIVER CONTEXTS OF RELEVANT TISSUE"
            )
            # remove genes that are found essential in the given tissue
            context_genes_pos = context_genes_pos.loc[
                context_genes_pos.posterior_mean_tissue < tiss_essent_thr
            ]
            print(
                f"{context_genes_pos.Gene.unique().shape} ({(context_genes_pos.Gene.unique().shape[0]/len(all_genes))*100:.0f}%) genes have increased essentiality in at least one cancer driver context"
            )

        # merge the tissue and cancer driver context associations that increase essentiality
        context_gene_assoc_merge = pd.concat(
            [
                context_genes_pos.rename(columns={"cancer_driver_context": "context"}),
                tissue_context_genes_pos.rename(columns={"tissue_context": "context"}),
            ]
        )
        context_gene_assoc_merge_decrease = pd.concat(
            [
                context_genes_decrease_pos.rename(
                    columns={"cancer_driver_context": "context"}
                ),
                tissue_context_genes_decrease_pos.rename(
                    columns={"tissue_context": "context"}
                ),
            ]
        )
        context_genes_merge = context_gene_assoc_merge.Gene.unique()
        print(
            f"{len(context_genes_merge)} ({(len(context_genes_merge)/len(all_genes))*100:.0f}%) genes have increased essentiality in at least one context"
        )
        context_genes_merge_decrease = context_gene_assoc_merge_decrease.Gene.unique()
        print(
            f"{len(context_genes_merge_decrease)} ({(len(context_genes_merge_decrease)/len(all_genes))*100:.0f}%) genes have decreased essentiality in at least one context"
        )

        # check if any of the essential contexts are those that have only few cell lines
        a = context_gene_assoc_merge.loc[
            (context_gene_assoc_merge.context_increase_essentiality == True)
            & (context_gene_assoc_merge.n_cls < 3)
        ].Gene.unique()
        print(
            f"{len(a)} ({(len(a)/len(all_genes))*100:.0f}%) genes have increased essentiality in contexts with < 3 cell lines"
        )
        b = set(a).difference(
            context_gene_assoc_merge.loc[
                (context_gene_assoc_merge.context_increase_essentiality == True)
                & (context_gene_assoc_merge.n_cls >= 3)
            ].Gene.unique()
        )
        print(
            f"{len(b)} ({(len(b)/len(all_genes))*100:.0f}%) genes have increased essentiality ONLY in contexts with < 3 cell lines"
        )

        self.cancer_drivers = [
            i for i in context_genes_pos["Cancer_Driver"].unique() if i != "many"
        ]

        self.context_genes_pos = context_genes_pos
        self.gene_incrcont_probabil_clnthr = context_genes_incr.loc[
            context_genes_incr.n_cls >= signf_thresholds["increase"]["ncls"]
        ].copy()

        self.context_genes_decrease_pos = context_genes_decrease_pos
        self.gene_decrcont_probabil_clnthr = context_genes_decr.loc[
            context_genes_decr.n_cls >= signf_thresholds["decrease"]["ncls"]
        ].copy()

        self.tissue_context_genes_pos = tissue_context_genes_pos
        self.gene_tissuecont_probabil_clnthr = tissue_context_genes.loc[
            tissue_context_genes.n_cls >= signf_thresholds["tissue_increase"]["ncls"]
        ].copy()

        self.tissue_context_genes_decrease_pos = tissue_context_genes_decrease_pos
        self.gene_tissuecont_probabil_decrease_clnthr = (
            tissue_context_genes_decrease.loc[
                tissue_context_genes_decrease.n_cls
                >= signf_thresholds["tissue_decrease"]["ncls"]
            ].copy()
        )

        self.context_gene_assoc_merge = context_gene_assoc_merge
        self.context_gene_assoc_merge_decrease = context_gene_assoc_merge_decrease

        self.genes_defo_notincrcontext = pd.concat(
            [
                tissue_notcontext_genes.rename(columns={"tissue_context": "context"}),
                notcontext_genes_incr.rename(
                    columns={"cancer_driver_context": "context"}
                ),
            ]
        )

        self.gene_tissuecont_probabil_clnthr.to_csv(
            saveoutputdir
            + "associations/integrated_tissuecontext_associations_{}.csv".format(
                self.save_suffixes["tissue_increase"]
            ),
            index=False,
        )

        self.gene_tissuecont_probabil_decrease_clnthr.to_csv(
            saveoutputdir
            + "associations/integrated_tissuecontext_decrease_associations_{}.csv".format(
                self.save_suffixes["tissue_decrease"]
            ),
            index=False,
        )

        self.gene_incrcont_probabil_clnthr.to_csv(
            saveoutputdir
            + "associations/integrated_increase_context_associations_{}.csv".format(
                self.save_suffixes["increase"]
            ),
            index=False,
        )

        self.gene_decrcont_probabil_clnthr.to_csv(
            saveoutputdir
            + "associations/integrated_decrease_context_associations_{}.csv".format(
                self.save_suffixes["decrease"]
            ),
            index=False,
        )

        context_genes_pos.to_csv(
            saveoutputdir
            + "/associations/integrated_increase_context_associations_{}_sign.csv".format(
                self.save_suffixes["increase"]
            ),
            index=False,
        )
        context_genes_decrease_pos.to_csv(
            saveoutputdir
            + "/associations/integrated_decrease_context_associations_{}_sign.csv".format(
                self.save_suffixes["decrease"]
            ),
            index=False,
        )
        tissue_context_genes_pos.to_csv(
            saveoutputdir
            + "/associations/integrated_tissuecontext_associations_{}_sign.csv".format(
                self.save_suffixes["tissue_increase"]
            ),
            index=False,
        )
        tissue_context_genes_decrease_pos.to_csv(
            saveoutputdir
            + "/associations/integrated_tissuecontext_decrease_associations_{}_sign.csv".format(
                self.save_suffixes["tissue_decrease"]
            ),
            index=False,
        )
        context_gene_assoc_merge.to_csv(
            saveoutputdir
            + "/associations/integrated_allcontext_associations_{}-tissue_{}-increase_sign.csv".format(
                self.save_suffixes["tissue_increase"], self.save_suffixes["increase"]
            ),
            index=False,
        )
        context_gene_assoc_merge_decrease.to_csv(
            saveoutputdir
            + "/associations/integrated_allcontext_associations_{}-tissue_{}-decrease_sign.csv".format(
                self.save_suffixes["tissue_decrease"], self.save_suffixes["decrease"]
            ),
            index=False,
        )

    # NEEDED
    def annotate_core_genes(self, external_lists={}, saveoutputdir=None):
        gene_annot = self.lfcs[["Gene"]].drop_duplicates().reset_index(drop=True)
        tmp = (
            pd.DataFrame(self.tissue_context_genes_pos.Gene.value_counts())
            .reset_index()
            .rename(columns={"count": "n_essential_tissues"})
        )

        gene_annot = gene_annot.merge(tmp, on="Gene", how="left").fillna(0)
        for name, gene_list in external_lists.items():
            gene_annot[name] = [
                True if i in gene_list else False for i in gene_annot.Gene
            ]

        self.annotated_genes = gene_annot
        if saveoutputdir is not None:
            gene_annot.to_csv(
                saveoutputdir + "/associations/gene_annotated_core.csv", index=False
            )

    # NEEDED
    def get_gene_cls_context_table(self, saveoutputdir, simpleclns=True):

        if simpleclns:
            # it is hard to properly allocate cell lines into the context/non-context bucket since they might have several conflicting (increasing/decreasing) contexts
            # so for the analysis just focus on cell lines that have simple context combinations:
            # only tissue
            # tissue + 1 cancer driver
            simple_cls = self.features_data_noncomplex.drop(columns="dummyID").sum(
                axis=1
            )
            simple_cls = simple_cls[simple_cls < 3].index
            model_matrix = self.features_data_noncomplex.loc[simple_cls, :]
            suffix = "_simplecls"
        else:
            # only retain gene-cell line pairs were cell line has context where gene has
            # 1. increased essentiality in at least one context
            # 2. has no decreased essentiality in any of the contexts
            # Non-context cell lines are those where the gene is definitely not essential in ALL contexts of that cell line
            model_matrix = self.features_data_noncomplex
            suffix = "_allcls"

        context_genes = self.context_gene_assoc_merge.Gene.unique()

        lfcs = self.lfcs
        # subset to context-essential genes
        lfcs = lfcs.loc[lfcs.Gene.isin(context_genes)]
        lfcs = lfcs.melt(
            id_vars=["Gene", "gene_type"],
            var_name="dummyID",
            value_name="essentiality_score",
        )

        gene_cls_context = generate_gene_cls_context_table(
            model_matrix,
            lfcs,
            self.context_gene_assoc_merge,
            self.context_genes_decrease_pos,
            context_genes,
            self.genes_defo_notincrcontext,
        )

        # only save the gene-cellline-iscontext columns
        # save the contexts of genes and cell lines separately
        gene_cls_context[
            ["Gene", "dummyID", "iscontext", "essentiality_score", "context_decrease"]
        ].to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}_unfiltered.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        gene_cont_incr = gene_cls_context[["Gene", "Gene_context_increase"]]
        gene_cont_incr = gene_cont_incr.loc[~gene_cont_incr.Gene.duplicated()]
        gene_cont_incr.to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}_geneincrcont.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        gene_cont_decr = gene_cls_context[["Gene", "Gene_context_decrease"]]
        gene_cont_decr = gene_cont_decr.loc[
            ~gene_cont_decr.Gene_context_decrease.isnull()
        ]
        gene_cont_decr = gene_cont_decr.loc[~gene_cont_decr.Gene.duplicated()]
        gene_cont_decr.to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}_genedecrcont.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        gene_cont_ne = gene_cls_context[["Gene", "Gene_context_notessential"]]
        gene_cont_ne = gene_cont_ne.loc[~gene_cont_ne.Gene.duplicated()]
        gene_cont_ne.to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}_genenecont.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        cln_cont = gene_cls_context[["dummyID", "cln_contexts"]]
        cln_cont = cln_cont.loc[~cln_cont.dummyID.duplicated()]
        cln_cont.to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}_clncont.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        # further remove cell lines with conflicting contexts: has both contexts where gene has increased and decreased essentiality
        gene_cls_context = gene_cls_context.loc[
            ~(
                (gene_cls_context.iscontext == "context")
                & (gene_cls_context.context_decrease == "decreased")
            )
        ]

        # remove genes where all context cell lines were removed
        genes_lostcontext = (
            gene_cls_context.groupby(["Gene", "iscontext"]).size().unstack()
        )
        genes_lostcontext = genes_lostcontext[genes_lostcontext.context.isnull()].index
        gene_cls_context = gene_cls_context.loc[
            ~gene_cls_context.Gene.isin(genes_lostcontext)
        ]

        gene_cls_context[
            ["Gene", "dummyID", "iscontext", "essentiality_score", "context_decrease"]
        ].to_csv(
            saveoutputdir
            + "associations/essent_context_genes{}_{}.csv.gz".format(
                suffix, self.save_suffixes["increase"]
            ),
            index=False,
            compression="gzip",
        )

        if simpleclns:
            self.gene_cls_context = gene_cls_context
        else:
            self.gene_cls_context_all = gene_cls_context

    # NEEDED
    def plot_diff_ess_context(self, saveoutputdir, simpleclns=True):
        if simpleclns:
            # self.gene_cls_context contains only cell lines with 1 or 2 contexts and no conflicting contexts (one increases, other decreases essentiality of gene)
            df = self.gene_cls_context
            suffix = "simplecln"
        else:
            df = self.gene_cls_context_all
            suffix = "allcln"
        metric = "essentiality_score"
        fig, ax = plt.subplots(1, 1, figsize=(6, 3.6))
        # account if a context is decreasing
        not_context = df.loc[
            (df.iscontext == "not_context")
            | ((df.iscontext == "context") & (df.context_decrease == "decreased")),
            metric,
        ].values
        context = df.loc[
            (df.iscontext == "context") & (df.context_decrease == "not_decreased"),
            metric,
        ].values
        groups = {"context cell lines": context, "not context cell lines": not_context}
        colors = {
            "context cell lines": [colors_palette[3], "context cls"],
            "not context cell lines": [colors_palette[0], "not context cls"],
        }
        group_naming = {
            "context cell lines": "Cell lines with context\nwhere gene is essential",
            "not context cell lines": "Cell lines with context\nwhere gene is not essential",
        }
        essent_diff = context.mean() - not_context.mean()
        plot_context_boxplot(
            groups,
            colors,
            group_naming,
            y_metric=f"{metric}",
            ax=ax,
            title=f"Essentiality of context-essential genes",
            ret_pval=False,
            test_title=False,
        )
        plt.tight_layout()
        fig.savefig(
            saveoutputdir
            + f'plots/essentiality_context_vs_notcontext_{suffix}_{self.save_suffixes["increase"]}.pdf',
            bbox_inches="tight",
        )
        fig.savefig(
            saveoutputdir
            + f'plots/essentiality_context_vs_notcontext_{suffix}_{self.save_suffixes["increase"]}.png',
            dpi=300,
            bbox_inches="tight",
        )
        plt.close()

    # NEEDED
    def get_diff_ess_context_gene(self, saveoutputdir, plot=False, simpleclns=True):
        if simpleclns:
            # self.gene_cls_context contains only cell lines with 1 or 2 contexts and no conflicting contexts (one increases, other decreases essentiality of gene)
            gene_cls_context = self.gene_cls_context
            suffix = "_simplecln"
        else:
            gene_cls_context = self.gene_cls_context_all
            suffix = "_allcln"
        tables = []

        for gene in gene_cls_context.Gene.unique():
            df = gene_cls_context.loc[(gene_cls_context.Gene == gene)]
            tables += [
                investigate_gene_contextdiff(
                    gene,
                    df,
                    self.save_suffixes["increase"],
                    saveoutputdir,
                    account_decr_cont=True,
                    plot=plot,
                )
            ]

        cols = [
            "Gene",
            "context_mean",
            "not_context_mean",
            "essent_diff",
            "essent_pval",
            "n_cls_context",
            "n_cls_not_context",
        ]
        gene_context_diffs = pd.DataFrame(tables, columns=cols)
        gene_context_diffs.to_csv(
            saveoutputdir
            + f'associations/essent_difference_context_genes_{suffix}_{self.save_suffixes["increase"]}.csv',
            index=False,
        )
        if simpleclns:
            # self.gene_cls_context contains only cell lines with 1 or 2 contexts and no conflicting contexts (one increases, other decreases essentiality of gene)
            self.gene_context_diffs = gene_context_diffs
        else:
            self.gene_context_diffs_all = gene_context_diffs

    # NEEDED
    def plot_mean_ess_context(
        self, saveoutputdir, pos_pos=2, neg_pos=-0.4, simpleclns=True
    ):
        if simpleclns:
            # self.gene_cls_context contains only cell lines with 1 or 2 contexts and no conflicting contexts (one increases, other decreases essentiality of gene)
            gene_context_diffs = self.gene_context_diffs
            suffix = "simplecln"
        else:
            gene_context_diffs = self.gene_context_diffs_all
            suffix = "allcln"
        fig, ax = plt.subplots(1, 1, figsize=(9, 4.8))
        df = gene_context_diffs.loc[gene_context_diffs.essent_diff > 0]
        ax.text(
            1,
            1,
            "n={}".format(df.shape[0]),
            fontsize=fontsizes[2],
            color=colors_palette[2],
            horizontalalignment="right",
            verticalalignment="top",
            transform=plt.gca().transAxes,
        )

        ax.scatter(df.not_context_mean, df.context_mean, color=colors_palette[2])
        df = gene_context_diffs.loc[gene_context_diffs.essent_diff <= 0]

        ax.text(
            1,
            0,
            "n={}".format(df.shape[0]),
            fontsize=fontsizes[2],
            color=colors_palette[3],
            horizontalalignment="right",
            verticalalignment="bottom",
            transform=plt.gca().transAxes,
        )
        ax.scatter(df.not_context_mean, df.context_mean, color=colors_palette[3])
        ax.axline((0, 0), (1, 1), linestyle="--", color="black")
        ax.axvline(x=0, color="grey", alpha=0.7)
        ax.axhline(y=0, color="grey", alpha=0.7)

        ax = set_plot_fontsizes(
            ax,
            x_label="$\mu$ of essentiality scores in cell lines not of context",
            y_label="$\mu$ of essentiality scores in cell lines of context",
        )
        plt.tight_layout()
        fig.savefig(
            saveoutputdir
            + f'plots/essentiality_context_vs_notcontext_scatter_{suffix}_{self.save_suffixes["increase"]}.pdf',
            bbox_inches="tight",
        )
        fig.savefig(
            saveoutputdir
            + f'plots/essentiality_context_vs_notcontext_scatter_{suffix}_{self.save_suffixes["increase"]}.png',
            dpi=300,
            bbox_inches="tight",
        )
        plt.close()

    # NEEDED
    def plot_nb_context(
        self, df, xlabel, savename, saveoutputdir, cont_type="increase"
    ):
        # distribution of number of contexts per gene
        n_contexts = df.groupby("Gene").size().values
        n, bins = np.histogram(n_contexts, bins=np.arange(1, n_contexts.max() + 2))
        fig, ax = plt.subplots(1, 1, figsize=(len(bins) / 2.5 * 0.6, 3))
        ax.bar(np.arange(1, n_contexts.max() + 1), n)
        ax.set_xticks(np.arange(1, n_contexts.max() + 1))
        ax.set_ylabel("Number of genes", fontsize=fontsizes[1])
        ax.set_xlabel(xlabel, fontsize=fontsizes[1])
        ax.tick_params(axis="both", labelsize=fontsizes[2])
        plt.tight_layout()
        plt.savefig(
            saveoutputdir
            + f'plots/number_{savename}_contexts_{self.save_suffixes["increase"]}.png',
            dpi=300,
            bbox_inches="tight",
        )
        plt.close()

    # NEEDED
    def define_robustly_unique_genes(self, saveoutputdir, unique_thr=0.05):
        # select genes that are significantly essential in only one tissue context in a given cancer driver context
        # for those genes get posterior distribution parameters also in the other (not significant) tissues
        # ONLY CONSIDER NON-COMPLEX CONTEXTS: tissue context exists by itself and cancer driver context doesn't contain multiple contexts
        context_genes_pos = self.context_genes_pos.loc[
            (self.context_genes_pos.Tissues.isin(self.tissues_clean_short))
            & (self.context_genes_pos.Cancer_Driver != "many")
        ]
        a = (
            context_genes_pos.groupby(["Cancer_Driver", "Gene"])
            .size()
            .reset_index()
            .rename(columns={0: "nb_essent_tissues"})
        )
        tissue_unique_genes = self.gene_incrcont_probabil_clnthr.drop(
            columns="context_increase_essentiality"
        ).merge(a, on=["Gene", "Cancer_Driver"])
        tissue_unique_genes = tissue_unique_genes.loc[
            tissue_unique_genes.nb_essent_tissues < 2
        ]
        # indicate in which tissue the gene is significant
        tissue_unique_genes = tissue_unique_genes.merge(
            context_genes_pos[
                ["Gene", "cancer_driver_context", "context_increase_essentiality"]
            ],
            on=["Gene", "cancer_driver_context"],
            how="left",
        )
        tissue_unique_genes["context_increase_essentiality"] = tissue_unique_genes[
            "context_increase_essentiality"
        ].fillna(False)

        # for each tissue-unique gene calculate the probability of the significant-tissue mean being part of the posteriors of the non-significant tissues
        if tissue_unique_genes.shape[0] > 0:
            tissue_unique_genes = tissue_unique_genes.groupby(
                ["Cancer_Driver", "Gene"], as_index=False, group_keys=False
            ).apply(lambda x: calc_p_unique_othertiss(x))
            tissue_unique_genes["gene_potent_ess_in_tissue"] = (
                tissue_unique_genes["p_othertiss"] > unique_thr
            )
        else:
            tissue_unique_genes["gene_potent_ess_in_tissue"] = False
        tissue_unique_genes = tissue_unique_genes.rename(
            columns={"context_increase_essentiality": "gene_sign_in_tissue"}
        )

        # Find robustly tissue-unique genes -> not potentially essential in any other tissue
        unique_genes = (
            tissue_unique_genes.groupby(["Cancer_Driver", "Gene"])
            .gene_potent_ess_in_tissue.value_counts()
            .rename("nb_potent_essent_tissues")
            .reset_index()
        )
        # robustly unique genes have only one potentially essential tissue (the originally identified one)
        unique_genes = unique_genes.loc[
            (unique_genes.gene_potent_ess_in_tissue == True)
            & (unique_genes.nb_potent_essent_tissues == 1)
        ]
        # find in which tissue the gene is robustly unique in
        unique_genes = context_genes_pos.merge(
            unique_genes, on=["Cancer_Driver", "Gene"]
        )

        for cd in context_genes_pos.Cancer_Driver.unique():
            print(
                f"Genes significantly essential in context of {cd} mutation:",
                context_genes_pos.loc[context_genes_pos.Cancer_Driver == cd]
                .Gene.unique()
                .shape,
            )
            print(
                "Genes significantly essential in only one specific tissue:",
                tissue_unique_genes.loc[tissue_unique_genes.Cancer_Driver == cd]
                .Gene.unique()
                .shape,
            )
            print(
                "Genes robustly essential only in only one specific tissue:",
                unique_genes.loc[unique_genes.Cancer_Driver == cd].Gene.unique().shape,
            )

        # count number of robustly unique genes per tissue
        uniqueness_tissues_robust = (
            unique_genes.groupby(["Cancer_Driver", "Tissues"])
            .size()
            .reset_index()
            .rename(columns={0: "nb_robust_unique_genes"})
        )
        uniqueness_tissues_sign = (
            tissue_unique_genes.loc[tissue_unique_genes.gene_sign_in_tissue == True]
            .groupby(["Cancer_Driver", "Tissues"])
            .size()
            .reset_index()
            .rename(columns={0: "nb_sign_unique_genes"})
        )

        uniqueness_tissues_total = (
            context_genes_pos.groupby(["Cancer_Driver", "Tissues", "n_cls"])
            .size()
            .reset_index()
            .rename(columns={0: "nb_total_sign_genes"})
        )
        uniqueness_tissues = (
            uniqueness_tissues_total.merge(
                uniqueness_tissues_sign, on=["Cancer_Driver", "Tissues"], how="outer"
            )
            .merge(
                uniqueness_tissues_robust, on=["Cancer_Driver", "Tissues"], how="outer"
            )
            .fillna(0)
        )

        # indicate whether cancer driver is in the context-essential genes
        l = [tuple([cd, cd]) for cd in context_genes_pos.Cancer_Driver.unique()]

        tmp = self.gene_incrcont_probabil_clnthr[
            self.gene_incrcont_probabil_clnthr[["Gene", "Cancer_Driver"]]
            .apply(tuple, axis=1)
            .isin(l)
        ][
            [
                "Cancer_Driver",
                "Tissues",
                "context_increase_essentiality_pval",
                "context_increase_essentiality_FDR",
            ]
        ]
        tmp = tmp.rename(
            columns={
                "context_increase_essentiality_pval": "cd_in_context_pval",
                "context_increase_essentiality_FDR": "cd_in_context_FDR",
            }
        )
        tmp2 = context_genes_pos[
            context_genes_pos[["Gene", "Cancer_Driver"]].apply(tuple, axis=1).isin(l)
        ][["Cancer_Driver", "Tissues"]]
        tmp2["cd_in_context"] = True
        uniqueness_tissues = uniqueness_tissues.merge(
            tmp.merge(tmp2, on=["Cancer_Driver", "Tissues"], how="outer").fillna(False),
            on=["Cancer_Driver", "Tissues"],
        )

        self.uniqueness_tissues = uniqueness_tissues
        self.unique_robust_genes = unique_genes
        self.unique_sign_genes = tissue_unique_genes

        uniqueness_tissues.to_csv(
            saveoutputdir
            + f'associations/context_essentials_totalvsuniquevsrobust_{self.save_suffixes["increase"]}.csv',
            index=False,
        )
        unique_genes.to_csv(
            saveoutputdir
            + f'associations/context_essentials_unique_robust_{self.save_suffixes["increase"]}.csv',
            index=False,
        )
        tissue_unique_genes.to_csv(
            saveoutputdir
            + f'associations/context_essentials_unique_sign_{self.save_suffixes["increase"]}.csv',
            index=False,
        )

    # NEEDED
    def define_pottissues_shared_genes(self, saveoutputdir, unique_thr=0.05):
        # select genes that are significantly essential in two or more tissue contexts in a given cancer driver context
        # for those genes get posterior distribution parameters also in the other (not significant) tissues
        # ONLY CONSIDER NON-COMPLEX CONTEXTS: tissue context exists by itself and cancer driver context doesn't contain multiple contexts
        context_genes_pos = self.context_genes_pos.loc[
            (self.context_genes_pos.Tissues.isin(self.tissues_clean_short))
            & (self.context_genes_pos.Cancer_Driver != "many")
        ]
        a = (
            context_genes_pos.groupby(["Cancer_Driver", "Gene"])
            .size()
            .reset_index()
            .rename(columns={0: "nb_essent_tissues"})
        )
        tissue_shared_genes = self.gene_incrcont_probabil_clnthr.drop(
            columns="context_increase_essentiality"
        ).merge(a, on=["Gene", "Cancer_Driver"])
        tissue_shared_genes = tissue_shared_genes.loc[
            tissue_shared_genes.nb_essent_tissues >= 2
        ]

        # indicate in which tissues the gene is significant
        tissue_shared_genes = tissue_shared_genes.merge(
            context_genes_pos[
                ["Gene", "cancer_driver_context", "context_increase_essentiality"]
            ],
            on=["Gene", "cancer_driver_context"],
            how="left",
        )
        tissue_shared_genes["context_increase_essentiality"] = tissue_shared_genes[
            "context_increase_essentiality"
        ].fillna(False)

        # for each significant tissue and each gene calculate the probability of the significant-tissue mean being part of the posteriors of the other tissues
        if tissue_shared_genes.shape[0] > 0:
            tissue_shared_genes = tissue_shared_genes.groupby(
                ["Cancer_Driver", "Gene"], as_index=False, group_keys=False
            ).apply(lambda x: calc_p_shared_othertiss(x))
            tiss_consider = [
                i for i in tissue_shared_genes.columns if "p_othertiss" in i
            ]
            for tiss in tiss_consider:
                tissname = tiss.split("_", maxsplit=2)[2]
                tissue_shared_genes[f"gene_potent_ess_in_tissue_{tissname}"] = (
                    tissue_shared_genes[tiss] > unique_thr
                )
        tissue_shared_genes = tissue_shared_genes.rename(
            columns={"context_increase_essentiality": "gene_sign_in_tissue"}
        )

        self.shared_genes_pottissues = tissue_shared_genes

        tissue_shared_genes.to_csv(
            saveoutputdir
            + f'associations/context_essentials_shared_pottissues_{self.save_suffixes["increase"]}.csv',
            index=False,
        )

    # NEEDED
    def plot_tissue_unique_genes(
        self,
        cancer_drivers,
        saveoutputdir,
        ncol=4,
        nrow=5,
        show_robust=True,
        show_nonsign=False,
    ):

        fig, ax = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 3.6 * nrow))
        for i, cd in enumerate(sorted(cancer_drivers)):
            if show_robust:
                plot_CENI_totalvsuniquevsrobust(
                    cd,
                    self.uniqueness_tissues.loc[
                        self.uniqueness_tissues["Cancer_Driver"] == cd
                    ],
                    ax[i // ncol, i % ncol],
                    ylab="Number of context-essential genes",
                    show_nonsign=show_nonsign,
                    dataversion=self.dataversion,
                )
            else:
                plot_CENI_totalvsunique(
                    cd,
                    self.nb_context_essentials.loc[
                        self.nb_context_essentials["Cancer_Driver"] == cd
                    ],
                    ax[i // ncol, i % ncol],
                    ylab="Number of context-essential genes",
                    show_nonsign=show_nonsign,
                    dataversion=self.dataversion,
                )
        plt.tight_layout()

        if not os.path.exists(saveoutputdir + "plots/"):
            os.makedirs(saveoutputdir + "plots/")

        fig.savefig(
            saveoutputdir
            + f'plots/context_essentials_totalvsunique_{self.save_suffixes["increase"]}.pdf',
            bbox_inches="tight",
        )
        fig.savefig(
            saveoutputdir
            + f'plots/context_essentials_totalvsunique_{self.save_suffixes["increase"]}.png',
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

        fig, ax = plt.subplots(1, 3, figsize=(9, 3))
        ax[0].scatter(
            self.uniqueness_tissues.nb_total_sign_genes,
            self.uniqueness_tissues.n_cls,
            color="grey",
        )
        ax[1].scatter(
            self.uniqueness_tissues.nb_sign_unique_genes,
            self.uniqueness_tissues.n_cls,
            color=colors_palette[0],
        )
        ax[2].scatter(
            self.uniqueness_tissues.nb_robust_unique_genes,
            self.uniqueness_tissues.n_cls,
            color=colors_palette[3],
        )

        ax[0].tick_params(axis="both", labelsize=fontsizes[2])
        ax[1].tick_params(axis="both", labelsize=fontsizes[2])
        ax[2].tick_params(axis="both", labelsize=fontsizes[2])

        ax[0].set_xlabel(
            "Number of total\ncontext-essential genes", fontsize=fontsizes[1]
        )
        ax[1].set_xlabel("Number of unique genes", fontsize=fontsizes[1])
        ax[2].set_xlabel("Number of robustly unique genes", fontsize=fontsizes[1])

        ax[0].set_ylabel("Number of cell lines in context", fontsize=fontsizes[1])
        ax[1].set_ylabel("Number of cell lines in context", fontsize=fontsizes[1])
        ax[2].set_ylabel("Number of cell lines in context", fontsize=fontsizes[1])

        fig.savefig(
            saveoutputdir
            + f'plots/context_essentials_totalvsunique_nbclns_{self.save_suffixes["increase"]}.pdf',
            bbox_inches="tight",
        )
        fig.savefig(
            saveoutputdir
            + f'plots/context_essentials_totalvsunique_nbclns_{self.save_suffixes["increase"]}.png',
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)


class GenePrediction:

    def __init__(
        self,
        genen,
        genetype,
        trace,
        lfcs,
        cred_interv,
        contexts,
        model_param,
        linear_softplus_coeffs,
        modelchoice,
        prior,
        priorstr,
    ):
        self.trace = trace
        self.cred_interv = cred_interv
        self.gene_name = genen
        self.gene_type = genetype
        self.gene_lfc = lfcs
        self.contexts = contexts
        self.model_param = model_param
        self.linear_softplus_coeffs = linear_softplus_coeffs
        self.modelchoice = modelchoice
        self.prior = prior
        self.priorstr = priorstr

    # NEEDED
    def transform_funct(self, x):
        if self.modelchoice == "linear_softplus_log":
            return -1 * np.log2(1 - x)
        else:
            return x

    # NEEDED
    def plot_context_weights(self, tissues="all", dataversion="pacini2021", **kwargs):

        fs = fontsizes
        plot_h = 1
        if type(tissues) == str:
            if tissues == "all":
                if dataversion == "biorxiv":
                    regex = r"^Tissue[a-zA-Z //]+(?!:)(_AND|_OR|$)"
                else:
                    regex = r"^Tissue[a-zA-Z_\\]+(?!:)(_AND|_OR|$)"
                coeff_tiss_indices, coeff_tissues = zip(
                    *[
                        (i, re.sub("_AND|_OR", "", re.match(regex, j).group()))
                        for i, j in enumerate(self.contexts)
                        if re.match(regex, j)
                    ]
                )
                height = 0.4
                fs = [12, 10, 8]
                plot_h = 0.5
            else:
                coeff_tiss_indices, coeff_tissues = zip(
                    *[(i, j) for i, j in enumerate(self.contexts) if j == tissues]
                )
                height = 0.4
            tissues = [tissues]
        else:
            coeff_tiss_indices, coeff_tissues = zip(
                *[(i, j) for i, j in enumerate(self.contexts) if j in tissues]
            )
            height = 0.4

        coeff_tiss_indices = list(coeff_tiss_indices)

        # get credibility intervals
        a = np.where(self.cred_interv["quantiles"] == 0.025)[0][0]
        b = np.where(self.cred_interv["quantiles"] == 0.5)[0][0]
        c = np.where(self.cred_interv["quantiles"] == 0.975)[0][0]
        coeff_cred_mean = self.cred_interv["context_weights"][b, :]
        coeff_cred_95 = np.absolute(
            self.cred_interv["context_weights"][[a, c], :] - coeff_cred_mean
        )

        # number of cancer driver contexts per tissue
        cd_tissue = [
            len([j for j in self.contexts if re.match(i, j)]) for i in coeff_tissues
        ]

        fig, ax = plt.subplots(
            len(coeff_tiss_indices),
            2,
            figsize=(9, height * sum(cd_tissue) * plot_h * 0.6),
            gridspec_kw={"height_ratios": cd_tissue},
            sharex="col",
            sharey="row",
        )
        if len(coeff_tiss_indices) < 2:
            ax = ax.reshape((1, -1))
        plot_count = 0
        for coeff_tiss_idx, coeff_tiss in zip(coeff_tiss_indices, coeff_tissues):
            coeff_tiss_strip = re.sub("^Tissue", "", coeff_tiss)
            coeff_weights = []
            coeff_weights_comb = []
            coeff_maxmin_comb = []
            contexts_intissue_indices, contexts_intissue = zip(
                *[
                    (i, j)
                    for i, j in enumerate(self.contexts)
                    if re.match(coeff_tiss, j)
                ]
            )
            # shorten the context names
            contexts_intissue = [
                re.sub(r"Tissue([a-zA-Z]+)", r"\1", i).replace("TRUE", "")
                for i in contexts_intissue
            ]
            contexts_intissue = [
                f"{contexts_intissue_indices[i]}_{j[:25]}..." if len(j) > 25 else j
                for i, j in enumerate(contexts_intissue)
            ]

            contexts_intissue_indices = list(contexts_intissue_indices)
            coeff_cred_mean_intissue = coeff_cred_mean[contexts_intissue_indices]
            coeff_cred_95_intissue = coeff_cred_95[:, contexts_intissue_indices]

            for idx_subplot, idx in enumerate(contexts_intissue_indices):
                coeff_weights += [(self.trace["context_weights"][:, idx]).mean()]
                #                 coeff_std += [(self.trace['context_weights'][:, idx]).std()]

                if idx == coeff_tiss_idx:
                    tiss_ind_subplot = idx_subplot
                    mu = np.array(
                        self.transform_funct(self.trace["context_weights"][:, idx])
                    )
                else:
                    mu = np.array(
                        self.transform_funct(
                            self.trace["context_weights"][:, coeff_tiss_idx]
                            + self.trace["context_weights"][:, idx]
                        )
                    )

                coeff_weights_comb += [mu.mean()]
                coeff_maxmin_comb += [
                    [
                        np.absolute(np.quantile(mu, 0.025) - mu.mean()),
                        np.absolute(np.quantile(mu, 0.925) - mu.mean()),
                    ]
                ]
            coeff_maxmin_comb = np.array(coeff_maxmin_comb).T

            # sort the contexts alphabetically
            sorted_indices = np.argsort(contexts_intissue)
            contexts_intissue = np.array(contexts_intissue)[sorted_indices]
            coeff_cred_mean_intissue = coeff_cred_mean_intissue[sorted_indices]
            coeff_cred_95_intissue = coeff_cred_95_intissue[:, sorted_indices]

            coeff_weights_comb = np.array(coeff_weights_comb)[sorted_indices]
            coeff_maxmin_comb = coeff_maxmin_comb[:, sorted_indices]

            ax[plot_count, 0].errorbar(
                coeff_cred_mean_intissue,
                contexts_intissue,
                xerr=coeff_cred_95_intissue,
                fmt="o",
                alpha=0.8,
                color=colors_palette[4],
                label="95% CI (posterior)",
                markersize=7,
                elinewidth=2,
            )
            ax[plot_count, 0].axvline(x=0, color="grey")
            ax[plot_count, 0].tick_params(axis="both", labelsize=fs[2])
            ax[plot_count, 0].set_xlabel("Context weight w", fontsize=fs[2])
            ax[plot_count, 0].set_title(
                f"{coeff_tiss_strip}, prior~{self.priorstr}({self.model_param[0]},{self.model_param[1]})",
                fontsize=fs[1],
            )

            ax[plot_count, 1].errorbar(
                coeff_weights_comb,
                contexts_intissue,
                xerr=coeff_maxmin_comb,
                fmt="o",
                alpha=0.8,
                color=colors_palette[0],
                label="95% CI (sample)",
                markersize=7,
                elinewidth=2,
            )
            ax[plot_count, 1].axvline(
                x=coeff_weights_comb[tiss_ind_subplot],
                color="grey",
                linewidth=2,
                linestyle="--",
            )
            ax[plot_count, 1].axvline(x=0, color="grey", linewidth=2)
            ax[plot_count, 1].tick_params(axis="both", labelsize=fs[2])
            ax[plot_count, 1].set_xlabel(
                f"ES $\mu$ if\noccurs with {coeff_tiss_strip}", fontsize=fs[2]
            )
            title = f"{self.modelchoice}"
            ax[plot_count, 1].set_title(title, fontsize=fs[1])

            lines = []
            labels = []
            for axes in ax[plot_count, :]:
                axLine, axLabel = axes.get_legend_handles_labels()
                lines.extend(axLine)
                labels.extend(axLabel)
            ax[plot_count, -1].legend(
                lines,
                labels,
                prop={"size": fs[2]},
                loc="upper left",
                bbox_to_anchor=(1.04, 1),
            )

            plot_count += 1

        fig.suptitle(f"{self.gene_name}", fontsize=fs[0])
        plt.tight_layout(rect=[0, 0.03, 1, 0.98])
        if "saveoutputdir" in kwargs.keys():
            if not os.path.exists(kwargs["saveoutputdir"] + "individual_genes/"):
                os.makedirs(kwargs["saveoutputdir"] + "individual_genes/")
            tiss = [i.replace("/", "") for i in tissues]
            tiss = "-".join(tiss)
            fig.savefig(
                kwargs["saveoutputdir"]
                + "individual_genes/model_fit_"
                + self.gene_name
                + "_context_weights_"
                + tiss
                + ".png",
                dpi=150,
                bbox_inches="tight",
            )
            plt.close(fig)

    # NEEDED
    def plot_model_fit(self, seed=42, **kwargs):
        np.random.seed(seed)
        fig, ax = plt.subplots(1, 4, figsize=(9.6, 3))
        # check if the model fit agrees with the input data
        fit = np.random.normal(
            self.trace["mu"].mean(axis=0), self.trace["sigma"].mean(axis=0)
        )
        b_min = min(self.gene_lfc.min(), fit.min())
        b_max = max(self.gene_lfc.max(), fit.max())
        bins = np.linspace(b_min, b_max, num=50)
        ax[0].hist(self.gene_lfc, bins=bins, histtype="step", label="data")
        ax[0].hist(fit, bins=bins, histtype="step", label="model")
        ax[0].set_xlabel("Essentiality score", fontsize=fontsizes[1])
        ax[0].set_ylabel("# cell lines", fontsize=fontsizes[1])
        ax[0].tick_params(axis="both", which="major", labelsize=fontsizes[2])
        ax[0].legend(fontsize=fontsizes[2])

        fit = self.trace["context_weights"].mean(axis=0)
        # draw some samples from the prior distribution
        prior_samples = self.prior(self.model_param[0], self.model_param[1], 1000)
        b_min = min(prior_samples.min(), fit.min())
        b_max = max(prior_samples.max(), fit.max())
        bins = np.linspace(b_min, b_max, num=50)
        ax[1].hist(
            prior_samples,
            bins=bins,
            histtype="step",
            label="weight prior ~ {}({}, {})".format(
                self.priorstr, self.model_param[0], self.model_param[1]
            ),
        )
        #         ax[1].hist(np.random.normal(self.model_param[0], self.model_param[1], 1000), bins=bins, histtype=u'step', label=f'prior ~ N({self.model_param[0]}, {self.model_param[1]})');
        ax[1].hist(fit, bins=bins, histtype="step", label="model fit")
        ax[1].set_xlabel("context weights", fontsize=fontsizes[1])
        ax[1].tick_params(axis="both", which="major", labelsize=fontsizes[2])
        ax[1].legend(fontsize=fontsizes[2])

        a = np.linspace(self.trace["mu"].min(), self.trace["mu"].max(), 50)
        if self.modelchoice in ["linear_softplus_log"]:

            sigma_fit = softplus(
                a,
                self.linear_softplus_coeffs["softplus_k"],
                self.linear_softplus_coeffs["softplus_beta"],
                offset=self.linear_softplus_coeffs["softplus_offset"],
            )
            ax[2].plot(a, sigma_fit, color="grey", label="softplus_fit")
        ax[2].scatter(self.trace["mu"], self.trace["sigma"], alpha=0.05)
        ax[2].set_xlabel("mu", fontsize=fontsizes[1])
        ax[2].set_ylabel("sigma", fontsize=fontsizes[1])
        ax[2].tick_params(axis="both", which="major", labelsize=fontsizes[2])

        ax[3].hist(
            self.trace["mu"].mean(axis=0),
            bins=a,
            alpha=0.5,
            color="orange",
            label="mu fitted",
        )
        ax[3].set_xlabel("mu", fontsize=fontsizes[1])
        ax[3].set_ylabel("# cell lines", fontsize=fontsizes[1])
        ax[3].tick_params(axis="both", which="major", labelsize=fontsizes[2])
        ax[3].legend(fontsize=fontsizes[2])

        fig.suptitle(f"{self.gene_name} - {self.gene_type}", fontsize=fontsizes[0])

        fig.tight_layout()
        if "saveoutputdir" in kwargs.keys():
            if not os.path.exists(kwargs["saveoutputdir"] + "individual_genes/"):
                os.makedirs(kwargs["saveoutputdir"] + "individual_genes/")
            fig.savefig(
                kwargs["saveoutputdir"]
                + "individual_genes/model_fit_"
                + self.gene_name
                + "_"
                + self.gene_type
                + "_fit_investigation.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(fig)
