#!/usr/bin/env python
# coding: utf-8

import argparse
from typing import List, Tuple, Dict

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from scipy.stats import ttest_ind, spearmanr

from modules.basic_variables import *


class Drug:
    def __init__(
        self,
        drug_resp1: pd.DataFrame,
        drug_resp2: pd.DataFrame,
        drug_meta: pd.DataFrame,
        context_genes: List[str],
        celllines: List[str],
    ):
        self.drug_meta = drug_meta
        self.context_genes = context_genes
        self.clns = {}

        self.find_drugs()

        # Filter drug response data to compounds that target context-essential genes
        self.drug_resp1 = drug_resp1.loc[
            drug_resp1.DRUG_ID.isin(self.drug_context_genes)
        ].copy()
        self.drug_resp2 = drug_resp2.loc[
            drug_resp2.DRUG_ID.isin(self.drug_context_genes)
        ].copy()

        self.merge_onetwo(celllines)

        self.calculate_zscore()

    def find_drugs(self):
        """
        Identifies drugs targeting context-essential genes.
        """
        drug_targets = self.drug_meta.set_index("DRUG_ID")["TARGET"].to_dict()
        drug_targets = {
            i: j.split(", ") for i, j in drug_targets.items() if isinstance(j, str)
        }

        self.drug_context_genes = [
            drug_id
            for drug_id, targets in drug_targets.items()
            if len(set(targets).intersection(self.context_genes)) > 0
        ]
        self.drug_targets_context_genes = {
            drug_id: set(targets).intersection(self.context_genes)
            for drug_id, targets in drug_targets.items()
            if drug_id in self.drug_context_genes
        }

        self.genes_w_drug = np.unique(
            [
                gene
                for targets in self.drug_targets_context_genes.values()
                for gene in targets
            ]
        )

    def merge_onetwo(self, celllines: List[str]):
        """
        Merges GDSC1 and GDSC2 drug response data, filters duplicates and ensures consistency.
        """
        # Concatenate and reset index
        drug_resp = pd.concat([self.drug_resp2, self.drug_resp1]).reset_index(drop=True)
        drug_resp = drug_resp.rename(columns={"SANGER_MODEL_ID": "CMP_model_id"})

        # Remove duplicated rows, keeping the first (GDSC2)
        drug_resp = drug_resp.loc[
            ~drug_resp.duplicated(subset=["CMP_model_id", "DRUG_ID"])
        ]

        # Check for missing drugs
        missing_drugs = set(self.drug_context_genes).difference(
            drug_resp.DRUG_ID.unique()
        )
        if missing_drugs:
            raise ValueError(
                f"Drugs not found in IC50 tables: {', '.join(missing_drugs)}"
            )

        # Update drug_context_genes to only include found drugs
        self.drug_context_genes = set(self.drug_context_genes).intersection(
            drug_resp.DRUG_ID.unique()
        )
        self.drug_targets_context_genes = {
            drug_id: targets
            for drug_id, targets in self.drug_targets_context_genes.items()
            if drug_id in self.drug_context_genes
        }
        self.genes_w_drug = np.unique(
            [
                gene
                for targets in self.drug_targets_context_genes.values()
                for gene in targets
            ]
        )

        # Filter cell lines
        self.drug_resp = drug_resp.loc[drug_resp.CMP_model_id.isin(celllines)].copy()

    def calculate_zscore(self):
        """
        Calculates the z-score for LN_IC50 within each drug.
        """
        self.drug_resp["Z_SCORE_NEW"] = self.drug_resp.groupby("DRUG_ID")[
            "LN_IC50"
        ].transform(lambda x: (x - x.mean()) / x.std())

    def expand_bygene(self):
        """
        Expands the drug response data by gene targets.
        """
        drugs = []
        genes = []
        for drug, targets in self.drug_targets_context_genes.items():
            for gene in targets:
                drugs.append(drug)
                genes.append(gene)

        drug_target = pd.DataFrame({"Gene": genes, "DRUG_ID": drugs})
        print(
            f"{len(drug_target.Gene.unique())} context-genes are targeted by {len(drug_target.DRUG_ID.unique())} drugs. "
            f"{len(self.context_genes) - len(drug_target.Gene.unique())} context-genes are not targeted by any drug."
        )

        cols_select = [
            "CELL_LINE_NAME",
            "CMP_model_id",
            "DRUG_ID",
            "DRUG_NAME",
            "PUTATIVE_TARGET",
            "PATHWAY_NAME",
            "LN_IC50",
            "Z_SCORE_NEW",
        ]
        self.drug_combi = self.drug_resp[cols_select].merge(drug_target, on="DRUG_ID")

    def merge_wcontextclns(self, cln_cont_table: pd.DataFrame, cln_meta: pd.DataFrame):
        """
        Merges drug combination data with gene and cell line context information.
        """
        tmp = self.drug_combi.merge(
            cln_meta[["dummyID", "CMP_model_id"]], on="CMP_model_id", how="inner"
        )
        self.drug_combi = tmp.merge(cln_cont_table, on=["dummyID", "Gene"], how="inner")


# ----------------------------
# Plotting Functions
# ----------------------------
def plot_boxplot(
    groups: Dict[str, np.ndarray],
    colors: Dict[str, List],
    group_naming: Dict[str, str],
    y_metric: str,
    title: str = "",
    ax: plt.Axes = None,
    ret_pval: bool = False,
    legend: bool = True,
    vert: bool = True,
) -> float:
    """
    Plots a boxplot for the provided groups.
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(3, 3))
    if vert:
        ax.axhline(y=0, color="grey", alpha=0.7, zorder=5)
    else:
        ax.axvline(x=0, color="grey", alpha=0.7, zorder=5)

    max_val = np.concatenate(list(groups.values())).max()
    min_val = np.concatenate(list(groups.values())).min()
    prop = (max_val - min_val) / 10

    for i, group in enumerate(groups.keys()):
        ax.boxplot(
            groups[group].flatten(),
            positions=[i],
            patch_artist=True,
            flierprops={
                "marker": ".",
                "markerfacecolor": colors[group][0],
                "markeredgecolor": colors[group][0],
            },
            medianprops={"color": "black", "linewidth": 1},
            boxprops={
                "linewidth": 1,
                "color": colors[group][0],
                "facecolor": colors[group][0],
            },
            whiskerprops={"linewidth": 1, "color": "black"},
            capprops={"linewidth": 1, "color": "black"},
            widths=0.7,
            vert=vert,
        )

    if vert:
        ax.set_xticks(np.arange(len(groups)))
        ax.set_xticklabels(
            [
                f"{group_naming[i]}\n(n={len(groups[i]):,}, μ={groups[i].mean():.1E})"
                for i in groups.keys()
            ]
        )
        y_label = y_metric
        x_label = ""
    else:
        ax.set_yticks(np.arange(len(groups)))
        ax.set_yticklabels(
            [
                f"{group_naming[i]}\n(n={len(groups[i]):,}, μ={groups[i].mean():.1E})"
                for i in groups.keys()
            ]
        )
        x_label = y_metric
        y_label = ""

    if legend:
        patches = [
            mpatches.Patch(color=colors[i][0], label=colors[i][1])
            for i in groups.keys()
        ]
        ax.legend(
            handles=patches,
            prop={"size": fontsizes[2]},
            bbox_to_anchor=(1, 1),
            frameon=False,
        )

    group_pos = {k: v for v, k in enumerate(groups.keys())}

    # Determine title based on conditions
    plot_title = title
    if "context cell lines" in groups and "not context cell lines" in groups:
        if (
            len(groups["context cell lines"]) >= 3
            and len(groups["not context cell lines"]) >= 3
        ):
            test = ("context cell lines", "not context cell lines")
            _, p = ttest_ind(groups[test[0]], groups[test[1]], alternative="two-sided")
            if vert:
                pos_line_y = [max_val + prop / 2, max_val + prop / 2]
                pos_line_x = [group_pos[test[0]], group_pos[test[1]]]
            else:
                pos_line_y = [group_pos[test[0]], group_pos[test[1]]]
                pos_line_x = [max_val + prop / 2, max_val + prop / 2]
            lw = 1 if vert else 2
            ax.plot(pos_line_x, pos_line_y, color="black", lw=lw)
            delta = np.median(groups[test[0]]) - np.median(groups[test[1]])
            if vert:
                pos_text = (group_pos[test[0]], max_val + prop * 0.6)
            else:
                pos_text = (max_val + prop * 0.6, group_pos[test[0]])
            text = "p-val={:.1E}, Δ={:.1E}".format(p, delta)
            rot = 0 if vert else 270
            ax.annotate(text, xy=pos_text, size=fontsizes[2], rotation=rot)
            plot_title = title + " Two-sample t-test"
            if vert:
                ax.set_ylim(min_val - prop, max_val + prop * 2)
            else:
                ax.set_xlim(min_val - prop, max_val + prop * 2)
        else:
            p = np.nan
    else:
        p = np.nan

    # Use set_plot_fontsizes for consistent font sizing
    ax = set_plot_fontsizes(
        ax, x_label=x_label, y_label=y_label, title=plot_title, legend=False
    )

    if ret_pval:
        return p


def plot_scatter(
    groups: Dict[str, Tuple[np.ndarray, np.ndarray]],
    colors: Dict[str, List],
    metrics: List[str],
    ax: plt.Axes,
    title: str = "",
    ret_corr: bool = False,
) -> List[float]:
    """
    Plots scatter plots for the provided groups and calculates Spearman correlations.
    """
    all_x = np.concatenate([group[0] for group in groups.values()]).ravel()
    all_y = np.concatenate([group[1] for group in groups.values()]).ravel()
    max_val = all_y.max()
    min_val = all_y.min()
    prop_y = (max_val - min_val) / 15
    prop_x = (all_x.max() - all_x.min()) / 4
    counter = 0
    corrs = []

    for group, content in groups.items():
        ax.scatter(
            content[0],
            content[1],
            label=group,
            color=colors[group][0],
            alpha=0.8,
            linewidth=0,
            edgecolors="none",
        )
        r, p = spearmanr(content[0], content[1])
        ax.annotate(
            f"r={r:.2f}, p-val={p:.1E}",
            xy=(all_x.min(), max_val + prop_y * 0.6 + prop_y * counter),
            size=fontsizes[2],
            color=colors[group][0],
        )
        counter += 1
        corrs.append(r)

    r_all, p_all = spearmanr(all_x, all_y)
    ax.annotate(
        f"r={r_all:.2f}, p-val={p_all:.1E}",
        xy=(all_x.min(), max_val + prop_y * 0.6 + prop_y * counter),
        size=fontsizes[2],
        color="black",
    )
    corrs.append(r_all)

    # Use set_plot_fontsizes for consistent font sizing
    ax = set_plot_fontsizes(
        ax, x_label=metrics[0], y_label=metrics[1], title=title, legend=False
    )
    ax.legend(fontsize=fontsizes[2], frameon=False)
    ax.axis(
        [
            all_x.min() - prop_x / 4,
            all_x.max() + prop_x / 4,
            min_val - prop_y,
            max_val + prop_y * 1.5 * (len(groups) + 1),
        ]
    )

    if ret_corr:
        return corrs


def investigate_drug_gene(
    drug_combi: pd.DataFrame,
    cln_cont_table: pd.DataFrame,
    gene: str,
    drug: str,
    drugid2name: Dict[str, str],
    colors_palette: List[str],
    ncls_thr: int = 3,
) -> List:
    """
    Investigates the association between a specific drug and gene.
    """
    drug_name = drugid2name.get(drug, "Unknown Drug")

    fig, ax = plt.subplots(1, 4, figsize=(12, 3))

    df = drug_combi[(drug_combi.DRUG_ID == drug) & (drug_combi.Gene == gene)].copy()
    metric_z = "Z_SCORE_NEW"
    metric_ess = "essentiality_score"

    # Z-score Boxplot
    not_context_z = df[df.iscontext == "not_context"][metric_z].values
    context_z = df[df.iscontext == "context"][metric_z].values

    if len(context_z) >= ncls_thr and len(not_context_z) >= ncls_thr:
        groups_z = {
            "context cell lines": context_z,
            "not context cell lines": not_context_z,
        }
        colors_z = {
            "context cell lines": [colors_palette[3], "Context CL"],
            "not context cell lines": [colors_palette[0], "Not Context CL"],
        }
        group_naming_z = {
            "context cell lines": f"Context where {gene}\nis essential",
            "not context cell lines": f"Context where {gene}\nis not essential",
        }
        zscore_pval = plot_boxplot(
            groups_z,
            colors_z,
            group_naming_z,
            y_metric=f"Z-score of {drug_name}",
            ax=ax[0],
            title=f"{drug_name} targeting {gene}",
            ret_pval=True,
        )
    else:
        zscore_pval = np.nan

    # Essentiality Score Boxplot
    not_context_ess = df[df.iscontext == "not_context"][metric_ess].values
    context_ess = df[df.iscontext == "context"][metric_ess].values

    if len(context_ess) >= ncls_thr and len(not_context_ess) >= ncls_thr:
        groups_ess = {
            "context cell lines": context_ess,
            "not context cell lines": not_context_ess,
        }
        colors_ess = {
            "context cell lines": [colors_palette[3], "Context CL"],
            "not context cell lines": [colors_palette[0], "Not Context CL"],
        }
        group_naming_ess = {
            "context cell lines": f"Context where {gene}\nis essential",
            "not context cell lines": f"Context where {gene}\nis not essential",
        }
        essent_pval = plot_boxplot(
            groups_ess,
            colors_ess,
            group_naming_ess,
            y_metric=metric_ess,
            ax=ax[1],
            title=f"{drug_name} targeting {gene}",
            ret_pval=True,
        )
    else:
        essent_pval = np.nan

    # Essentiality Score without Drug Context
    df_gene = cln_cont_table[cln_cont_table.Gene == gene].copy()
    not_context_gene = df_gene[df_gene.iscontext == "not_context"][metric_ess].values
    context_gene = df_gene[df_gene.iscontext == "context"][metric_ess].values

    if len(context_gene) >= ncls_thr and len(not_context_gene) >= ncls_thr:
        groups_gene = {
            "context cell lines": context_gene,
            "not context cell lines": not_context_gene,
        }
        colors_gene = {
            "context cell lines": [colors_palette[3], "Context CL"],
            "not context cell lines": [colors_palette[0], "Not Context CL"],
        }
        group_naming_gene = {
            "context cell lines": f"Context where {gene}\nis essential",
            "not context cell lines": f"Context where {gene}\nis not essential",
        }
        essent_gene_pval = plot_boxplot(
            groups_gene,
            colors_gene,
            group_naming_gene,
            y_metric=f"Essentiality score of {gene}",
            ax=ax[2],
            title=f"Essentiality of {gene}",
            ret_pval=True,
        )
    else:
        essent_gene_pval = np.nan

    # Scatter Plot
    metrics = [metric_z, metric_ess]
    groups_scatter = {
        "not context cls": [
            df[df.iscontext == "not_context"][metric_z].values,
            df[df.iscontext == "not_context"][metric_ess].values,
        ],
        "context cls": [
            df[df.iscontext == "context"][metric_z].values,
            df[df.iscontext == "context"][metric_ess].values,
        ],
    }
    colors_scatter = {
        "not context cls": [colors_palette[0], "Not Context CL"],
        "context cls": [colors_palette[3], "Context CL"],
    }
    scatter_corrs = plot_scatter(
        groups_scatter,
        colors_scatter,
        metrics=metrics,
        ax=ax[3],
        title=f"{drug_name} targeting {gene}",
        ret_corr=True,
    )
    # plt.tight_layout()
    # plt.savefig(
    #     f"{gene}_{drug}_{drug_name}_drugresp_comp.png", dpi=300, bbox_inches="tight"
    # )
    # plt.savefig(
    #     f"{gene}_{drug}_{drug_name}_drugresp_comp.pdf", dpi=300, bbox_inches="tight"
    # )
    # plt.close(fig)

    return [
        gene,
        drug,
        drug_name,
        len(context_z),
        len(not_context_z),
        np.median(context_z) if len(context_z) else np.nan,
        np.median(not_context_z) if len(not_context_z) else np.nan,
        (
            (np.median(context_z) - np.median(not_context_z))
            if len(context_z) and len(not_context_z)
            else np.nan
        ),
        zscore_pval,
        (
            np.median(context_ess) - np.median(not_context_ess)
            if len(context_ess) and len(not_context_ess)
            else np.nan
        ),
        essent_pval,
        len(context_gene),
        len(not_context_gene),
        (
            np.median(context_gene) - np.median(not_context_gene)
            if len(context_gene) and len(not_context_gene)
            else np.nan
        ),
        essent_gene_pval,
        scatter_corrs[0] if len(scatter_corrs) > 0 else np.nan,
        scatter_corrs[1] if len(scatter_corrs) > 1 else np.nan,
        scatter_corrs[2] if len(scatter_corrs) > 2 else np.nan,
    ]


def plot_zscore_essent_diff(df, color_n_targets=False):
    fig, ax = plt.subplots(1, 1, figsize=(3, 3))

    # Create a colormap
    cmap = plt.cm.viridis

    # Normalize the 'n_targets' column to range between 0 and 1 for the color mapping
    if color_n_targets:
        suffix = "_ntargetscolor"
        norm = mcolors.Normalize(vmin=df["n_targets"].min(), vmax=df["n_targets"].max())
        sc = ax.scatter(
            df.zscore_diff,
            df.essent_drug_diff,
            alpha=0.8,
            s=20,
            c=cmap(norm(df["n_targets"].values)),
            linewidth=0,
            edgecolors="none",
        )

        # Add the colorbar
        sc = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = fig.colorbar(sc, ax=ax, shrink=0.50)
        cbar.ax.set_ylabel("Number of targets", rotation=90, fontsize=fontsizes[2])

        # Adjust the position of the colorbar title
        cbar.ax.yaxis.set_label_coords(-1.01, 0.5)

        # Set the font size of the colorbar tick labels
        cbar.ax.tick_params(labelsize=fontsizes[2])
    else:
        suffix = ""
        sc = ax.scatter(
            df.zscore_diff,
            df.essent_drug_diff,
            alpha=0.8,
            s=20,
            c=colors_palette[2],
            linewidth=0,
            edgecolors="none",
        )
    print(
        f"Number of drug-gene tuples in different quadrants (color_n_targets={color_n_targets}):"
    )
    print(
        "zscore diff < 0 , essentiality diff > 0: n={}".format(
            df.loc[(df.zscore_diff < 0) & (df.essent_drug_diff > 0)].shape[0]
        )
    )
    print(
        "zscore diff >= 0 , essentiality diff > 0: n={}".format(
            df.loc[(df.zscore_diff >= 0) & (df.essent_drug_diff > 0)].shape[0]
        )
    )
    print(
        "zscore diff < 0 , essentiality diff <= 0: n={}".format(
            df.loc[(df.zscore_diff < 0) & (df.essent_drug_diff <= 0)].shape[0]
        )
    )
    print(
        "zscore diff >= 0 , essentiality diff <= 0: n={}".format(
            df.loc[(df.zscore_diff >= 0) & (df.essent_drug_diff <= 0)].shape[0]
        )
    )

    ax.axhline(y=0, color="grey", alpha=0.7)
    ax.axvline(x=0, color="grey", alpha=0.7)

    ax = set_plot_fontsizes(
        ax,
        x_label="$\Delta$ Z-score of drug",
        y_label="$\Delta$ Essentiality score of gene",
        title=None,
    )

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    ax.set_aspect(abs(x1 - x0) / abs(y1 - y0))

    plt.tight_layout()

    if not color_n_targets:
        fig1_csv = f"Figure1_drug_agreement_zscorediff_essentdiff{suffix}_data.csv"
        df.to_csv(fig1_csv, index=False)

    plt.savefig(
        f"Figure1_drug_agreement_zscorediff_essentdiff{suffix}.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.savefig(
        f"Figure1_drug_agreement_zscorediff_essentdiff{suffix}.pdf",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def plot_gene_drug_pair(gene, drug, drug_object, drugid2name):
    rng = np.random.default_rng(seed=42)

    df = drug_object.drug_combi.loc[
        (drug_object.drug_combi.Gene == gene) & (drug_object.drug_combi.DRUG_ID == drug)
    ]

    # Separate data into two groups based on 'iscontext'
    context_data = df[df["iscontext"] == "context"]["Z_SCORE_NEW"]
    not_context_data = df[df["iscontext"] == "not_context"]["Z_SCORE_NEW"]

    # Create a figure and a set of subplots
    fig, ax = plt.subplots(1, 1, figsize=(3.5, 3.5))

    # Separate data into two groups based on 'iscontext'
    context_data = df[df["iscontext"] == "context"]
    not_context_data = df[df["iscontext"] == "not_context"]

    # Spearman correlations
    spearman_all = spearmanr(df["Z_SCORE_NEW"], df["essentiality_score"])[0]
    spearman_context = spearmanr(
        context_data["Z_SCORE_NEW"], context_data["essentiality_score"]
    )[0]
    spearman_not_context = spearmanr(
        not_context_data["Z_SCORE_NEW"], not_context_data["essentiality_score"]
    )[0]

    # Scatter plot
    ax.scatter(
        not_context_data["Z_SCORE_NEW"],
        not_context_data["essentiality_score"],
        s=20,
        color=colors_palette[0],
        alpha=0.8,
        label=f"{gene} not essential\nin contexts of cell line\n(n={not_context_data.shape[0]})",
        linewidth=0,
        edgecolors="none",
    )
    ax.scatter(
        context_data["Z_SCORE_NEW"],
        context_data["essentiality_score"],
        s=20,
        color=colors_palette[3],
        alpha=0.8,
        label=f"{gene} essential\nin contexts of cell line\n(n={context_data.shape[0]})",
        linewidth=0,
        edgecolors="none",
    )

    ax.legend(
        fontsize=fontsizes[2],
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=2,
        frameon=False,
    )

    # Display Spearman correlations
    ax.text(
        0.02,
        0.95,
        "$r_{all}$:" + f" {spearman_all:.2f}",
        transform=ax.transAxes,
        fontsize=fontsizes[2],
    )
    ax.text(
        0.02,
        0.90,
        "$r_{context}$:" + f" {spearman_context:.2f}",
        transform=ax.transAxes,
        color=colors_palette[3],
        fontsize=fontsizes[2],
    )
    ax.text(
        0.02,
        0.85,
        "$r_{not-context}$:" + f" {spearman_not_context:.2f}",
        transform=ax.transAxes,
        color=colors_palette[0],
        fontsize=fontsizes[2],
    )

    ax.axhline(0, color="grey")
    ax.axvline(0, color="grey")

    set_plot_fontsizes(
        ax=ax,
        x_label=f"Z-score of {drugid2name[drug]}",
        y_label=f"Essentiality score of {gene}",
    )

    out_scatter = df.copy()
    out_scatter["DRUG_NAME"] = drugid2name[drug]
    out_scatter.to_csv(
        f"Figure1_drugresp_essent_scatter_{gene}_{drug}_{drugid2name[drug]}_data.csv",
        index=False,
    )

    # Adjust the spacing between the subplots
    plt.tight_layout()

    plt.savefig(
        f"Figure1_drugresp_essent_scatter_{gene}_{drug}_{drugid2name[drug]}.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.savefig(
        f"Figure1_drugresp_essent_scatter_{gene}_{drug}_{drugid2name[drug]}.pdf",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def main(args):

    # Load data
    drug_resp1_path = args.gdsc1
    drug_resp2_path = args.gdsc2
    drug_meta_path = args.drug_meta_path

    drug_resp1 = pd.read_excel(drug_resp1_path)
    drug_resp2 = pd.read_excel(drug_resp2_path)
    drug_meta = pd.read_csv(drug_meta_path)

    cln_cont_table = pd.read_csv(args.cln_cont_table)
    context_genes = cln_cont_table.Gene.unique().tolist()

    cln_meta = pd.read_csv(args.cln_meta_path)
    celllines = cln_meta.dropna(subset=["CMP_model_id"]).CMP_model_id.unique().tolist()

    # Initialize Drug class
    drug_both = Drug(
        drug_resp1=drug_resp1,
        drug_resp2=drug_resp2,
        drug_meta=drug_meta,
        context_genes=context_genes,
        celllines=celllines,
    )

    # Expand by gene and merge with contexts
    drug_both.expand_bygene()
    drug_both.merge_wcontextclns(cln_cont_table, cln_meta)

    # Create drug to name mapping
    drugid2name = (
        drug_both.drug_combi[["DRUG_ID", "DRUG_NAME"]]
        .drop_duplicates()
        .set_index("DRUG_ID")["DRUG_NAME"]
        .to_dict()
    )

    # Investigate each drug-gene pair
    tables = []
    for drug, targets in drug_both.drug_targets_context_genes.items():
        for gene in targets:
            result = investigate_drug_gene(
                drug_combi=drug_both.drug_combi,
                cln_cont_table=cln_cont_table,
                gene=gene,
                drug=drug,
                drugid2name=drugid2name,
                colors_palette=colors_palette,
                ncls_thr=3,
            )
            tables.append(result)

    cols = [
        "Gene",
        "DRUG_ID",
        "DRUG_NAME",
        "n_cls_context_drug",
        "n_cls_notcontext_drug",
        "zscore_context",
        "zscore_notcontext",
        "zscore_diff",
        "zscore_pval",
        "essent_drug_diff",
        "essent_drug_pval",
        "n_cls_context",
        "n_cls_notcontext",
        "essent_diff",
        "essent_pval",
        "corr_context",
        "corr_notcontext",
        "corr_all",
    ]
    drug_gene_assocs = pd.DataFrame(tables, columns=cols)

    # Merge number of targets
    a = drug_both.drug_resp[["DRUG_ID", "PUTATIVE_TARGET"]].drop_duplicates()
    a = {row.DRUG_ID: row.PUTATIVE_TARGET.split(", ") for _, row in a.iterrows()}

    drugs = []
    n_targets = []
    for drug, genes in a.items():
        drugs.append(drug)
        n_targets.append(len(genes))

    tmp = pd.DataFrame({"DRUG_ID": drugs, "n_targets": n_targets})
    drug_gene_assocs = drug_gene_assocs.merge(tmp, on="DRUG_ID", how="left")

    # Save drug-gene associations
    assoc_output_path = "drug_gene_associations.csv"
    drug_gene_assocs.to_csv(assoc_output_path, index=False)

    # only consider drugs with one target and at least 3 drug measured cell lines per group (context and not-context)
    drug_gene_assocs_onetarget = drug_gene_assocs.loc[drug_gene_assocs.n_targets == 1]
    drug_gene_assocs_onetarget = drug_gene_assocs_onetarget.loc[
        (drug_gene_assocs_onetarget.n_cls_context_drug >= 3)
        & (drug_gene_assocs_onetarget.n_cls_notcontext_drug >= 3)
    ]
    print(
        f"{drug_gene_assocs_onetarget.shape[0]} entries of {drug_gene_assocs_onetarget.Gene.unique().shape[0]} genes are targeted by {drug_gene_assocs_onetarget.DRUG_ID.unique().shape[0]} drugs that have only one target"
    )

    # plot the difference of zscores and essentiality scores between context and not-context cell lines
    plot_zscore_essent_diff(drug_gene_assocs_onetarget, color_n_targets=False)
    plot_zscore_essent_diff(drug_gene_assocs, color_n_targets=True)

    # plot correlation of drug response and essentiality scores for the different drug-gene pair with highest and lowest difference in zscore between context and not-context cell lines
    a = drug_gene_assocs_onetarget.loc[
        drug_gene_assocs_onetarget["zscore_diff"]
        == drug_gene_assocs_onetarget["zscore_diff"].max()
    ]
    plot_gene_drug_pair(a.Gene.values[0], a.DRUG_ID.values[0], drug_both, drugid2name)

    b = drug_gene_assocs_onetarget.loc[
        drug_gene_assocs_onetarget["zscore_diff"]
        == drug_gene_assocs_onetarget["zscore_diff"].min()
    ]
    plot_gene_drug_pair(b.Gene.values[0], b.DRUG_ID.values[0], drug_both, drugid2name)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Process and analyze drug response and gene essentiality data."
    )
    parser.add_argument(
        "--cln_cont_table",
        type=str,
        required=True,
        help="Path to the table with genes, cell lines and context assignment",
    )
    parser.add_argument(
        "--cln_meta_path",
        type=str,
        required=True,
        help="Path to the cell line metadata CSV file.",
    )
    parser.add_argument(
        "--gdsc1",
        type=str,
        required=True,
        help="Path to the GDSC1 IC50 data file.",
    )
    parser.add_argument(
        "--gdsc2",
        type=str,
        required=True,
        help="Path to the GDSC2 IC50 data file.",
    )
    parser.add_argument(
        "--drug_meta_path",
        type=str,
        required=True,
        help="Path to the compound metadata file.",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_arguments()
    main(args)
