#!/usr/bin/env python
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.gridspec as gridspec
from scipy import stats
from scipy.stats import mannwhitneyu, wilcoxon, kruskal
from modules.basic_variables import *
from modules.plotting_functions import (
    box_jitter_cdf,
    gene_category_color_map,
    significance_asteriks,
)

import argparse


def harmonise_express_table_CMP(df, cell_lines_map, clns, genes, metric="tpm"):
    df = df.loc[df.model_id.isin(cell_lines_map.keys())].copy()
    df["dummyID"] = df["model_id"].map(cell_lines_map)
    df = df.loc[df.dummyID.isin(clns)]
    df = df.loc[df.gene_symbol.isin(genes)]
    df = (
        df[["dummyID", "gene_symbol", metric]]
        .reset_index(drop=True)
        .rename(columns={"gene_symbol": "Gene"})
    )
    return df


def harmonise_express_table_depmap(
    df, cell_lines_map, clns, genes, metric="log2(TPM+1)"
):
    df.columns = [
        "ModelID" if i == "Unnamed: 0" else i.split(" ")[0] for i in df.columns
    ]
    df = df.loc[df.ModelID.isin(cell_lines_map.keys())].copy()
    df["dummyID"] = df["ModelID"].map(cell_lines_map)
    df = df.loc[df.dummyID.isin(clns)]
    df = df.melt(id_vars=["ModelID", "dummyID"], var_name="Gene", value_name=metric)
    # df = df.loc[df.Gene.isin(genes)]
    print(
        "RNA expression table: Number of rows before averaging duplicates: ",
        len(df),
    )

    df = df.groupby(["dummyID", "Gene"])[metric].mean().reset_index()
    print(
        "RNA expression table: Number of rows after averaging duplicates: ",
        len(df),
    )
    return df


def harmonise_protein_table(df, cell_lines_map, clns, genes):
    df = df.loc[df.model_id.isin(cell_lines_map.keys())].copy()
    df["dummyID"] = df["model_id"].map(cell_lines_map)
    df = df.loc[df.dummyID.isin(clns)]
    # df = df.loc[df.symbol.isin(genes)]
    # there's also a protein_intensity column but that can only be used to compare the same gene across cell lines, not to compare different genes
    df = (
        df[["dummyID", "symbol", "zscore", "protein_intensity"]]
        .reset_index(drop=True)
        .rename(columns={"symbol": "Gene", "zscore": "protein_zscore"})
    )
    print(
        "Protein table: Number of rows before averaging duplicates: ",
        len(df),
    )

    df = (
        df.groupby(["dummyID", "Gene"])
        .agg({"protein_zscore": "mean", "protein_intensity": "mean"})
        .reset_index()
    )
    print(
        "Protein table: Number of rows after averaging duplicates: ",
        len(df),
    )
    return df


def harmonise_meth_table(df, cell_lines_map, clns, genes):
    df.columns = [
        (
            cell_lines_map[i.split("_")[0]]
            if i.split("_")[0] in cell_lines_map.keys()
            else i
        )
        for i in df.columns
    ]
    df["gene"] = df["locus_id"].str.split("_").str[0]
    # df = df.loc[df.gene.isin(genes)]
    cln_intersect = set(clns).intersection(df.columns)
    df = df[["locus_id", "gene"] + list(cln_intersect)]

    df = df.replace("     NA", np.nan)

    df = pd.melt(
        df,
        id_vars=["locus_id", "gene"],
        var_name="dummyID",
        value_name="1kbupstreamTSS_meth_density",
    ).rename(columns={"gene": "Gene"})
    df = df.dropna(subset=["1kbupstreamTSS_meth_density"])
    df["1kbupstreamTSS_meth_density"] = df["1kbupstreamTSS_meth_density"].astype(float)
    df = df.loc[df.dummyID.isin(clns)]

    print(
        "Methylation table: Number of rows before averaging duplicates: ",
        len(df),
    )
    # for some genes there are multiple TSS, I'll just average over them
    df = (
        df.groupby(["dummyID", "Gene"])["1kbupstreamTSS_meth_density"]
        .mean()
        .reset_index()
    )
    print(
        "Methylation table: Number of rows after averaging duplicates: ",
        len(df),
    )

    return df


def merge_tables(cln_cont_table, metric_tables_list):
    for table in metric_tables_list:
        cln_cont_table = cln_cont_table.merge(table, on=["dummyID", "Gene"], how="left")

    return cln_cont_table


def export_figure1_omics_csv(
    df: pd.DataFrame, metric_keys: list, out_path: str
) -> None:
    """
    Long-format rows matching plot_metric / box_jitter_cdf inputs (same transforms as plot_metric).
    """
    id_cols = ["dummyID", "Gene", "iscontext"] + metric_keys
    df[id_cols].to_csv(out_path, index=False)


def plot_metric(
    ax,
    df,
    metric,
    metric_name,
    title=None,
    plot_cone=False,
    alphadots=0.01,
    num_bins=1000,
):
    widths = 0.8

    ax_main = ax[0]
    ax_histogram = ax[1] if len(ax) > 1 else None

    # Prepare per-group data
    cont = df[df["iscontext"] == "context"][metric].dropna()
    notcont = df[df["iscontext"] == "not_context"][metric].dropna()
    core = df[df["iscontext"] == "core"][metric].dropna()
    never = df[df["iscontext"] == "never"][metric].dropna()

    if plot_cone:
        data_to_plot = [core, cont, notcont, never]
        labels = [
            f"core\n(n={len(core):,})",
            f"context\n(n={len(cont):,})",
            f"not context\n(n={len(notcont):,})",
            f"never\n(n={len(never):,})",
        ]
        colors = [
            gene_category_color_map["core_essential"],
            gene_category_color_map["context"],
            gene_category_color_map["not_context"],
            gene_category_color_map["never_essential"],
        ]
    else:
        data_to_plot = [cont, notcont]
        labels = [f"context\n(n={len(cont):,})", f"not context\n(n={len(notcont):,})"]
        colors = [
            gene_category_color_map["context"],
            gene_category_color_map["not_context"],
        ]

    box_jitter_cdf(
        ax_main=ax_main,
        data_to_plot=data_to_plot,
        labels=labels,
        colors=colors,
        metric_name=metric_name,
        title=title,
        alphadots=alphadots,
        widths=widths,
        ax_hist=ax_histogram,
        num_bins=num_bins,
        jitter_seed=42,
        jitter_type="laplace",
        rasterized=True,
        point_size=1,
    )


def get_stats_table(df, metrics):
    results = []

    for metric in metrics:
        context_data = df[df["iscontext"] == "context"][metric].dropna()
        not_context_data = df[df["iscontext"] == "not_context"][metric].dropna()
        core_data = df[df["iscontext"] == "core"][metric].dropna()
        never_data = df[df["iscontext"] == "never"][metric].dropna()

        # ‘less’: the distribution underlying x is stochastically less than the distribution underlying y, i.e. SX(u) < SY(u) for all u.
        # ‘greater’: the distribution underlying x is stochastically greater than the distribution underlying y, i.e. SX(u) > SY(u) for all u.
        alternative = "less" if metric == "1kbupstreamTSS_meth_density" else "greater"

        _, p_value_contvsnotcont = mannwhitneyu(
            context_data.values, not_context_data.values, alternative=alternative
        )
        _, p_value_corevscont = mannwhitneyu(
            core_data.values, context_data.values, alternative=alternative
        )
        _, p_value_contvsnever = mannwhitneyu(
            context_data.values, never_data.values, alternative=alternative
        )

        _, p_value_notcontvsnever = mannwhitneyu(
            not_context_data.values, never_data.values, alternative=alternative
        )

        results.append(
            {
                "metric": metric,
                "group1": "context",
                "group1_n_obs": len(context_data),
                "group1_mean": context_data.mean(),
                "group1_median": context_data.median(),
                "group2": "not_context",
                "group2_n_obs": len(not_context_data),
                "group2_mean": not_context_data.mean(),
                "group2_median": not_context_data.median(),
                "mean_difference": context_data.mean() - not_context_data.mean(),
                "median_difference": context_data.median() - not_context_data.median(),
                "test_altnerative": alternative,
                "mannwhitneyu_pval": p_value_contvsnotcont,
            }
        )

        results.append(
            {
                "metric": metric,
                "group1": "core",
                "group1_n_obs": len(core_data),
                "group1_mean": core_data.mean(),
                "group1_median": core_data.median(),
                "group2": "context",
                "group2_n_obs": len(context_data),
                "group2_mean": context_data.mean(),
                "group2_median": context_data.median(),
                "mean_difference": core_data.mean() - context_data.mean(),
                "median_difference": core_data.median() - context_data.median(),
                "test_altnerative": alternative,
                "mannwhitneyu_pval": p_value_corevscont,
            }
        )

        results.append(
            {
                "metric": metric,
                "group1": "context",
                "group1_n_obs": len(context_data),
                "group1_mean": context_data.mean(),
                "group1_median": context_data.median(),
                "group2": "never",
                "group2_n_obs": len(never_data),
                "group2_mean": never_data.mean(),
                "group2_median": never_data.median(),
                "mean_difference": context_data.mean() - never_data.mean(),
                "median_difference": context_data.median() - never_data.median(),
                "test_altnerative": alternative,
                "mannwhitneyu_pval": p_value_contvsnever,
            }
        )

        results.append(
            {
                "metric": metric,
                "group1": "not_context",
                "group1_n_obs": len(not_context_data),
                "group1_mean": not_context_data.mean(),
                "group1_median": not_context_data.median(),
                "group2": "never",
                "group2_n_obs": len(never_data),
                "group2_mean": never_data.mean(),
                "group2_median": never_data.median(),
                "mean_difference": not_context_data.mean() - never_data.mean(),
                "median_difference": not_context_data.median() - never_data.median(),
                "test_altnerative": alternative,
                "mannwhitneyu_pval": p_value_notcontvsnever,
            }
        )

    results_df = pd.DataFrame(results)

    return results_df


def add_significance_annotations(ax, df, metric, stat_tests_metric):
    if stat_tests_metric is None or stat_tests_metric.empty:
        return

    groups_order = ["core", "context", "not_context", "never"]
    x_positions = {group: (i * 2) + 1 for i, group in enumerate(groups_order)}

    data_values = []
    for group in groups_order:
        group_vals = df[df["iscontext"] == group][metric].dropna()
        data_values.extend(group_vals.values.tolist())

    if len(data_values) == 0:
        return

    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min if y_max > y_min else 1.0
    data_max = max(data_values) + y_range * 0.05
    h = y_range * 0.02
    y_offset = y_range * 0.06

    def sort_key(row):
        idx1 = groups_order.index(row["group1"])
        idx2 = groups_order.index(row["group2"])
        return (abs(idx1 - idx2), min(idx1, idx2))

    tests_sorted = sorted(stat_tests_metric.to_dict("records"), key=sort_key)

    max_thresh = max(significance_asteriks.keys())
    new_y_max = y_max

    for i, test in enumerate(tests_sorted):
        g1 = test["group1"]
        g2 = test["group2"]
        if g1 not in groups_order or g2 not in groups_order:
            continue

        data1 = df[df["iscontext"] == g1][metric].dropna()
        data2 = df[df["iscontext"] == g2][metric].dropna()
        if data1.empty or data2.empty:
            continue

        x1 = x_positions[g1]
        x2 = x_positions[g2]

        y = data_max + y_offset * i
        ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1, c="black")

        height = h * 2

        pval = test["mannwhitneyu_pval"]
        if pval >= max_thresh:
            pval_text = f"p = {pval:.2f}"
            height *= 1.3
        else:
            smaller_limits = [
                limit for limit in significance_asteriks.keys() if pval < limit
            ]
            if len(smaller_limits) == 0:
                pval_text = f"p = {pval:.2f}"
                height *= 1.15
            else:
                pval_limit = min(smaller_limits)
                pval_text = significance_asteriks[pval_limit]

        ax.text(
            (x1 + x2) * 0.5,
            y + height,
            pval_text,
            ha="center",
            va="center",
            fontsize=fontsizes[2],
        )

        if y + (h * 3) > new_y_max:
            new_y_max = y + (h * 3)

    if new_y_max > y_max:
        ax.set_ylim(y_min, new_y_max)


def analyse_proteomics_context_effect(
    cln_cont_table_metrics,
    protein_metric="protein_zscore",
    output_prefix="proteomics",
):
    """
    Analyse proteomics data in cln_cont_table_metrics: (1) context effect via
    per-gene Delta Z and one-sample Wilcoxon; (2) variance (SD across cell lines)
    by gene group (core / context / never) and Kruskal-Wallis.
    """
    df = cln_cont_table_metrics.dropna(subset=[protein_metric]).copy()
    if df.empty:
        print(
            f"[analyse_proteomics_context_effect] No rows with non-NA {protein_metric}; skipping."
        )
        return

    # ---- Analysis 1: Context effect (Delta Z) ----
    # Context-essential genes: have both context and not_context rows
    genes_with_context = set(df.loc[df["iscontext"] == "context", "Gene"].unique())
    genes_with_not_context = set(
        df.loc[df["iscontext"] == "not_context", "Gene"].unique()
    )
    context_essential_genes = set(genes_with_context).intersection(
        genes_with_not_context
    )

    delta_z_list = []
    tmp = []
    for g in context_essential_genes:
        rows_g = df[df["Gene"] == g]
        z_essential = rows_g.loc[
            rows_g["iscontext"] == "context", protein_metric
        ].median()
        z_non_essential = rows_g.loc[
            rows_g["iscontext"] == "not_context", protein_metric
        ].median()
        tmp.append(
            {
                "Gene": g,
                "z_essential": z_essential,
                "n_essential": len(rows_g.loc[rows_g["iscontext"] == "context"]),
                "z_non_essential": z_non_essential,
                "n_non_essential": len(
                    rows_g.loc[rows_g["iscontext"] == "not_context"]
                ),
                "delta_z": z_essential - z_non_essential,
            }
        )

    delta_z_df = pd.DataFrame(tmp)
    delta_z_df.to_csv(f"{output_prefix}_context_effect_deltaZ_by_gene.csv", index=False)

    delta_z_df = delta_z_df.loc[
        (delta_z_df["n_essential"] >= 10) & (delta_z_df["n_non_essential"] >= 10)
    ]

    delta_z = delta_z_df["delta_z"].values
    n_genes_delta = len(delta_z)

    if n_genes_delta == 0:
        print(
            "[analyse_proteomics_context_effect] No context-essential genes with both context and not_context rows; skipping Delta Z."
        )
    else:
        stat_w, pval_w = wilcoxon(delta_z, alternative="greater")
        print("--- Proteomics Analysis 1: Context effect (Delta Z) ---")
        print(
            f"Number of genes for which Delta Z could be calculated: {n_genes_delta} out of {len(context_essential_genes)} context-essential genes."
        )
        print(
            f"One-Sample Wilcoxon Signed-Rank Test (H1: median Delta Z > 0): statistic={stat_w:.4f}, p-value={pval_w:.4f}"
        )
        print("--------------------------------------------------------")

        fig, ax = plt.subplots(1, 1, figsize=(2.5, 3))
        ax.hist(
            delta_z,
            bins=50,
            color=colors_palette[3],
            edgecolor=colors_palette[3],
        )
        ax.axvline(0, color="grey", linewidth=1)
        ax.text(
            0.95,
            0.95,
            f"p = {pval_w:.2e}" if pval_w < 0.01 else f"p = {pval_w:.3f}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=fontsizes[2],
        )
        set_plot_fontsizes(
            ax,
            x_label=r"$\Delta Z$ (cont. - not cont.)",
            y_label="No. of genes",
        )
        fig.tight_layout()
        delta_z_df.to_csv(
            f"{output_prefix}_context_effect_deltaZ_histogram_data.csv", index=False
        )
        fig.savefig(
            f"{output_prefix}_context_effect_deltaZ_histogram.png",
            dpi=800,
            bbox_inches="tight",
        )
        fig.savefig(
            f"{output_prefix}_context_effect_deltaZ_histogram.pdf",
            dpi=1200,
            bbox_inches="tight",
        )
        plt.close(fig)

    # ---- Analysis 2: Variance (SD across cell lines) by gene group ----
    # Per-gene SD of protein_intensity across cell lines (normalized spread; for log-scale data SD_log2 is analogous)
    sd_per_gene = (
        df.groupby("Gene")["protein_intensity"].agg(["std", "count"]).reset_index()
    )
    sd_per_gene = sd_per_gene.rename(columns={"std": "sd_value"})
    sd_per_gene = sd_per_gene.dropna(subset=["sd_value"])
    # Need at least 2 observations per gene for SD
    sd_per_gene = sd_per_gene[sd_per_gene["count"] >= 2].drop(columns=["count"])

    if sd_per_gene.empty:
        print(
            "[analyse_proteomics_context_effect] No genes with valid SD; skipping variance analysis."
        )
        return

    # Assign each gene to one group: core, context, or never
    genes_core = set(df.loc[df["iscontext"] == "core", "Gene"].unique())
    genes_never = set(df.loc[df["iscontext"] == "never", "Gene"].unique())
    genes_context = set(df.loc[df["iscontext"] == "context", "Gene"].unique())

    def assign_group(g):
        if g in genes_context:
            return "context"
        if g in genes_core:
            return "core"
        if g in genes_never:
            return "never"
        return None

    sd_per_gene["group"] = sd_per_gene["Gene"].map(assign_group)
    sd_per_gene = sd_per_gene.dropna(subset=["group"])

    if sd_per_gene.empty:
        print(
            "[analyse_proteomics_context_effect] No genes in core/context/never; skipping variance analysis."
        )
        return

    core_sd = sd_per_gene[sd_per_gene["group"] == "core"]["sd_value"].values
    context_sd = sd_per_gene[sd_per_gene["group"] == "context"]["sd_value"].values
    never_sd = sd_per_gene[sd_per_gene["group"] == "never"]["sd_value"].values

    h_stat, p_kw = kruskal(core_sd, context_sd, never_sd)
    print("--- Proteomics Analysis 2: Variance (SD) by gene group ---")
    print(f"Kruskal-Wallis H-test: H={h_stat:.4f}, p-value={p_kw:.4f}")
    print(
        f"Group sizes: core n={len(core_sd)}, context n={len(context_sd)}, never n={len(never_sd)}"
    )
    print("----------------------------------------------------------------")

    # Pairwise tests for significance annotations
    _, p_context_core = mannwhitneyu(context_sd, core_sd, alternative="greater")
    _, p_core_never = mannwhitneyu(core_sd, never_sd, alternative="two-sided")
    _, p_context_never = mannwhitneyu(context_sd, never_sd, alternative="greater")
    stat_tests_sd = pd.DataFrame(
        [
            {
                "group1": "context",
                "group2": "core",
                "alternative": "greater",
                "mannwhitneyu_pval": p_context_core,
            },
            # {
            #     "group1": "core",
            #     "group2": "never",
            #     "alternative": "two-sided",
            #     "mannwhitneyu_pval": p_core_never,
            # },
            {
                "group1": "context",
                "group2": "never",
                "alternative": "greater",
                "mannwhitneyu_pval": p_context_never,
            },
        ]
    )

    data_to_plot = [core_sd, context_sd, never_sd]
    labels = [
        f"core-ess.\ngenes\n(n={len(core_sd):,})",
        f"context-essen.\ngenes\n(n={len(context_sd):,})",
        f"never-essen.\ngenes\n(n={len(never_sd):,})",
    ]
    colors = [
        gene_category_color_map["core_essential"],
        gene_category_color_map["context"],
        gene_category_color_map["never_essential"],
    ]

    fig = plt.figure(figsize=(4.0, 3))
    gs = gridspec.GridSpec(1, 2, width_ratios=[3, 1], wspace=0.1)
    ax_main = fig.add_subplot(gs[0])
    ax_histogram = fig.add_subplot(gs[1], sharey=ax_main)
    ax = [ax_main, ax_histogram]

    box_jitter_cdf(
        ax_main=ax_main,
        data_to_plot=data_to_plot,
        labels=labels,
        colors=colors,
        metric_name="Std of protein intensity",
        alphadots=0.1,
        widths=0.8,
        ax_hist=ax_histogram,
        num_bins=50,
        jitter_seed=42,
        jitter_type="laplace",
        rasterized=True,
        point_size=1,
    )
    add_significance_annotations_three_groups(
        ax_main, data_to_plot, stat_tests_sd, groups_order=["core", "context", "never"]
    )
    fig.tight_layout()
    sd_per_gene.to_csv(
        f"{output_prefix}_variance_SD_by_group_data.csv",
        index=False,
    )
    fig.savefig(
        f"{output_prefix}_variance_SD_by_group.png",
        dpi=800,
        bbox_inches="tight",
    )
    fig.savefig(
        f"{output_prefix}_variance_SD_by_group.pdf",
        dpi=1200,
        bbox_inches="tight",
    )
    plt.close(fig)

    stat_tests_sd.to_csv(
        f"{output_prefix}_variance_SD_by_group_stattests.csv", index=False
    )


def add_significance_annotations_three_groups(
    ax, data_to_plot, stat_tests, groups_order
):
    """Add pairwise significance brackets for three groups (e.g. core, context, never)."""
    if stat_tests is None or stat_tests.empty:
        return
    x_positions = {g: (i * 2) + 1 for i, g in enumerate(groups_order)}
    all_vals = []
    for d in data_to_plot:
        all_vals.extend(np.asarray(d).tolist())
    if not all_vals:
        return
    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min if y_max > y_min else 1.0
    data_max = max(all_vals) + y_range * 0.05
    h = y_range * 0.02
    y_offset = y_range * 0.07

    def sort_key(row):
        idx1 = groups_order.index(row["group1"])
        idx2 = groups_order.index(row["group2"])
        return (abs(idx1 - idx2), min(idx1, idx2))

    tests_sorted = sorted(stat_tests.to_dict("records"), key=sort_key)
    new_y_max = y_max

    for i, test in enumerate(tests_sorted):
        g1, g2 = test["group1"], test["group2"]
        if g1 not in groups_order or g2 not in groups_order:
            continue
        x1 = x_positions[g1]
        x2 = x_positions[g2]
        y = data_max + y_offset * i
        ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1, c="black")
        height = h * 2
        pval = test["mannwhitneyu_pval"]
        if pval >= max(significance_asteriks.keys()):
            pval_text = f"p = {pval:.2f}"
            height *= 1.3
        else:
            smaller_limits = [
                limit for limit in significance_asteriks.keys() if pval < limit
            ]
            if len(smaller_limits) == 0:
                pval_text = f"p = {pval:.2f}"
                height *= 1.15
            else:
                pval_text = significance_asteriks[min(smaller_limits)]
        ax.text(
            (x1 + x2) * 0.5,
            y + height,
            pval_text,
            ha="center",
            va="center",
            fontsize=fontsizes[2],
        )
        if y + (h * 3) > new_y_max:
            new_y_max = y + (h * 3)
    if new_y_max > y_max:
        ax.set_ylim(y_min, new_y_max)


def plot_omics(
    df,
    metrics,
    title=None,
    plot_cone=False,
    plot_margin=True,
    alphadots=0.01,
    num_bins=1000,
):
    if plot_margin:
        fig = plt.figure(figsize=(5.2 * len(metrics), 3))
        width_ratios = []
        n_plots = 0
        for i in enumerate(metrics):
            width_ratios.append(4)
            width_ratios.append(1)
            n_plots += 2
            if len(metrics) > 1:
                width_ratios.append(0.5)
                n_plots += 1
        gs = gridspec.GridSpec(1, n_plots, width_ratios=width_ratios, wspace=0.1)
    else:
        fig, axes = plt.subplots(1, len(metrics), figsize=(3.7 * len(metrics), 3))
        if len(metrics) < 2:
            axes = [axes]

    for i, metric in enumerate(metrics.items()):
        if plot_margin:
            ax_main = fig.add_subplot(gs[i * 3])
            ax_histogram = fig.add_subplot(gs[i * 3 + 1], sharey=ax_main)
            ax = [ax_main, ax_histogram]
        else:
            ax = [axes[i]]
        plot_metric(
            ax,
            df,
            metric[0],
            metric[1],
            title,
            plot_cone,
            alphadots=alphadots,
            num_bins=num_bins,
        )

    return fig


def create_folders(outputdir):
    if not os.path.exists(f"{outputdir}/literatureexamples"):
        os.makedirs(f"{outputdir}/literatureexamples")


def prepare_corenever_data(essentiality_file, geneannotcone):
    geneannotcone = pd.read_csv(geneannotcone)
    coreessentials = geneannotcone.loc[
        geneannotcone.CoRe_FiPer_AUC == True
    ].Gene.unique()
    neveressentials = geneannotcone.loc[
        geneannotcone.CoRe_BAGEL_never == True
    ].Gene.unique()
    all_genes = geneannotcone.Gene.unique()

    essentiality = pd.read_csv(essentiality_file)
    essentiality_cone = (
        essentiality.loc[
            essentiality.Gene.isin(set(coreessentials).union(set(neveressentials)))
        ]
        .drop(columns="gene_type")
        .copy()
    )
    essentiality_cone["iscontext"] = [
        "core" if gene in coreessentials else "never" for gene in essentiality_cone.Gene
    ]
    essentiality_cone = essentiality_cone.melt(
        id_vars=["Gene", "iscontext"],
        var_name="dummyID",
        value_name="essentiality_score",
    )

    return (essentiality_cone, coreessentials, neveressentials, all_genes)


def prepare_meta_data(meta_file):
    cell_lines = pd.read_csv(meta_file)
    clns_depname2dummy = cell_lines.set_index("DepMap_StrippedCellLineName")[
        "dummyID"
    ].to_dict()
    clns_depid2dummy = cell_lines.set_index("DepMap_ModelID")["dummyID"].to_dict()
    clns_modelid2dummy = cell_lines.set_index("CMP_model_id")["dummyID"].to_dict()

    return (clns_depname2dummy, clns_depid2dummy, clns_modelid2dummy)


def prepare_data(args):
    cln_cont_table = pd.read_csv(args.cln_cont_table)
    proteomics = pd.read_csv(args.proteomics)
    rnaexpression_depmap = pd.read_csv(args.rnaexpression)
    methylation = pd.read_table(args.methylation, sep="\t")

    essentiality_cone, coreessentials, neveressentials, all_genes = (
        prepare_corenever_data(args.essentialityscores, args.geneannotcone)
    )

    clns_depname2dummy, clns_depid2dummy, clns_modelid2dummy = prepare_meta_data(
        args.cln_meta
    )

    examples = pd.read_csv(args.litexamples)
    examples = examples.loc[examples.Type.str.contains("Omics")]

    cln_cont_table = pd.concat(
        [
            cln_cont_table,
            essentiality_cone[["Gene", "dummyID", "iscontext", "essentiality_score"]],
        ]
    )

    clns = cln_cont_table.dummyID.unique()

    all_other_genes = (
        set(all_genes)
        .difference(coreessentials)
        .difference(neveressentials)
        .difference(cln_cont_table.Gene.unique())
    )

    other_genes_df = pd.MultiIndex.from_product(
        [sorted(all_other_genes), clns], names=["Gene", "dummyID"]
    ).to_frame(index=False)
    other_genes_df["iscontext"] = "not_annotated"
    other_genes_df["essentiality_score"] = np.nan

    cln_cont_table = pd.concat(
        [cln_cont_table, other_genes_df],
        ignore_index=True,
    ).reset_index(drop=True)

    expr_harm_depmap = harmonise_express_table_depmap(
        rnaexpression_depmap, clns_depid2dummy, clns, all_genes, metric="log2(TPM+1)"
    )
    prot_harm = harmonise_protein_table(proteomics, clns_modelid2dummy, clns, all_genes)
    meth_harm = harmonise_meth_table(methylation, clns_depname2dummy, clns, all_genes)

    cln_cont_table_metrics = merge_tables(
        cln_cont_table, [expr_harm_depmap, prot_harm, meth_harm]
    )

    # remove context genes that are core
    # remove never that are context
    print("Context genes that are also core only show up in the core group")
    print(
        "Never-essential genes that are also context only show up in the context group"
    )

    contgenes = cln_cont_table_metrics.loc[
        cln_cont_table_metrics.iscontext == "context"
    ].Gene.unique()
    nevergenes = set(neveressentials).difference(contgenes)
    contgenes = set(contgenes).difference(coreessentials)
    tmp_cont = cln_cont_table_metrics.loc[
        (cln_cont_table_metrics.iscontext.isin(["context", "not_context"]))
        & (cln_cont_table_metrics.Gene.isin(contgenes))
    ]
    tmp_core = cln_cont_table_metrics.loc[
        cln_cont_table_metrics.iscontext.isin(["core"])
    ]
    tmp_never = cln_cont_table_metrics.loc[
        (cln_cont_table_metrics.iscontext.isin(["never"]))
        & (cln_cont_table_metrics.Gene.isin(nevergenes))
    ]
    tmp_notannotated = cln_cont_table_metrics.loc[
        cln_cont_table_metrics.iscontext.isin(["not_annotated"])
    ]

    cln_cont_table_metrics_nointersect = pd.concat(
        [tmp_cont, tmp_core, tmp_never, tmp_notannotated]
    )

    return (
        cln_cont_table_metrics_nointersect,
        coreessentials,
        neveressentials,
        examples,
    )


def plot_examples(cln_cont_table_metrics, metrics, examples):
    for gene in examples.Gene.unique():
        df = cln_cont_table_metrics.loc[cln_cont_table_metrics.Gene == gene]
        fig = plot_omics(
            df, metrics, title=gene, plot_margin=False, alphadots=0.4, num_bins=10
        )
        fig.savefig(
            "literatureexamples/{}_omics.png".format(gene),
            dpi=800,
            bbox_inches="tight",
        )
        fig.savefig(
            "literatureexamples/{}_omics.pdf".format(gene),
            dpi=1200,
            bbox_inches="tight",
        )

        fig = plot_omics(
            df,
            {"essentiality_score": "Essentiality score"},
            title=gene,
            plot_margin=False,
            alphadots=0.4,
            num_bins=10,
        )
        fig.savefig(
            "literatureexamples/{}_essentiality_score.png".format(gene),
            dpi=1200,
            bbox_inches="tight",
        )
        fig.savefig(
            "literatureexamples/{}_essentiality_score.pdf".format(gene),
            dpi=1200,
            bbox_inches="tight",
        )


def plot_allgenes(
    cln_cont_table_metrics,
    metrics,
    coreessentials,
    neveressentials,
    plot_significance=False,
    stat_tests=None,
):

    # export_figure1_omics_csv(
    #     cln_cont_table_metrics,
    #     list(metrics.keys()),
    #     "Figure1_contextgenes_omics_four_groups_all_modalities_long.csv",
    # )
    fig = plot_omics(
        cln_cont_table_metrics,
        metrics,
        plot_cone=True,
        plot_margin=True,
        alphadots=0.1,
        num_bins=50,
    )
    if plot_significance and stat_tests is not None:
        for i, metric in enumerate(metrics.keys()):
            ax_main = fig.axes[i * 2]
            stat_tests_metric = stat_tests.loc[stat_tests["metric"] == metric]
            add_significance_annotations(
                ax_main, cln_cont_table_metrics, metric, stat_tests_metric
            )
    fig.savefig("contextgenes_omics.png", dpi=800, bbox_inches="tight")
    fig.savefig("contextgenes_omics.pdf", dpi=1200, bbox_inches="tight")
    for metric in metrics.items():
        export_figure1_omics_csv(
            cln_cont_table_metrics,
            [metric[0]],
            f"Figure1_contextgenes_omics_{metric[0]}_data.csv",
        )
        tmp = {metric[0]: metric[1]}
        fig = plot_omics(
            cln_cont_table_metrics,
            tmp,
            plot_cone=True,
            plot_margin=True,
            alphadots=0.1,
            num_bins=50,
        )
        if plot_significance and stat_tests is not None:
            ax_main = fig.axes[0]
            stat_tests_metric = stat_tests.loc[stat_tests["metric"] == metric[0]]
            add_significance_annotations(
                ax_main,
                cln_cont_table_metrics,
                metric[0],
                stat_tests_metric,
            )
        fig.savefig(
            f"Figure1_contextgenes_omics_{metric[0]}.png", dpi=800, bbox_inches="tight"
        )
        fig.savefig(
            f"Figure1_contextgenes_omics_{metric[0]}.pdf", dpi=1200, bbox_inches="tight"
        )

        # print out the means for manuscript
        print(f"{metric[0]}")
        means = {}
        medians = {}
        for context in ["context", "not_context", "never", "core"]:
            means[context] = cln_cont_table_metrics.loc[
                cln_cont_table_metrics.iscontext == context, metric[0]
            ].mean()

            medians[context] = cln_cont_table_metrics.loc[
                cln_cont_table_metrics.iscontext == context, metric[0]
            ].median()

            sigma = cln_cont_table_metrics.loc[
                cln_cont_table_metrics.iscontext == context, metric[0]
            ].std()

            print(f"{context} mean: {means[context]:.2f}")
            print(f"{context} median: {medians[context]:.2f}")
            print(f"{context} std: {sigma:.2f}")

        print(
            f"Mean Difference context vs not context: {means['context'] - means['not_context']:.2f}"
        )
        print(
            f"Mean Difference context vs never: {means['context'] - means['never']:.2f}"
        )
        print(
            f"Mean Difference context vs core: {means['context'] - means['core']:.2f}"
        )
        print(
            f"Mean Difference not context vs never: {means['not_context'] - means['never']:.2f}"
        )
        print(
            f"Mean Difference not context vs core: {means['not_context'] - means['core']:.2f}"
        )

        print(
            f"Median Difference context vs not context: {medians['context'] - medians['not_context']:.2f}"
        )
        print(
            f"Median Difference context vs never: {medians['context'] - medians['never']:.2f}"
        )
        print(
            f"Median Difference context vs core: {medians['context'] - medians['core']:.2f}"
        )
        print(
            f"Median Difference not context vs never: {medians['not_context'] - medians['never']:.2f}"
        )
        print(
            f"Median Difference not context vs core: {medians['not_context'] - medians['core']:.2f}"
        )

        print("-------------------------")

    fig = plot_omics(
        cln_cont_table_metrics,
        {"essentiality_score": "Essentiality score"},
        plot_cone=True,
        plot_margin=True,
        alphadots=0.1,
        num_bins=50,
    )
    fig.savefig(
        f"contextgenes_omics_essentiality_score.png", dpi=800, bbox_inches="tight"
    )
    fig.savefig(
        f"contextgenes_omics_essentiality_score.pdf", dpi=1200, bbox_inches="tight"
    )

    # plot only gene-cell line tuples that have data in all three modalities
    cln_cont_table_metrics_intsectgenes = cln_cont_table_metrics.dropna(
        subset=["log2(TPM+1)", "protein_zscore", "1kbupstreamTSS_meth_density"]
    )
    fig = plot_omics(
        cln_cont_table_metrics_intsectgenes,
        metrics,
        plot_cone=True,
        plot_margin=True,
        alphadots=0.1,
        num_bins=50,
    )
    if plot_significance and stat_tests is not None:
        for i, metric in enumerate(metrics.keys()):
            ax_main = fig.axes[i * 2]
            stat_tests_metric = stat_tests.loc[stat_tests["metric"] == metric]
            add_significance_annotations(
                ax_main,
                cln_cont_table_metrics_intsectgenes,
                metric,
                stat_tests_metric,
            )
    fig.savefig(
        "contextgenes_omics_intersectinggenes.png", dpi=800, bbox_inches="tight"
    )
    fig.savefig(
        "contextgenes_omics_intersectinggenes.pdf", dpi=1200, bbox_inches="tight"
    )
    for metric in metrics.items():
        tmp = {metric[0]: metric[1]}
        fig = plot_omics(
            cln_cont_table_metrics_intsectgenes,
            tmp,
            plot_cone=True,
            plot_margin=True,
            alphadots=0.1,
            num_bins=50,
        )
        if plot_significance and stat_tests is not None:
            ax_main = fig.axes[0]
            stat_tests_metric = stat_tests.loc[stat_tests["metric"] == metric[0]]
            add_significance_annotations(
                ax_main,
                cln_cont_table_metrics_intsectgenes,
                metric[0],
                stat_tests_metric,
            )
        fig.savefig(
            f"contextgenes_omics_intersectinggenes_{metric[0]}.png",
            dpi=800,
            bbox_inches="tight",
        )
        fig.savefig(
            f"contextgenes_omics_intersectinggenes_{metric[0]}.pdf",
            dpi=1200,
            bbox_inches="tight",
        )

    fig = plot_omics(
        cln_cont_table_metrics_intsectgenes,
        {"essentiality_score": "Essentiality score"},
        plot_cone=True,
        plot_margin=True,
        alphadots=0.1,
        num_bins=50,
    )
    fig.savefig(
        f"contextgenes_omics_intersectinggenes_essentiality_score.png",
        dpi=800,
        bbox_inches="tight",
    )
    fig.savefig(
        f"contextgenes_omics_intersectinggenes_essentiality_score.pdf",
        dpi=1200,
        bbox_inches="tight",
    )

    return cln_cont_table_metrics


def test_overrepresentation(df, group, data_column):
    contingency_table = pd.crosstab(df["iscontext"] == group, df[data_column].notna())
    a = contingency_table.iloc[0, 0]  # iscontext == False and data_column is NA
    b = contingency_table.iloc[
        0, 1
    ]  # iscontext == False and data_column is not NA, i.e. measurement present
    c = contingency_table.iloc[1, 0]  # iscontext == True and data_column is NA
    d = contingency_table.iloc[
        1, 1
    ]  # iscontext == True and data_column is not NA, i.e. measurement present
    # rearrange the contingency table to be in the format:
    contingency_table = np.array([[d, c], [b, a]])
    oddsratio, p_value = stats.fisher_exact(contingency_table, alternative="two-sided")

    return (oddsratio, p_value, [d, c, b, a])


def calc_overrepresentation_omics(cln_cont_table_metrics, data_columns):
    groups = cln_cont_table_metrics.iscontext.unique()
    # exclude not_annotated
    groups = [group for group in groups if group != "not_annotated"]

    results = []
    for group in groups:
        for data_column in data_columns:
            oddsratio, p_value, contingency_table = test_overrepresentation(
                cln_cont_table_metrics, group, data_column
            )
            results.append(
                (
                    group,
                    data_column,
                    p_value,
                    oddsratio,
                    contingency_table[0],
                    contingency_table[1],
                    contingency_table[2],
                    contingency_table[3],
                )
            )

    results_df = pd.DataFrame(
        results,
        columns=[
            "gene_group",
            "omics_layer",
            "p_value",
            "odds_ratio",
            "n_ingroup_measurement",
            "n_ingroup_not_measurement",
            "n_outgroup_measurement",
            "n_outgroup_not_measurement",
        ],
    )

    return results_df


def plot_overrepresentation(results_df, metrics):

    fig, ax = plt.subplots(1, 1, figsize=(3.5, 3.0))
    ax.axvline(1, color="grey")
    genegroups = ["core", "context", "not_context", "never"]
    colors = [
        gene_category_color_map["core_essential"],
        gene_category_color_map["context"],
        gene_category_color_map["not_context"],
        gene_category_color_map["never_essential"],
    ]
    omiclevels = metrics.keys()
    labels = [metrics[i] for i in omiclevels]

    for i, level in enumerate(omiclevels):
        groupcounter = -0.15
        for j, group in enumerate(genegroups):
            res = results_df.loc[
                (results_df["omics_layer"] == level)
                & (results_df["gene_group"] == group)
            ]
            pval = res["p_value"].iloc[0] if res["p_value"].iloc[0] > 1e-10 else 1e-10
            size = 30  # (-1 * np.log10(pval) + 1) * 2.5
            ax.scatter(
                res["odds_ratio"],
                i + groupcounter,
                color=colors[j],
                s=size,
            )
            groupcounter += 0.1

    ax.set_yticks(np.arange(len(omiclevels)))

    set_plot_fontsizes(
        ax,
        x_label="Enrichment of gene group\nin omics layer (odds ratio)",
        y_label="",
    )
    ax.set_yticklabels(labels)

    legend_elements = [
        mlines.Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=colors[i],
            markersize=5,
            label=group.replace("_", " "),
        )
        for i, group in enumerate(genegroups)
    ]

    ax.legend(
        handles=legend_elements,
        fontsize=fontsizes[2],
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=(len(legend_elements) + 1) // 2,
        frameon=False,
    )

    plt.tight_layout()

    enrich_plot = results_df.copy()
    enrich_plot["omics_label"] = enrich_plot["omics_layer"].map(metrics)
    enrich_plot.to_csv("Figure1_enrichment_genecategories_omics_data.csv", index=False)

    fig.savefig(
        "Figure1_enrichment_genecategories_omics.png", dpi=300, bbox_inches="tight"
    )
    fig.savefig(
        "Figure1_enrichment_genecategories_omics.pdf", dpi=300, bbox_inches="tight"
    )


def parse_arguments():
    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--cln_meta",
        type=str,
        required=True,
        help="Path to the table with cell line metadata",
    )

    argParser.add_argument(
        "--cln_cont_table",
        type=str,
        required=True,
        help="Path to the table with genes, cell lines and context assignment",
    )

    argParser.add_argument(
        "--essentialityscores",
        type=str,
        required=True,
        help="Table containing essentiality scores for each gene per cell line in long format",
    )

    argParser.add_argument(
        "--methylation",
        type=str,
        required=True,
        help="Table with methylation data",
    )

    argParser.add_argument(
        "--rnaexpression",
        type=str,
        required=True,
        help="Table with RNA expression data",
    )

    argParser.add_argument(
        "--proteomics",
        type=str,
        required=True,
        help="Table with proteomics data",
    )

    argParser.add_argument(
        "--litexamples",
        type=str,
        required=True,
        help="Table with literature examples",
    )

    argParser.add_argument(
        "--geneannotcone",
        type=str,
        required=True,
        help="Path to the file with gene annotations for core and never essential genes",
    )

    return argParser.parse_args()


def main():
    args = parse_arguments()

    create_folders(".")

    cln_cont_table_metrics, coreessentials, neveressentials, examples = prepare_data(
        args
    )

    metrics = {
        "1kbupstreamTSS_meth_density": "Methylation\ndensity",
        "log2(TPM+1)": "RNA\nexpression",
        "protein_zscore": "Protein\nabundance",
    }
    stat_tests = get_stats_table(cln_cont_table_metrics, metrics)

    analyse_proteomics_context_effect(
        cln_cont_table_metrics,
        protein_metric="protein_zscore",
        output_prefix="Figure1_proteomics",
    )

    plot_examples(cln_cont_table_metrics, metrics, examples)
    plot_allgenes(
        cln_cont_table_metrics,
        metrics,
        coreessentials,
        neveressentials,
        plot_significance=True,
        stat_tests=stat_tests,
    )

    enrich_results = calc_overrepresentation_omics(
        cln_cont_table_metrics, metrics.keys()
    )
    stat_tests.to_csv("contextgenes_omics_stattests.csv", index=False)
    enrich_results.to_csv("enrichment_genecategories_omics.csv", index=False)
    # remove the not_annotated group from the table
    cln_cont_table_metrics = cln_cont_table_metrics.loc[
        cln_cont_table_metrics.iscontext != "not_annotated"
    ]
    cln_cont_table_metrics.to_csv("contextgenes_omics.csv", index=False)

    plot_overrepresentation(enrich_results, metrics)


if __name__ == "__main__":
    main()
