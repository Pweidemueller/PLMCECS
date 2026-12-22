#!/usr/bin/env python

from modules.data_wrangling_functions import *
from modules.basic_variables import *
from scipy import stats
import os
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib import patches
import numpy as np
import networkx as nx
import scipy.cluster.hierarchy as sch
from scipy.spatial.distance import squareform
from scipy.spatial.distance import pdist
from matplotlib.patches import Circle, Ellipse, Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize
import matplotlib.patches as mpatches
from mpl_toolkits.axes_grid1 import make_axes_locatable

gene_category_color_map = {
    "common": colors_palette[2],
    "medium": colors_palette[0],
    "rare": colors_palette[4],
    "robustly_unique": colors_palette[3],
    "core_essential": colors_palette[2],
    "never_essential": colorblindfr["additional"][1],
    "not_enough_tissues": "grey",
    "context": colors_palette[3],
    "not_context": colors_palette[0],
    "decreased_essentiality": colors_palette[1],
    "increased_essentiality": colors_palette[3],
}

significance_asteriks = {
    0.05: "*",
    0.01: "**",
    0.001: "***",
    0.0001: "****",
}

# Custom color map for visualizations
color_map_no_gray = [
    "#0072b2",  # Base Blue
    "#005a90",  # Darker Blue
    "#339ac8",  # Lighter Blue
    "#56b4e9",  # Light Blue
    "#e69d00",  # Base Orange
    "#cc8400",  # Deeper Orange
    "#ffb733",  # Lighter Orange
    "#d95f02",  # Warm Orange
    "#009e73",  # Green
    "#1b9e77",  # Teal Green
    "#a6d854",  # Soft Lime Green
    "#cc79a7",  # Magenta
    "#c44eab",  # Deeper Magenta
    "#e78ac3",  # Light Pink-Magenta
    "#f0e442",  # Yellow
    "#ffd92f",  # Brighter Yellow
    "#7570b3",  # Purple
    "#9e9ac8",  # Soft Purple
    "#a6761d",  # Brownish Gold
    "#e5c494",  # Light Brown-Gold
]

tissue_colors = {
    "Biliary_Tract": "#a6d854",
    "Bladder": "#d95f02",
    "Bone": "#cc79a7",
    "Breast": "#9e9ac8",
    "Central_Nervous_System": "#ffd92f",
    "Cervix": "#005a90",
    "Esophagus": "#0072b2",
    "Eye": "#7570b3",
    "Haematopoietic_and_Lymphoid": "#009e73",
    "Head_and_Neck": "#e69d00",
    "Kidney": "#c44eab",
    "Large_Intestine": "#e78ac3",
    "Liver": "#cc8400",
    "Lung": "#a6761d",
    "Ovary": "#339ac8",
    "Pancreas": "#f0e442",
    "Peripheral_Nervous_System": "#56b4e9",
    "Skin": "#ffb733",
    "Soft_Tissue": "#e5c494",
    "Stomach": "#1b9e77",
}


def _rect_data_size_from_inches(ax, x_data, y_data, width_in, height_in):
    """Convert a physical width/height (inches) to data units at (x_data, y_data)."""
    fig = ax.figure
    p0 = ax.transData.transform((x_data, y_data))
    p1 = ax.transData.transform((x_data + 1.0, y_data))
    p2 = ax.transData.transform((x_data, y_data + 1.0))
    sx = abs(p1[0] - p0[0])
    sy = abs(p2[1] - p0[1])
    w_data = (width_in * fig.dpi) / sx if sx > 0 else width_in
    h_data = (height_in * fig.dpi) / sy if sy > 0 else height_in
    return w_data, h_data


def plot_network(
    df,
    tissue_colors,
    tfs=set(),
    network_type="bipartite",
    saveas=None,
    driver_order=None,
):
    """Create an optimized network visualization where genes are positioned near their tissue.
    For tripartite networks, cancer drivers are positioned in the middle.

    Args:
        df (pd.DataFrame): Table containing tissue-gene or tissue-cancer driver-gene associations
        tissue_colors (dict): Color mapping for tissues
        tfs (set): Set of transcription factors
        network_type (str): Type of network to create ('bipartite' or 'tripartite')
        saveas (str, optional): Path to save the figure. If None, display only.
        driver_order (list, optional): Top-to-bottom order of cancer drivers in a
            tripartite network; defaults to the gold-standard driver order.
    """
    setup_matplotlib()

    FIG_WIDTH_IN = 3.0
    layout_scale = 0.4
    EDGE_LW = 3 * layout_scale

    # Create graph
    G = nx.Graph()

    # Get unique tissues and sort them, replace underscores with spaces
    tissues = sorted(df["Tissue"].unique())
    tissue_display_names = {t: shorten_tissues_Pacini[t] for t in tissues}

    # Create dictionaries to store nodes and edge weights
    if network_type == "bipartite":
        tissue_genes = {tissue: [] for tissue in tissues}
        edge_weights = {}
        for _, row in df.iterrows():
            tissue_genes[row["Tissue"]].append(row["Gene"])
            edge_weights[(row["Tissue"], row["Gene"])] = row["proportion_true_strict"]

    else:  # tripartite
        tissue_drivers = {tissue: [] for tissue in tissues}
        driver_tissues = {}
        driver_genes = {}
        edge_weights = {}
        # Create mappings for driver and gene nodes to handle duplicates
        driver_node_map = {}
        gene_node_map = {}
        display_names = {}

        for _, row in df.iterrows():
            tissue = row["Tissue"]
            driver = row["Cancer_Driver"]
            gene = row["Gene"]

            # Create unique node IDs for drivers and genes
            if driver not in driver_node_map:
                driver_node_map[driver] = f"driver_{driver}"
                display_names[driver_node_map[driver]] = driver

            if gene not in gene_node_map:
                gene_node_map[gene] = f"gene_{gene}"
                display_names[gene_node_map[gene]] = gene

            if tissue not in tissue_drivers:
                tissue_drivers[tissue] = []
            if tissue not in driver_genes:
                driver_genes[tissue] = {}
            if driver_node_map[driver] not in driver_genes[tissue]:
                driver_genes[tissue][driver_node_map[driver]] = []
            if driver_node_map[driver] not in driver_tissues:
                driver_tissues[driver_node_map[driver]] = []
            if tissue not in driver_tissues[driver_node_map[driver]]:
                driver_tissues[driver_node_map[driver]].append(tissue)

            tissue_drivers[tissue].append(driver_node_map[driver])
            driver_genes[tissue][driver_node_map[driver]].append(gene_node_map[gene])
            edge_weights[(tissue, driver_node_map[driver])] = row[
                "proportion_true_strict"
            ]
            # Store edge with tissue information for driver-gene connections
            edge_weights[(driver_node_map[driver], gene_node_map[gene], tissue)] = row[
                "proportion_true_strict"
            ]

    # Create figure: width 3"; height tracks graph size (same logic as old design, scaled)
    if network_type == "bipartite":
        fig_height = max(
            8, len([g for tmp in tissue_genes.values() for g in tmp]) * 0.75
        )
    else:
        fig_height = max(
            12,
            len(
                [
                    g
                    for tmp in driver_genes.values()
                    for tmp2 in tmp.values()
                    for g in tmp2
                ]
            )
            * 0.8,
        )
    fig_height_in = fig_height * 0.65 * layout_scale
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, fig_height_in))

    # Add nodes with optimized positions
    pos = {}
    y_spacing = 1

    if network_type == "bipartite":
        gene_x_offset = 0.5

        # Position tissues vertically on the left
        nextind = 0
        for tissue in tissues:
            genes = sorted(tissue_genes[tissue])
            genes_other = [
                gene for gene, d in G.nodes(data=True) if d["bipartite"] == 1
            ]
            # genes unique to tissue
            genes_unique = sorted(set(genes) - set(genes_other))
            genes_alreadythere = set(genes).intersection(set(genes_other))
            y_pos = nextind

            for j, gene in enumerate(genes_unique):
                y_pos = nextind + j * y_spacing
                pos[gene] = np.array([gene_x_offset, y_pos])
                G.add_node(gene, bipartite=1)
                G.add_edge(tissue, gene)

            for gene in genes_alreadythere:
                G.add_edge(tissue, gene)

            # position of tissue
            if len(genes_unique) < 2:
                tiss_y = nextind
            else:
                tiss_y = nextind + (len(genes_unique) - 1) / 2

            pos[tissue] = np.array([0, tiss_y])
            G.add_node(tissue, bipartite=0)
            nextind = y_pos + y_spacing
    else:  # tripartite
        driver_x_offset = 0.7
        gene_x_offset = 1.0

        # Position tissues on the left
        nextind = 0
        ind_max_tiss = 0
        if driver_order is None:
            driver_order = ["TP53", "PIK3CA", "BRAF", "NRAS", "KRAS"]
        driver_order_manual = [f"driver_{driver}" for driver in driver_order]

        unexpected_drivers = set(driver_tissues.keys()) - set(driver_order_manual)
        if unexpected_drivers:
            raise ValueError(f"Unexpected drivers found: {unexpected_drivers}")

        for driver in driver_order_manual:
            tiss_driv = sorted(set(driver_tissues[driver]))
            y_pos = nextind

            # Position genes on the right
            genes = sorted(
                set(gene for tiss in tiss_driv for gene in driver_genes[tiss][driver])
            )
            genes_other = [
                gene for gene, d in G.nodes(data=True) if d["bipartite"] == 2
            ]
            # genes unique
            genes_unique = sorted(set(genes) - set(genes_other))
            genes_alreadythere = set(genes).intersection(set(genes_other))

            for j, gene in enumerate(genes_unique):
                y_pos = nextind + j * y_spacing
                pos[gene] = np.array([gene_x_offset, y_pos])
                G.add_node(gene, bipartite=2)
                G.add_edge(driver, gene)

            for gene in genes_alreadythere:
                G.add_edge(driver, gene)

            # position of driver
            if len(genes_unique) < 2:
                driver_y = nextind
            else:
                driver_y = nextind + (len(genes_unique) - 1) / 2

            if driver not in pos:
                pos[driver] = np.array([driver_x_offset, driver_y])
                G.add_node(driver, bipartite=1)

            # Positions of tissues on the left

            tissues_other = [
                tiss for tiss, d in G.nodes(data=True) if d["bipartite"] == 0
            ]
            # tissues unique
            tissues_unique = sorted(set(tiss_driv) - set(tissues_other))
            tissues_alreadythere = set(tiss_driv).intersection(set(tissues_other))
            tissue_order_manual = [
                "Skin",
                "Haematopoietic_and_Lymphoid",
                "Biliary_Tract",
                "Large_Intestine",
                "Lung",
                "Ovary",
            ]
            tmp = set(tissues_unique).intersection(tissue_order_manual)
            tissues_unique_sorted = sorted(
                tmp, key=lambda x: tissue_order_manual.index(x)
            )
            tissues_unique = tissues_unique_sorted + [
                t for t in tissues_unique if t not in tissue_order_manual
            ]

            for tissue in tissues_alreadythere:
                G.add_edge(tissue, driver)

            if len(tissues_unique) == 1:
                tissue = tissues_unique[0]
                tiss_y = pos[driver][1]
                pos[tissue] = np.array([0, tiss_y])
                G.add_node(tissue, bipartite=0)
                G.add_edge(tissue, driver)
                ind_max_tiss = tiss_y
            elif len(tissues_unique) > 1:
                tiss_y_offset = pos[driver][1] - (len(tissues_unique) - 1) / 2
                for j, tissue in enumerate(tissues_unique):
                    tiss_y = tiss_y_offset + j * y_spacing
                    if tiss_y <= ind_max_tiss + 1:
                        tiss_y = ind_max_tiss + 1
                        ind_max_tiss = tiss_y
                    pos[tissue] = np.array([0, tiss_y])
                    G.add_node(tissue, bipartite=0)
                    G.add_edge(tissue, driver)
                ind_max_tiss = tiss_y
            nextind = y_pos + y_spacing

    # Get node sets
    tissue_nodes = {n for n, d in G.nodes(data=True) if d["bipartite"] == 0}
    if network_type == "bipartite":
        gene_nodes = set(G) - tissue_nodes
        driver_nodes = set()
    else:
        driver_nodes = {n for n, d in G.nodes(data=True) if d["bipartite"] == 1}
        gene_nodes = {n for n, d in G.nodes(data=True) if d["bipartite"] == 2}

    # Data validation (proportions still expected in input table)
    weight_options = df["proportion_true_strict"].unique()
    weight_minn = 0.5
    weight_maxx = 1
    if (
        not (weight_options >= weight_minn).all()
        or not (weight_options <= weight_maxx).all()
    ):
        raise ValueError("Weight options must be between 0.5 and 1")

    # Edges: single linewidth (no legend)
    if network_type == "bipartite":
        for tissue in tissues:
            edge_list = [(tissue, gene) for gene in tissue_genes[tissue]]
            nx.draw_networkx_edges(
                G,
                pos,
                edgelist=edge_list,
                edge_color=[tissue_colors[tissue]],
                width=EDGE_LW,
                alpha=0.8,
            )
    else:
        for tissue in tissues:
            for driver in tissue_drivers[tissue]:
                nx.draw_networkx_edges(
                    G,
                    pos,
                    edgelist=[(tissue, driver)],
                    edge_color=[tissue_colors[tissue]],
                    width=EDGE_LW,
                    alpha=0.8,
                )

                for gene in driver_genes[tissue][driver]:
                    edge_key = (driver, gene, tissue)
                    if edge_key in edge_weights:
                        all_tissues_for_pair = []
                        for key in edge_weights.keys():
                            if len(key) == 3:
                                d, g, t = key
                                if d == driver and g == gene:
                                    all_tissues_for_pair.append(key)
                        edge_index = all_tissues_for_pair.index(edge_key)
                        offset = (edge_index - (len(all_tissues_for_pair) - 1) / 2) * (
                            0.2 * layout_scale
                        )

                        path = [
                            (pos[driver][0], pos[driver][1] + offset),
                            (
                                (pos[driver][0] + pos[gene][0]) / 2,
                                (pos[driver][1] + pos[gene][1]) / 2 + offset,
                            ),
                            (pos[gene][0], pos[gene][1] + offset),
                        ]

                        edge_path = Path(path, [Path.MOVETO, Path.CURVE3, Path.CURVE3])
                        patch = patches.PathPatch(
                            edge_path,
                            facecolor="none",
                            edgecolor=tissue_colors[tissue],
                            linewidth=EDGE_LW,
                            alpha=0.8,
                        )
                        ax.add_patch(patch)

    # Gene names only (no markers); TFs in bold
    for g in gene_nodes:
        if network_type == "bipartite":
            label = g
            sym = g
        else:
            label = display_names[g]
            sym = display_names[g]
        ax.text(
            pos[g][0],
            pos[g][1],
            label,
            ha="left",
            va="center",
            fontsize=fontsizes[2],
            color="black",
            fontweight="bold" if sym in tfs else "normal",
            zorder=7,
        )

    ax.set_axis_off()
    plt.margins(x=0.12)
    plt.tight_layout()

    # Tripartite: elongated horizontal ovals behind driver labels (sized in inches after layout)
    if network_type == "tripartite":
        fs_d = fontsizes[2]
        height_in = fs_d / 72.0 * 2.0
        for d in driver_nodes:
            label = display_names[d]
            x, y = float(pos[d][0]), float(pos[d][1])
            width_in = 0.8
            w_data, h_data = _rect_data_size_from_inches(ax, x, y, width_in, height_in)
            ax.add_patch(
                Ellipse(
                    (x, y),
                    width=w_data,
                    height=h_data,
                    facecolor="dimgrey",
                    edgecolor="none",
                    zorder=5,
                    transform=ax.transData,
                )
            )
            ax.text(
                x,
                y,
                label,
                ha="center",
                va="center",
                fontsize=fs_d,
                color="white",
                zorder=6,
            )

    # Tissue boxes: fixed physical width (inches); height scales loosely with label fontsize
    tissue_box_w_in = 1.5
    tissue_box_h_in = 0.18

    for t in tissue_nodes:
        s = tissue_display_names[t]
        x, y = float(pos[t][0]), float(pos[t][1])
        w_data, h_data = _rect_data_size_from_inches(
            ax, x, y, tissue_box_w_in, tissue_box_h_in
        )
        ax.add_patch(
            Rectangle(
                (x - 0.5 * w_data, y - 0.5 * h_data),
                w_data,
                h_data,
                facecolor=tissue_colors[t],
                edgecolor="none",
                zorder=5,
                transform=ax.transData,
            )
        )
        ax.text(
            x,
            y,
            s,
            ha="center",
            va="center",
            fontsize=fontsizes[2],
            color="black",
            zorder=6,
        )

    if saveas is not None:
        plt.savefig(saveas + f"_{network_type}.png", dpi=300, bbox_inches="tight")
        plt.savefig(saveas + f"_{network_type}.pdf", bbox_inches="tight")
        plt.close()
    else:
        plt.show()


def plot_posteriors(
    gene, tissue_unique_genes, weight_thres, canc_driv=None, saveoutputdir=None
):
    gene_df = tissue_unique_genes.loc[(tissue_unique_genes.Gene == gene)].sort_values(
        "posterior_mean"
    )
    post_means = gene_df.posterior_mean.values
    post_scales = gene_df.posterior_scale.values
    tissues_long = (
        gene_df.cancer_driver_context + " (n=" + gene_df.n_cls.astype(str) + ")"
    ).values

    tissues = []
    # Loop through each element in the list
    for item in tissues_long:
        # Split by ':'
        parts = item.split(":")
        # Replace the first part if it exists in the dictionary
        if parts[0] in shorten_tissues_Pacini.keys():
            parts[0] = shorten_tissues_Pacini[parts[0]]
        # Join back the parts into a single string and append to replaced_list
        tissues.append(":".join(parts))

    unique_tiss = np.where(gene_df.gene_sign_in_tissue == True)[0][0]
    other_tiss = [i for i in range(len(tissues)) if i != unique_tiss]
    potent_tissu = np.where(gene_df.gene_potent_ess_in_tissue == True)[0]
    nb_tissues = len(other_tiss)

    x_min = post_means.min() - (post_scales.max() * 3)
    x_max = post_means.max() + (post_scales.max() * 3)
    fig, ax = plt.subplots(1, 1, figsize=(4.8, 4.8))
    ax.axvline(weight_thres, color="grey")

    x = np.linspace(x_min, x_max, 100)
    y = stats.norm.pdf(x, post_means[unique_tiss], post_scales[unique_tiss])
    ax.axvline(post_means[unique_tiss], color=colors_palette[3])
    y = y / y.max() + nb_tissues
    ax.plot(x, y, color=colors_palette[3])

    for i in range(nb_tissues):
        tiss_ind = other_tiss[i]
        color = colors_palette[0] if tiss_ind in potent_tissu else "black"
        y = stats.norm.pdf(x, post_means[tiss_ind], post_scales[tiss_ind])
        y = y / y.max() + i
        ax.plot(x, y, color=color)

    ax.set_yticks(ticks=range(nb_tissues + 1))
    ax.set_yticklabels([tissues[tiss] for tiss in other_tiss] + [tissues[unique_tiss]])
    ax = set_plot_fontsizes(ax, x_label="context weight posterior", title=gene)
    plt.tight_layout()
    if saveoutputdir is not None:
        if canc_driv is None:
            raise TypeError("Please provide name of cancer driver context.")
        if not os.path.exists(saveoutputdir + "uniqueness_effectsize/"):
            os.makedirs(saveoutputdir + "uniqueness_effectsize/")
        plt.savefig(
            saveoutputdir
            + f"uniqueness_effectsize/{canc_driv}_{gene}_unique_posterior_distributions_alltissues.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.savefig(
            saveoutputdir
            + f"uniqueness_effectsize/{canc_driv}_{gene}_unique_posterior_distributions_alltissues.pdf",
            dpi=300,
            bbox_inches="tight",
        )

        plt.close()


def plot_posteriors_multiple(
    gene,
    probabil_table,
    context_genes,
    weight_thres,
    canc_driv=None,
    saveoutputdir=None,
    plot_vline=True,
    annotate_pvalfdr=False,
    ax=None,
):
    # only consider clean tissues
    gene_probabil_df = probabil_table.loc[
        ~(probabil_table.cancer_driver_context.str.contains("AND|OR"))
        & (probabil_table.Gene == gene)
    ]
    gene_probabil_df = gene_probabil_df.sort_values("posterior_mean")
    gene_context_df = context_genes.loc[(context_genes.Gene == gene)]
    post_means = gene_probabil_df.posterior_mean.values
    post_scales = gene_probabil_df.posterior_scale.values
    fdrs = gene_probabil_df.context_increase_essentiality_FDR.values
    pvals = gene_probabil_df.context_increase_essentiality_pval.values
    tissues = gene_probabil_df.Tissues.values
    tissues_ncls = [
        f'{shorten_tissues_Pacini[entry.cancer_driver_context.split(":")[0]]}:{entry.cancer_driver_context.split(":")[1]} (n={entry.n_cls})'
        for i, entry in gene_probabil_df.iterrows()
    ]

    #     (gene_probabil_df.cancer_driver_context + '_(n=' + gene_probabil_df.n_cls.astype(str) + ')').values
    unique_tissues = gene_context_df.Tissues.values
    unique_tissues_ind = [i for i, tiss in enumerate(tissues) if tiss in unique_tissues]
    # store the index of the other tissues in the gene_probabil_df files
    other_tiss_ind = [i for i, tiss in enumerate(tissues) if tiss not in unique_tissues]
    nb_other_tissues = len(other_tiss_ind)

    x_min = post_means.min() - (post_scales.max() * 3)
    if x_min > 0:
        x_min = 0.05
    x_max = post_means.max() + (post_scales.max() * 3) + 0.1

    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(4.8, 6))
    ax.axvline(weight_thres, color="grey")

    yticklabels = []
    x = np.linspace(x_min, x_max, 100)
    for i in range(len(other_tiss_ind)):
        y = stats.norm.pdf(
            x, post_means[other_tiss_ind[i]], post_scales[other_tiss_ind[i]]
        )
        y = y / y.max() + i
        ax.plot(x, y, color="black")
        if annotate_pvalfdr:
            pval = pvals[other_tiss_ind[i]]
            fdr = fdrs[other_tiss_ind[i]]
            ax.text(
                x_max,
                i + 0.1,
                f"prob.={pval:.1e},\nFDR={fdr:.1e}",
                fontsize=fontsizes[2] - 2,
                ha="right",
            )
        yticklabels += [tissues_ncls[other_tiss_ind[i]]]

    for i in range(len(unique_tissues_ind)):
        y = stats.norm.pdf(
            x, post_means[unique_tissues_ind[i]], post_scales[unique_tissues_ind[i]]
        )
        if plot_vline:
            ax.axvline(post_means[unique_tissues_ind[i]], color=colors_palette[3])
        y = y / y.max() + i + nb_other_tissues
        ax.plot(x, y, color=colors_palette[3])
        yticklabels += [tissues_ncls[unique_tissues_ind[i]]]

    ax.set_yticks(ticks=range(len(tissues)))
    ax.set_yticklabels(yticklabels)
    ax = set_plot_fontsizes(ax, x_label="context weight posterior", title=gene)
    ax.margins(y=0.02)
    plt.tight_layout()

    if saveoutputdir is not None:
        if canc_driv is None:
            raise TypeError("Please provide name of cancer driver context.")
        if not os.path.exists(saveoutputdir + "uniqueness_effectsize/"):
            os.makedirs(saveoutputdir + "uniqueness_effectsize/")
        plt.savefig(
            saveoutputdir
            + f"uniqueness_effectsize/{canc_driv}_{gene}_unique_posterior_distributions_alltissues.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.savefig(
            saveoutputdir
            + f"uniqueness_effectsize/{canc_driv}_{gene}_unique_posterior_distributions_alltissues.pdf",
            dpi=300,
            bbox_inches="tight",
        )

        plt.close()


def plot_context_weights(gene_name, df, **kwargs):
    """Plot context weights with one subplot per tissue.

    Parameters
    ----------
    gene_name : str
        Gene name to plot
    df : pd.DataFrame
        DataFrame containing the context associations
    **kwargs
        Additional arguments:
            - saveoutputdir: Directory to save the plot
    """
    # Filter for the specified gene if provided
    if gene_name:
        df = df[df["Gene"] == gene_name]

    if df.empty:
        print(f"No data found for gene {gene_name}")
        return

    # Group by tissue and get number of cancer driver contexts per tissue
    tissues = df["Tissues"].unique()
    cd_tissue = [
        len(df[df["Tissues"] == tissue]["cancer_driver_context"].unique())
        for tissue in tissues
    ]

    # Create figure with one row per tissue
    fig, ax = plt.subplots(
        len(tissues),
        2,
        figsize=(9, 0.3 * sum(cd_tissue)),
        gridspec_kw={"height_ratios": cd_tissue},
        sharex="col",
        sharey="row",
    )

    if len(tissues) < 2:
        ax = ax.reshape((1, -1))

    for i, tissue in enumerate(tissues):
        # Get data for this tissue
        tissue_df = df[df["Tissues"] == tissue].sort_values(
            "posterior_mean", key=abs, ascending=False
        )
        y_pos = np.arange(len(tissue_df))

        # Plot 1: Context weights with error bars
        ax[i, 0].errorbar(
            tissue_df["posterior_mean"],
            y_pos,
            xerr=tissue_df["posterior_scale"],
            fmt="o",
            alpha=0.8,
            color=colors_palette[4],
            markersize=7,
            elinewidth=1,
            capsize=3,
        )
        ax[i, 0].axvline(x=0, color="grey", linestyle="--", alpha=0.7)
        ax[i, 0].set_yticks(y_pos)
        ax[i, 0].set_yticklabels(tissue_df["cancer_driver_context"].values)

        # Set plot fonts and styles using set_plot_fontsizes
        set_plot_fontsizes(
            ax[i, 0],
            x_label="Context weight (posterior mean ± scale)",
            y_label="",
            title=tissue,
        )

        # Plot 2: Tissue essentiality (just the mean value)
        ax[i, 1].scatter(
            tissue_df["posterior_mean_tissue"],
            y_pos,
            color=colors_palette[0],
            s=70,
            alpha=0.8,
        )
        ax[i, 1].axvline(x=0, color="grey", linestyle="--", alpha=0.7)
        ax[i, 1].set_yticks(y_pos)
        ax[i, 1].set_yticklabels(
            [""] * len(y_pos)
        )  # No labels on y-axis for right plot

        # Set plot fonts and styles using set_plot_fontsizes
        set_plot_fontsizes(
            ax[i, 1],
            x_label="Tissue essentiality (posterior mean)",
            y_label="",
            title="",
        )

    # Adjust layout
    # plt.tight_layout(rect=[0, 0.03, 1, 0.98])
    fig.suptitle(f"{gene_name}", fontsize=fontsizes[0])

    # Save or show the plot
    if "saveoutputdir" in kwargs:
        output_dir = kwargs["saveoutputdir"]
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)

        # Save as PNG and PDF with Type 42 fonts
        base_path = os.path.join(output_dir, f"{gene_name}_context_weights")
        fig.savefig(f"{base_path}.png", dpi=300, bbox_inches="tight")
        fig.savefig(
            f"{base_path}.pdf",
            dpi=300,
            bbox_inches="tight",
            metadata={"CreationDate": None},
        )  # Prevent PDF metadata changes
        plt.close(fig)
    else:
        plt.show()


def plot_bubble_heatmap(
    data,
    row_labels,
    col_labels=None,
    cmap="Blues",
    title=None,
    xlabel=None,
    ylabel=None,
    cbar_title=None,
    figsize=(7.2, 6),
    saveas=None,
    x_annotation=None,
    y_annotation=None,
    annotation_colors=None,
    x_annotation2=None,
    y_annotation2=None,
    annotation2_colors=None,
    order=None,
    separator_labels=None,
    **kwargs,
):
    """
    Create a bubble heatmap with optional hierarchical clustering or user-defined ordering.

    Args:
        data (np.ndarray): 2D array of values to plot
        row_labels (list): Labels for rows
        col_labels (list, optional): Labels for columns. If None, same as row_labels
        cmap (str or matplotlib colormap): Colormap to use for bubble colors
        title (str, optional): Plot title
        xlabel (str, optional): X-axis label
        ylabel (str, optional): Y-axis label
        cbar_title (str, optional): Title for the colorbar
        figsize (tuple): Figure size (width, height)
        saveas (str, optional): If provided, save the plot with this base filename
        order (list[int], optional): If provided, use this index order for both
            rows and columns instead of hierarchical clustering.
        separator_labels (list, optional): Group labels (one per row/col, pre-order).
            Cells where both row and column share the same group label are
            given a light grey background to highlight within-group regions.
        **kwargs: Additional arguments passed to plt.scatter
    """
    setup_matplotlib()

    if col_labels is None:
        col_labels = row_labels

    if order is not None:
        row_idx = list(order)
        col_idx = list(order)
    else:
        row_linkage = sch.linkage(pdist(data), method="average")
        col_linkage = sch.linkage(pdist(data.T), method="average")
        row_idx = sch.dendrogram(row_linkage, no_plot=True)["leaves"]
        col_idx = sch.dendrogram(col_linkage, no_plot=True)["leaves"]

    # Reorder data and labels
    data = data[np.ix_(row_idx, col_idx)]
    row_labels = [row_labels[i] for i in row_idx]
    col_labels = [col_labels[i] for i in col_idx]

    # Create figure and axis
    fig, ax = plt.subplots(figsize=figsize)

    # Create a grid for the bubbles
    n_rows, n_cols = data.shape
    x, y = np.meshgrid(np.arange(n_cols), np.arange(n_rows))

    # Normalize data for color mapping
    norm = Normalize(vmin=data.min(), vmax=data.max())
    cmap = plt.get_cmap(cmap)

    # Scale the bubble sizes (area) based on the data values
    # Use a smaller scaling factor to prevent bubbles from overlapping too much
    sizes = 300 * (data / data.max())

    # Plot bubbles
    scatter = ax.scatter(
        x.flatten(),
        y.flatten(),
        s=sizes.flatten(),
        c=data.flatten(),
        cmap=cmap,
        **kwargs,
    )

    # Set ticks and labels
    ax.set_xticks(np.arange(n_cols))
    ax.set_yticks(np.arange(n_rows))
    ax.set_xticklabels(col_labels, rotation=90)
    ax.set_yticklabels(row_labels)
    set_plot_fontsizes(ax, x_label=xlabel, y_label=ylabel, title=title)

    # Add colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="3.5%", pad=0.15)
    cbar = plt.colorbar(scatter, cax=cax)
    cbar.ax.tick_params(labelsize=fontsizes[2])
    cbar.set_label(cbar_title, fontsize=fontsizes[2])

    # Shade diagonal blocks where row and column share the same group label
    if separator_labels is not None:
        reordered = [separator_labels[i] for i in row_idx]
        for i in range(n_rows):
            for j in range(n_cols):
                if reordered[i] == reordered[j]:
                    ax.add_patch(
                        mpatches.Rectangle(
                            (j - 0.5, i - 0.5),
                            1,
                            1,
                            facecolor="#d9d9d9",
                            edgecolor="none",
                            zorder=0,
                        )
                    )

    # Save or show the plot
    if saveas is not None:
        fig.savefig(f"{saveas}.png", dpi=300, bbox_inches="tight")
        fig.savefig(f"{saveas}.pdf", dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        plt.show()


def box_jitter_cdf(
    ax_main,
    data_to_plot,
    labels,
    colors,
    metric_name=None,
    title=None,
    alphadots=0.01,
    widths=0.8,
    ax_hist=None,
    num_bins=100,
    jitter_seed=42,
    jitter_type="normal",
    rasterized=True,
    point_size=10,
):
    """
    Draw a grouped boxplot with overlaid jittered points, and optionally a
    horizontal cumulative density histogram on a secondary axis.

    Parameters
    ----------
    ax_main : matplotlib.axes.Axes
        Axis to draw the boxplot and jitter on.
    data_to_plot : list of array-like
        Sequence where each element is a 1D iterable of values for a group.
    labels : list of str
        Tick labels for each group (same length as data_to_plot).
    colors : list of color
        Colors per group (same length as data_to_plot).
    metric_name : str, optional
        Y-axis label.
    title : str, optional
        Title for the main axis.
    alphadots : float, default 0.01
        Alpha for jittered points.
    widths : float, default 0.8
        Box width used in boxplot; also used for jitter bounds.
    ax_hist : matplotlib.axes.Axes, optional
        If provided, plots horizontal cumulative density histograms there.
    num_bins : int, default 100
        Number of bins for the histogram (if ax_hist is provided).
    jitter_seed : int, default 42
        Seed for reproducible jitter.
    jitter_type : str, default "normal"
        Type of jitter distribution to use. Can be "normal" or "laplace".
    rasterized : bool, default True
        Rasterize scatter to keep vector PDFs lightweight.
    point_size : int or float, default 10
        Marker size for jittered points.
    """
    import numpy as np

    if not (len(data_to_plot) == len(labels) == len(colors)):
        raise ValueError("data_to_plot, labels, and colors must have the same length.")

    concatenated = (
        np.concatenate(
            [np.asarray(d).astype(float) for d in data_to_plot if len(d) > 0]
        )
        if any(len(d) > 0 for d in data_to_plot)
        else np.array([])
    )

    if concatenated.size == 0:
        set_plot_fontsizes(
            ax_main,
            x_label="",
            y_label=metric_name if metric_name is not None else "",
            title=title,
        )
        ax_main.set_xticks([])
        return ax_main, ax_hist

    bin_min = np.nanmin(concatenated)
    bin_max = np.nanmax(concatenated)
    # Ensure at least 2 bins
    bins = np.linspace(bin_min, bin_max, num=max(2, int(num_bins)))

    # Boxplot styling
    boxprops = dict(linestyle="-", linewidth=1, color="black")
    flierprops = dict(
        marker=".",
        markerfacecolor="black",
        markersize=15,
        markeredgecolor="black",
        alpha=0.5,
    )
    medianprops = dict(linestyle="-", linewidth=1, color="black")
    whiskerprops = dict(linestyle="-", linewidth=1, color="black")
    capprops = dict(linestyle="-", linewidth=1, color="black")

    num_groups = len(data_to_plot)
    ticks = (np.arange(num_groups) * 2) + 1
    bp = ax_main.boxplot(
        data_to_plot,
        positions=ticks + widths / 2,
        labels=labels,
        widths=widths,
        patch_artist=True,
        whiskerprops=whiskerprops,
        capprops=capprops,
        boxprops=boxprops,
        flierprops=flierprops,
        medianprops=medianprops,
        showfliers=False,
    )

    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)

    # Shift whiskers and caps to align visually with shifted boxes
    for whisker in bp["whiskers"]:
        x, y = whisker.get_data()
        whisker.set_data([x - widths / 2, y])
    for cap in bp["caps"]:
        x, y = cap.get_data()
        cap.set_data([x - widths / 2, y])

    # Jittered points
    rng = np.random.default_rng(jitter_seed)
    for j, group_vals in enumerate(data_to_plot):
        center = (j * 2) + 1
        # Mean aligned slightly left of center to keep a gap from the box/midline
        mean_left = center - 0.05
        # Sample symmetric deltas then force all to be non-positive to stay on the left
        if jitter_type == "normal":
            delta = rng.normal(0.0, widths / 4, size=len(group_vals))
        elif jitter_type == "laplace":
            delta = rng.laplace(0.0, widths / 12, size=len(group_vals))
        else:
            raise ValueError(f"Invalid jitter type: {jitter_type}")
        delta = -np.abs(delta)
        x = mean_left + delta
        # Maintain left band lower clip at center - widths
        x[x < (center - widths)] = center - widths
        ax_main.scatter(
            x,
            group_vals,
            alpha=alphadots,
            color=colors[j],
            s=point_size,
            linewidths=0,  # prevents faint marker outlines
            edgecolors="none",  # prevents marker outlines
            antialiased=False,
        )
        if rasterized:
            ax_main.set_rasterized(True)

    # Optional cumulative density histogram panel
    if ax_hist is not None:
        for i, group_vals in enumerate(data_to_plot):
            ax_hist.hist(
                group_vals,
                bins=bins,
                color=colors[i],
                orientation="horizontal",
                alpha=0.8,
                density=True,
                histtype="step",
                cumulative=True,
                linewidth=1,
            )
        ax_hist.set_xticks([0, 0.5, 1])
        ax_hist.tick_params(axis="y", which="both", left=False, labelleft=False)
        set_plot_fontsizes(
            ax_hist,
            x_label="Cumulative\ndensity",
            y_label="",
        )

    # Axis labels, ticks, title
    ax_main.set_xticks(ticks)
    ax_main.set_xticklabels(labels)
    set_plot_fontsizes(
        ax_main,
        x_label="",
        y_label=metric_name if metric_name is not None else "",
        title=title,
    )
    return ax_main, ax_hist
