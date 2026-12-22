#!/usr/bin/env python

import argparse

import matplotlib.pyplot as plt
import pandas as pd
import upsetplot as upset
from matplotlib.collections import PathCollection
from matplotlib.patches import Rectangle

from modules.basic_variables import *
from modules.data_wrangling_functions import (
    get_tsgs,
    shorten_context_name,
    shorten_tissues_Pacini,
)
from modules.plotting_functions import (
    plot_network,
    gene_category_color_map,
    tissue_colors,
)


PLMCECS_SET_LABELS = [
    "PLMCECS CEG tissue",
    "PLMCECS CEG cancer driver",
    "PLMCECS PSG tissue",
    "PLMCECS PSG cancer driver",
]
SET_LABELS = PLMCECS_SET_LABELS + ["Lenoir PSG", "COSMIC TSG"]


COMPLEX_CONTEXT_MARKERS = ("_AND_", "_OR_", "SPACE")
MIN_CELL_LINES_PER_CONTEXT = 2


def genes_from_plmcecs(path):
    table = pd.read_csv(path)
    return set(table["Gene"].dropna().unique())


def load_lenoir(path):
    """Cell line-gene rows from the Lenoir Avana screen."""
    table = pd.read_csv(path, sep="\t", usecols=["Cell_Line", "GENE", "hit_mix"])
    table["GENE"] = table["GENE"].astype(str).str.strip().str.strip('"')
    table["Cell_Line"] = table["Cell_Line"].astype(str).str.strip()
    return table


def lenoir_hit_genes(table):
    """Unique genes called as proliferation suppressors (hit_mix == 1)."""
    return set(table.loc[table["hit_mix"] == 1, "GENE"])


def format_context_set(contexts):
    return ";".join(sorted(contexts))


def _as_set(value):
    if isinstance(value, set):
        return value
    return set()


def tested_genes(path):
    table = pd.read_csv(path)
    return set(table["Gene"].dropna().unique())


def restrict_to_tested(gene_set, tested):
    return gene_set.intersection(tested)


def cosmic_tsg_genes(path, tested):
    """COSMIC tumour suppressors, including those also annotated as oncogenes, tested by PLMCECS."""
    cosmic_classification = pd.read_csv(path)
    return restrict_to_tested(set(get_tsgs(cosmic_classification)), tested)


def build_membership(args, lenoir, tested, tsgs):
    """Gene membership in the PLMCECS sets; external sets are only used for printed overlaps."""
    print(f"Genes tested by PLMCECS: n={len(tested)}")
    gene_sets = {
        "PLMCECS CEG tissue": genes_from_plmcecs(args.tissue_increase),
        "PLMCECS CEG cancer driver": genes_from_plmcecs(args.cd_increase),
        "PLMCECS PSG tissue": genes_from_plmcecs(args.tissue_decrease),
        "PLMCECS PSG cancer driver": genes_from_plmcecs(args.cd_decrease),
        "Lenoir PSG": restrict_to_tested(lenoir_hit_genes(lenoir), tested),
        "COSMIC TSG": tsgs,
    }

    for label in SET_LABELS:
        print(f"{label}: n={len(gene_sets[label])}")

    print_overlap_counts(gene_sets)

    genes = sorted(set.union(*(gene_sets[label] for label in PLMCECS_SET_LABELS)))
    membership = pd.DataFrame({"Gene": genes})
    for label in PLMCECS_SET_LABELS:
        membership[label] = membership["Gene"].isin(gene_sets[label])
    print(f"Genes in at least one PLMCECS set: n={membership.shape[0]}")
    return membership


def print_overlap_counts(gene_sets):
    psg = gene_sets["PLMCECS PSG tissue"] | gene_sets["PLMCECS PSG cancer driver"]
    ceg = gene_sets["PLMCECS CEG tissue"] | gene_sets["PLMCECS CEG cancer driver"]
    lenoir_psg = gene_sets["Lenoir PSG"]
    cosmic_tsg = gene_sets["COSMIC TSG"]
    external_psg = lenoir_psg | cosmic_tsg
    ceg_exclusive = ceg - psg
    print(
        f"{len(psg & lenoir_psg)} genes are PSG in either tissue or cancer driver context and Lenoir PSG."
    )
    print(
        f"{len(psg & cosmic_tsg)} genes are PSG in either tissue or cancer driver context and COSMIC TSG."
    )
    print(
        f"{len(psg & external_psg)} genes are PSG in either tissue or cancer driver context and Lenoir PSG or COSMIC TSG."
    )
    print(
        f"{len(ceg_exclusive & cosmic_tsg)} genes are exclusively context essential in either tissue or cancer context and COSMIC TSG."
    )
    print(
        f"{len(ceg & psg)} genes are context essential in either tissue or cancer context and PSG in either tissue or cancer context"
    )
    just_psg = (cosmic_tsg & psg) - ceg
    just_ceg = (cosmic_tsg & ceg) - psg
    in_both = cosmic_tsg & psg & ceg
    print(
        f"Of {len(cosmic_tsg)} genes in COSMIC TSG {len(just_psg)} are just in PLMCECS PSG and {len(just_ceg)} are just in PLMCECS CEG and {len(in_both)} in both sets."
    )


def write_plmcecs_psg_external_table(membership, lenoir_psg, cosmic_tsg, path):
    """PLMCECS PSG genes (tissue or cancer driver) flagged against Lenoir and COSMIC."""
    is_psg = (
        membership["PLMCECS PSG tissue"] | membership["PLMCECS PSG cancer driver"]
    )
    table = membership.loc[is_psg, ["Gene"]].copy()
    table["PSG_in_Lenoir"] = table["Gene"].isin(lenoir_psg)
    table["TSG_in_COSMIC"] = table["Gene"].isin(cosmic_tsg)
    table = table.rename(columns={"Gene": "PSG_PLMCECS"})
    table = table.sort_values("PSG_PLMCECS", ignore_index=True)
    table.to_csv(path, index=False)
    print(f"Wrote {len(table)} PLMCECS PSG genes to {path}")


SET_COLORS = {
    "PLMCECS CEG tissue": gene_category_color_map["increased_essentiality"],
    "PLMCECS CEG cancer driver": gene_category_color_map["increased_essentiality"],
    "PLMCECS PSG tissue": gene_category_color_map["decreased_essentiality"],
    "PLMCECS PSG cancer driver": gene_category_color_map["decreased_essentiality"],
}


def style_upset_axes(plot_result, unit, legend=False):
    """Shared dot size and font sizes for upsetplot figures."""
    for coll in plot_result["matrix"].collections:
        if isinstance(coll, PathCollection):
            coll.set_sizes([35.0] * len(coll.get_sizes()))
    plot_result["matrix"].tick_params(axis="y", labelsize=fontsizes[2])

    set_plot_fontsizes(
        plot_result["totals"],
        x_label=f"No. of {unit}",
        y_label="",
        title=None,
        legend=False,
    )
    barchart_area = "extra0" if "extra0" in plot_result.keys() else "intersections"
    set_plot_fontsizes(
        plot_result[barchart_area],
        x_label="",
        y_label=f"No. of {unit}",
        title=None,
        legend=legend,
    )
    for area in ["totals", barchart_area]:
        for text in plot_result[area].texts:
            text.set_fontsize(fontsizes[2])


def plot_psg_upset(membership):
    indexed = membership.set_index(PLMCECS_SET_LABELS)

    fig = plt.figure(figsize=(9.0, 3.4))
    upset_plot = upset.UpSet(
        indexed,
        subset_size="count",
        show_counts=True,
        shading_color="lightgray",
        element_size=None,
        sort_categories_by=None,
    )
    for label, color in SET_COLORS.items():
        upset_plot.style_categories(label, shading_facecolor=color)
    plot_result = upset_plot.plot(fig=fig)
    style_upset_axes(plot_result, "genes")

    membership.to_csv("Figure1_psgs_comp_data.csv", index=False)
    plt.savefig("Figure1_psgs_comp.png", dpi=300, bbox_inches="tight")
    plt.savefig("Figure1_psgs_comp.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)


def select_simple_context_columns(present):
    """Context columns that are neither combined contexts nor single cell line contexts."""
    simple = [
        column
        for column in present.columns
        if not any(marker in column for marker in COMPLEX_CONTEXT_MARKERS)
    ]
    n_cell_lines = present[simple].sum()
    kept = n_cell_lines.index[n_cell_lines >= MIN_CELL_LINES_PER_CONTEXT].tolist()
    print(
        f"Model-matrix contexts: {present.shape[1]}; removed "
        f"{present.shape[1] - len(simple)} complex contexts and "
        f"{len(simple) - len(kept)} contexts with fewer than "
        f"{MIN_CELL_LINES_PER_CONTEXT} cell lines"
    )
    shortened = [shorten_context_name(column) for column in kept]
    n_driver = sum(_context_kind(context) == "cancer_driver" for context in shortened)
    print(
        f"Contexts considered: {len(kept) - n_driver} tissue, "
        f"{n_driver} cancer driver"
    )
    return kept


def cell_line_context_sets(path):
    """Contexts present in each cell line, using model-matrix entries equal to 1."""
    matrix = pd.read_csv(path)
    if matrix["dummyID"].duplicated().any():
        raise ValueError("dummyID is not unique in the model matrix")
    present = matrix.drop(columns="dummyID").eq(1)
    context_columns = select_simple_context_columns(present)
    present = present[context_columns]
    contexts = {}
    for dummy_id, row in zip(
        matrix["dummyID"], present.itertuples(index=False, name=None)
    ):
        contexts[dummy_id] = {
            shorten_context_name(column)
            for column, is_present in zip(context_columns, row)
            if is_present
        }
    return contexts


def depmap_to_dummy_id(path):
    metadata = pd.read_csv(path, usecols=["dummyID", "DepMap_ModelID"])
    metadata = metadata.dropna(subset=["DepMap_ModelID", "dummyID"])
    if metadata["DepMap_ModelID"].duplicated().any():
        raise ValueError("DepMap_ModelID is not unique in the cell line metadata")
    return metadata.set_index("DepMap_ModelID")["dummyID"].to_dict()


def model_cell_line_contexts(context_by_dummy, depmap_to_dummy):
    """DepMap ID to contexts for model-matrix cell lines with at least one context."""
    return {
        depmap_id: context_by_dummy[dummy_id]
        for depmap_id, dummy_id in depmap_to_dummy.items()
        if dummy_id in context_by_dummy and context_by_dummy[dummy_id]
    }


def restrict_lenoir_to_cell_lines(lenoir, cell_contexts):
    """Keep only Lenoir rows from cell lines that have model-matrix contexts."""
    restricted = lenoir.loc[lenoir["Cell_Line"].isin(cell_contexts)].copy()
    print(
        f"Lenoir cell lines in the model matrix: "
        f"{restricted['Cell_Line'].nunique()} of {lenoir['Cell_Line'].nunique()}"
    )
    return restricted


def shared_cell_line_contexts(lenoir, cell_contexts):
    """Contexts of the cell lines present in both Lenoir and the model matrix."""
    shared = {
        cell_line: cell_contexts[cell_line]
        for cell_line in sorted(set(lenoir["Cell_Line"]))
    }
    print(
        f"Cell lines in both Lenoir and the model matrix: {len(shared)} "
        f"of {len(cell_contexts)} model-matrix cell lines"
    )
    return shared


def restrict_psg_contexts(psg_contexts, cell_contexts):
    """Drop PSG contexts absent from the given cell lines, then genes left without contexts."""
    present = set().union(*cell_contexts.values())
    all_contexts = set().union(*psg_contexts.values())
    restricted = {
        gene: contexts & present
        for gene, contexts in psg_contexts.items()
        if contexts & present
    }
    print(
        f"PLMCECS PSG contexts present in shared cell lines: "
        f"{len(all_contexts & present)} of {len(all_contexts)}"
    )
    print(
        f"PLMCECS PSG genes with a context present in shared cell lines: "
        f"{len(restricted)} of {len(psg_contexts)}"
    )
    return restricted


def plmcecs_psg_contexts(tissue_decrease, cd_decrease):
    """Gene to the tissue and cancer-driver contexts where it is a PSG."""
    tissue = pd.read_csv(tissue_decrease, usecols=["Gene", "tissue_context"])
    cancer_driver = pd.read_csv(
        cd_decrease, usecols=["Gene", "cancer_driver_context"]
    )
    contexts = {}
    for gene, context in zip(tissue["Gene"], tissue["tissue_context"]):
        if pd.notna(gene) and pd.notna(context):
            contexts.setdefault(gene, set()).add(context)
    for gene, context in zip(
        cancer_driver["Gene"], cancer_driver["cancer_driver_context"]
    ):
        if pd.notna(gene) and pd.notna(context):
            contexts.setdefault(gene, set()).add(context)
    return contexts


def restrict_to_genes_tested_by_both(lenoir, psg_contexts, tested):
    """Keep genes screened by Lenoir and tested by PLMCECS in both inputs."""
    common = set(lenoir["GENE"]) & tested
    print(
        f"Genes screened by Lenoir and tested by PLMCECS: n={len(common)}"
    )
    restricted_psgs = {
        gene: contexts for gene, contexts in psg_contexts.items() if gene in common
    }
    print(
        f"PLMCECS PSG genes screened by Lenoir: "
        f"{len(restricted_psgs)} of {len(psg_contexts)}"
    )
    restricted_lenoir = lenoir.loc[lenoir["GENE"].isin(common)].copy()
    print(
        f"Lenoir PSG genes tested by PLMCECS: "
        f"{len(lenoir_hit_genes(restricted_lenoir))} of {len(lenoir_hit_genes(lenoir))}"
    )
    return restricted_lenoir, restricted_psgs


def build_cell_line_context_table(cell_contexts):
    """One row per shared cell line and the contexts annotated on it."""
    cell_lines = sorted(cell_contexts)
    contexts = [set(cell_contexts[cell_line]) for cell_line in cell_lines]
    return pd.DataFrame(
        {
            "Cell_line": cell_lines,
            "Cell_line_contexts": contexts,
            "n_contexts": [len(value) for value in contexts],
        }
    )


def build_cell_line_gene_calls(lenoir, cell_contexts, psg_contexts):
    """Cell line-gene rows where Lenoir or PLMCECS calls the gene in that line.

    Hit_in_PLMCECS is 1 when the cell line carries a context in which PLMCECS
    calls the gene a PSG. PLMCECS_contexts_in_cell_line is that overlap.
    lenoir and psg_contexts must already be restricted to the cell lines in
    cell_contexts and to genes tested by both sources.
    """
    missing_genes = set(psg_contexts) - set(lenoir["GENE"])
    if missing_genes:
        raise ValueError(
            f"{len(missing_genes)} PLMCECS PSG genes are not in the Lenoir screen"
        )
    pairs = lenoir.loc[
        (lenoir["hit_mix"] == 1) | lenoir["GENE"].isin(psg_contexts),
        ["Cell_Line", "GENE", "hit_mix"],
    ].copy()
    line_contexts = [set(cell_contexts[cell_line]) for cell_line in pairs["Cell_Line"]]
    gene_contexts = [_as_set(psg_contexts.get(gene)) for gene in pairs["GENE"]]
    intersection = [
        left & right for left, right in zip(line_contexts, gene_contexts)
    ]
    calls = pd.DataFrame(
        {
            "Cell_line": pairs["Cell_Line"].to_numpy(),
            "Cell_line_contexts": line_contexts,
            "Gene": pairs["GENE"].to_numpy(),
            "Hit_in_Lenoir": (pairs["hit_mix"].to_numpy() == 1).astype(int),
            "Hit_in_PLMCECS": [int(len(value) > 0) for value in intersection],
            "PLMCECS_contexts_in_cell_line": intersection,
        }
    )
    return calls.loc[
        (calls["Hit_in_Lenoir"] == 1) | (calls["Hit_in_PLMCECS"] == 1)
    ].reset_index(drop=True)


def _contexts_from_cell(value):
    if isinstance(value, set):
        return value
    if pd.isna(value) or value == "":
        return set()
    return {context for context in str(value).split(";") if context}


def summarise_agreement_by_gene(calls):
    """One row per gene with at least one Lenoir hit in a PLMCECS PSG context."""
    rows = []
    for gene, group in calls.groupby("Gene", sort=True):
        lenoir_hits = group.loc[group["Hit_in_Lenoir"] == 1]
        matched = lenoir_hits.loc[lenoir_hits["Hit_in_PLMCECS"] == 1]
        if matched.empty:
            continue
        matched_contexts = set()
        for contexts in matched["PLMCECS_contexts_in_cell_line"]:
            matched_contexts.update(_contexts_from_cell(contexts))
        plmcecs_contexts = set()
        for contexts in group["PLMCECS_contexts_in_cell_line"]:
            plmcecs_contexts.update(_contexts_from_cell(contexts))
        rows.append(
            {
                "Gene": gene,
                "nb_matching_cell_lines": int(len(matched)),
                "nb_cell_lines_Lenoir": int(len(lenoir_hits)),
                "PLMCECS_contexts": format_context_set(plmcecs_contexts),
                "matching_contexts": format_context_set(matched_contexts),
            }
        )
    return pd.DataFrame(rows)


def write_table_with_context_sets(table, context_columns, path):
    formatted = table.copy()
    for column in context_columns:
        formatted[column] = formatted[column].map(format_context_set)
    formatted.to_csv(path, index=False)


AGREEMENT_SET_COLUMNS = {"PSG_PLMCECS": "PLMCECS PSG", "PSG_Lenoir": "Lenoir PSG"}
TSG_LABELS = {True: "Known TSG", False: "Other gene"}
TSG_COLORS = {
    "Known TSG": gene_category_color_map["decreased_essentiality"],
    "Other gene": "#d9d9d9",
}
LENOIR_MAJORITY_FRACTION = 0.5
MIN_DRIVER_NETWORK_CELL_LINES = 3


def count_cell_lines_per_context(cell_lines):
    """Number of unique cell lines annotated with each context."""
    counts = pd.Series(
        [
            context
            for contexts in cell_lines.drop_duplicates("Cell_line")[
                "Cell_line_contexts"
            ]
            for context in contexts
        ]
    ).value_counts()
    counts.index.name = "context"
    return counts.rename("n_celllines")


def _explode_contexts(table, context_column):
    exploded = table.assign(
        context=table[context_column].map(lambda contexts: sorted(_as_set(contexts)))
    ).explode("context")
    return exploded.dropna(subset=["context"])


def build_context_gene_associations(cell_lines, calls, tsgs):
    """Context-gene PSG calls from the cell-line table and the call table.

    n_celllines counts cell lines annotated with each context. n_PSG_Lenoir
    counts Lenoir hits in cell lines that carry the context. PSG_PLMCECS is
    true when that context is listed in PLMCECS_contexts_in_cell_line. Lenoir
    calls a gene a PSG in a context at a hit fraction of at least
    LENOIR_MAJORITY_FRACTION. Pairs called by neither source are dropped.
    Gene_TSG flags genes in the COSMIC TSG set.
    """
    n_celllines = count_cell_lines_per_context(cell_lines)
    lenoir_hits = _explode_contexts(
        calls.loc[calls["Hit_in_Lenoir"] == 1], "Cell_line_contexts"
    )
    n_lenoir = (
        lenoir_hits.groupby(["context", "Gene"]).size().rename("n_PSG_Lenoir")
    )
    plmcecs_pairs = (
        _explode_contexts(
            calls.loc[calls["Hit_in_PLMCECS"] == 1],
            "PLMCECS_contexts_in_cell_line",
        )[["context", "Gene"]]
        .drop_duplicates()
        .assign(PSG_PLMCECS=True)
    )

    associations = n_lenoir.reset_index().merge(
        plmcecs_pairs, on=["context", "Gene"], how="outer"
    )
    associations["PSG_PLMCECS"] = (
        associations["PSG_PLMCECS"].astype("boolean").fillna(False).astype(bool)
    )
    associations["n_PSG_Lenoir"] = (
        associations["n_PSG_Lenoir"].fillna(0).astype(int)
    )
    # A context left with no cell lines after subsetting cannot be scored.
    keep_context = associations["context"].isin(n_celllines.index)
    n_dropped = int((~keep_context).sum())
    if n_dropped:
        print(
            f"Dropped {n_dropped} associations in contexts with no remaining "
            f"cell lines after the cell-line subset"
        )
    associations = associations.loc[keep_context].copy()
    associations["n_celllines"] = associations["context"].map(n_celllines)
    associations["percent_PSG_Lenoir"] = (
        associations["n_PSG_Lenoir"] / associations["n_celllines"]
    )
    associations["PSG_Lenoir"] = (
        associations["percent_PSG_Lenoir"] >= LENOIR_MAJORITY_FRACTION
    )
    associations = associations.loc[
        associations["PSG_PLMCECS"] | associations["PSG_Lenoir"]
    ].copy()
    associations["Gene_TSG"] = associations["Gene"].isin(tsgs)
    associations["context_type"] = associations["context"].map(_context_kind)
    columns = [
        "context",
        "context_type",
        "n_celllines",
        "Gene",
        "PSG_PLMCECS",
        "n_PSG_Lenoir",
        "percent_PSG_Lenoir",
        "PSG_Lenoir",
        "Gene_TSG",
    ]
    return associations[columns].sort_values(["context", "Gene"], ignore_index=True)


def count_agreement_intersections(associations):
    """Associations per source combination, split by known TSG status."""
    counts = (
        associations.assign(TSG=associations["Gene_TSG"].map(TSG_LABELS))
        .groupby([*AGREEMENT_SET_COLUMNS, "TSG"])
        .size()
        .unstack("TSG", fill_value=0)
        .reindex(columns=list(TSG_COLORS), fill_value=0)
        .rename_axis(index=list(AGREEMENT_SET_COLUMNS.values()), columns=None)
    )
    counts["Total"] = counts.sum(axis=1)
    return counts.reset_index()


def _overlay_tsg_bars(ax, intersections, tsg_counts):
    """Recolour upset intersection bars and overlay the known TSG portion.

    The bar patches are drawn in the order of intersections.
    """
    tsg_counts = tsg_counts.reindex(intersections.index, fill_value=0)
    bars = list(ax.patches)
    if len(bars) != len(intersections):
        raise ValueError("Intersection bars do not match the upset intersections")
    for patch, n_tsg in zip(bars, tsg_counts):
        patch.set_facecolor(TSG_COLORS["Other gene"])
        patch.set_edgecolor("black")
        patch.set_linewidth(0.6)
        ax.bar(
            patch.get_x() + patch.get_width() / 2,
            n_tsg,
            width=patch.get_width(),
            color=TSG_COLORS["Known TSG"],
            edgecolor="black",
            linewidth=0.6,
            zorder=patch.get_zorder() + 1,
        )
    tsg_handle = Rectangle(
        (0, 0),
        1,
        1,
        facecolor=TSG_COLORS["Known TSG"],
        edgecolor="black",
        linewidth=0.6,
    )
    ax.legend(
        [tsg_handle],
        ["Known TSG"],
        loc="upper right",
        fontsize=fontsizes[2],
        frameon=False,
    )


def plot_psg_agreement_upset(associations):
    """Upset plot of context-gene associations per source, highlighting known TSGs."""
    set_labels = list(AGREEMENT_SET_COLUMNS.values())
    indexed = associations.rename(columns=AGREEMENT_SET_COLUMNS).set_index(set_labels)

    fig = plt.figure(figsize=(4.4, 3.6))
    upset_plot = upset.UpSet(
        indexed,
        subset_size="count",
        show_counts=True,
        shading_color="lightgray",
        element_size=None,
        sort_categories_by=None,
    )
    plot_result = upset_plot.plot(fig=fig)
    style_upset_axes(plot_result, "associations")
    _overlay_tsg_bars(
        plot_result["intersections"],
        upset_plot.intersections,
        indexed.groupby(level=set_labels)["Gene_TSG"].sum(),
    )

    counts = count_agreement_intersections(associations)
    counts.to_csv("Figure2_psgs_agreement_upset_data.csv", index=False)
    fig.savefig("Figure2_psgs_agreement_upset.png", dpi=300, bbox_inches="tight")
    fig.savefig("Figure2_psgs_agreement_upset.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(counts.to_string(index=False))


def _context_kind(context):
    return "cancer_driver" if ":" in context else "tissue"


def _context_tissue(context):
    return context.split(":", 1)[0]


def _context_display_name(context):
    tissue = _context_tissue(context)
    if tissue not in shorten_tissues_Pacini:
        raise ValueError(f"No display name for tissue {tissue}")
    short_tissue = shorten_tissues_Pacini[tissue]
    if ":" not in context:
        return short_tissue
    return f"{short_tissue}:{context.split(':', 1)[1]}"


def print_goldstandard_association_counts(associations):
    """Counts of associations called PSG by both sources, by context type."""
    both = associations.loc[
        associations["PSG_PLMCECS"] & associations["PSG_Lenoir"]
    ]
    counts = both["context_type"].value_counts().reindex(
        ["tissue", "cancer_driver"], fill_value=0
    )
    print(
        f"Goldstandard associations (PLMCECS and Lenoir): "
        f"{int(counts['tissue'])} tissue, "
        f"{int(counts['cancer_driver'])} cancer driver "
        f"(total {len(both)})"
    )


def select_psg_context_edges(associations, kind, min_cell_lines=1):
    """Context-gene associations called PSG by both PLMCECS and Lenoir."""
    selected = associations.loc[
        (associations["context_type"] == kind)
        & associations["PSG_PLMCECS"]
        & associations["PSG_Lenoir"]
        & (associations["n_celllines"] >= min_cell_lines)
    ].copy()
    if selected.empty:
        raise ValueError(f"No {kind} associations found by both PLMCECS and Lenoir")
    n_genes = selected.groupby("context")["Gene"].nunique()
    selected["n_genes_in_context"] = selected["context"].map(n_genes)
    selected["context_label"] = selected["context"].map(_context_display_name)
    print(
        f"{kind} network: {selected['context'].nunique()} contexts, "
        f"{selected['Gene'].nunique()} genes, {len(selected)} associations"
    )
    return selected.sort_values(
        ["n_genes_in_context", "context", "Gene"], ascending=[False, True, True]
    )


def to_goldstandard_network_table(edges):
    """Associations in the column layout expected by plot_network.

    Cancer-driver contexts are split into Tissue and Cancer_Driver.
    plot_network requires proportion_true_strict, so it is set to a constant.
    """
    table = pd.DataFrame(
        {
            "Tissue": edges["context"].map(_context_tissue),
            "Gene": edges["Gene"],
            "proportion_true_strict": 1.0,
        }
    )
    if (edges["context_type"] == "cancer_driver").all():
        table.insert(1, "Cancer_Driver", edges["context"].str.split(":", n=1).str[1])
    return table


def order_drivers_by_shared_genes(table):
    """Driver order that keeps drivers of widely shared genes together.

    Drivers are sorted by the mean number of drivers per linked gene, so
    drivers of rarely shared genes are placed first and drivers linked to hub
    genes are stacked next to each other, close to those hubs.
    """
    n_drivers_per_gene = table.groupby("Gene")["Cancer_Driver"].nunique()
    genes_of = table.groupby("Cancer_Driver")["Gene"].apply(set)
    return sorted(
        genes_of.index,
        key=lambda driver: (
            n_drivers_per_gene[list(genes_of[driver])].mean(),
            -len(genes_of[driver]),
            driver,
        ),
    )


def plot_psg_context_network(edges, saveas):
    """Network in the cancer-driver gold-standard style with TSG genes in bold."""
    table = to_goldstandard_network_table(edges)
    is_tripartite = "Cancer_Driver" in table.columns
    driver_order = order_drivers_by_shared_genes(table) if is_tripartite else None
    edges.to_csv(saveas + "_data.csv", index=False)
    plot_network(
        table,
        tissue_colors=tissue_colors,
        tfs=set(edges.loc[edges["Gene_TSG"], "Gene"]),
        network_type="tripartite" if is_tripartite else "bipartite",
        saveas=saveas,
        driver_order=driver_order,
    )


def print_contexts_per_cell_line(cell_contexts):
    """Number of cell lines with 1, 2, 3 or 4+ contexts."""
    n_contexts = pd.Series([len(contexts) for contexts in cell_contexts.values()])
    bins = n_contexts.clip(upper=4).map(lambda n: "4+" if n == 4 else str(n))
    counts = bins.value_counts().reindex(["1", "2", "3", "4+"], fill_value=0)
    print(f"Contexts per cell line ({len(n_contexts)} cell lines):")
    for label, count in counts.items():
        print(f"  {label}: {count}")


def print_lenoir_context_matches(calls):
    lenoir_hits = calls.loc[calls["Hit_in_Lenoir"] == 1]
    n_hits = len(lenoir_hits)
    n_matched = int((lenoir_hits["Hit_in_PLMCECS"] == 1).sum())
    print(
        f"{n_matched} of {n_hits} Lenoir PSG cell line-gene hits have a matching PLMCECS context."
    )


def subset_cell_lines_by_n_contexts(cell_lines, calls, max_n_contexts):
    """Keep cell lines with at most max_n_contexts, and their call rows."""
    kept = cell_lines.loc[cell_lines["n_contexts"] <= max_n_contexts].copy()
    kept_calls = calls.loc[calls["Cell_line"].isin(set(kept["Cell_line"]))].copy()
    print(
        f"Cell lines with at most {max_n_contexts} contexts: "
        f"{len(kept)} of {len(cell_lines)}"
    )
    return kept, kept_calls


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Compare PLMCECS context-essential and proliferation-suppressor genes with Lenoir PSGs and COSMIC tumor suppressors."
    )
    parser.add_argument(
        "--cd_increase",
        type=str,
        required=True,
        help="Cancer-driver contexts with increased essentiality",
    )
    parser.add_argument(
        "--cd_decrease",
        type=str,
        required=True,
        help="Cancer-driver contexts with decreased essentiality",
    )
    parser.add_argument(
        "--tissue_increase",
        type=str,
        required=True,
        help="Tissue contexts with increased essentiality",
    )
    parser.add_argument(
        "--tissue_decrease",
        type=str,
        required=True,
        help="Tissue contexts with decreased essentiality",
    )
    parser.add_argument(
        "--geneannotcone",
        type=str,
        required=True,
        help="Genes tested by PLMCECS; Lenoir and COSMIC sets are restricted to this Gene column",
    )
    parser.add_argument(
        "--psgs_lenoir",
        type=str,
        required=True,
        help="Lenoir et al. proliferation suppressor gene table",
    )
    parser.add_argument(
        "--cosmic_census",
        type=str,
        required=True,
        help="COSMIC Cancer Gene Census table",
    )
    parser.add_argument(
        "--model_matrix",
        type=str,
        required=True,
        help="Cell line by context model matrix",
    )
    parser.add_argument(
        "--cell_line_metadata",
        type=str,
        required=True,
        help="Cell line metadata with DepMap_ModelID and dummyID",
    )
    parser.add_argument(
        "--max_ncontexts_cln",
        type=int,
        default=None,
        help="For associations, upset and networks, keep only cell lines with "
        "at most this many contexts; the full cell-line and call tables "
        "are still written (default: keep all)",
    )
    return parser.parse_args()


if __name__ == "__main__":
    setup_matplotlib()
    args = parse_arguments()
    cell_contexts = model_cell_line_contexts(
        cell_line_context_sets(args.model_matrix),
        depmap_to_dummy_id(args.cell_line_metadata),
    )
    lenoir = restrict_lenoir_to_cell_lines(
        load_lenoir(args.psgs_lenoir), cell_contexts
    )
    tested = tested_genes(args.geneannotcone)
    tsgs = cosmic_tsg_genes(args.cosmic_census, tested)
    membership = build_membership(args, lenoir, tested, tsgs)
    write_plmcecs_psg_external_table(
        membership,
        restrict_to_tested(lenoir_hit_genes(lenoir), tested),
        tsgs,
        "plmcecs_psg_lenoir_cosmic.csv",
    )
    plot_psg_upset(membership)
    shared_contexts = shared_cell_line_contexts(lenoir, cell_contexts)
    print_contexts_per_cell_line(shared_contexts)
    lenoir_common, psg_common = restrict_to_genes_tested_by_both(
        lenoir,
        plmcecs_psg_contexts(args.tissue_decrease, args.cd_decrease),
        tested,
    )
    psg_contexts = restrict_psg_contexts(psg_common, shared_contexts)
    cell_lines = build_cell_line_context_table(shared_contexts)
    calls = build_cell_line_gene_calls(lenoir_common, shared_contexts, psg_contexts)
    print_lenoir_context_matches(calls)
    write_table_with_context_sets(
        cell_lines,
        ["Cell_line_contexts"],
        "lenoir_plmcecs_cellline_contexts.csv",
    )
    write_table_with_context_sets(
        calls,
        ["Cell_line_contexts", "PLMCECS_contexts_in_cell_line"],
        "lenoir_plmcecs_psg_cellline_gene.csv",
    )
    by_gene = summarise_agreement_by_gene(calls)
    by_gene.to_csv("lenoir_plmcecs_psg_bygene.csv", index=False)
    cell_lines_for_assoc = cell_lines
    calls_for_assoc = calls
    if args.max_ncontexts_cln is not None:
        cell_lines_for_assoc, calls_for_assoc = subset_cell_lines_by_n_contexts(
            cell_lines, calls, args.max_ncontexts_cln
        )
    associations = build_context_gene_associations(
        cell_lines_for_assoc, calls_for_assoc, tsgs
    )
    associations.to_csv("lenoir_plmcecs_psg_context_gene.csv", index=False)
    print_goldstandard_association_counts(associations)
    plot_psg_agreement_upset(associations)
    plot_psg_context_network(
        select_psg_context_edges(associations, "tissue"),
        "Figure2_psgs_network_tissue",
    )
    plot_psg_context_network(
        select_psg_context_edges(
            associations, "cancer_driver", MIN_DRIVER_NETWORK_CELL_LINES
        ),
        "Figure2_psgs_network_cancerdriver",
    )
