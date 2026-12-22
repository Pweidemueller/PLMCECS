#!/usr/bin/env python
# coding: utf-8

import argparse
import pandas as pd
import numpy as np
from modules.basic_variables import *


def process_pacini_figshare(df):
    df = df.rename(
        columns={
            "CLASS": "MARKERCLASS",
            "Depleted.Gene": "TARGET",
            "FEATURE": "MARKER",
            "ANALYSIS": "cancerType",
            "depAssoc": "ASSOCIATION_EFFECT",
            "assoc_id": "ANOVA_table_entry",
        }
    )
    # since I'm only interested in mutations, this split is not a perfect equivalent to the MARKER_TYPE in ST5 but good enough for what we need
    df["MARKER_TYPE"] = df["MARKER"].str.split("_").str[1]
    return df


def translate_pacini_tisscd(
    df_tissuecd, all_genes, all_tissues, all_mutcds, marker_classes=["A", "B", "C", "D"]
):
    # Class A:
    #     FDR < 5%
    #     |logFC| > 1.5
    #     f2 ≥ 0.9 for discrete/copy number markers and ≥ 1.5 for others
    # Class B:
    #     FDR < 5%
    # Class C:
    #     FDR < 10%
    # Class D:
    #     FDR < 15%

    # associations of gene essentiality with cancer driver mutations in cancer driver context
    # only consider associations with mutations in the cancer driver
    # and where the gene has increased essentiality in mutated cell lines
    # some entries are from several different ANOVA tests separated by '//'
    # only keep entries with one ANOVA test to avoid confusion, also remove entries that are NAN
    df_tisscd = df_tissuecd.loc[
        (df_tissuecd["MARKERCLASS"].isin(marker_classes))
        & (df_tissuecd["MARKER_TYPE"].isin(["mut,variant", "mut"]))
        & (df_tissuecd["ASSOCIATION_EFFECT"].str.contains("Increased Dep."))
        & (~df_tissuecd["ANOVA_table_entry"].str.contains("//").fillna(True))
    ]
    # there are some entries where the MARKER has multiple markers, not clear why
    df_tisscd = df_tisscd[["cancerType", "TARGET", "MARKER"]].rename(
        columns={"cancerType": "Pacini_tissue", "TARGET": "Gene"}
    )

    tmp = df_tisscd
    tmp = tmp.assign(MARKER=tmp["MARKER"].str.split(",")).explode("MARKER")
    tmp["MARKER"] = tmp["MARKER"].str.strip()
    tmp["Cancer_Driver"] = tmp["MARKER"].str.split("_").str[0]
    df_tisscd = tmp[["Gene", "Pacini_tissue", "Cancer_Driver"]].drop_duplicates()

    # map cancer types to PLMCECS tissues
    tiss_translate = {}
    tiss_translate["Plasma.Cell.Myeloma"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["Acute.Myeloid.Leukemia"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["Biliary.Tract.Carcinoma"] = "Biliary_Tract"
    tiss_translate["Bladder.Carcinoma"] = "Bladder"
    tiss_translate["Breast.Carcinoma"] = "Breast"
    tiss_translate["Colorectal.Carcinoma"] = "Large_Intestine"
    tiss_translate["Glioblastoma"] = "Central_Nervous_System"
    tiss_translate["Endometrial.Carcinoma"] = np.nan  # No match
    tiss_translate["Gastric.Carcinoma"] = "Stomach"
    tiss_translate["Ovarian.Carcinoma"] = "Ovary"
    tiss_translate["Melanoma"] = "Skin"
    tiss_translate["Neuroblastoma"] = "Peripheral_Nervous_System"
    tiss_translate["Non.Small.Cell.Lung.Carcinoma"] = "Lung"
    tiss_translate["Pancreatic.Carcinoma"] = "Pancreas"

    df_tisscd["Tissue"] = df_tisscd["Pacini_tissue"].map(tiss_translate)

    df_tisscd = df_tisscd.loc[
        (df_tisscd.Gene.isin(all_genes))
        & (df_tisscd.Tissue.isin(all_tissues))
        & (df_tisscd.Cancer_Driver.isin(all_mutcds))
    ].copy()

    df_tisscd["in_Pacini"] = True

    return (tiss_translate, df_tisscd)


def translate_behan_tisscd(
    df_tissuecd,
    all_genes,
    all_tissues,
    all_mutcds,
    marker_classes=["A", "B", "C", "Weaker"],
):
    # Class A Marker:
    #     P-value threshold: $10^{-3}$
    #     FDR threshold: 25% (or 5% for MSI)
    #     Glass’s Delta > 1
    #     Different FDR thresholds used for CDE and MSI associations due to a larger number of tests for CDE.
    # Class B Marker:
    #     FDR threshold: 30%
    #     At least one Glass’s Delta > 1 for pan-cancer associations.
    # Class C Marker (or weaker):
    #     Class C:
    #         ANOVA P-value threshold: $10^{-3}$
    #         For pan-cancer associations, at least one Glass’s Delta > 1.
    #     Weaker Marker:
    #         Student’s t-test P-value threshold: 0.05 (for mean depletion fold change between CDE-positive and CDE-negative cell lines)
    #         For pan-cancer associations, at least one Glass’s Delta > 1.

    # associations of gene essentiality with cancer driver mutations in cancer driver context
    # only consider associations with mutations in the cancer driver in a given cancer tissue/type
    # and where the gene has increased essentiality in mutated cell lines
    df_tisscd = df_tissuecd.loc[
        (df_tissuecd["Marker Class"].isin(marker_classes))
        & (df_tissuecd["Cancer Tissue/Type"] != "PanCancer")
        & (df_tissuecd["Differential Dependency"].str.contains("Increased dep."))
        & (df_tissuecd["FEATURE"].str.contains("mut"))
    ]
    # there are some entries where the MARKER has multiple markers, not clear why
    df_tisscd = df_tisscd[["Cancer Tissue/Type", "Priority Target", "FEATURE"]].rename(
        columns={"Cancer Tissue/Type": "Behan_tissue", "Priority Target": "Gene"}
    )

    df_tisscd["Cancer_Driver"] = df_tisscd["FEATURE"].str.split("_").str[0]
    df_tisscd = df_tisscd.drop(columns="FEATURE")

    # map cancer types to PLMCECS tissues
    tiss_translate = {}
    tiss_translate["Bone"] = "Bone"
    tiss_translate["Breast Carcinoma"] = "Breast"
    tiss_translate["Central Nervous System"] = "Central_Nervous_System"
    tiss_translate["Colorectal Carcinoma"] = "Large_Intestine"
    tiss_translate["Esophagus"] = "Esophagus"
    tiss_translate["Haematopoietic and Lymphoid"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["Head and Neck Carcinoma"] = "Head_and_Neck"
    tiss_translate["Neuroblastoma"] = "Peripheral_Nervous_System"
    tiss_translate["Ovarian Carcinoma"] = "Ovary"
    tiss_translate["Gastric Carcinoma"] = "Stomach"
    tiss_translate["Lung Adenocarcinoma"] = "Lung"
    tiss_translate["Oral Cavity Carcinoma"] = "Head_and_Neck"
    tiss_translate["Pancreatic Carcinoma"] = "Pancreas"
    tiss_translate["Squamous Cell Lung Carcinoma"] = "Lung"

    df_tisscd["Tissue"] = df_tisscd["Behan_tissue"].map(tiss_translate)

    df_tisscd = df_tisscd.loc[
        (df_tisscd.Gene.isin(all_genes))
        & (df_tisscd.Tissue.isin(all_tissues))
        & (df_tisscd.Cancer_Driver.isin(all_mutcds))
    ].copy()
    df_tisscd["in_Behan"] = True

    return (tiss_translate, df_tisscd)


def translate_srivatsa_tisscd(
    df_tissuecd,
    all_genes,
    all_tissues,
    all_mutcds,
    colname="in_Srivatsa",
    literature=False,
):
    """Translate tissue and gene names from Srivatsa to PLMCECS standard."""

    # map cancer types to PLMCECS tissues
    tiss_translate = {}
    tiss_translate["Bone"] = "Bone"
    tiss_translate["Breast"] = "Breast"
    tiss_translate["CNS"] = "Central_Nervous_System"
    tiss_translate["Endometrium"] = np.nan  # No match
    tiss_translate["Blood"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["Kidney"] = "Kidney"

    tiss_translate["Liver"] = "Liver"
    tiss_translate["Lung"] = "Lung"
    tiss_translate["Oesophagus"] = "Esophagus"
    tiss_translate["Ovary"] = "Ovary"
    tiss_translate["Pancreas"] = "Pancreas"
    tiss_translate["Skin"] = "Skin"
    tiss_translate["SoftTissue"] = "Soft_Tissue"
    tiss_translate["Stomach"] = "Stomach"
    tiss_translate["Thyroid"] = np.nan  # No match
    tiss_translate["UrinaryTract"] = "Bladder"

    if literature:
        tiss_translate["Large intestine"] = "Large_Intestine"
        df_tisscd = df_tissuecd[
            ["Driver Gene", "SL Partner gene", "Primary site (DRIVE dataset)"]
        ].rename(
            columns={
                "Driver Gene": "Cancer_Driver",
                "SL Partner gene": "Gene",
                "Primary site (DRIVE dataset)": "Srivatsa_literature_tissue",
            }
        )
        df_tisscd["Tissue"] = df_tisscd["Srivatsa_literature_tissue"].map(
            tiss_translate
        )

    else:
        tiss_translate["LargeIntestine"] = "Large_Intestine"
        df_tisscd = df_tissuecd[
            ["Driver gene", "SL partner gene", "Srivatsa_tissue"]
        ].rename(columns={"Driver gene": "Cancer_Driver", "SL partner gene": "Gene"})
        df_tisscd["Tissue"] = df_tisscd["Srivatsa_tissue"].map(tiss_translate)

    df_tisscd = df_tisscd.loc[
        (df_tisscd.Gene.isin(all_genes))
        & (df_tisscd.Tissue.isin(all_tissues))
        & (df_tisscd.Cancer_Driver.isin(all_mutcds))
    ].copy()

    df_tisscd[colname] = True

    return (tiss_translate, df_tisscd)


def translate_dvir_tiss(df, all_genes, all_tissues):
    dvir_tissues = [i.split(", ") for i in df.Tissue]
    dvir_tissues = np.unique([j for i in dvir_tissues for j in i])
    tiss_translate = {i: i.capitalize() for i in dvir_tissues}
    # translate the tissues
    tiss_translate["bile_duct"] = "Biliary_Tract"
    tiss_translate["blood"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["central_nervous_system"] = "Central_Nervous_System"
    tiss_translate["colorectal"] = "Large_Intestine"
    tiss_translate["gastric"] = "Stomach"
    tiss_translate["lymphocyte"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["peripheral_nervous_system"] = "Peripheral_Nervous_System"
    tiss_translate["plasma_cell"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["soft_tissue"] = "Soft_Tissue"
    tiss_translate["upper_aerodigestive"] = "Head_and_Neck"
    tiss_translate["uterus"] = "Endometrium"

    df_sub = (
        df[["Tissue-specific gene", "Tissue"]]
        .rename(columns={"Tissue-specific gene": "Gene"})
        .copy()
    )
    df_sub["Dvir_tissue"] = df_sub["Tissue"]
    df_sub["Tissue"] = df_sub["Tissue"].map(tiss_translate)
    df_sub = df_sub.loc[
        (df_sub.Tissue.isin(all_tissues)) & (df_sub.Gene.isin(all_genes))
    ]
    df_sub["in_Dvir"] = True

    return (tiss_translate, df_sub)


def translate_centools_tiss(
    df, all_genes, all_tissues, all_mutcds, high_confidence=False, min_signcutoff=1
):
    # subset to associations with tissue as context using essentiality rather than expression (dashes)
    # with increased essentiality in context
    # For a statistical test to fall on Group A category, at least 6 samples were required for each group in categorical comparision and at least 10 samples were required for correlations
    df_signi = df.loc[
        (df.dashes == False)
        & (df.higher == "high_in_group")
        & (df.Project == "INTEGRATED")
        & (df.width >= min_signcutoff)
    ]
    if high_confidence:
        df_signi = df_signi.loc[df_signi.Confidence == "Group A"]

    # associations of gene essentiality with tissue context
    df_tiss = df_signi.loc[(df_signi.effector == "tissue")]
    df_tiss = (
        df_tiss[["from", "to"]]
        .rename(columns={"to": "CEN-tools_tissue", "from": "Gene"})
        .copy()
    )

    # associations of gene essentiality with cancer driver mutations in context
    cd_addiction = df_signi.loc[
        (df_signi.effector.isin(["oncogenic_mutation", "hotspot_mutation"]))
        & (df_signi.comparision_in != "Pancancer")
        & (df_signi.group == "tissue")
    ]
    cd_addiction = cd_addiction[["from", "comparision_in"]].rename(
        columns={"from": "Gene", "comparision_in": "CEN-tools_tissue"}
    )
    cd_addiction["Cancer_Driver"] = cd_addiction["Gene"]

    cd_context = df_signi.loc[
        (df_signi.effector.isin(["oncogenic_co_mutation", "hotspot_co_mutation"]))
        & (df_signi.comparision_in != "Pancancer")
        & (df_signi.group == "tissue")
    ]
    cd_context = cd_context[["from", "to", "comparision_in"]].rename(
        columns={
            "from": "Cancer_Driver",
            "to": "Gene",
            "comparision_in": "CEN-tools_tissue",
        }
    )
    # since I concatenated the results are two definitions of mutations
    # there can be duplicate entries
    df_tisscd = pd.concat([cd_context, cd_addiction]).drop_duplicates()

    # 'Ascites' and 'Pleura' couldn't be assigned
    centools_tissues = sorted(set(df_tisscd["CEN-tools_tissue"]).union(df_tiss))
    tiss_translate = {i: i.replace(" ", "_") for i in centools_tissues}
    tiss_translate["Colon/Rectum"] = "Large_Intestine"
    tiss_translate["Haematopoietic And Lymphoid"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["Head And Neck"] = "Head_and_Neck"
    tiss_translate["Nervous System1"] = "Peripheral_Nervous_System"
    tiss_translate["Nervous System2"] = "Central_Nervous_System"

    # PROCESS TISSUE ASSOCIATIONS
    df_tiss["Tissue"] = df_tiss["CEN-tools_tissue"].map(tiss_translate)

    # CEN-tools only has Nervous System -> double the entries and label one as CNS and one as PNS
    df_sub = df_tiss.loc[df_tiss["CEN-tools_tissue"] != "Nervous System"]
    df_tiss_nerv = df_tiss.loc[df_tiss["CEN-tools_tissue"] == "Nervous System"]
    df_tiss_cns = df_tiss_nerv.copy()
    df_tiss_cns["Tissue"] = "Central_Nervous_System"

    df_tiss_pns = df_tiss_nerv.copy()
    df_tiss_pns["Tissue"] = "Peripheral_Nervous_System"

    df_tiss = pd.concat([df_sub, df_tiss_cns, df_tiss_pns])

    df_tiss = df_tiss.loc[
        (df_tiss.Tissue.isin(all_tissues)) & (df_tiss.Gene.isin(all_genes))
    ]
    df_tiss["in_CEN-tools"] = True

    # PROCESS TISSUE-CANCER DRIVER ASSOCIATIONS
    df_tisscd["Tissue"] = df_tisscd["CEN-tools_tissue"].map(tiss_translate)
    df_sub = df_tisscd.loc[df_tisscd["CEN-tools_tissue"] != "Nervous System"]
    df_tisscd_nerv = df_tisscd.loc[df_tisscd["CEN-tools_tissue"] == "Nervous System"]
    df_tisscd_cns = df_tisscd_nerv.copy()
    df_tisscd_cns["Tissue"] = "Central_Nervous_System"

    df_tisscd_pns = df_tisscd_nerv.copy()
    df_tisscd_pns["Tissue"] = "Peripheral_Nervous_System"

    df_tisscd = pd.concat([df_sub, df_tisscd_cns, df_tisscd_pns])

    df_tisscd = df_tisscd.loc[
        (df_tisscd.Tissue.isin(all_tissues))
        & (df_tisscd.Gene.isin(all_genes))
        & (df_tisscd.Cancer_Driver.isin(all_mutcds))
    ]
    df_tisscd["in_CEN-tools"] = True

    return (tiss_translate, df_tiss, df_tisscd)


def translate_pacini_tiss(df, all_genes, all_tissues):

    df_tiss = pd.melt(
        df, id_vars=["Gene"], var_name="Pacini_tissue", value_name="tissue_essential"
    )

    df_tiss = df_tiss.loc[df_tiss.tissue_essential == 1].drop(
        columns=["tissue_essential"]
    )

    pacini_tissues = [i for i in df_tiss["Pacini_tissue"].unique()]
    tiss_translate = {i: i.replace(" ", "_") for i in pacini_tissues}
    df_tiss["Tissue"] = df_tiss["Pacini_tissue"].map(tiss_translate)

    df_sub = df_tiss.loc[
        (df_tiss.Gene.isin(all_genes)) & (df_tiss.Tissue.isin(all_tissues))
    ].copy()

    df_sub["in_Pacini"] = True

    return (tiss_translate, df_sub)


def translate_behan_tiss(df, all_genes, all_tissues):

    cols_interest = [i for i in df.columns if i[1] in ["HGNC Symbol", "ADM Status"]]
    df_tiss = df[cols_interest]
    df_tiss.columns = [i[0] for i in df_tiss.columns]

    # for some reason there is a gene MAK16 that has two rows entered in the original dataframe
    # first entry MAK16 -> HGNC:13703 which seems to be the true mapping
    # second entry MAK16 -> HGNC:9530 which is very odd, because this seems to be gene PSMA1 and I can't find any trace of this ever being called MAK16
    # the good thing is that the annotation of CF for the different tissues is identical, so I can just drop one entry
    # and hope the original table provides the correct info for MAK16 gene
    #     print(df_tiss['Gene Annotation'].value_counts())
    df_tiss = df_tiss.drop_duplicates()

    df_tiss = pd.melt(
        df_tiss,
        id_vars=["Gene Annotation"],
        var_name="Behan_tissue",
        value_name="adam_classification",
    )

    # only consider associations that were detected by ADaM as core fitness in a given tissue type
    df_tiss = df_tiss.loc[df_tiss.adam_classification == "CF"].drop(
        columns=["adam_classification"]
    )

    pacini_tissues = [i for i in df_tiss["Behan_tissue"].unique()]
    tiss_translate = {i: i.replace(" ", "_") for i in pacini_tissues}
    tiss_translate["Haematopoietic and  Lymphoid "] = "Haematopoietic_and_Lymphoid"
    df_tiss["Tissue"] = df_tiss["Behan_tissue"].map(tiss_translate)

    df_tiss = df_tiss.rename(columns={"Gene Annotation": "Gene"})
    df_sub = df_tiss.loc[
        (df_tiss.Gene.isin(all_genes)) & (df_tiss.Tissue.isin(all_tissues))
    ].copy()

    df_sub["in_Behan"] = True

    return (tiss_translate, df_sub)


def translate_kim_tiss(df, all_genes, all_tissues):

    # absolute beta_coefficient cutoff as described in Kim et al. paper
    cutoff_beta = 1.2

    df_tiss = pd.melt(
        df, id_vars=["Kim_tissue"], var_name="Gene", value_name="beta_coefficient"
    )
    # I manually looked at which of the contexts correspond to tissues
    # [i for i in a.context.unique() if "LOF" not in i if "VIM" not in i if "GOF" not in i if "carcinoma"]
    # no correspondence for: 'uterus'
    tiss_translate = {}
    tiss_translate["urinary_tract"] = "Bladder"
    tiss_translate["bone"] = "Bone"
    tiss_translate["breast"] = "Breast"
    tiss_translate["central_nervous_system"] = "Central_Nervous_System"
    tiss_translate["cervix"] = "Cervix"
    tiss_translate["esophagus"] = "Esophagus"
    tiss_translate["lymphocyte"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["blood"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["plasma_cell"] = "Haematopoietic_and_Lymphoid"
    tiss_translate["upper_aerodigestive"] = "Head_and_Neck"
    tiss_translate["colorectal"] = "Large_Intestine"
    tiss_translate["lung"] = "Lung"
    tiss_translate["peripheral_nervous_system"] = "Peripheral_Nervous_System"
    tiss_translate["soft_tissue"] = "Soft_Tissue"
    tiss_translate["gastric"] = "Stomach"

    df_tiss = df_tiss.loc[np.abs(df_tiss.beta_coefficient) > 1.2].drop(
        columns=["beta_coefficient"]
    )

    # they have a lot of different types of contexts in their model: lineage, cancer type and LOF, GOF, VIM of genes
    # I've manually looked through the contexts and assigned lineages to PLMCECS tissues
    kim_contexts = [i for i in df_tiss["Kim_tissue"].unique()]
    df_tiss["Tissue"] = df_tiss["Kim_tissue"].map(tiss_translate)

    df_sub = df_tiss.loc[
        (df_tiss.Gene.isin(all_genes)) & (df_tiss.Tissue.isin(all_tissues))
    ].copy()

    df_sub["in_Kim"] = True

    return (tiss_translate, df_sub)


def calculate_proportion(row, tissue_columns, tissue_in_correspondance):

    nonna_tissues = row[tissue_columns][row[tissue_columns].notna()].index

    nonna_in = [j for i in nonna_tissues for j in tissue_in_correspondance[i]]
    total_count = len(nonna_in)

    true_count = row[nonna_in].astype(int).sum()

    if total_count == 0:  # Avoid division by zero
        return 0

    return true_count / total_count


def get_n_tested_resources(
    row, tissue_columns, tissue_in_correspondance, cd_in_resource=None
):
    nonna_resources = row[tissue_columns][row[tissue_columns].notna()].index.values

    if cd_in_resource is not None:
        cancdriver = row["Cancer_Driver"]
        if "Tissue" in nonna_resources:
            nonna_resources[nonna_resources == "Tissue"] = "PLMCECS_tissue"

        nonna_resources = [
            "Tissue" if i == "PLMCECS_tissue" else i
            for i in nonna_resources
            if cancdriver in cd_in_resource[i.rsplit("_", 1)[0]]
        ]

    nonna_in = [j for i in nonna_resources for j in tissue_in_correspondance[i]]
    total_count = len(nonna_in)

    return total_count


def define_relevant_column_names():
    tiss_in_columns = [
        "in_PLMCECS",
        "in_Dvir",
        "in_CEN-tools_lenient",
        "in_CEN-tools_strict",
        "in_Pacini",
        "in_Behan",
        "in_Kim",
    ]

    tisscd_in_columns = [
        "in_PLMCECS",
        "in_CEN-tools_lenient",
        "in_CEN-tools_strict",
        "in_Pacini_lenient",
        "in_Pacini_strict",
        "in_Behan_lenient",
        "in_Behan_strict",
        "in_Srivatsa",
        # "in_Srivatsa_literature",
        "in_Srivatsa_CERES",
    ]

    tissue_columns = [
        "Tissue",
        "Dvir_tissue",
        "CEN-tools_strict_tissue",
        "CEN-tools_lenient_tissue",
        "Pacini_tissue",
        "Behan_tissue",
        "Kim_tissue",
    ]

    tissuecd_columns = [
        "Tissue",
        "CEN-tools_strict_tissue",
        "CEN-tools_lenient_tissue",
        "Pacini_strict_tissue",
        "Pacini_lenient_tissue",
        "Behan_strict_tissue",
        "Behan_lenient_tissue",
        "Srivatsa_tissue",
        # "Srivatsa_literature_tissue",
        "Srivatsa_CERES_tissue",
    ]

    tissue_in_correspondance = {
        "Tissue": ["in_PLMCECS"],
        "Dvir_tissue": ["in_Dvir"],
        "CEN-tools_strict_tissue": ["in_CEN-tools_strict"],
        "CEN-tools_lenient_tissue": ["in_CEN-tools_lenient"],
        "Pacini_tissue": ["in_Pacini"],
        "Behan_tissue": ["in_Behan"],
        "Kim_tissue": ["in_Kim"],
    }

    tissuecd_in_correspondance = {
        "Tissue": ["in_PLMCECS"],
        "CEN-tools_strict_tissue": ["in_CEN-tools_strict"],
        "CEN-tools_lenient_tissue": ["in_CEN-tools_lenient"],
        "Pacini_strict_tissue": ["in_Pacini_strict"],
        "Pacini_lenient_tissue": ["in_Pacini_lenient"],
        "Behan_strict_tissue": ["in_Behan_strict"],
        "Behan_lenient_tissue": ["in_Behan_lenient"],
        "Srivatsa_tissue": ["in_Srivatsa"],
        # "Srivatsa_literature_tissue": ["in_Srivatsa_literature"],
        "Srivatsa_CERES_tissue": ["in_Srivatsa_CERES"],
    }

    return (
        tiss_in_columns,
        tisscd_in_columns,
        tissue_columns,
        tissuecd_columns,
        tissue_in_correspondance,
        tissuecd_in_correspondance,
    )


def harmonize_tables(
    plmcecs_tissue,
    plmcecs_tisscd,
    all_genes,
    all_tissues,
    all_mutcds,
    dvir_st3,
    centools,
    pacini_st1,
    behan_st3,
    kim_st2,
    pacini_st5_figshare,
    behan_st8,
    srivatsa_sd1,
    srivatsa_sd2,
    srivatsa_sd5,
):
    associations_tiss = {
        "PLMCECS": np.nan,
        "Dvir": np.nan,
        "CEN-tools_strict": np.nan,
        "CEN-tools_lenient": np.nan,
        "Pacini": np.nan,
        "Behan": np.nan,
        "Kim": np.nan,
    }
    associations_tisscd = {
        "PLMCECS": np.nan,
        "CEN-tools_strict": np.nan,
        "CEN-tools_lenient": np.nan,
        "Pacini_strict": np.nan,
        "Pacini_lenient": np.nan,
        "Behan_strict": np.nan,
        "Behan_lenient": np.nan,
        "Srivatsa": np.nan,
        # "Srivatsa_literature": np.nan,
        "Srivatsa_CERES": np.nan,
    }

    tissue_maps = {
        "PLMCECS": np.nan,
        "Dvir": np.nan,
        "CEN-tools_strict": np.nan,
        "CEN-tools_lenient": np.nan,
        "Pacini": np.nan,
        "Behan": np.nan,
        "Kim": np.nan,
    }
    tissuecd_maps = {
        "PLMCECS": np.nan,
        "CEN-tools_strict": np.nan,
        "CEN-tools_lenient": np.nan,
        "Pacini_strict": np.nan,
        "Pacini_lenient": np.nan,
        "Behan_strict": np.nan,
        "Behan_lenient": np.nan,
        "Srivatsa": np.nan,
        # "Srivatsa_literature": np.nan,
        "Srivatsa_CERES": np.nan,
    }

    associations_tiss["PLMCECS"] = plmcecs_tissue[["Gene", "tissue_context"]].copy()
    tissue_maps["PLMCECS"] = plmcecs_tissue.tissue_context.unique()
    associations_tisscd["PLMCECS"] = plmcecs_tisscd[
        ["Gene", "Tissues", "Cancer_Driver"]
    ].copy()
    tissuecd_maps["PLMCECS"] = plmcecs_tisscd.Tissues.unique()

    tissue_maps["Dvir"], associations_tiss["Dvir"] = translate_dvir_tiss(
        dvir_st3, all_genes, all_tissues
    )

    (
        tissue_maps["CEN-tools_lenient"],
        associations_tiss["CEN-tools_lenient"],
        associations_tisscd["CEN-tools_lenient"],
    ) = translate_centools_tiss(
        centools, all_genes, all_tissues, all_mutcds, min_signcutoff=1
    )
    (
        tissue_maps["CEN-tools_strict"],
        associations_tiss["CEN-tools_strict"],
        associations_tisscd["CEN-tools_strict"],
    ) = translate_centools_tiss(
        centools,
        all_genes,
        all_tissues,
        all_mutcds,
        min_signcutoff=4,
        high_confidence=True,
    )

    tissue_maps["Pacini"], associations_tiss["Pacini"] = translate_pacini_tiss(
        pacini_st1, all_genes, all_tissues
    )
    tissuecd_maps["Pacini_lenient"], associations_tisscd["Pacini_lenient"] = (
        translate_pacini_tisscd(
            pacini_st5_figshare,
            all_genes,
            all_tissues,
            all_mutcds,
            marker_classes=["A", "B", "C", "D"],
        )
    )
    tissuecd_maps["Pacini_strict"], associations_tisscd["Pacini_strict"] = (
        translate_pacini_tisscd(
            pacini_st5_figshare,
            all_genes,
            all_tissues,
            all_mutcds,
            marker_classes=["A"],
        )
    )

    tissue_maps["Behan"], associations_tiss["Behan"] = translate_behan_tiss(
        behan_st3, all_genes, all_tissues
    )
    tissuecd_maps["Behan_lenient"], associations_tisscd["Behan_lenient"] = (
        translate_behan_tisscd(
            behan_st8,
            all_genes,
            all_tissues,
            all_mutcds,
            marker_classes=["A", "B", "C", "Weaker"],
        )
    )
    tissuecd_maps["Behan_strict"], associations_tisscd["Behan_strict"] = (
        translate_behan_tisscd(
            behan_st8, all_genes, all_tissues, all_mutcds, marker_classes=["A"]
        )
    )

    tissue_maps["Kim"], associations_tiss["Kim"] = translate_kim_tiss(
        kim_st2, all_genes, all_tissues
    )

    tissuecd_maps["Srivatsa"], associations_tisscd["Srivatsa"] = (
        translate_srivatsa_tisscd(
            srivatsa_sd1,
            all_genes,
            all_tissues,
            all_mutcds,
            colname="in_Srivatsa",
            literature=False,
        )
    )

    # tissuecd_maps["Srivatsa_literature"], associations_tisscd["Srivatsa_literature"] = (
    #     translate_srivatsa_tisscd(srivatsa_sd2, all_genes, all_tissues, all_mutcds, colname="in_Srivatsa_literature", literature=True)
    # )

    tissuecd_maps["Srivatsa_CERES"], associations_tisscd["Srivatsa_CERES"] = (
        translate_srivatsa_tisscd(
            srivatsa_sd5,
            all_genes,
            all_tissues,
            all_mutcds,
            colname="in_Srivatsa_CERES",
            literature=False,
        )
    )

    tissuecd_maps["CEN-tools_lenient"] = tissue_maps["CEN-tools_lenient"]
    tissuecd_maps["CEN-tools_strict"] = tissue_maps["CEN-tools_strict"]

    return (tissuecd_maps, tissue_maps, associations_tisscd, associations_tiss)


def create_tissue_name_mappingtable(tissue_maps, tissuecd_maps):

    tissue_maps_table = pd.DataFrame(tissue_maps["PLMCECS"], columns=["Tissue"])

    for resource, tissmap in tissue_maps.items():
        if resource == "PLMCECS":
            continue
        else:
            tmp = pd.DataFrame(
                list(tissmap.items()), columns=[f"{resource}_tissue", "Tissue"]
            )
            if "CEN-tools" in resource:
                # remove the dummy 1 and 2 from Nervous System
                tmp[f"{resource}_tissue"] = tmp[f"{resource}_tissue"].replace(
                    ["Nervous System1", "Nervous System2"], "Nervous System"
                )
            tissue_maps_table = tissue_maps_table.merge(tmp, on="Tissue", how="left")

    tisscd_maps_table = pd.DataFrame(tissuecd_maps["PLMCECS"], columns=["Tissue"])

    for resource, tissmap in tissuecd_maps.items():
        if resource == "PLMCECS":
            continue
        else:
            tmp = pd.DataFrame(
                list(tissmap.items()), columns=[f"{resource}_tissue", "Tissue"]
            )
            if "CEN-tools" in resource:
                # remove the dummy 1 and 2 from Nervous System
                tmp[f"{resource}_tissue"] = tmp[f"{resource}_tissue"].replace(
                    ["Nervous System1", "Nervous System2"], "Nervous System"
                )
            tisscd_maps_table = tisscd_maps_table.merge(tmp, on="Tissue", how="left")

    return (tissue_maps_table, tisscd_maps_table)


def create_goldstandard_tissassocs(
    associations_tiss,
    tissue_maps_table,
    tiss_in_columns,
    fiper_core,
    tissue_columns,
    tissue_in_correspondance,
):
    tiss_assoc_table = associations_tiss["PLMCECS"]
    tiss_assoc_table["in_PLMCECS"] = True
    tiss_assoc_table = tiss_assoc_table.rename(columns={"tissue_context": "Tissue"})

    for resource, assocs in associations_tiss.items():
        if resource == "PLMCECS":
            continue
        else:
            if "lenient" in resource or "strict" in resource:
                resou = resource.split("_")[0]
                assocs = assocs.rename(
                    columns={
                        f"in_{resou}": f"in_{resource}",
                        f"{resou}_tissue": f"{resource}_tissue",
                    }
                )

            tiss_assoc_table = tiss_assoc_table.merge(
                assocs, on=["Gene", "Tissue"], how="outer"
            )

    # map from PLMCECS tissue back to resource tissue, if there are 1 to many mappings, pandas just goes with the first
    # I don't care about the actual mapping, I just want to indicate which tissues were not even tested by a resource (NaN)
    for resource in associations_tiss.keys():
        if resource == "PLMCECS":
            continue
        tissmap = (
            tissue_maps_table[["Tissue", f"{resource}_tissue"]]
            .set_index("Tissue")
            .to_dict()[f"{resource}_tissue"]
        )
        tiss_assoc_table[f"{resource}_tissue"] = tiss_assoc_table["Tissue"].map(tissmap)

    fillnas = {i: False for i in tiss_in_columns}

    tiss_assoc_table = tiss_assoc_table.fillna(value=fillnas).infer_objects(copy=False)

    tiss_assoc_table["is_FiPer_AUC"] = tiss_assoc_table.Gene.isin(fiper_core)

    # remove associations that involve a FiPer core gene
    tiss_assoc_table_noncore = tiss_assoc_table.loc[
        tiss_assoc_table["is_FiPer_AUC"] == False
    ].reset_index(drop=True)
    # some sources are present twice as lenient and strict
    # do some of the stats only considering the strict versions
    # or only considering the lenient versions
    tiss_in_columns_strict = [i for i in tiss_in_columns if "lenient" not in i]

    tiss_in_columns_lenient = [i for i in tiss_in_columns if "strict" not in i]

    tiss_assoc_table_noncore["found_in_n_sources_strict"] = tiss_assoc_table_noncore[
        tiss_in_columns_strict
    ].sum(axis=1)
    tiss_assoc_table_noncore["found_in_n_sources_lenient"] = tiss_assoc_table_noncore[
        tiss_in_columns_lenient
    ].sum(axis=1)

    # I don't want to count the strict and lenient versions of a resource twice
    # just use the lenient columns to count how many resources tested a gene-tissue pair
    tissue_columns_lenient = [
        i for i in tissue_columns if "strict" not in i if i != "Tissue"
    ]

    for tiss_resource in tissue_columns_lenient:
        resource_name = tiss_resource.split("_")[0]
        column_name = f"likely_tested_in_{resource_name}"

        # Create a new column for each resource
        tiss_assoc_table_noncore[column_name] = tiss_assoc_table_noncore.apply(
            lambda row: (
                # Check if the resource column is not NaN
                pd.notna(row[tiss_resource])
            ),
            axis=1,
        )

    # Count how many of the likely_tested_in_{resource_name} columns are TRUE
    likely_tested_columns = [
        col
        for col in tiss_assoc_table_noncore.columns
        if col.startswith("likely_tested_in_")
    ]
    tiss_assoc_table_noncore["likely_tested_in_n_sources"] = tiss_assoc_table_noncore[
        likely_tested_columns
    ].sum(axis=1)
    # add plus one since all associations where tested in PLMCECS
    tiss_assoc_table_noncore["likely_tested_in_n_sources"] += 1

    tiss_assoc_table_noncore["proportion_true_strict"] = (
        tiss_assoc_table_noncore["found_in_n_sources_strict"]
        / tiss_assoc_table_noncore["likely_tested_in_n_sources"]
    )

    tiss_assoc_table_noncore["proportion_true_lenient"] = (
        tiss_assoc_table_noncore["found_in_n_sources_lenient"]
        / tiss_assoc_table_noncore["likely_tested_in_n_sources"]
    )

    # there can be duplicated entries where the same gene was associated to multiple tissues in a resource but those tissues all mapped to the same PLMCECS tissue
    # don't count those cases twice
    tiss_assoc_table_noncore_nodupl = tiss_assoc_table_noncore.drop_duplicates(
        subset=["Gene", "Tissue"] + tiss_in_columns
    )

    return tiss_assoc_table_noncore_nodupl


def create_goldstandard_tisscdassocs(
    associations_tisscd,
    tisscd_maps_table,
    tisscd_in_columns,
    fiper_core,
    tissuecd_columns,
    tissuecd_in_correspondance,
    cancerdrivers_tissues_resources,
):

    tisscd_assoc_table = associations_tisscd["PLMCECS"]
    tisscd_assoc_table["in_PLMCECS"] = True
    tisscd_assoc_table = tisscd_assoc_table.rename(columns={"Tissues": "Tissue"})

    for resource, assocs in associations_tisscd.items():
        if resource == "PLMCECS":
            continue
        else:
            if "lenient" in resource or "strict" in resource or "CERES" in resource:
                resou = resource.split("_")[0]
                assocs = assocs.rename(
                    columns={
                        f"in_{resou}": f"in_{resource}",
                        f"{resou}_tissue": f"{resource}_tissue",
                    }
                )

            tisscd_assoc_table = tisscd_assoc_table.merge(
                assocs, on=["Gene", "Tissue", "Cancer_Driver"], how="outer"
            )
    # map from PLMCECS tissue back to resource tissue, if there are 1 to many mappings, pandas just goes with the first
    # I don't care about the actual mapping, I just want to indicate which tissues were not even tested by a resource (NaN)

    for resource in associations_tisscd.keys():
        if resource == "PLMCECS":
            continue
        else:
            tissmap = (
                tisscd_maps_table[["Tissue", f"{resource}_tissue"]]
                .set_index("Tissue")
                .to_dict()[f"{resource}_tissue"]
            )
            tisscd_assoc_table[f"{resource}_tissue"] = tisscd_assoc_table["Tissue"].map(
                tissmap
            )

    fillnas = {i: False for i in tisscd_in_columns}

    tisscd_assoc_table = tisscd_assoc_table.fillna(value=fillnas).infer_objects(
        copy=False
    )

    tisscd_assoc_table["is_FiPer_AUC"] = tisscd_assoc_table.Gene.isin(fiper_core)

    # remove associations that involve a FiPer core gene
    tisscd_assoc_table_noncore = tisscd_assoc_table.loc[
        tisscd_assoc_table["is_FiPer_AUC"] == False
    ].reset_index(drop=True)

    # for Srivatsa only consider their main associations and not the ones they reported when applying SlIdR to CERES
    tisscd_in_columns_strict = [
        i for i in tisscd_in_columns if "lenient" not in i if "CERES" not in i
    ]

    tisscd_in_columns_lenient = [
        i for i in tisscd_in_columns if "strict" not in i if "CERES" not in i
    ]

    tisscd_assoc_table_noncore["found_in_n_sources_strict"] = (
        tisscd_assoc_table_noncore[tisscd_in_columns_strict].sum(axis=1)
    )
    tisscd_assoc_table_noncore["found_in_n_sources_lenient"] = (
        tisscd_assoc_table_noncore[tisscd_in_columns_lenient].sum(axis=1)
    )

    # I don't want to count the strict and lenient versions of a resource twice
    # just use the lenient columns to count how many resources tested a gene-tissue pair
    tissuecd_columns_lenient = [
        i
        for i in tissuecd_columns
        if "strict" not in i
        if "CERES" not in i
        if i != "Tissue"
    ]

    # Add columns to indicate whether each row was likely tested in each resource
    for tiss_resource in tissuecd_columns_lenient:
        resource_name = tiss_resource.split("_")[0]
        column_name = f"likely_tested_in_{resource_name}"

        # Create a new column for each resource
        tisscd_assoc_table_noncore[column_name] = tisscd_assoc_table_noncore.apply(
            lambda row: (
                # Check if the resource column is not NaN AND the Tissue+Cancer_Driver is in the resource's list
                pd.notna(row[tiss_resource])
                and (row["Tissue"] + row["Cancer_Driver"])
                in cancerdrivers_tissues_resources[tiss_resource.rsplit("_", 1)[0]]
            ),
            axis=1,
        )

    # Count how many of the likely_tested_in_{resource_name} columns are TRUE
    likely_tested_columns = [
        col
        for col in tisscd_assoc_table_noncore.columns
        if col.startswith("likely_tested_in_")
    ]
    tisscd_assoc_table_noncore["likely_tested_in_n_sources"] = (
        tisscd_assoc_table_noncore[likely_tested_columns].sum(axis=1)
    )
    # add plus one since all associations where tested in PLMCECS
    tisscd_assoc_table_noncore["likely_tested_in_n_sources"] += 1

    tisscd_assoc_table_noncore["proportion_true_strict"] = (
        tisscd_assoc_table_noncore["found_in_n_sources_strict"]
        / tisscd_assoc_table_noncore["likely_tested_in_n_sources"]
    )
    tisscd_assoc_table_noncore["proportion_true_lenient"] = (
        tisscd_assoc_table_noncore["found_in_n_sources_lenient"]
        / tisscd_assoc_table_noncore["likely_tested_in_n_sources"]
    )

    # there can be duplicated entries where the same gene was associated to multiple tissues in a resource but those tissues all mapped to the same PLMCECS tissue
    # don't count those cases twice
    tisscd_assoc_table_noncore_nodupl = tisscd_assoc_table_noncore.drop_duplicates(
        subset=["Gene", "Tissue"] + tisscd_in_columns
    )

    return tisscd_assoc_table_noncore_nodupl


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Generate intersection tables for gold standard datasets"
    )
    parser.add_argument(
        "--plmcecs_tissue", required=True, help="PLMCECS tissue associations file"
    )
    parser.add_argument(
        "--plmcecs_tisscd",
        required=True,
        help="PLMCECS tissue-cancer driver associations file",
    )
    parser.add_argument(
        "--dvir_st3", required=True, help="Dvir et al. Supplementary Table 3"
    )
    parser.add_argument("--centools", required=True, help="CEN-tools results")
    parser.add_argument(
        "--pacini_st1", required=True, help="Pacini et al. Supplementary Table 1"
    )
    parser.add_argument(
        "--behan_st3", required=True, help="Behan et al. Supplementary Table 3"
    )
    parser.add_argument(
        "--kim_st2", required=True, help="Kim et al. Supplementary Table 2"
    )
    parser.add_argument(
        "--pacini_st5_figshare", required=True, help="Pacini et al. Figshare ST5"
    )
    parser.add_argument(
        "--behan_st8", required=True, help="Behan et al. Supplementary Table 8"
    )
    parser.add_argument(
        "--srivatsa_sd1", required=True, help="Srivatsa et al. Supplementary Table 2"
    )
    parser.add_argument(
        "--srivatsa_sd2", required=True, help="Srivatsa et al. Supplementary Table 3"
    )
    parser.add_argument(
        "--srivatsa_sd5", required=True, help="Srivatsa et al. Supplementary Table 5"
    )
    parser.add_argument(
        "--core_classif",
        required=True,
        help="Classification of genes into core-essential",
    )
    parser.add_argument("--output_dir", default=".", help="Output directory")
    return parser.parse_args()


def main():
    args = parse_arguments()

    # Read input files
    plmcecs_tissue = pd.read_csv(args.plmcecs_tissue)
    plmcecs_tisscd = pd.read_csv(args.plmcecs_tisscd)
    dvir_st3 = pd.read_excel(
        args.dvir_st3, sheet_name="Tissue-specific genes", header=0
    )
    centools = pd.read_csv(args.centools)
    pacini_st1 = pd.read_excel(
        args.pacini_st1, sheet_name="Tissue specific core fitness"
    ).rename(columns={"Unnamed: 0": "Gene"})
    behan_st3 = pd.read_excel(args.behan_st3, header=[1, 2])
    kim_st2 = pd.read_table(args.kim_st2).rename(columns={"Unnamed: 0": "Kim_tissue"})

    pacini_st5_figshare = pd.read_csv(args.pacini_st5_figshare, low_memory=False)
    pacini_st5_figshare = process_pacini_figshare(pacini_st5_figshare)
    behan_st8 = pd.read_excel(args.behan_st8, header=[1])
    srivatsa_sd1 = []
    df = pd.read_excel(args.srivatsa_sd1, sheet_name=None)
    for i in df.keys():
        if i != "PanCancer":
            tmp = pd.read_excel(args.srivatsa_sd1, sheet_name=i)
            tmp["Srivatsa_tissue"] = i
            srivatsa_sd1 += [tmp]
    srivatsa_sd1 = pd.concat(srivatsa_sd1)

    srivatsa_sd2 = pd.read_excel(
        args.srivatsa_sd2, sheet_name="Cancer type-specific", header=[1]
    )

    srivatsa_sd5 = []
    df = pd.read_excel(args.srivatsa_sd5, sheet_name=None)
    for i in df.keys():
        if i != "PanCancer":
            tmp = pd.read_excel(args.srivatsa_sd5, sheet_name=i)
            tmp["Srivatsa_tissue"] = i
            srivatsa_sd5 += [tmp]
    srivatsa_sd5 = pd.concat(srivatsa_sd5)

    # this table doesn't contain only hits for the CERES dataset but a mix of hits in CERES and/or in DRIVE
    # based on the methods to determine a hit in CERES they applied the following cutoffs, however this wasn't clearly explained so this might not be exactly what the authors did
    # M is the number of knockdowns and N is the number of driver genes
    M = 7837 - 460  # this is all I could find in the methods
    N = 84  # ?
    srivatsa_sd5 = srivatsa_sd5.loc[
        (srivatsa_sd5["CRISPR WT pval"] > 0.1)
        & (srivatsa_sd5["CRISPR mut pval"] < (1 / M * N))
    ]

    core_classif = pd.read_csv(args.core_classif)

    all_genes = list(core_classif.Gene.unique())
    fiper_core = list(
        core_classif.loc[core_classif.CoRe_FiPer_AUC == True].Gene.unique()
    )

    # all tissues
    all_tissues = list(plmcecs_tissue.tissue_context.unique())
    # all cancer driver mutation contexts
    all_mutcds = list(plmcecs_tisscd.Cancer_Driver.unique())

    # Process the data and generate tables
    (
        tiss_in_columns,
        tisscd_in_columns,
        tissue_columns,
        tissuecd_columns,
        tissue_in_correspondance,
        tissuecd_in_correspondance,
    ) = define_relevant_column_names()

    tissuecd_maps, tissue_maps, associations_tisscd, associations_tiss = (
        harmonize_tables(
            plmcecs_tissue,
            plmcecs_tisscd,
            all_genes,
            all_tissues,
            all_mutcds,
            dvir_st3,
            centools,
            pacini_st1,
            behan_st3,
            kim_st2,
            pacini_st5_figshare,
            behan_st8,
            srivatsa_sd1,
            srivatsa_sd2,
            srivatsa_sd5,
        )
    )

    cancerdrivers_resources = {}
    cancerdrivers_tissues_resources = {}
    for resource, df in associations_tisscd.items():
        cancerdrivers_resources[resource] = df.Cancer_Driver.unique()
        tiss_col = "Tissues" if "Tissues" in df.columns else "Tissue"
        cancerdrivers_tissues_resources[resource] = (
            df[tiss_col] + df.Cancer_Driver
        ).unique()

    # create tissue name mapping table
    tissue_maps_table, tisscd_maps_table = create_tissue_name_mappingtable(
        tissue_maps, tissuecd_maps
    )

    # Generate the final tables
    tiss_assoc_table = create_goldstandard_tissassocs(
        associations_tiss,
        tissue_maps_table,
        tiss_in_columns,
        fiper_core,
        tissue_columns,
        tissue_in_correspondance,
    )
    tisscd_assoc_table = create_goldstandard_tisscdassocs(
        associations_tisscd,
        tisscd_maps_table,
        tisscd_in_columns,
        fiper_core,
        tissuecd_columns,
        tissuecd_in_correspondance,
        cancerdrivers_tissues_resources,
    )

    # gold-standard requirements
    gs_nsources = 2
    gs_prop = 0.50
    tiss_assoc_table["is_goldstandard_lenient"] = (
        tiss_assoc_table["found_in_n_sources_lenient"] >= gs_nsources
    ) & (tiss_assoc_table["proportion_true_lenient"] >= gs_prop)
    tisscd_assoc_table["is_goldstandard_lenient"] = (
        tisscd_assoc_table["found_in_n_sources_lenient"] >= gs_nsources
    ) & (tisscd_assoc_table["proportion_true_lenient"] >= gs_prop)
    tiss_assoc_table["is_goldstandard_strict"] = (
        tiss_assoc_table["found_in_n_sources_strict"] >= gs_nsources
    ) & (tiss_assoc_table["proportion_true_strict"] >= gs_prop)
    tisscd_assoc_table["is_goldstandard_strict"] = (
        tisscd_assoc_table["found_in_n_sources_strict"] >= gs_nsources
    ) & (tisscd_assoc_table["proportion_true_strict"] >= gs_prop)

    print(">>>Gold-standard sets")
    print(f"Requirements for gold-standard: found in {gs_nsources} resources and with a proportion of {gs_prop}")
    print(f"No. of tissue associations in gold-standard: {tiss_assoc_table.loc[(tiss_assoc_table["is_goldstandard_strict"] == True)].shape[0]}")
    print(f"No. of tissue-cancer driver associations in gold-standard: {tisscd_assoc_table.loc[(tisscd_assoc_table["is_goldstandard_strict"] == True)].shape[0]}")
    

    # Save the tables
    tiss_assoc_table.to_csv(
        f"{args.output_dir}/tiss_assoc_table_noncore_nodupl.csv", index=False
    )
    tisscd_assoc_table.to_csv(
        f"{args.output_dir}/tisscd_assoc_table_noncore_nodupl.csv", index=False
    )

    # Save strict versions: drop lenient columns and keep only entries found in >=1 strict source
    for table, name in [
        (tiss_assoc_table, "tiss_assoc_table"),
        (tisscd_assoc_table, "tisscd_assoc_table"),
    ]:
        lenient_cols = [c for c in table.columns if "lenient" in c.lower()]
        strict_table = table.drop(columns=lenient_cols)
        strict_table = strict_table[strict_table["found_in_n_sources_strict"] >= 1]
        strict_table.to_csv(
            f"{args.output_dir}/{name}_noncore_nodupl_strict.csv", index=False
        )


if __name__ == "__main__":
    main()
