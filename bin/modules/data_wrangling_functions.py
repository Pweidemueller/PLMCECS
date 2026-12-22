import re
import pandas as pd
import numpy as np

# variables
shorten_tissues = {
    "Haematopoietic And Lymphoid": "Haem+Lym",
    "Biliary Tract": "Bil_tract",
    "Head And Neck": "Head+Neck",
    "Nervous System": "Nerv_system",
    "Pleural Effusion": "Pleural_eff",
    "Colon/Rectum": "Colorectal",
}

shorten_tissues_Pacini = {
    "Biliary_Tract": "Biliary Tract",
    "Bladder": "Bladder",
    "Bone": "Bone",
    "Breast": "Breast",
    "Central_Nervous_System": "CNS",
    "Cervix": "Cervix",
    "Endometrium": "Endometrium",
    "Esophagus": "Esophagus",
    "Eye": "Eye",
    "Haematopoietic_and_Lymphoid": "Haem.&Lymph.",
    "Head_and_Neck": "Head&Neck",
    "Kidney": "Kidney",
    "Large_Intestine": "Large Intestine",
    "Liver": "Liver",
    "Lung": "Lung",
    "Ovary": "Ovary",
    "Pancreas": "Pancreas",
    "Peripheral_Nervous_System": "PNS",
    "Placenta": "Placenta",
    "Prostate": "Prostate",
    "Skin": "Skin",
    "Soft_Tissue": "Soft Tissue",
    "Stomach": "Stomach",
    "Thyroid": "Thyroid",
    "Uterus": "Uterus",
}

# based on:
# https://en.wikipedia.org/wiki/Germ_layer
# https://discovery.lifemapsc.com/in-vivo-development/lung
# https://discovery.lifemapsc.com/library/review-of-medical-embryology/chapter-25-germ-layers-and-their-derivatives
germ_layers = {'ectoderm': ['Central_Nervous_System', 'Peripheral_Nervous_System', 'Skin', 'Breast'],
               'mesoderm': ['Bone', 'Soft_Tissue', 'Haematopoietic_and_Lymphoid', 'Kidney', 'Cervix', 'Ovary', 'Endometrium'],
               'endoderm': ['Stomach', 'Esophagus', 'Lung', 'Large_Intestine', 'Pancreas', 'Liver', 'Bladder', 'Biliary_Tract'],
               'unclear': ['Placenta', 'Head_and_Neck', 'Eye']
              }

# functions
def shorten_context_name(string):
    return re.sub(r"Tissue([a-zA-Z]+)", r"\1", string).replace("TRUE", "")


def add_ncln_to_context_name(df, context_col):
    tissue_label_map = df[[context_col, "n_cls"]].drop_duplicates(
        subset=[context_col, "n_cls"]
    )
    tissue_label_map["label"] = tissue_label_map.apply(
        lambda row: f"{shorten_tissues_Pacini[row[context_col]]} (n={int(row['n_cls'])})",
        axis=1,
    )
    tissue_label_map = tissue_label_map.set_index(context_col)["label"].to_dict()

    return tissue_label_map


def quantile_norm(df):
    # order the values in each column (axis=0) in ascending order, the index reflects that starting from 1 (lowest value)
    df_sorted = pd.DataFrame(
        np.sort(df.values, axis=0),
        index=np.arange(1, df.shape[0] + 1),
        columns=df.columns,
    )
    # compute row means for sorted values
    df_mean = df_sorted.mean(axis=1)
    # get the order (rank) of the entries in each column in ascending order
    # transform wide dataframe into long dataframe (stack) to do efficient mapping
    # for each gene retrieve the mean value associated with its rank (applymap)
    df_qn = df.rank(method="min").stack().astype(int).map(df_mean).unstack()

    return df_qn


# def softplus(x, k, beta, offset=0.0):
#     return(k*torch.nn.functional.softplus(torch.tensor(x), beta=beta, threshold=20)+offset)
def softplus(x, k, beta, offset=0.0):
    return k * (1 / beta * np.log(1 + np.exp(beta * x))) + offset


def load_coreneveressentials(essen_file, non_essen_file):
    BEG = [line.split("\t")[0].strip("\n") for line in open(essen_file).readlines()]
    BNEG = [
        line.split("\t")[0].strip("\n") for line in open(non_essen_file).readlines()
    ]
    return (BEG[1:], BNEG[1:])

def get_tfs(tfs_table):
    tfs = set(tfs_table.loc[tfs_table.manually_edited != "yes"]['HGNC_symbol'])
    tfs = tfs.union(set(tfs_table.loc[tfs_table.manually_edited == "yes"]['HGNC_symbol_new']))

    return(tfs)

def get_oncogenes(cosmic_classification):
    oncos = cosmic_classification.loc[~cosmic_classification["Role in Cancer"].isna()]
    oncos = oncos.loc[oncos["Role in Cancer"].str.contains("oncogene")]
    # remove oncogenes that can also be tumor suppressors
    oncos = oncos.loc[~oncos["Role in Cancer"].str.contains("TSG")][
        "Gene Symbol"
    ].unique()
    return (oncos)


def get_tsgs(cosmic_classification):
    """Return COSMIC census genes annotated as tumor suppressors.

    Genes that are also annotated as oncogenes are kept.
    """
    tsgs = cosmic_classification.loc[~cosmic_classification["Role in Cancer"].isna()]
    tsgs = tsgs.loc[tsgs["Role in Cancer"].str.contains("TSG")]["Gene Symbol"].unique()
    return tsgs


def get_tsg_oncogenes(cosmic_classification):
    """Return COSMIC census genes annotated as both tumor suppressor and oncogene."""
    annotated = cosmic_classification.loc[~cosmic_classification["Role in Cancer"].isna()]
    both = annotated.loc[
        annotated["Role in Cancer"].str.contains("TSG")
        & annotated["Role in Cancer"].str.contains("oncogene")
    ]
    return both["Gene Symbol"].unique()

def calculate_jaccard_index(set1, set2):
    """Calculate Jaccard index between two sets."""
    intersection = len(set1.intersection(set2))
    union = len(set1.union(set2))
    return intersection / union if union > 0 else 0.0

def calculate_jaccard_setA(setA, setB):
    """Calculate the intersection over the size of set A."""
    intersection = len(setA.intersection(setB))
    denominator = len(setA)
    return intersection / denominator if denominator > 0 else 0.0
