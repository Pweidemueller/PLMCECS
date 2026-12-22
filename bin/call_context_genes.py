#!/usr/bin/env python
import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt
import matplotlib as mpl
import json
import argparse
from modules.basic_variables import *
from modules.data_wrangling_functions import *
from modules.model_output_object import ContextPrediction

mpl.rcParams["pdf.fonttype"] = 42


def create_folders(outputdir):
    # if not os.path.exists(f'{outputdir}/expression'):
    #     os.makedirs(f'{outputdir}/expression')
    if not os.path.exists(f"{outputdir}/individual_genes"):
        os.makedirs(f"{outputdir}/individual_genes")

    if not os.path.exists(f"{outputdir}/uniqueness_effectsize"):
        os.makedirs(f"{outputdir}/uniqueness_effectsize")

    if not os.path.exists(f"{outputdir}/associations"):
        os.makedirs(f"{outputdir}/associations")

    if not os.path.exists(f"{outputdir}/expression_valid"):
        os.makedirs(f"{outputdir}/expression_valid")

    if not os.path.exists(f"{outputdir}/plots"):
        os.makedirs(f"{outputdir}/plots")


def load_plmcecs_inputs(modelmat_f, ncln_cont_f, lfcs_f, softpluscoeffs_f):
    plmcecs_inputs = {}
    plmcecs_inputs["model_matrix"] = modelmat_f
    plmcecs_inputs["cls_per_context"] = pd.read_csv(ncln_cont_f)[["context", "n_cls"]]
    plmcecs_inputs["lfcs"] = lfcs_f
    plmcecs_inputs["softplus_mean_std_fit_coeffs"] = softpluscoeffs_f
    return plmcecs_inputs


def init_context_analysis(
    plmcecs_inputs,
    plmcecs_outputs,
    modelchoice="linear_softplus_log",
    dataversion="pacini2021",
):
    Integrated_softplus_pac_log = ContextPrediction(
        plmcecs_inputs,
        plmcecs_outputs,
        modelchoice=modelchoice,
        dataversion=dataversion,
    )

    return Integrated_softplus_pac_log


def analyse_specific_genes(Integrated_softplus_pac_log, outputdir):
    # IGF1R was a star in CEN-tools in NRAS-mutant melanoma
    gene = "IGF1R"
    Gene = Integrated_softplus_pac_log.analyse_single_gene(
        [i for i, j in Integrated_softplus_pac_log.idx2gene.items() if j == gene][0],
        gene,
    )
    Gene.plot_context_weights(
        tissues="all",
        saveoutputdir=outputdir,
        dataversion=Integrated_softplus_pac_log.dataversion,
    )
    Gene.plot_model_fit(saveoutputdir=outputdir)

    # CCT4: core-essential gene
    # ACCSL: never-essential gene
    for gene in ["SOX10", "BRAF", "KRAS", "TP53", "CCT4", "ACCSL", "MDM2", "MITF"]:
        Gene = Integrated_softplus_pac_log.analyse_single_gene(
            [i for i, j in Integrated_softplus_pac_log.idx2gene.items() if j == gene][
                0
            ],
            gene,
        )
        if gene in ["SOX10", "TP53", "BRAF", "NRAS"]:
            Gene.plot_context_weights(
                tissues="TissueSkin",
                saveoutputdir=outputdir,
                dataversion=Integrated_softplus_pac_log.dataversion,
            )
        if gene in ["TP53", "KRAS"]:
            Gene.plot_context_weights(
                tissues="TissueLarge_Intestine",
                saveoutputdir=outputdir,
                dataversion=Integrated_softplus_pac_log.dataversion,
            )
        if gene in ["TP53", "KRAS"]:
            Gene.plot_context_weights(
                tissues="TissuePancreas",
                saveoutputdir=outputdir,
                dataversion=Integrated_softplus_pac_log.dataversion,
            )
        if gene in ["TP53", "KRAS"]:
            Gene.plot_context_weights(
                tissues="TissueLung",
                saveoutputdir=outputdir,
                dataversion=Integrated_softplus_pac_log.dataversion,
            )
        Gene.plot_context_weights(
            tissues="all",
            saveoutputdir=outputdir,
            dataversion=Integrated_softplus_pac_log.dataversion,
        )
        Gene.plot_model_fit(saveoutputdir=outputdir)

        # save the traces of theses genes so I can use them in gene-specific plots
        if gene in ["TP53", "PIK3CA", "BRAF", "KRAS", "NRAS"]:
            np.savetxt(
                outputdir + f"individual_genes/{gene}_95credinterval.txt",
                Gene.cred_interv["context_weights"][[0, 2, 4]],
            )
            np.savetxt(
                outputdir + f"individual_genes/{gene}_contexts.txt",
                Gene.contexts,
                fmt="%s",
            )


def calc_std_NEs(Integrated_softplus_pac_log):
    ne_lfcs = (
        Integrated_softplus_pac_log.lfcs[
            Integrated_softplus_pac_log.lfcs.gene_type == "NE"
        ]
        .drop(["Gene", "gene_type"], axis=1)
        .values.flatten()
    )
    return np.std(ne_lfcs)


def get_default_thresholds(Integrated_softplus_pac_log, outputdir, thresholds_f=None):
    thresholds_default = {}
    # -> need to transform this into the context weight space: ES = -1*log2(1-contextweight) => contextweight = 1-2**(-1*ES)
    # as default use the standard deviation of never-essentials as the threshold to find significantly increased/decreased essentiality in specific contexts
    # multiplier says how many standard deviations away from the never-essential distribution the context weight posterior should lie.
    thresholds_default["weight_thres_cd_multiplier"] = 1
    thresholds_default["weight_thres_tissue_multiplier"] = 1
    thresholds_default["tiss_cd_cont_thrs_multiplier"] = 1
    thresholds_default["weight_thres_cd"] = 1 - 2 ** (
        -1
        * thresholds_default["weight_thres_cd_multiplier"]
        * calc_std_NEs(Integrated_softplus_pac_log)
    )
    thresholds_default["weight_thres_tissue"] = 1 - 2 ** (
        -1
        * thresholds_default["weight_thres_tissue_multiplier"]
        * calc_std_NEs(Integrated_softplus_pac_log)
    )
    thresholds_default["tiss_cd_cont_thrs"] = 1 - 2 ** (
        -1
        * thresholds_default["tiss_cd_cont_thrs_multiplier"]
        * calc_std_NEs(Integrated_softplus_pac_log)
    )
    thresholds_default["pval_thr"] = 1e-2
    thresholds_default["FDR_thr"] = 0.1
    thresholds_default["FDR_method"] = "indep"
    thresholds_default["n_clns"] = 1

    # Very tissue essential genes are those where the essentiality score is > x
    # need to convert this into the context weight space: ES = -1*log2(1-contextweight) => contextweight = 1-2**(-1*ES)
    thresholds_default["tiss_essent_thr"] = 1 - 2 ** (-1)

    if thresholds_f is not None:
        with open(thresholds_f, "r") as file:
            thresholds = json.load(file)

        if "tiss_essent_thr" in thresholds.keys():
            thresholds["tiss_essent_thr"] = 1 - 2 ** (
                -1 * thresholds["tiss_essent_thr"]
            )

        # fill in missing thresholds with default
        missing_thr = set(thresholds_default.keys()).difference(set(thresholds.keys()))
        for thr in missing_thr:
            thresholds[thr] = thresholds_default[thr]
        # check if weight thresholds are requested as standard deviations of NEs
        if thresholds["weight_thres_cd"] == "std_NE":
            multiplier = thresholds["weight_thres_cd_multiplier"]
            thresholds["weight_thres_cd"] = 1 - 2 ** (
                -1 * multiplier * calc_std_NEs(Integrated_softplus_pac_log)
            )
        elif type(thresholds["weight_thres_cd"]) == str:
            thresholds["weight_thres_cd"] = float(thresholds["weight_thres_cd"])
        if thresholds["weight_thres_tissue"] == "std_NE":
            multiplier = thresholds["weight_thres_tissue_multiplier"]
            thresholds["weight_thres_tissue"] = 1 - 2 ** (
                -1 * multiplier * calc_std_NEs(Integrated_softplus_pac_log)
            )
        elif type(thresholds["weight_thres_tissue"]) == str:
            thresholds["weight_thres_tissue"] = float(thresholds["weight_thres_tissue"])
        if thresholds["tiss_cd_cont_thrs"] == "std_NE":
            multiplier = thresholds["tiss_cd_cont_thrs_multiplier"]
            thresholds["tiss_cd_cont_thrs"] = 1 - 2 ** (
                -1 * multiplier * calc_std_NEs(Integrated_softplus_pac_log)
            )
        elif type(thresholds["tiss_cd_cont_thrs"]) == str:
            thresholds["tiss_cd_cont_thrs"] = float(thresholds["tiss_cd_cont_thrs"])
    else:
        thresholds = thresholds_default

    thresholds["contgene_cutoffs"] = {
        "increase": {
            "pval": thresholds["pval_thr"],
            "FDR": thresholds["FDR_thr"],
            "ncls": thresholds["n_clns"],
        },
        "decrease": {
            "pval": thresholds["pval_thr"],
            "FDR": thresholds["FDR_thr"],
            "ncls": thresholds["n_clns"],
        },
        "tissue_increase": {
            "pval": thresholds["pval_thr"],
            "FDR": thresholds["FDR_thr"],
            "ncls": thresholds["n_clns"],
        },
        "tissue_decrease": {
            "pval": thresholds["pval_thr"],
            "FDR": thresholds["FDR_thr"],
            "ncls": thresholds["n_clns"],
        },
    }

    with open(f"{outputdir}/thresholds.json", "w") as file:
        json.dump(thresholds, file)
    return thresholds


def calc_prob_context_genes(
    Integrated_softplus_pac_log, plmcecs_inputs, outputdir, thresholds
):
    FDR_method = thresholds["FDR_method"]
    Integrated_softplus_pac_log.get_cd_context_associations(
        outputdir,
        plmcecs_inputs["cls_per_context"],
        sig_test="increase",
        weight_thres=thresholds["weight_thres_cd"],
        fdrmethod=FDR_method,
    )
    Integrated_softplus_pac_log.get_cd_context_associations(
        outputdir,
        plmcecs_inputs["cls_per_context"],
        sig_test="decrease",
        weight_thres=(-1 * thresholds["weight_thres_cd"]),
        fdrmethod=FDR_method,
    )
    Integrated_softplus_pac_log.get_tissue_context_associations(
        outputdir,
        plmcecs_inputs["cls_per_context"],
        weight_thres=thresholds["weight_thres_tissue"],
        sig_test="increase",
        fdrmethod=FDR_method,
    )

    Integrated_softplus_pac_log.get_tissue_context_associations(
        outputdir,
        plmcecs_inputs["cls_per_context"],
        weight_thres=(-1 * thresholds["weight_thres_tissue"]),
        sig_test="decrease",
        fdrmethod=FDR_method,
    )

    Integrated_softplus_pac_log.get_ne_associations(
        outputdir, plmcecs_inputs["cls_per_context"], sig_thr=0.9
    )


def call_context_genes(Integrated_softplus_pac_log, outputdir, thresholds):
    thrs = thresholds["contgene_cutoffs"]
    tiss_cd_cont_thrs = thresholds["tiss_cd_cont_thrs"]
    tiss_essent_thr = thresholds["tiss_essent_thr"]

    Integrated_softplus_pac_log.define_context_genes(
        thrs,
        outputdir,
        tiss_cd_cont_thrs=tiss_cd_cont_thrs,
        remove_core="tissue",
        tiss_essent_thr=tiss_essent_thr,
    )


def annotate_potessential_context(Integrated_softplus_pac_log, outputdir):
    # get tissue uniqueness of genes in cancerdriver-tissue contexts
    Integrated_softplus_pac_log.define_robustly_unique_genes(outputdir)

    nb_cd_genes = len(Integrated_softplus_pac_log.cancer_drivers)
    num_columns = min(nb_cd_genes, 5)
    num_rows = (nb_cd_genes + num_columns - 1) // num_columns

    Integrated_softplus_pac_log.plot_tissue_unique_genes(
        Integrated_softplus_pac_log.cancer_drivers,
        outputdir,
        ncol=num_columns,
        nrow=num_rows,
    )
    Integrated_softplus_pac_log.define_pottissues_shared_genes(outputdir)


if __name__ == "__main__":
    argParser = argparse.ArgumentParser()

    argParser.add_argument(
        "--modelmat",
        type=str,
        dest="modelmat",
        help="Model matrix file",
    )

    argParser.add_argument(
        "--lfcs",
        type=str,
        dest="lfcs",
        help="Essentiality score file",
    )

    argParser.add_argument(
        "--ncln_cont",
        type=str,
        dest="ncln_cont",
        help="Number of cell lines per context table",
    )

    argParser.add_argument(
        "--softpluscoeffs",
        type=str,
        dest="softpluscoeffs",
        help="Softplus mean and std fit coefficients table",
    )

    argParser.add_argument(
        "--readme",
        type=str,
        dest="readme",
        help="PLMCECS README file",
    )

    argParser.add_argument(
        "--trace",
        type=str,
        dest="trace",
        help="PLMCECS trace file",
    )

    argParser.add_argument(
        "--credibility_intervals",
        type=str,
        dest="credibility_intervals",
        help="PLMCECS credibility intervals file",
    )

    argParser.add_argument(
        "--guide_loc_scale",
        type=str,
        dest="guide_loc_scale",
        help="PLMCECS guide_loc_scale file",
    )

    argParser.add_argument(
        "--modelchoice",
        type=str,
        default="linear_softplus_log",
        choices=(
            "linear",
            "linear_softplus_log",
        ),
        dest="modelchoice",
        help="choice of model",
    )

    argParser.add_argument(
        "--dataversion",
        type=str,
        default="pacini2021",
        dest="dataversion",
        help="Essentiality data version",
    )

    argParser.add_argument(
        "--thresholds",
        type=str,
        default=None,
        dest="thresholds",
        help="JSON file with thresholds",
    )

    argParser.add_argument(
        "--ceg_fiper_file",
        type=str,
        dest="ceg_fiper_file",
        help="FiPer core essentials file",
    )

    argParser.add_argument(
        "--ceg_file",
        type=str,
        dest="ceg_file",
        help="Gold standard core essentials file",
    )

    argParser.add_argument(
        "--neg_file",
        type=str,
        dest="neg_file",
        help="Gold standard never essentials file",
    )

    argParser.add_argument(
        "--outputdir",
        type=str,
        default=".",
        dest="outputdir",
        help="Output folder",
    )

    args = argParser.parse_args()

    create_folders(args.outputdir)

    # load the CoRe set of core-essentials, Vinceti et al. 2021
    with open(args.ceg_fiper_file) as file:
        core_essentials_FiPer_AUC = [line.rstrip("\n") for line in file]
    with open(args.ceg_file) as file:
        core_essentials_Core = [line.rstrip("\n") for line in file]
    with open(args.neg_file) as file:
        never_essentials_Core = [line.rstrip("\n") for line in file]

    plmcecs_inputs = load_plmcecs_inputs(
        args.modelmat, args.ncln_cont, args.lfcs, args.softpluscoeffs
    )
    plmcecs_outputs = {
        "README": args.readme,
        "trace": args.trace,
        "credibility_intervals": args.credibility_intervals,
        "guide_loc_scale": args.guide_loc_scale,
    }
    # dfg
    Integrated_softplus_pac_log = init_context_analysis(
        plmcecs_inputs,
        plmcecs_outputs,
        args.modelchoice,
        args.dataversion,
    )

    analyse_specific_genes(Integrated_softplus_pac_log, args.outputdir)

    thresholds = get_default_thresholds(
        Integrated_softplus_pac_log, args.outputdir, thresholds_f=args.thresholds
    )

    calc_prob_context_genes(
        Integrated_softplus_pac_log, plmcecs_inputs, args.outputdir, thresholds
    )

    call_context_genes(Integrated_softplus_pac_log, args.outputdir, thresholds)

    lists = {
        "CoRe_FiPer_AUC": core_essentials_FiPer_AUC,
        "CoRe_BAGEL_core": core_essentials_Core,
        "CoRe_BAGEL_never": never_essentials_Core,
    }
    Integrated_softplus_pac_log.annotate_core_genes(
        external_lists=lists, saveoutputdir=args.outputdir
    )

    annotate_potessential_context(Integrated_softplus_pac_log, args.outputdir)

    Integrated_softplus_pac_log.get_gene_cls_context_table(
        args.outputdir, simpleclns=True
    )
    Integrated_softplus_pac_log.get_gene_cls_context_table(
        args.outputdir, simpleclns=False
    )

    Integrated_softplus_pac_log.plot_nb_context(
        Integrated_softplus_pac_log.context_genes_pos,
        "Number of cancer driver contexts",
        "cancerdriver",
        args.outputdir,
        cont_type="increase",
    )
    Integrated_softplus_pac_log.plot_nb_context(
        Integrated_softplus_pac_log.tissue_context_genes_pos,
        "Number of tissue contexts",
        "tissue",
        args.outputdir,
        cont_type="tissue",
    )
    Integrated_softplus_pac_log.plot_nb_context(
        Integrated_softplus_pac_log.context_gene_assoc_merge,
        "Number of contexts",
        "all",
        args.outputdir,
        cont_type="increase",
    )

    # investigate trend of essentiality based on context
    Integrated_softplus_pac_log.plot_diff_ess_context(args.outputdir, simpleclns=True)
    Integrated_softplus_pac_log.get_diff_ess_context_gene(
        args.outputdir, simpleclns=True
    )
    Integrated_softplus_pac_log.plot_mean_ess_context(
        args.outputdir, pos_pos=2, neg_pos=-0.4, simpleclns=True
    )

    Integrated_softplus_pac_log.plot_diff_ess_context(args.outputdir, simpleclns=False)
    Integrated_softplus_pac_log.get_diff_ess_context_gene(
        args.outputdir, simpleclns=False
    )
    Integrated_softplus_pac_log.plot_mean_ess_context(
        args.outputdir, pos_pos=2, neg_pos=-0.4, simpleclns=False
    )
