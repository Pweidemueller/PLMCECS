#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
 * Cancer drivers overview plot
 */

process plot_cancerdrivers_overview {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/cancerdrivers/", pattern: "*", mode: 'copy'

    publishDir "${figure_dir}/Figure4/",
        pattern: "Figure4_*",
        mode: 'copy'

    executor 'slurm'
    time '10min'
    cpus 1
    memory '8 GB'

    input:
    tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(cdincrease_table), val(tabletype_tissue), path(tincrease_table)

    output:
    tuple path("*.png"), path("*.pdf"), path("*.csv"), emit: cancerdrivers_plots

    script:
    """
    cancerdrivers_overview.py \
        --input ${cdincrease_table} \
        --tissue_input ${tincrease_table} \
        --tabletype ${tabletype} \
        --output Figure4_cancerdrivers_overview_ncontextessentialgenes
    """
}

process plot_cancerdrivers_overview_decrease {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/cancerdrivers/", pattern: "*", mode: 'copy'

    publishDir "${figure_dir}/Figure4/",
        pattern: "Figure4_*",
        mode: 'copy'

    executor 'slurm'
    time '10min'
    cpus 1
    memory '8 GB'

    input:
    tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(cddecrease_table), val(tabletype_tissue), path(tdecrease_table)

    output:
    tuple path("*.png"), path("*.pdf"), path("*.csv"), emit: cancerdrivers_plots

    script:
    """
    cancerdrivers_overview.py \
        --input ${cddecrease_table} \
        --tissue_input ${tdecrease_table} \
        --tabletype ${tabletype} \
        --output Figure4_cancerdrivers_overview_ncontextessentialgenes_decrease
    """
}

process plot_cancerdrivers_ras_focus {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/cancerdrivers/", pattern: "*", mode: 'copy'

    publishDir "${figure_dir}/Figure4/",
        pattern: "Figure4_*",
        mode: 'copy'

    executor 'slurm'
    time '30min'
    cpus 1
    memory '8 GB'

    input:
    tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(cdincrease_table), path(thres_json), path(all_genes), path(reactome_pathways), path(omnipath_kinase_substrate), path(stringdb_network), path(stringdb_protein_names)

    output:
    tuple path("*.png"), path("*.pdf"), path("output_cancerdrivers_ras_focus.txt"), path("*.csv"), emit: outputs

    script:
    """
    cancerdrivers_ras_focus.py \
        --cdincrease ${cdincrease_table} \
        --all_genes ${all_genes} \
        --msigdb_pathways ${params.msigdb_c2cpreactome_path} \
        --reactome_pathways ${reactome_pathways} \
        --omnipath_kinase_substrate ${omnipath_kinase_substrate} \
        --log_level INFO >> output_cancerdrivers_ras_focus.txt 2>&1
    """
}

/*
 * GENIE LOF clinical validation analysis
 */

process run_genie_lof_analysis {
    container 'file://env/r_genie.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/cancerdrivers/genie_lof/",
        pattern: "output_genie/**",
        mode: 'copy'

    publishDir "${figure_dir}/Figure4/",
        pattern: "output_genie/plots/Figure4_*.pdf",
        mode: 'copy'
    
    publishDir "${figure_dir}/Figure4/",
        pattern: "output_genie/plots/Figure4_*.csv",
        mode: 'copy'

    executor 'slurm'
    time '2h'
    cpus 1
    memory '32 GB'

    input:
    tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(cdincrease_table), path(tincrease_table), path(cddecrease_table), path(tdecrease_table), path(notcontext_essential), path(gene_annot_core_never), path(genie_mutations), path(genie_cna), path(genie_sample), path(genie_gene_matrix), path(genie_gene_panels), path(cosmic_cmc), path(gofcards), path(tissue_mapping), path(tsg_genes)

    output:
    path("output_genie/**"), emit: outputs

    script:
    """
    cancerdrivers_genieLOF.R \
        ${cdincrease_table} \
        ${tincrease_table} \
        ${cddecrease_table} \
        ${tdecrease_table} \
        ${gene_annot_core_never} \
        ${genie_mutations} \
        ${genie_cna} \
        ${genie_sample} \
        ${genie_gene_matrix} \
        ${genie_gene_panels} \
        ${cosmic_cmc} \
        ${gofcards} \
        ${tissue_mapping} \
        ${tsg_genes} \
        ${notcontext_essential} \
        output_genie
    """
}
