#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process analyse_omics_layers {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:30:00'
    cpus 1
    memory '20 GB'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/omics",
    pattern: "literatureexamples/*",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/omics",
    pattern: "*.png",
    mode: 'copy'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/omics",
    pattern: "*.pdf",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/omics",
    pattern: "*.csv",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/omics",
    pattern: "output.txt",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/omics/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/omics/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/omics/",
    pattern: "Figure1_*_data.csv",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(gene_cln_cont_table), path(geneannotcone), path(essentiality_scores), path(rna_expression_data), path(proteomics_data), path(cell_line_metadata)
    output:
        tuple path("*_context_effect_deltaZ_by_gene.csv"), path("*_variance_SD_by_group*.csv"), path("*_context_effect_deltaZ_histogram_data.csv"), path("Figure1_contextgenes_omics*.csv"), path("contextgenes_omics.csv"), path('Figure1_enrichment_genecategories_omics_data.csv'), path('contextgenes_omics_stattests.csv'), emit: publishoutput
        path('output.txt'), emit: textoutput
        tuple path('*.png'), path('*.pdf'), path('literatureexamples/*'), emit: plots
    script:
    """
    echo "sanitychecks_omics_contextgenes.py" > output.txt
    sanitychecks_omics_contextgenes.py \
        --cln_meta ${cell_line_metadata} \
        --cln_cont_table ${gene_cln_cont_table} \
        --essentialityscores ${essentiality_scores} \
        --methylation ${params.depmap_methylation_data} \
        --rnaexpression ${rna_expression_data} \
        --proteomics ${proteomics_data} \
        --litexamples ${params.literatureexamples} \
        --geneannotcone ${geneannotcone} >> output.txt
    echo "----------------------------------" >> output.txt
    """
}

process intersect_context_cone {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '6 GB'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/cone_intersect",
    pattern: "*.png",
    mode: 'copy'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/cone_intersect",
    pattern: "*.pdf",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/associations",
    pattern: "gene_annotation_core_never_context.csv",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/cone_intersect",
    pattern: "output.txt",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/cone_intersect/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/cone_intersect/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/cone_intersect/",
    pattern: "Figure1_*_data.csv",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(gene_cont_incr_table), path(gene_cont_decr_table), path(gene_cln_cont_table), path(gene_coneannot_table), path(gene_classification)
    output:
        path('gene_annotation_core_never_context.csv'), emit: geneannot
        tuple path('Figure1_intersections_core_never_context*'), path('Figure1_comp_contextcorevsnoncore*'), path('Figure1_tissue_distribution_comp_contextcorevsnoncore_data.csv'), emit: outputs
        path('output.txt'), emit: textoutput

    script:
    """
    echo "sanitychecks_intersect_conegenes.py" > output.txt
    sanitychecks_intersect_conegenes.py \
        --increasecont ${gene_cont_incr_table} \
        --decreasecont ${gene_cont_decr_table} \
        --coneannot ${gene_coneannot_table} \
        --cln_cont_table ${gene_cln_cont_table} \
        --geneclass ${gene_classification} \
        >> output.txt
    echo "----------------------------------" >> output.txt
    """
}

process test_oncogene_addiction {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '6 GB'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/oncogene_addict",
    pattern: "*",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/oncogene_addiction/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/oncogene_addiction/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/oncogene_addiction/",
    pattern: "Figure1_*_data.csv",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(increase_cd_context), val(tabletype), path(assoc_classif)
    output:
        path('Figure1_oncogene_addiction*'), emit: plots

    script:
    """
    sanitychecks_oncogene_addiction.py \
        --thresholds ${thresholds} \
        --increase_cd ${increase_cd_context} \
        --assoc_classif ${assoc_classif} \
        --cosmic_census "${params.cosmic_census}"
    """
}

process compare_to_drugresponse {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:30:00'
    cpus 1
    memory '6 GB'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/drug_response/individual_genedrugs",
    pattern: "*drugresp_comp*",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/drug_response",
    pattern: "Figure1_*",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/sanitychecks/drug_response",
    pattern: "output.txt",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/drug_response/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/drug_response/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/drug_response/",
    pattern: "Figure1_*_data.csv",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(gene_cln_cont_table), path(drug_gdcs1), path(drug_gdcs2), path(drug_gdcs_meta), path(cell_line_metadata)
    output:
        tuple path('*.png'), path('*.pdf'), path('*.csv'), emit: publishoutput
        path('output.txt'), emit: textoutput

    script:
    """
    echo "sanitychecks_drugcomp.py" > output.txt
    sanitychecks_drugcomp.py \
        --cln_cont_table ${gene_cln_cont_table} \
        --cln_meta_path ${cell_line_metadata} \
        --gdsc1 ${drug_gdcs1} \
        --gdsc2 ${drug_gdcs2} \
        --drug_meta_path ${drug_gdcs_meta} >> output.txt
    echo "----------------------------------" >> output.txt
    """
}
