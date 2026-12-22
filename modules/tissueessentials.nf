#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process plot_tissueessential_overview {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tincreasetable)

    output:
        tuple path("*.png"), path("*.pdf"), path("*.csv"), path("*.txt"), emit: tissueessentials_plots

    script:
    """
    tissueessential_overview.py --assoctable ${Tincreasetable} --tabletype ${tabletype} >> output_tissuedistribution.txt
    """
}

process plot_tissueessential_overview_decrease {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/psgs/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tdecreasetable)

    output:
        tuple path("*.png"), path("*.pdf"), path("*.csv"), path("*.txt"), emit: tissuedecreaseessentials_plots

    script:
    """
    tissueessential_overview.py --assoctable ${Tdecreasetable} --tabletype ${tabletype} >> output_tissuedistribution_decrease.txt
    """
}

process plot_tissueessential_enrichment {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gene_fam_enrichment/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tincreasetable), path(thres_json), path(all_genes), path(tfs_table), path(interpro_toplevel_families), path(uniprot_interpro)

    output:
        tuple path("CRISPR_genes_notin_UniProt.txt"), path("assoctable_genes_notin_UniProt.txt"), emit: additional_data
        tuple path("*.png"), path("*.pdf"), path("*.csv"), path("*.txt"), emit: tissueessentials_enrichment_plots

    script:
    """
    tissueessential_enrichment.py --assoctable ${Tincreasetable} --all_genes ${all_genes} --tfs ${tfs_table} --interpro_families ${interpro_toplevel_families} --uniprot_interpro ${uniprot_interpro} >> output_proteinfam_enrichment.txt
    """
}

process plot_tissueessential_enrichment_decrease {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gene_fam_enrichment_decrease/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/psgs/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tdecreasetable), path(thres_json), path(all_genes), path(tfs_table), path(interpro_toplevel_families), path(uniprot_interpro)

    output:
        tuple path("CRISPR_genes_notin_UniProt.txt"), path("assoctable_genes_notin_UniProt.txt"), emit: additional_data
        tuple path("*.png"), path("*.pdf"), path("*.csv"), path("*.txt"), emit: tissueessentials_enrichment_plots

    script:
    """
    tissueessential_enrichment.py --assoctable ${Tdecreasetable} --all_genes ${all_genes} --tfs ${tfs_table} --interpro_families ${interpro_toplevel_families} --uniprot_interpro ${uniprot_interpro} >> output_proteinfam_enrichment.txt
    """
}

process plot_tissueessential_enrichment_pertissue {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gene_tissue_enrichment/",
        pattern: "*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tincreasetable), path(thres_json), path(all_genes), path(tf_regulons)

    output:
        tuple path("*.csv"), path("*.txt")

    script:
    """
    tissueessential_enrichmentpertissue.py --assoctable ${Tincreasetable} --all_genes ${all_genes} --tf_regulons ${tf_regulons} --msigdb_c5gobp ${params.msigdb_c5gobp_path} --msigdb_c2cp ${params.msigdb_c2cp_path} --msigdb_c6 ${params.msigdb_c6_path} --msigdb_c8 ${params.msigdb_c8_path} >> output_processes_enrichment.txt
    """
}

process plot_tissueessential_enrichment_pertissue_decrease {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gene_tissue_enrichment_decrease/",
        pattern: "*",
        mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '10 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tdecreasetable), path(thres_json), path(all_genes), path(tf_regulons)

    output:
        tuple path("*.csv"), path("*.txt")

    script:
    """
    tissueessential_enrichmentpertissue.py --assoctable ${Tdecreasetable} --all_genes ${all_genes} --tf_regulons ${tf_regulons} --msigdb_c5gobp ${params.msigdb_c5gobp_path} --msigdb_c2cp ${params.msigdb_c2cp_path} --msigdb_c6 ${params.msigdb_c6_path} --msigdb_c8 ${params.msigdb_c8_path} >> output_processes_enrichment.txt
    """
}

process analyze_gnomAD_mutations {
    container 'file://env/plmcecs_python.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gnomad_analysis/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '2h'
    cpus 4
    memory '20 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tincreasetable), path(thres_json), path(all_genes), path(gnomad_constraint)

    output:
        tuple path("*.png"), path("*.pdf"), path("*.txt"), path("Figure3_*.csv"), emit: constraint_plots
        path("gnomad_constraint_metrics.csv"), emit: constraint_metrics
        path("gnomad_constraint_summary.csv"), emit: constraint_summary
        path("gnomad_constraint_statistical_tests.csv"), emit: constraint_statistical_tests

    script:
    """
    tissueessential_gnomad.py \
        --gnomad_constraint ${gnomad_constraint} \
        --assoctable ${Tincreasetable} \
        --all_genes ${all_genes} \
        --output_dir . \
        --output_prefix "gnomad_constraint" >> output_gnomad_analysis.txt
    """
}

process analyze_gnomAD_mutations_decrease {
    container 'file://env/plmcecs_python.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/tissueessentials/gnomad_analysis_decrease/",
        pattern: "*",
        mode: 'copy'

    publishDir "${figure_dir}/Figure3/psgs/",
        pattern: "Figure3_*",
        mode: 'copy'

    executor 'slurm'
    time '2h'
    cpus 4
    memory '20 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path(Tdecreasetable), path(thres_json), path(all_genes), path(gnomad_constraint)

    output:
        tuple path("*.png"), path("*.pdf"), path("*.txt"), path("Figure3_*.csv"), emit: constraint_plots
        path("gnomad_constraint_metrics.csv"), emit: constraint_metrics
        path("gnomad_constraint_summary.csv"), emit: constraint_summary
        path("gnomad_constraint_statistical_tests.csv"), emit: constraint_statistical_tests

    script:
    """
    tissueessential_gnomad.py \
        --gnomad_constraint ${gnomad_constraint} \
        --assoctable ${Tdecreasetable} \
        --all_genes ${all_genes} \
        --output_dir . \
        --output_prefix "gnomad_constraint" >> output_gnomad_analysis.txt
    """
}
