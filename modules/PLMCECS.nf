#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process prepare_PLMCECS_input {
    container 'file://env/python_pandas.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    pattern: "*.csv",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    pattern: "all_genes.txt",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/plots/",
    pattern: "*.png",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), path(model_matrix)
        tuple path(cell_line_metadata), path(cell_line_essentiality), path(cell_line_mutations)
        tuple path(core_essent_list), path(never_essent_list)
    output:
        tuple val(cd_definition), val(thr_ncln), path('essentiality_scores.csv'), path(model_matrix), path('softplus_mean_std_fit_coeffs.csv'), path('ncls_percontext.csv'), emit: plmcecsinputs
        path '*', emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), path("output.txt"), emit: textoutput

    script:
    """
    echo "prepare_PLMCECS_input.py" > output.txt
    prepare_PLMCECS_input.py \
        --modelmatrix ${model_matrix} \
        --essentialityscores ${cell_line_essentiality} \
        --ceg_file ${core_essent_list} \
        --neg_file ${never_essent_list} \
        --outputdir ./ >> output.txt
    echo "----------------------------------" >> output.txt
    """
}

process prepare_PLMCECS_input_plots {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/plots_separated/",
    pattern: "*.png",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/plots_separated/",
    pattern: "*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/softplus_fit/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/softplus_fit/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/softplus_fit/",
    pattern: "Figure1_mean_std_CENE_softplusfit_data.csv",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), path(essentiality_scores), path(model_matrix), path(softpluscoeffs), path(ncls_percontext)
    output:
        path('*.png'), emit: publishoutput_png
        path('*.pdf'), emit: publishoutput_pdf
        path('Figure1_mean_std_CENE_softplusfit_data.csv'), emit: publishoutput_data
        path("output.txt"), emit: textoutput

    script:
    """
    echo "prepare_PLMCECS_input_plots.py" > output.txt
    prepare_PLMCECS_input_plots.py \
        --essentiality_scores ${essentiality_scores} \
        --softplus_coeffs ${softpluscoeffs} \
        --outputdir ./ >> output.txt
    echo "----------------------------------" >> output.txt
    """
}

process run_PLMCECS {
    container 'file://env/python_pyro.sif'
    containerOptions = '--nv'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    mode: 'copy',
    saveAs: { filename ->
        filename.endsWith('.png') ? null : filename
    }  

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/plots/",
    pattern: "*.png",
    mode: 'copy'

    executor 'slurm'
    time '2:00:00'
    cpus 4
    memory '120 GB'
    clusterOptions = '--gres=gpu:a100:1'

    input:
        tuple val(cd_definition), val(thr_ncln), path(essentiality_scores), path(model_matrix), path(softpluscoeffs), path(ncls_percontext)
    output:
        tuple val(cd_definition), val(thr_ncln), path('trace.hdf5'), path('credibility_intervals.hdf5'), path('guide_loc_scale.hdf5'), path('README.txt'), emit: plmcecsoutputs
        path '*', emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), path("output.txt"), emit: textoutput

    script:
    """
    echo "run_PLMCECS.py" > output.txt
    fit_model_gpu.py \
        --lfcs ${essentiality_scores} \
        --modelmat ${model_matrix} \
        --modelchoice linear_softplus_log \
        --softplus_coeffs ${softpluscoeffs} \
        -prior normal \
        -mu 0 \
        -std 0.3 \
        -nsteps 25000 \
        --outputdir ./ >> output.txt
    echo "----------------------------------" >> output.txt
    """
}

process create_threshold_file {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:05:00'
    cpus 1
    memory '1 GB'

    input:
        val weight_thres_cd
        val weight_thres_cd_multiplier
        each weight_thres_tissue_multiplier
        each tiss_cd_cont_thrs_multiplier
        each ncln_thres

    output:
        tuple val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path('thresholds_input.json')

    script:
    """
    echo '{
    "weight_thres_cd_multiplier": '${weight_thres_cd_multiplier}',
    "weight_thres_tissue_multiplier": '${weight_thres_tissue_multiplier}',
    "tiss_cd_cont_thrs_multiplier": '${tiss_cd_cont_thrs_multiplier}',
    "weight_thres_cd": "${weight_thres_cd}",
    "weight_thres_tissue": "std_NE",
    "tiss_cd_cont_thrs": "std_NE",
    "pval_thr": 0.01,
    "FDR_thr": 0.1,
    "FDR_method": "indep",
    "core_ess_thres": 0.95,
    "n_clns": ${ncln_thres},
    "tiss_essent_thr": 1
    }' > thresholds_input.json
    """
}

process call_context_genes {
    container 'file://env/plmcecs_python.sif'

    // publishDir "${output_dir}/modelx_thresholdsy/",
    // pattern: '*/*',
    // mode: 'copy'

    // publishDir "${output_dir}/modelx_thresholds_${weight_thres_cd}_${weight_thres_cd_multiplier}_${weight_thres_tissue_multiplier}_${tiss_cd_cont_thrs_multiplier}/",
    // pattern: '*',
    // mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/",
    pattern: "*",
    mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '30 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), path(essentiality_scores), path(model_matrix), path(softpluscoeffs), path(ncls_percontext), path(trace), path(cred_interval), path(guide_loc_scale), path(readme), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(ceg_fiper_file), path(ceg_file), path(neg_file)

    output:
        path('*'), emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path("output.txt"), emit: textoutput
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/essent_context_genes_allcls_*essentthr_*pval_*FDR_*ncls_*tisscdcont.csv.gz'), path('associations/integrated_nonessential_context_associations_probabilities_*essenthr_*pval.csv'),  emit: geneclncont
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/integrated_tissuecontext_associations_*essentthr_*pval_*FDR_*ncls.csv'), path('associations/integrated_tissuecontext_associations_*essentthr_*pval_*FDR_*ncls_sign.csv'),  emit: tissueincrease
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/integrated_tissuecontext_decrease_associations_*essentthr_*pval_*FDR_*ncls.csv'), path('associations/integrated_tissuecontext_decrease_associations_*essentthr_*pval_*FDR_*ncls_sign.csv'),  emit: tissuedecrease
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/integrated_increase_context_associations_*essentthr_*pval_*FDR_*ncls_*tisscdcont.csv'), path('associations/integrated_increase_context_associations_*essentthr_*pval_*FDR_*ncls_*tisscdcont_sign.csv'),  emit: cdincrease
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/integrated_decrease_context_associations_*essentthr_*pval_*FDR_*ncls_*tisscdcont.csv'), path('associations/integrated_decrease_context_associations_*essentthr_*pval_*FDR_*ncls_*tisscdcont_sign.csv'),  emit: cddecrease
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/integrated_allcontext_associations_*essentthr_*pval_*FDR_*ncls-tissue_*essentthr_*pval_*FDR_*ncls_*tisscdcont-increase_sign.csv'), path('associations/integrated_allcontext_associations_*essentthr_*pval_*FDR_*ncls-tissue_*essentthr_*pval_*FDR_*ncls_*tisscdcont-decrease_sign.csv'),  emit: allcontext
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path('associations/gene_annotated_core.csv'),  emit: geneannotcone

    script:
    """
    echo "call_context_genes.py" > output.txt
    call_context_genes.py \
        --modelmat ${model_matrix} \
        --lfcs ${essentiality_scores} \
        --ncln_cont ${ncls_percontext} \
        --softpluscoeffs ${softpluscoeffs} \
        --readme ${readme} \
        --trace ${trace} \
        --credibility_intervals ${cred_interval} \
        --guide_loc_scale ${guide_loc_scale} \
        --modelchoice linear_softplus_log \
        --dataversion pacini2021 \
        --thresholds ${thresholds} \
        --ceg_fiper_file ${ceg_fiper_file} \
        --ceg_file ${ceg_file} \
        --neg_file ${neg_file} \
        --outputdir ./ >> output.txt
    echo "----------------------------------" >> output.txt
    """

}

process classify_cd_context_genes {
    container 'file://env/plmcecs_python.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/associations/sign_vs_shared/",
    pattern: "*",
    mode: 'copy'

    executor 'slurm'
    time '1h'
    cpus 1
    memory '30 GB'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(all_context_assocs), path(sign_context_assocs), val(tabletype)
    
    output:
        tuple path('*_sign_vs_potential_associations*'), path('*_robust_unique_shared_genes.*'), path('*_geneclassification_tissue_thresholds.csv'), path("*_potential_association_test.csv"), emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), val(tabletype), path('*_sign_pot_associations_geneclass.csv'), emit: assocclassification
    script:
    """
    classify_context_genes.py \
        --contgenes_all ${all_context_assocs} \
        --contgenes_sign ${sign_context_assocs} \
        --tabletype ${tabletype} \
        --pval_thr "0.01"
    """
}

process plot_context_distributions {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/plots",
    pattern: "*",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/context_distributions/",
    pattern: "Figure1_*.png",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure1/context_distributions/",
    pattern: "Figure1_*.pdf",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/context_distributions/",
    pattern: "Figure1_*_data.csv",
    mode: 'copy'

    executor 'slurm'
    time '10min'
    cpus 1
    memory '20 GB'
    
    input:
        tuple val(cd_definition), 
          val(thr_ncln), 
          val(weight_thres_cd),
          val(weight_thres_cd_multiplier),
          val(weight_thres_tissue_multiplier),
          val(tiss_cd_cont_thrs_multiplier),
          val(ncln_thres),
          path(thresholds),
          path(cd_increase),
          path(cd_decrease),
          path(tissue_increase),
          path(tissue_decrease),
          path(geneannotcone)
          
    output:
        path('Figure1_nb_contextgenes_panelfigure_distribution*'), emit: plots
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path("output.txt"), emit: textoutput

    script:
    """
    echo "plot_distribution_context_pergene.py" > output.txt
    plot_distribution_context_pergene.py \
        --cd-increase ${cd_increase} \
        --cd-decrease ${cd_decrease} \
        --t-increase ${tissue_increase} \
        --t-decrease ${tissue_decrease} \
        --allgenes ${geneannotcone} \
        --output-dir . >> output.txt

    echo "----------------------------------" >> output.txt
    """
}
