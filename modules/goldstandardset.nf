#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process download_pacini_st1 {
    executor 'local'

    output:
        path('pacini_st1.xls'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_goldstand_pacini_st1}" >> output.txt
    echo "Pacini et al. Score 2, Suppl. Table 1" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_pacini_st1} pacini_st1.xls
    """
}
process download_pacini_st5_figshare {
    executor 'local'

    output:
        path('39_allMarkers_all.Rdata'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_goldstand_pacini_st5figshare}" >> output.txt
    echo "Pacini et al. Score 2, Figshare RData object corresponding to Suppl. Table 5" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_pacini_st5figshare} 39_allMarkers_all.Rdata
    """
}

process convert_rdata_to_csv {
    container 'file://env/r_tidy.sif'

    publishDir "${output_dir}/processed_data/goldstandardsets/",
    pattern: "pacini_st5_figshare.csv.gz",
    mode: 'copy'

    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '2 GB'

    input:
        path rdata_file

    output:
        path 'pacini_st5_figshare.csv.gz'

    script:
    """
    Rscript -e '
    library(data.table)

    # Load the RData file
    load("${rdata_file}")

    # Convert the named list to a data.table
    if (!exists("allMarkers")) stop("allMarkers object not found in the RData file.")
    allMarkers_dt <- as.data.table(allMarkers)

    # Save as compressed CSV
    fwrite(allMarkers_dt, "pacini_st5_figshare.csv.gz", compress = "gzip")
    '
    """
}

process download_behan {
    executor 'local'

    output:
        tuple path('behan_st3.xlsx'), path('behan_st8.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local files: ${params.file_goldstand_behan_st3}, ${params.file_goldstand_behan_st8}" >> output.txt
    echo "Behan et al., Supplementary Data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_behan_st3} behan_st3.xlsx
    cp ${params.file_goldstand_behan_st8} behan_st8.xlsx
    """
}

process download_srivatsa_sd1 {
    executor 'local'

    output:
        path('srivatsa_sd1.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_goldstand_srivatsa_sd1}" >> output.txt
    echo "Srivatsa et al., Suppl. Data 1" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_srivatsa_sd1} srivatsa_sd1.xlsx
    """
}

process download_srivatsa_sd2 {
    executor 'local'

    output:
        path('srivatsa_sd2.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_goldstand_srivatsa_sd2}" >> output.txt
    echo "Srivatsa et al., Suppl. Data 2" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_srivatsa_sd2} srivatsa_sd2.xlsx
    """
}

process download_srivatsa_sd5 {
    executor 'local'

    output:
        path('srivatsa_sd5.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_goldstand_srivatsa_sd5}" >> output.txt
    echo "Srivatsa et al., Suppl. Table 5" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_goldstand_srivatsa_sd5} srivatsa_sd5.xlsx
    """
}

process download_kim_st2 {
    executor 'local'

    output:
        path('kim_st2.txt'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_kim_st2}" >> output.txt
    echo "Kim et al., Suppl. Table 2" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_kim_st2} kim_st2.txt
    """
}

process generate_goldstandard_tables {
    container 'file://env/python_pandas.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/goldstandardset/",
        pattern: "*assoc_table_noncore_nodupl*",
        mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(plmcecs_tissue), path(plmcecs_tisscd), path(all_genes), path(pacini_st1), path(pacini_st5), path(behan_st3), path(behan_st8), path(srivatsa_sd1), path(srivatsa_sd2), path(srivatsa_sd5), path(kim_st2)

    output:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(all_genes), path('tiss_assoc_table_noncore_nodupl_strict.csv'), path('tisscd_assoc_table_noncore_nodupl_strict.csv'), emit: goldstandard_tables
        path 'output_gs_tables.txt', emit: textoutput
        tuple path('tiss_assoc_table_noncore_nodupl.csv'), path('tisscd_assoc_table_noncore_nodupl.csv'), emit: lenient_tables

    script:
    """
    echo "generate_goldstandard_tables.py" > output_gs_tables.txt
    goldstandard_generate_tables.py \
        --plmcecs_tissue ${plmcecs_tissue} \
        --plmcecs_tisscd ${plmcecs_tisscd} \
        --dvir_st3 ${params.goldstand_dvir_st3_path} \
        --centools ${params.goldstand_sharma_path} \
        --pacini_st1 ${pacini_st1} \
        --behan_st3 ${behan_st3} \
        --kim_st2 ${kim_st2} \
        --pacini_st5_figshare ${pacini_st5} \
        --behan_st8 ${behan_st8} \
        --srivatsa_sd1 ${srivatsa_sd1} \
        --srivatsa_sd2 ${srivatsa_sd2} \
        --srivatsa_sd5 ${srivatsa_sd5} \
        --core_classif ${all_genes} \
        --output_dir ./ >> output_gs_tables.txt
    echo "----------------------------------" >> output_gs_tables.txt
    """
}

process generate_goldstandard_plots {
    container 'file://env/plmcecs_python.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/goldstandardset/plots/",
        mode: 'copy'

    publishDir "${figure_dir}/Figure2/goldstandard_plots/",
        pattern: "Figure2_*",
        mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(all_genes), path(tiss_goldstandard), path(tisscd_goldstandard), path(tfs)

    output:
        tuple path('*.png'), path('*.pdf'), emit: plots
        path('*.csv'), emit: metrics
        path 'output_gs_plots.txt', emit: textoutput

    script:
    """
    echo "generate_goldstandard_plots.py" > output_gs_plots.txt
    goldstandard_generate_plots.py \
        --tiss_assoc_table ${tiss_goldstandard} \
        --tisscd_assoc_table ${tisscd_goldstandard} \
        --all_genes ${all_genes} \
        --tfs ${tfs} \
        --cosmic_census "${params.cosmic_census}" \
        --output_dir ./ >> output_gs_plots.txt
    echo "----------------------------------" >> output_gs_plots.txt
    """
}

process generate_sankey_plots {
    container 'file://env/r_tidy.sif'
    
    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/goldstandardset/plots",
        mode: 'copy'

    publishDir "${figure_dir}/Figure2/goldstandard_plots/",
        pattern: "Figure2_*",
        mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(all_genes), path(tiss_goldstandard), path(tisscd_goldstandard)

    output:
        path('*_combined_alluvial.png'), emit: sankey_plots
        path('*_combined_alluvial_data.csv'), emit: sankey_plots_data
        path 'output_gs_sankey.txt', emit: textoutput

    script:
    """
    echo "goldstandard_sankey_plots.R" > output_gs_sankey.txt
    goldstandard_sankey_plots.R \
        ${tiss_goldstandard} \
        ${tisscd_goldstandard} \
        ./Figure2_tiss_tisscd_strict_ \
        ${projectDir} >> output_gs_sankey.txt
    echo "----------------------------------" >> output_gs_sankey.txt
    """
}

process intersect_psgs {
    container 'file://env/plmcecs_python.sif'
    
    executor 'slurm'
    time '00:30:00'
    cpus 1
    memory '16 GB'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns/contextgenes_${weight_thres_cd}cdweight_${weight_thres_cd_multiplier}cdmulti_${weight_thres_tissue_multiplier}tissmulti_${tiss_cd_cont_thrs_multiplier}cdtissmulti_${ncln_thres}nclns/goldstandardset/intersect_psgs",
    pattern: "*",
    mode: 'copy'

    publishDir "${figure_dir}/Figure1/intersect_psgs/",
    pattern: "Figure1_*.*",
    mode: 'copy'
    
    publishDir "${figure_dir}/Figure2/intersect_psgs/",
    pattern: "Figure2_*.*",
    mode: 'copy'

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
          path(geneannotcone),
          path(model_matrix),
          path(cell_line_metadata)
    output:
        path('Figure1_psgs_*'), emit: plots
        path('Figure2_psgs_*'), emit: plots_psgs
        path('lenoir_plmcecs_*.csv'), emit: agreement
        path('plmcecs_psg_lenoir_cosmic*.csv'), emit: agreement_genlevel
        path('output.txt'), emit: textoutput

    script:
    """
    echo "goldstandard_intersect_psgs.py" > output.txt
    goldstandard_intersect_psgs.py \
        --cd_increase ${cd_increase} \
        --cd_decrease ${cd_decrease} \
        --tissue_increase ${tissue_increase} \
        --tissue_decrease ${tissue_decrease} \
        --geneannotcone ${geneannotcone} \
        --psgs_lenoir ${params.psg_lenoir} \
        --cosmic_census "${params.cosmic_census}" \
        --model_matrix ${model_matrix} \
        --cell_line_metadata ${cell_line_metadata} >> output.txt
    echo "----------------------------------" >> output.txt
    """
}


