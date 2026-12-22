#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
process the integrated essentiality dataset:
0. remove cell lines that don't have a LFC in ALL genes (unclear why these are there, authors didn't note it anywhere)
1. quantile normalise the LFCs across cell lines
2. scale the LFCs to core- and never essential genes
*/
process scale_essentiality_data {
    container 'file://env/python_pandas.sif'

    publishDir "${output_dir}/processed_data/integrated_essentiality_dataset/",
    pattern: "*",
    mode: 'copy'

    input:
        tuple path(core_essent_list), path(never_essent_list)
    output:
        path 'integrated_qnorm_scaled_LFC.txt', emit: essentialityscores
        path '*', emit: publishoutput
        path "output.txt", emit: textoutput

    script:
    """
    echo "qnorm_scale_logfc.py" > output.txt
    qnorm_scale_logfc.py \
        ${params.integrated_crispr_data} \
        ./ \
        ${core_essent_list} \
        ${never_essent_list} \
        --remove_g_cls cellline >> output.txt
    echo "----------------------------------" >> output.txt

    """
}

/*
harmonise cell line tables needed for PLMCECS inputs

create a common cell line ID called `dummyID`

merge cell line metadata from Broad and Sanger sources; tissue annotation of Sanger, but mutational annotation of Broad will be used

convert the essentiality data from wide to long format
*/
process harmonise_input_data {
    container 'file://env/r_tidy.sif'

    publishDir "${output_dir}/processed_data/harmonised_cell_line_datasets/",
    pattern: "cell_line*",
    mode: 'copy'

    input:
        path integrated_lfc_file
        path cln_meta_depmap_file
        path cln_meta_CMP_file
        path mutations_file
    output:
        path('cell_lines.txt'), emit: publishoutput
        tuple path('cell_line_metadata.csv'), path('cell_line_essentiality.csv'), path('cell_line_mutations.csv'), emit: harmonised_data
        path "output.txt", emit: textoutput

    script:
    """
    echo "harmonise_input_files.R" > output.txt
    harmonise_input_files.R \
        ${cln_meta_depmap_file} \
        ${cln_meta_CMP_file} \
        ${integrated_lfc_file} \
        ${mutations_file} \
        ./ >> output.txt
    echo "----------------------------------" >> output.txt

    """
}

/*
select cancer driver genes based on the definition provided by the user

cancer drivers are selected either based on hotspot mutations or mutations with clinical significance

only cancer drivers that have above mentioned mutations in a minimum number of cell lines are selected
*/
process select_cancerdriver_genes {
    container 'file://env/r_tidy.sif'

    publishDir "${output_dir}/processed_data/mutation_summary/${cd_definition}_${thr_ncln}nclns",
    pattern: "plot*",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/mutation_summary/${cd_definition}_${thr_ncln}nclns",
    pattern: "df*",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    pattern: "cell_line_mutations_cancerdrivers.csv",
    mode: 'copy'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    pattern: "cancerdriver_genes.txt",
    mode: 'copy'

    input:
        tuple path(celllines_meta_file), path(celllines_essentiality), path(mutations_file)
        tuple val(cd_definition), val(thr_ncln)
    output:
        path('*'), emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), path('cell_line_mutations_cancerdrivers.csv'), emit: cancerdrivers
        tuple val(cd_definition), val(thr_ncln), path ("output.txt"), emit: textoutput

    script:
    """
    echo "cellline_mutation_summary.R" > output.txt
    cellline_mutation_summary.R \
        ${params.basic_variables_path} \
        ${celllines_meta_file} \
        ${mutations_file} \
        ${cd_definition} \
        ${thr_ncln} \
        ./ >> output.txt
    echo "----------------------------------" >> output.txt

    """
}

/*
generates the model matrix

the model matrix is a one-hot encoding matrix of the Tissue and presence of relevant mutations in the selected cancer drivers for each cell line
it will have emptry interactions removed, duplicated columns merged and linearly dependent columns replaced by orthogonal vectors that span the space of the original columns
*/
process produce_model_matrix {
    container 'file://env/r_tidy.sif'

    publishDir "${output_dir}/processed_data/PLMCECS_files/${cd_definition}_${thr_ncln}nclns",
    pattern: "*",
    mode: 'copy'

    input:
        tuple path(celllines_meta_file), path(celllines_essentiality), path(mutations_file)
        tuple val(cd_definition), val(thr_ncln), path(cd_mutations_file)
    output:
        tuple path('model_matrix_raw.csv'), path('SPACES'), emit: publishoutput
        tuple val(cd_definition), val(thr_ncln), path('model_matrix.csv'), emit: modelmatrix
        tuple val(cd_definition), val(thr_ncln), path ("output.txt"), emit: textoutput
        
    script:
    """
    echo "produce_model_matrix.R" > output.txt
    produce_model_matrix.R \
        ${params.basic_variables_path} \
        ${celllines_meta_file} \
        ${cd_mutations_file} \
        ./ >> output.txt
    echo "----------------------------------" >> output.txt

    """
}

/*
query OmniPath for kinase-substrate relationships

takes a list of genes and queries OmniPath to retrieve all kinase-substrate
relationships where either the kinase or substrate is in the input gene list
*/
process query_omnipath_kinase_substrate {
    container 'file://env/omnipath.sif'

    publishDir "${output_dir}/processed_data/omnipath/",
    pattern: "*",
    mode: 'copy'

    input:
        tuple val(cd_definition), val(thr_ncln), val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), val(ncln_thres), path(thresholds), path(all_genes)
    output:
        path 'kinase_substrate_results.csv', emit: kinase_substrate_table
        path "output.txt", emit: textoutput

    script:
    """
    echo "query_omnipath_kinase_substrate.py" > output.txt
    query_omnipath_kinase_substrate.py \
        --all_genes ${all_genes} \
        --output kinase_substrate_results.csv >> output.txt
    echo "----------------------------------" >> output.txt

    """
}

/*
combine multiple Reactome pathway TSV files into one file

concatenates multiple Reactome pathway files and adds a reactome_pathway_name
column containing the pathway identifier extracted from each filename
*/
process combine_reactome_pathways {
    container 'file://env/plmcecs_python.sif'

    publishDir "${output_dir}/processed_data/reactome/",
    pattern: "*",
    mode: 'copy'

    input:
        path pathway_files
    output:
        path 'combined_reactome_pathways.tsv', emit: combined_pathways
        path "output.txt", emit: textoutput

    script:
    def fileList = pathway_files instanceof List ? pathway_files : [pathway_files]
    """
    echo "concat_reactome_pathways.py" > output.txt
    concat_reactome_pathways.py \
        ${fileList.join(' ')} \
        --output combined_reactome_pathways.tsv >> output.txt
    echo "----------------------------------" >> output.txt

    """
}